"""The RECIST 1.1 engine (Eisenhauer et al., Eur J Cancer 2009) on hand-written synthetic scans."""

from dataclasses import replace

import pytest

from tumorkit import workbench
from tumorkit.model import GUIDELINE, OBSERVED, PLACEHOLDER, Entry, add_version, new_file
from tumorkit.workbench import response

NOW = "2026-01-01T00:00:00+00:00"
DAYS = {0: "2026-01-01", 28: "2026-01-29", 35: "2026-02-05", 42: "2026-02-12",
        49: "2026-02-19", 56: "2026-02-26", 84: "2026-03-26", 112: "2026-04-23",
        168: "2026-06-18"}


def les(id, mm=None, role="target", node=False, state="", site=None):
    return {"id": id, "site": site if site is not None else f"site of {id}", "role": role,
            "node": node, "mm": mm, "state": state}


def scan(day, *lesions):
    return Entry(kind="imaging", name="Lesion measurements (CT)", date=DAYS.get(day, day),
                 workbench="response", details={"modality": "CT", "lesions": list(lesions)})


def file_of(*scans, cancer="breast", extra=()):
    f = new_file("P-0001", "Synthetic example", cancer, kind="synthetic", now=NOW)
    return add_version(f, [*extra, *scans], "scans", now=NOW) if extra or scans else f


def sums(*totals):
    """One target lesion per scan, 56 days apart from day 0, each with the given size."""
    days = [0, 56, 112, 168]
    return file_of(*(scan(d, les("T1", t)) for d, t in zip(days, totals, strict=False)))


def test_the_workbench_is_registered_with_its_contract():
    wb = response.WORKBENCH
    assert workbench.register(wb) is wb and workbench.REGISTRY["response"] is wb
    assert (wb.key, wb.title, wb.kinds, wb.page) == ("response", "Response", (),
                                                    "app.views.response:render")
    assert response.SOURCE.kind == GUIDELINE and "Eisenhauer" in response.SOURCE.cite
    assert response.MIN_STABLE_SOURCE.kind == PLACEHOLDER
    assert "protocol" in response.MIN_STABLE_SOURCE.cite
    assert all(m["source"] is not None for m in wb.methods())


def test_the_worked_sequence_by_hand():
    """Two targets, 56 days apart, no treatment recorded, so the first scan is the baseline.

    baseline 60 + 40 = 100 mm.
    day 56:  40 + 25 = 65 mm: (65 - 100) / 100 = -35.0%, at least 30% below baseline: PR.
    day 112: 36 + 24 = 60 mm: -40.0% from baseline: PR; nadir before it 65 (day 56).
    day 168: 45 + 30 = 75 mm: nadir 60 (day 112); (75 - 60) / 60 = +25.0% and +15 mm, at least
             20% and 5 mm: PD.
    Best overall response with confirmation: the PR of day 56 is met again on day 112, 56 days
    later (at least 28): PR.
    """
    f = file_of(scan(0, les("T1", 60), les("T2", 40)), scan(56, les("T1", 40), les("T2", 25)),
                scan(112, les("T1", 36), les("T2", 24)), scan(168, les("T1", 45), les("T2", 30)))
    tps = response.timepoints(f)
    assert [p["response"] for p in tps] == ["PR", "PR", "PD"]
    assert [p["target_sum"] for p in tps] == [65, 60, 75]
    assert [p["pct_baseline"] for p in tps] == [-35.0, -40.0, -25.0]
    assert [p["nadir_sum"] for p in tps] == [100, 65, 60]
    assert tps[2]["nadir_date"] == DAYS[112] and tps[2]["pct_nadir"] == 25.0
    assert tps[2]["abs_nadir"] == 15 and tps[2]["baseline_sum"] == 100
    assert "first scan (no treatment recorded)" in tps[0]["baseline_basis"]
    best = response.best_overall(f)
    assert best["response"] == "PR" and best["confirmed"]["response"] == "PR"
    assert "confirmed by partial response" in best["rule"]
    [a] = response.alerts(f)
    assert a.consequence == 3 and a.trust == "strong" and a.evidence == OBSERVED
    assert a.threshold == response.SOURCE and a.key == "response:progression"
    assert a.opens == ("response", "e0004") and response.BASIS in a.what


@pytest.mark.parametrize("now, expected", [(70.1, "SD"), (70.0, "PR"), (69.9, "PR")])
def test_a_thirty_percent_fall_from_baseline_is_a_partial_response(now, expected):
    [p] = response.timepoints(sums(100, now))
    assert p["response"] == expected
    assert p["pct_baseline"] == round(now - 100, 1)


@pytest.mark.parametrize("before, now, expected", [
    (60, 72, "PD"),     # +20%, +12 mm
    (60, 71.9, "SD"),   # +19.8%
    (15, 18, "SD"),     # +20% but +3 mm: the 5 mm guard
    (25, 30, "PD"),     # +20% and +5 mm
    (25, 29.9, "SD")])
def test_a_twenty_percent_rise_over_the_nadir_needs_five_mm(before, now, expected):
    [p] = response.timepoints(sums(before, now))
    assert p["response"] == expected and p["nadir_sum"] == before


def test_the_nadir_includes_the_baseline_and_progression_is_against_it():
    tps = response.timepoints(sums(50, 40, 49))  # 49 is -2% from baseline, +22.5% and +9 mm
    assert [p["response"] for p in tps] == ["SD", "PD"]
    assert "above the nadir of 40 mm" in tps[1]["rule"]


@pytest.mark.parametrize("node_mm, expected", [(9.9, "CR"), (10, "PR")])
def test_a_complete_response_needs_every_target_node_under_ten_mm(node_mm, expected):
    f = file_of(scan(0, les("T1", 20), les("N1", 16, node=True)),
                scan(56, les("T1", state="absent"), les("N1", node_mm, node=True)))
    [p] = response.timepoints(f)
    assert p["target"] == expected and p["target_sum"] == node_mm  # a node keeps its short axis


def test_a_lesion_too_small_to_measure_counts_five_mm_unless_measured():
    f = file_of(scan(0, les("T1", 20), les("T2", 20)),
                scan(56, les("T1", state="too small"), les("T2", 10)),
                scan(112, les("T1", 3, state="too small"), les("T2", state="absent")))
    tps = response.timepoints(f)
    assert tps[0]["target_sum"] == 15 and tps[0]["response"] == "PR"
    assert tps[1]["target_sum"] == 3 and tps[1]["response"] == "PR"  # not gone: not a CR


def test_a_new_lesion_is_progression_even_while_targets_shrink():
    f = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 20), les("X1", 8, role="new")))
    [p] = response.timepoints(f)
    assert p["target"] == "PR" and p["new"] and p["response"] == "PD"
    assert p["rule"] == "new lesion(s) recorded: X1"
    absent_new = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 20),
                                                     les("X1", role="new", state="absent")))
    assert response.timepoints(absent_new)[0]["response"] == "PR"


def test_a_missing_target_is_not_evaluable_unless_the_measured_ones_prove_progression():
    """The paper's own example (section 4.4.2): a baseline sum of 50 mm over three lesions; two
    measured at follow-up sum 80 mm, which is progression whatever the third measures."""
    base = scan(0, les("T1", 20), les("T2", 20), les("T3", 10))
    f = file_of(base, scan(56, les("T1", 45), les("T2", 35), les("T3", state="not evaluable")))
    [p] = response.timepoints(f)
    assert p["response"] == "PD" and p["missing"] == ["T3"] and not p["complete"]
    assert "could only add to it" in p["rule"] and p["pct_baseline"] is None
    [a] = response.alerts(f)
    assert a.trust == "moderate" and "T3" in a.why_trust
    g = file_of(base, scan(56, les("T1", 15), les("T2", 15)))  # T3 not given at all
    [q] = response.timepoints(g)
    assert q["response"] == "NE" and q["missing"] == ["T3"]
    assert "not measured" in q["rule"] and response.alerts(g) == []


def test_a_baseline_without_every_target_measured_decides_nothing_but_progression():
    f = file_of(scan(0, les("T1", 40), les("T2", state="not evaluable")),
                scan(56, les("T1", 20), les("T2", 10)),
                scan(112, les("T1", 20), les("T2", 10), les("X1", role="new")))
    tps = response.timepoints(f)
    assert [p["response"] for p in tps] == ["NE", "PD"]
    assert "baseline lacks a measurement of target lesion(s) T2" in tps[0]["rule"]
    assert tps[0]["baseline_sum"] is None and not tps[0]["complete"]
    assert response.spider(f) == []


def test_a_lesion_is_followed_in_its_own_role():
    f = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 20, role="non-target")))
    assert response.timepoints(f)[0]["response"] == "NE"
    assert any("recorded as non-target but is not one" in c for c in response.checks(f))


def test_non_target_progression_alone_is_progression():
    f = file_of(scan(0, les("T1", 40), les("B1", role="non-target")),
                scan(56, les("T1", 38), les("B1", role="non-target",
                                            state="unequivocal progression")))
    [p] = response.timepoints(f)
    assert (p["target"], p["non_target"], p["response"]) == ("SD", "PD", "PD")
    assert "unequivocal progression of non-target lesion(s) B1" in p["rule"]


@pytest.mark.parametrize("target_after, other_after, expected", [
    (les("T1", state="absent"), les("B1", role="non-target", state="absent"), "CR"),
    (les("T1", state="absent"), les("B1", role="non-target"), "PR"),
    (les("T1", state="absent"), les("B1", role="non-target", state="not evaluable"), "PR"),
    (les("T1", 20), les("B1", role="non-target", state="not evaluable"), "PR"),
    (les("T1", 38), les("B1", role="non-target", state="not evaluable"), "SD"),
    (les("T1", state="not evaluable"), les("B1", role="non-target"), "NE")])
def test_the_time_point_table_with_target_disease(target_after, other_after, expected):
    f = file_of(scan(0, les("T1", 40), les("B1", role="non-target")),
                scan(56, target_after, other_after))
    assert response.timepoints(f)[0]["response"] == expected


@pytest.mark.parametrize("after, expected", [
    (les("B1", role="non-target", state="absent"), "CR"),
    (les("B1", role="non-target"), "non-CR/non-PD"),
    (les("B1", role="non-target", state="not evaluable"), "NE"),
    (les("B1", role="non-target", state="unequivocal progression"), "PD")])
def test_the_time_point_table_with_non_target_disease_only(after, expected):
    f = file_of(scan(0, les("B1", role="non-target")), scan(56, after))
    [p] = response.timepoints(f)
    assert p["response"] == expected and p["target"] is None and p["target_sum"] is None


def test_a_target_seen_again_after_a_complete_response_is_progression():
    f = file_of(scan(0, les("T1", 20)), scan(56, les("T1", state="absent")),
                scan(112, les("T1", 4)))
    assert [p["response"] for p in response.timepoints(f)] == ["CR", "PD"]


def test_a_target_back_after_a_target_only_cr_is_added_to_the_sum_not_progression():
    """T1 20 + T2 30 = 50 mm with non-target B1. Day 56: both targets gone, B1 still there: the
    targets are CR but the time point is PR. Day 112: T1 3 mm. The patient never reached an
    overall CR, so 3 mm goes into the sum: 3 against the nadir 0 is under 5 mm (not PD) and
    -94% from 50 (PR)."""
    nt = les("B1", role="non-target")
    f = file_of(scan(0, les("T1", 20), les("T2", 30), nt),
                scan(56, les("T1", state="absent"), les("T2", state="absent"), nt),
                scan(112, les("T1", 3), les("T2", state="absent"), nt))
    tps = response.timepoints(f)
    assert [(p["target"], p["response"]) for p in tps] == [("CR", "PR"), ("PR", "PR")]
    assert response.alerts(f) == []


def test_a_non_target_back_after_an_overall_cr_is_progression():
    gone = les("B1", role="non-target", state="absent")
    f = file_of(scan(0, les("T1", 20), les("B1", role="non-target")),
                scan(56, les("T1", state="absent"), gone),
                scan(112, les("T1", state="absent"), les("B1", role="non-target")))
    tps = response.timepoints(f)
    assert [p["response"] for p in tps] == ["CR", "PD"]
    assert "present again after an overall complete response" in tps[1]["rule"]


def test_a_target_node_after_an_overall_cr_stays_on_the_sum_rule():
    f = file_of(scan(0, les("T1", 20), les("N1", 16, node=True)),
                scan(56, les("T1", state="absent"), les("N1", 8, node=True)),
                scan(112, les("T1", state="absent"), les("N1", 11, node=True)))
    assert [p["response"] for p in response.timepoints(f)] == ["CR", "PR"]  # 11 vs 36: -69%


@pytest.mark.parametrize("third, expected", [
    (les("N1", 15, role="non-target", node=True), "PD"),     # disease again after a CR
    (les("N1", 8, role="non-target", node=True), "CR"),      # under 10 mm: a normal node
    (les("N1", role="non-target", node=True), "PD")])        # present, no size
def test_a_non_target_node_after_an_overall_cr(third, expected):
    """N1 (non-target node) 18, 6, then the third value, with T1 gone from day 56."""
    f = file_of(scan(0, les("T1", 20), les("N1", 18, role="non-target", node=True)),
                scan(56, les("T1", state="absent"), les("N1", 6, role="non-target", node=True)),
                scan(112, les("T1", state="absent"), third))
    tps = response.timepoints(f)
    assert [p["response"] for p in tps] == ["CR", expected]
    if expected == "PD":
        assert "Table 3, note a), for review" in tps[1]["rule"]


def test_a_lesion_absent_at_a_course_baseline_is_new_when_it_returns():
    """X1 is new at line 1's growth scan (PD); line 2's baseline records it as new but absent;
    back at 8 mm during line 2, it is a new lesion of line 2: PD."""
    f = file_of(scan(0, les("T1", 40)), scan("2026-03-01", les("T1", 42), les("X1", 5, role="new")),
                scan("2026-03-08", les("T1", 41), les("X1", role="new", state="absent")),
                scan("2026-05-01", les("T1", 40), les("X1", 8, role="new")),
                extra=(line("One", DAYS[0]), line("Two", "2026-03-10")))
    tps = response.timepoints(f)
    assert [(p["course"], p["response"]) for p in tps] == [(1, "PD"), (1, "SD"), (2, "PD")]
    assert tps[2]["baseline_date"] == "2026-03-08"
    assert tps[2]["rule"] == "new lesion(s) recorded: X1 (absent at the course's baseline)"
    found = "\n".join(response.checks(f))
    assert "X1 is recorded absent at the baseline of 2026-03-08: it is not baseline disease" in (
        found)
    stays = file_of(scan(0, les("T1", 40), les("B1", role="non-target", state="absent")),
                    scan(56, les("T1", 38), les("B1", role="non-target", state="absent")))
    assert [p["response"] for p in response.timepoints(stays)] == ["SD"]
    assert any("B1 is recorded absent at the baseline of 2026-01-01: it is not baseline disease"
               in c for c in response.checks(stays))
    back = file_of(scan(0, les("T1", 40), les("B1", role="non-target", state="absent")),
                   scan(56, les("T1", 38), les("B1", role="non-target")))
    assert response.timepoints(back)[0]["response"] == "PD"


@pytest.mark.parametrize("later, expected", [
    (les("N2", 8, node=True), "SD"),                                    # under 10 mm: normal
    (les("N2", node=True, state="too small"), "SD"),                     # too small: normal
    (les("N2", 12, node=True), "PD"),                                    # 10 mm or more
    (les("B2", 3, role="non-target", state="unequivocal progression"), "PD"),  # the reader's call
    (les("N3", 4, role="non-target", node=True, state="unequivocal progression"), "PD"),
    (les("X1", 4, role="new", node=True), "PD")])                        # stated as new
def test_a_lesion_absent_at_the_baseline_by_its_size_and_by_what_the_record_states(later,
                                                                                   expected):
    f = file_of(scan(0, les("T1", 40), les("N2", node=True, state="absent"),
                     les("B2", role="non-target", state="absent"),
                     les("N3", role="non-target", node=True, state="absent")),
                scan(56, les("T1", 38), later))
    assert response.timepoints(f)[0]["response"] == expected


def test_a_new_lesion_at_a_course_baseline_is_followed_as_baseline_disease():
    """Line 1 progresses on 2026-05-01 by a new lesion X1; line 2 starts 2026-05-10 with that scan
    as its baseline. X1 listed again as new on 2026-07-01 is baseline disease of line 2, not a new
    lesion: the targets hold, so stable disease, never PD. While X1 is present a CR is not given."""
    def x1(state="present"):
        return les("X1", 6, role="new", state=state)
    f = file_of(scan(0, les("T1", 40)), scan("2026-03-01", les("T1", 30)),
                scan("2026-05-01", les("T1", 31), x1()), scan("2026-07-01", les("T1", 30), x1()),
                scan("2026-09-01", les("T1", state="absent"), x1()),
                extra=(line("One", DAYS[0]), line("Two", "2026-05-10")))
    tps = response.timepoints(f)
    assert [(p["course"], p["response"]) for p in tps] == [(1, "SD"), (1, "PD"), (2, "SD"),
                                                           (2, "PR")]
    assert tps[3]["target"] == "CR" and "X1 persist" in tps[3]["rule"]
    assert response.alerts(f) == []
    found = "\n".join(response.checks(f))
    assert "X1 is recorded as new at the baseline of 2026-05-01; it is baseline disease, " \
           "followed as a non-target in this course" in found
    assert "X1 on 2026-07-01 is recorded as new but is at its course's baseline" in found
    assert "not followed" not in found


def test_a_baseline_target_miscoded_as_new_keeps_its_role():
    f = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 38, role="new")))
    [p] = response.timepoints(f)
    assert p["response"] == "SD" and p["target_sum"] == 38 and not p["new"]
    assert any("T1 on 2026-02-26 is recorded as new but is at its course's baseline; it is "
               "followed as a target" in c for c in response.checks(f))


def test_a_non_text_state_is_not_evaluable_and_listed():
    good = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 20)))
    edited = replace(good.entries[1], details={"lesions": [les("T1", 20, state=3)]})
    f = replace(good, entries=(good.entries[0], edited))  # the model refuses it; a hand edit
    assert response.timepoints(f)[0]["response"] == "NE"
    assert any("state '3'" in c for c in response.checks(f))


def test_a_percent_next_to_a_threshold_shows_two_decimals():
    [p] = response.timepoints(sums(100, 70.04))
    assert p["response"] == "SD" and p["pct_baseline"] == -29.96
    [q] = response.timepoints(sums(60, 71.99))
    assert q["response"] == "SD" and q["pct_nadir"] == 19.98
    assert response.timepoints(sums(100, 70))[0]["pct_baseline"] == -30.0
    assert response.timepoints(sums(100, 70.004))[0]["pct_baseline"] == -29.996  # unrounded


def test_texts_say_how_they_were_made():
    f = file_of(scan(0, les("T1", 20), les("T2", 20), les("T3", 10)),
                scan(56, les("T1", 45), les("T2", 35)))
    [a] = response.alerts(f)
    assert "not a radiologist's read" in a.what and "not a radiologist's read" in a.why_trust
    assert all("not a radiologist's read" in x.text for x in response.findings(f))


def test_a_scan_after_treatment_began_as_baseline_is_a_check():
    f = file_of(scan(56, les("T1", 40)), scan(112, les("T1", 30)),
                extra=(line("One", DAYS[0]),))
    assert any("no scan is on or before the first treatment's start" in c
               for c in response.checks(f))


def test_a_course_without_time_points_says_so():
    f = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 50)), scan(112, les("T1", 52)),
                extra=(line("One", DAYS[0], 1), line("Two", "2026-03-01", 2),
                       line("Three", "2026-03-05", 3)))
    assert [c["course"] for c in response.courses(f)] == [1, 2, 3]
    assert response.best_overall(f, course=2)["rule"] == "no assessment after course 2's baseline"


def test_the_waterfall_leaves_out_points_after_progression():
    f = sums(100, 130, 60)   # PD on day 56; the later 60 mm does not count
    [row] = response.waterfall([f])
    assert row["best_pct"] == 30.0 and row["response"] == "PD"


def tp(day, code, target="SD"):
    return {"date": DAYS[day], "response": code, "target": None if target is None else code,
            "baseline_ids": ("e0001",), "entry_ids": (f"d{day}",), "course": 1,
            "course_line": None, "course_start": DAYS[0],
            "course_start_basis": f"the baseline scan ({DAYS[0]})"}


@pytest.fixture
def series(monkeypatch):
    """A file whose baseline scan is day 0 (no treatment, so day 0 is the start) and whose time
    points are set by the test."""
    f = file_of(scan(0, les("T1", 40)))

    def use(*points):
        monkeypatch.setattr(response, "timepoints", lambda file, **_: list(points))
        return f
    return use


@pytest.mark.parametrize("points, confirmed", [   # Table 3, row by row
    ([(56, "CR"), (112, "CR")], "CR"),
    ([(56, "CR"), (112, "PR")], "SD"),     # note a; the minimum (42 days) met on day 56
    ([(28, "CR"), (35, "PR")], "PD"),      # note a; the minimum not met
    ([(56, "CR"), (112, "SD")], "SD"),
    ([(28, "CR"), (35, "SD")], "PD"),
    ([(56, "CR"), (112, "PD")], "SD"),
    ([(28, "CR"), (35, "PD")], "PD"),
    ([(56, "CR"), (112, "NE")], "SD"),
    ([(28, "CR"), (35, "NE")], "NE"),
    ([(56, "PR"), (112, "CR")], "PR"),
    ([(56, "PR"), (112, "PR")], "PR"),
    ([(56, "PR"), (112, "SD")], "SD"),
    ([(28, "PR"), (35, "SD")], "SD"),      # PR then SD is SD in the table, minimum or not
    ([(56, "PR"), (112, "PD")], "SD"),
    ([(28, "PR"), (35, "PD")], "PD"),
    ([(56, "PR"), (112, "NE")], "SD"),
    ([(28, "PR"), (35, "NE")], "NE"),
    ([(56, "NE"), (112, "NE")], "NE"),
    ([(28, "PR"), (56, "NE"), (112, "PR")], "PR"),   # PR, NE, PR counts as confirmed (4.4.4)
    ([(42, "PR"), (56, "PR")], "SD"),     # 14 days later is too soon to confirm
    ([(42, "PR"), (56, "PR"), (84, "PR")], "PR")])
def test_best_overall_response_with_confirmation(series, points, confirmed):
    f = series(*(tp(d, c) for d, c in points))
    best = response.best_overall(f)
    assert best["confirmed"]["response"] == confirmed and best["response"] == confirmed
    assert best["start_basis"].startswith("the baseline scan")


def test_the_rows_read_by_judgement_say_so(series):
    cr_pr = response.best_overall(series(tp(56, "CR"), tp(112, "PR")))["rule"]
    assert "PR if the first CR is revised (Table 3, note a), for review" in cr_pr
    pr_sd = response.best_overall(series(tp(28, "PR"), tp(35, "SD")))["rule"]
    assert "as Table 3's row reads (it attaches no minimum duration to this row)" in pr_sd


def test_an_unconfirmed_partial_response_then_stable_disease(series):
    f = series(tp(56, "PR"), tp(112, "SD"))
    best = response.best_overall(f, confirm=False)
    assert best["response"] == "PR" and best["unconfirmed"]["response"] == "PR"
    assert best["confirmed"]["response"] == "SD" and not best["confirm"]


@pytest.mark.parametrize("points, minimum, expected", [
    ([(28, "SD"), (56, "PD")], 42, "PD"),   # stable shorter than the minimum, then PD
    ([(28, "SD")], 42, "NE"),                # stable shorter than the minimum, then lost
    ([(49, "SD")], 42, "SD"),
    ([(49, "SD")], 56, "NE"),
    ([(56, "PD"), (112, "PR"), (168, "PR")], 42, "PD")])  # nothing after progression counts
def test_stable_disease_needs_the_minimum_duration(series, points, minimum, expected):
    f = series(*(tp(d, c) for d, c in points))
    for confirm in (True, False):
        assert response.best_overall(f, confirm=confirm,
                                     min_stable_days=minimum)["response"] == expected


def test_non_target_only_disease_says_non_cr_non_pd_and_a_bad_minimum_is_the_default(series):
    f = series(tp(56, "non-CR/non-PD", target=None))
    best = response.best_overall(f, min_stable_days=float("nan"))
    assert best["response"] == "non-CR/non-PD" and best["min_stable_days"] == 42


def test_no_time_point_says_so():
    best = response.best_overall(file_of(scan(0, les("T1", 40))))
    assert best["response"] is None and best["rule"] == "no assessment after the baseline"
    assert response.best_overall(file_of())["rule"] == "no lesion measurements"


def test_the_baseline_is_the_last_scan_on_or_before_the_first_treatment():
    start = Entry(kind="treatment", name="Chemotherapy", date="2026-01-10")
    f = file_of(scan(0, les("T1", 50)), scan("2026-01-08", les("T1", 40)),
                scan(56, les("T1", 26)), extra=(start,))
    [p] = response.timepoints(f)
    assert p["baseline_date"] == "2026-01-08" and p["baseline_sum"] == 40
    assert "last scan on or before the first treatment's start (Chemotherapy" in (
        p["baseline_basis"])
    assert p["response"] == "PR"   # 26 is -35% from 40
    assert response.best_overall(f)["start_date"] == "2026-01-10"
    chosen = response.timepoints(f, baseline="e0002")  # the day-0 scan, as its entry id
    assert chosen[0]["baseline_sum"] == 50 and chosen[0]["baseline_basis"].startswith(
        "the scan chosen")
    odd = response.timepoints(f, baseline="e9999")
    assert odd[0]["baseline_sum"] == 40 and "is not a scan with lesions" in (
        odd[0]["baseline_basis"])
    late = file_of(scan(56, les("T1", 50)), scan(112, les("T1", 40)),
                   extra=(replace(start, date="2026-01-01"),))
    assert "none is on or before" in response.timepoints(late)[0]["baseline_basis"]


def line(name, start, n=None):
    return Entry(kind="treatment", name=name, date=start,
                 details={} if n is None else {"line": n})


def test_a_second_line_is_assessed_against_its_own_baseline():
    """Line 1 starts 2026-01-01 on a baseline of 100 mm (2025-12-28): 60 mm on day 56 is a PR,
    80 mm on day 112 is +33.3% and +20 mm over the nadir 60: PD. Line 2 starts 2026-05-01, after
    that progression, so its baseline is the 80 mm scan of day 112. 82 and 81 mm are +2.5% and
    +1.25% from it: stable disease, where against line 1's nadir of 60 they would be PD again."""
    f = file_of(scan("2025-12-28", les("T1", 100)), scan(56, les("T1", 60)),
                scan(112, les("T1", 80)), scan(168, les("T1", 82)),
                scan("2026-08-13", les("T1", 81)),
                extra=(line("Line one", DAYS[0]), line("Line two", "2026-05-01")))
    tps = response.timepoints(f)
    assert [(p["course"], p["response"]) for p in tps] == [(1, "PR"), (1, "PD"), (2, "SD"),
                                                           (2, "SD")]
    assert tps[2]["baseline_date"] == DAYS[112] and tps[2]["baseline_sum"] == 80
    assert "a new course, started after progression on 2026-04-23" in tps[2]["baseline_basis"]
    assert tps[2]["pct_baseline"] == 2.5 and tps[2]["nadir_sum"] == 80
    best = response.best_overall(f, course=2)
    assert best["response"] == "SD" and best["start_date"] == "2026-05-01"  # 48 days to 06-18
    line_one = response.best_overall(f)   # PR then PD; the PR was 56 days from the start
    assert line_one["response"] == "SD" and line_one["unconfirmed"]["response"] == "PR"
    assert response.alerts(f) == []
    assert response.best_overall(f, course=3)["rule"] == "no course 3"
    assert [c["course"] for c in response.courses(f)] == [1, 2]
    assert [x.key for x in response.findings(f)][-2:] == ["response:best:1", "response:best:2"]
    assert [(r["course"], r["day"]) for r in response.spider(f)] == [
        (1, 0), (1, 60), (1, 116), (2, 0), (2, 56), (2, 112)]
    assert response.waterfall([f])[0]["best_pct"] == -40.0
    assert response.waterfall([f], course=2)[0]["best_pct"] == 1.2


def test_a_later_stated_line_starts_a_course_and_the_same_line_does_not():
    scans = (scan(0, les("T1", 100)), scan(56, les("T1", 60)), scan(112, les("T1", 55)))
    later = file_of(*scans, extra=(line("A", "2025-12-30", 1), line("B", "2026-03-01", 2)))
    assert [p["course"] for p in response.timepoints(later)] == [1, 2]
    assert "line 2, after line 1" in response.timepoints(later)[1]["baseline_basis"]
    same = file_of(*scans, extra=(line("A", "2025-12-30", 1), line("A plus", "2026-03-01", 1)))
    assert [p["course"] for p in response.timepoints(same)] == [1, 1]
    unstated = file_of(*scans, extra=(line("A", "2025-12-30"), line("B", "2026-03-01")))
    assert [p["course"] for p in response.timepoints(unstated)] == [1, 1]


def test_the_state_words_and_an_unknown_word():
    assert response.STATES == ("measured", "too small", "absent", "not evaluable", "present",
                               "unequivocal progression")
    f = file_of(scan(0, les("T1", 40, state="measured"), les("T2", 20)),
                scan(56, les("T1", 20, state="shrunk"), les("T2", 10)),
                scan(112, les("T1", state="measured"), les("T2", 10)))
    assert [p["response"] for p in response.timepoints(f)] == ["NE", "NE"]  # no mm: not measured
    assert any("state 'shrunk' is not one for a target lesion" in c and "not evaluable" in c
               for c in response.checks(f))


def test_the_checks_report_what_departs_from_the_criteria():
    base = scan(0, les("T1", 30, site="Liver"), les("T2", 20, site="liver"),
                les("T3", 12, site="liver"), les("T4", 8, site="lung"),
                les("T5", 12, node=True, site="axilla"), les("T6", 20, site=""),
                les("N1", 8, role="non-target", node=True), les("X1", 5, role="new"))
    later = scan(56, les("T1", 30), les("T9", 15), les("N1", role="non-target", state="odd"))
    twice = Entry(kind="imaging", name="MRI liver", date=DAYS[56],
                  details={"lesions": [les("T1", 31)]})
    start = Entry(kind="treatment", name="Chemotherapy", date="2026-02-20")
    found = "\n".join(response.checks(file_of(base, later, twice, extra=(start,))))
    for words in ("6 target lesions", "3 target lesions in liver", "T6 have no site",
                  "target lesion T4 is 8 mm", "target node T5 is 12 mm short axis",
                  "non-target node N1 is 8 mm", "X1 is recorded as new at the baseline",
                  "50 days before the start of Chemotherapy",
                  "T1 is given more than once", "state 'odd'", "T9 on 2026-02-26 is recorded as "
                  "target but is not one at its course's baseline"):
        assert words in found
    assert response.checks(file_of(scan(0, les("T1", 30)))) == []


def test_spider_and_waterfall_data():
    f = sums(100, 65, 60, 75)
    assert response.spider(f) == [
        {"course": 1, "date": DAYS[0], "day": 0, "pct": 0.0, "response": "baseline"},
        {"course": 1, "date": DAYS[56], "day": 56, "pct": -35.0, "response": "PR"},
        {"course": 1, "date": DAYS[112], "day": 112, "pct": -40.0, "response": "PR"},
        {"course": 1, "date": DAYS[168], "day": 168, "pct": -25.0, "response": "PD"}]
    g = replace(sums(100, 110), id="P-0002")
    rows = response.waterfall([f, g, file_of()])
    assert [(r["file_id"], r["best_pct"], r["response"]) for r in rows] == [
        ("P-0002", 10.0, "SD"), ("P-0001", -40.0, "PR")]


def test_findings_name_their_measurements_and_say_how_they_were_made():
    f = sums(100, 65, 60, 75)
    found = response.findings(f)
    assert [x.key for x in found] == [f"response:{DAYS[d]}" for d in (56, 112, 168)] + [
        "response:best:1"]
    assert all(x.evidence == OBSERVED and response.BASIS in x.text for x in found)
    assert found[2].entry_ids == ("e0004", "e0001", "e0003")  # the scan, the baseline, the nadir
    assert found[2].detail["value"] == "PD" and "Eisenhauer" in found[2].detail["source"]
    assert response.summary(f)["headline"] == (
        "4 scans with lesions, latest time point: progressive disease (computed from recorded "
        "measurements, not a radiologist's read)")


def test_an_old_version_and_a_withdrawn_scan():
    f = sums(100, 65, 60)
    f = add_version(f, [scan(168, les("T1", 75))], "a later scan", now=NOW)
    assert [p["response"] for p in response.timepoints(f.at(2))] == ["PR", "PR"]
    assert response.alerts(f.at(2)) == [] and len(response.alerts(f)) == 1
    gone = add_version(f, withdraw=("e0004",), event="withdrawn", now=NOW)
    assert [p["response"] for p in response.timepoints(gone)] == ["PR", "PR"]
    assert response.alerts(gone) == []


def test_odd_hand_edited_details_do_not_crash():
    f = sums(100, 65)
    odd = [{"lesions": "not a list"}, {"lesions": [1, {"id": 5}, {"id": "T1", "role": "odd"},
                                                   {"id": "T1", "role": "target", "mm": "40"}]},
           {"lesions": [{"id": "T1", "role": "target", "mm": float("inf"), "node": "yes",
                         "state": 3, "site": None}]}, "not a dict"]
    entries = f.entries + tuple(replace(f.entries[0], id=f"e{90 + k}", date=DAYS[112 + k * 56]
                                        if k < 2 else "2026-09-01", details=d)
                                for k, d in enumerate(odd))
    bad = replace(f, entries=entries, versions=f.versions[:-1] + (replace(
        f.versions[-1], entry_ids=tuple(e.id for e in entries)),))
    for fn in (response.timepoints, response.findings, response.alerts, response.summary,
               response.checks, response.spider, response.best_overall):
        fn(bad)
    assert [p["response"] for p in response.timepoints(bad)] == ["PR", "NE", "NE"]


def test_lymphoma_is_left_to_its_own_criteria():
    f = file_of(scan(0, les("T1", 40)), scan(56, les("T1", 20)), cancer="diffuse large b-cell "
                                                                        "lymphoma")
    assert response.timepoints(f) == [] and response.findings(f) == []
    assert response.checks(f) == [response.NOT_COVERED["lymphoma"]]
    assert "not intended for lymphoma" in response.best_overall(f)["rule"]
