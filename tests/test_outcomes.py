"""Endpoints from a file's record, and Kaplan-Meier, the median, the log-rank test and the
restricted mean across files, checked against the 6-MP leukemia remission data (Freireich EJ et
al. Blood 1963;21:699-716; as listed by Gehan EA. Biometrika 1965;52:203-223), weeks, the example
of most survival textbooks. Every expected value below was reproduced by independent computation:
lifelines 0.30.3 (KaplanMeierFitter, median_survival_times, logrank_test,
multivariate_logrank_test, restricted_mean_survival_time), run outside this suite, and the hand
arithmetic shown in the comments."""

import math
import statistics
from dataclasses import replace

import pytest

from tumorkit import outcomes
from tumorkit.model import INFERENCE, OBSERVED, PLANNED, Entry, add_version, new_file

NOW = "2026-01-01T00:00:00+00:00"
# 6-MP arm: 21 patients, 9 relapses (1) and 12 censored (0)
MP_T = [6, 6, 6, 6, 7, 9, 10, 10, 11, 13, 16, 17, 19, 20, 22, 23, 25, 32, 32, 34, 35]
MP_E = [1, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0]
# placebo arm: 21 patients, every one relapsed
PL_T = [1, 1, 2, 2, 3, 4, 4, 5, 5, 8, 8, 8, 8, 11, 11, 12, 12, 15, 17, 22, 23]
PL_E = [1] * 21


def test_kaplan_meier_matches_the_textbook_6mp_table():
    # 6-MP arm: S(t) and Greenwood's standard error at each relapse time, to 3 decimals, as the
    # textbooks print them for this data set (reproduced by lifelines)
    book = {6: (0.857, 0.076), 7: (0.807, 0.087), 10: (0.753, 0.096), 13: (0.690, 0.107),
            16: (0.627, 0.114), 22: (0.538, 0.128), 23: (0.448, 0.135)}
    curve = outcomes.kaplan_meier(MP_T, MP_E)
    steps = [r for r in curve if r["events"]]
    assert [r["time"] for r in steps] == list(book)
    for r in steps:
        s, se = book[r["time"]]
        assert r["survival"] == pytest.approx(s, abs=5e-4)
        assert r["std_err"] == pytest.approx(se, abs=5e-4)
    assert [(r["at_risk"], r["events"], r["censored"]) for r in steps] == [
        (21, 3, 0), (17, 1, 1), (15, 1, 1), (12, 1, 2), (11, 1, 0), (7, 1, 3), (6, 1, 0)]
    end = curve[-1]   # follow-up runs to 35 after the last relapse at 23
    assert (end["time"], end["events"], end["censored"], end["at_risk"]) == (35, 0, 4, 1)
    assert end["censored_at"] == [25, 32, 32, 34] and end["survival"] == steps[-1]["survival"]


def test_the_log_log_interval_matches_lifelines():
    # lifelines 0.30.3 KaplanMeierFitter (the exponential Greenwood, i.e. log(-log), interval)
    # on the same data, run outside this suite: (lower, upper)
    ref = {6: (0.6197, 0.9516), 13: (0.4316, 0.8491), 23: (0.1881, 0.6801)}
    rows = {r["time"]: r for r in outcomes.kaplan_meier(MP_T, MP_E)}
    for t, (lo, hi) in ref.items():
        assert rows[t]["lower"] == pytest.approx(lo, abs=5e-4)
        assert rows[t]["upper"] == pytest.approx(hi, abs=5e-4)
    placebo = outcomes.kaplan_meier(PL_T, PL_E)
    assert (placebo[5]["time"], placebo[5]["lower"], placebo[5]["upper"]) == pytest.approx(
        (8, 0.1831, 0.5778), abs=5e-4)
    last = placebo[-1]   # everyone has relapsed: S is 0 and its interval is undefined
    assert last["survival"] == 0 and last["lower"] is None and last["std_err"] is None


def test_the_median_and_its_interval():
    # medians 23 and 8 weeks, as the textbooks give them for this data set; the intervals as
    # lifelines' median_survival_times computes them
    m = outcomes.median(outcomes.kaplan_meier(MP_T, MP_E))
    assert (m["median"], m["lower"], m["upper"]) == (23, 13, outcomes.NOT_REACHED)
    p = outcomes.median(outcomes.kaplan_meier(PL_T, PL_E))
    assert (p["median"], p["lower"], p["upper"]) == (8, 4, 11)
    assert "Brookmeyer" in m["source"].cite
    assert outcomes.median(outcomes.kaplan_meier([1, 2], [1, 0]))["median"] == 1  # S = 0.5 at 1
    assert outcomes.median([])["reason"] == "no patients"


def test_the_log_rank_test_matches_the_textbook():
    # the textbook log-rank result for this data set, reproduced by lifelines' logrank_test:
    # chi-square 16.79, 1 df, P = 0.0000417; observed 9 and 21, expected 19.25 and 10.75
    r = outcomes.logrank({"6-MP": (MP_T, MP_E), "placebo": (PL_T, PL_E)})
    assert r["statistic"] == pytest.approx(16.793, abs=5e-4) and r["df"] == 1
    assert r["p"] == pytest.approx(0.0000417, abs=5e-7)
    assert [(g["observed"], round(g["expected"], 2)) for g in r["groups"]] == [
        (9, 19.25), (21, 10.75)]


def test_the_log_rank_test_for_three_groups():
    # the 6-MP arm split in two plus placebo: lifelines' multivariate_logrank_test gives 24.3528
    # (2 df, p 5.1507e-06); the statistic does not depend on which group is left out of V
    groups = {"a": (MP_T[:11], MP_E[:11]), "b": (MP_T[11:], MP_E[11:]), "c": (PL_T, PL_E)}
    r = outcomes.logrank(groups)
    assert r["statistic"] == pytest.approx(24.3528, abs=5e-4) and r["df"] == 2
    assert r["p"] == pytest.approx(5.1507e-06, rel=1e-4)
    again = outcomes.logrank({k: groups[k] for k in ("c", "b", "a")})
    assert again["statistic"] == pytest.approx(r["statistic"], rel=1e-12)


def test_the_log_rank_test_says_why_it_cannot_run():
    assert "two or more" in outcomes.logrank({"a": (MP_T, MP_E)})["reason"]
    assert "has no patients" in outcomes.logrank({"a": (MP_T, MP_E), "b": ([], [])})["reason"]
    assert "no group has an event" in outcomes.logrank(
        {"a": ([1, 2], [0, 0]), "b": ([3], [0])})["reason"]
    assert "nobody at risk" in outcomes.logrank(
        {"a": ([1, 2], [0, 0]), "b": ([5, 6], [1, 1])})["reason"]
    assert "not a finite number" in outcomes.logrank(
        {"a": ([math.nan], [1]), "b": ([1], [1])})["reason"]
    assert "give (times, events)" in outcomes.logrank({"a": [1, 2, 3], "b": ([1], [1])})["reason"]
    assert "two or more" in outcomes.logrank("not groups")["reason"]


def test_restricted_mean_survival_time():
    # 6-MP to 35 weeks: 6(1) + 1(0.857) + 3(0.807) + 3(0.753) + 3(0.690) + 6(0.627) + 1(0.538)
    # + 12(0.448) = 23.287 (lifelines' restricted_mean_survival_time agrees); its standard error,
    # sqrt of the sum of A^2 d / (n (n - d)) (Klein and Moeschberger 2003), is 2.827 by hand:
    # 17.287^2 3/378 + 16.430^2/272 + 14.010^2/210 + 11.751^2/132 + 9.681^2/110 + 5.916^2/42
    # + 5.378^2/30 = 7.995
    curve = outcomes.kaplan_meier(MP_T, MP_E)
    r = outcomes.rmst(curve, 35)
    assert r["rmst"] == pytest.approx(23.287, abs=5e-4)
    assert r["std_err"] == pytest.approx(2.827, abs=5e-4)
    assert outcomes.rmst(curve, 23)["rmst"] == pytest.approx(17.909, abs=5e-4)
    # with no censoring the restricted mean to the last time is the sample mean, 182/21, and its
    # variance the sample variance over n
    p = outcomes.rmst(outcomes.kaplan_meier(PL_T, PL_E), 23)
    assert p["rmst"] == pytest.approx(182 / 21, rel=1e-12)
    assert p["std_err"] == pytest.approx(statistics.pstdev(PL_T) / math.sqrt(21), rel=1e-9)
    assert outcomes.rmst(outcomes.kaplan_meier(PL_T, PL_E), 40)["rmst"] == pytest.approx(182 / 21)
    assert "after the longest follow-up" in outcomes.rmst(curve, 36)["reason"]
    for bad in (0, -1, math.inf, math.nan, "35", True):
        assert "reason" in outcomes.rmst(curve, bad)
    assert outcomes.rmst([], 5)["reason"] == "no patients"


def test_ties_put_events_before_censorings():
    curve = outcomes.kaplan_meier([2, 2, 2, 3], [1, 0, 1, 1])
    first, second = curve
    assert (first["time"], first["at_risk"], first["events"], first["survival"]) == (2, 4, 2, 0.5)
    assert (second["at_risk"], second["censored"], second["censored_at"]) == (1, 1, [2])
    assert second["survival"] == 0
    assert outcomes.risk_table(curve, [2, 2.5, 3, 4]) == [
        {"time": 2, "at_risk": 4, "events": 2}, {"time": 2.5, "at_risk": 1, "events": 2},
        {"time": 3, "at_risk": 1, "events": 3}, {"time": 4, "at_risk": 0, "events": 3}]


def test_all_censored_no_censored_one_patient_and_empty():
    none = outcomes.kaplan_meier([1, 2, 3], [0, 0, 0])
    assert len(none) == 1 and none[0]["survival"] == 1 and none[0]["censored"] == 2
    assert (none[0]["lower"], none[0]["upper"], none[0]["at_risk"]) == (1, 1, 1)
    assert outcomes.median(none)["median"] == outcomes.NOT_REACHED
    assert all(r["censored"] == 0 for r in outcomes.kaplan_meier(PL_T, PL_E))
    [died] = outcomes.kaplan_meier([5], [True])
    assert (died["survival"], died["at_risk"], died["lower"]) == (0, 1, None)
    assert outcomes.median([died])["median"] == 5
    [alive] = outcomes.kaplan_meier([5], [False])
    assert (alive["survival"], alive["events"]) == (1, 0)
    assert outcomes.kaplan_meier([], []) == []
    assert outcomes.risk_table([], [0, 1]) == [{"time": 0, "at_risk": 0, "events": 0},
                                               {"time": 1, "at_risk": 0, "events": 0}]


@pytest.mark.parametrize("times, events", [
    ([math.nan], [1]), ([math.inf], [1]), ([-1], [1]), (["3"], [1]), ([True], [1]),
    ([10 ** 400], [1]), ([1], [2]), ([1], ["yes"]), ([1, 2], [1]), ("12", "10")])
def test_bad_times_and_flags_are_refused(times, events):
    with pytest.raises(ValueError):
        outcomes.kaplan_meier(times, events)


def test_survival_at_a_time_and_the_risk_table():
    curve = outcomes.kaplan_meier(MP_T, MP_E)
    assert outcomes.at(curve, 3)["survival"] == 1.0
    assert outcomes.at(curve, 12)["survival"] == pytest.approx(0.753, abs=5e-4)
    assert outcomes.at(curve, 35)["survival"] == pytest.approx(0.448, abs=5e-4)
    assert "longest follow-up" in outcomes.at(curve, 40)["reason"]
    assert "reason" in outcomes.at(curve, -2) and "reason" in outcomes.at([], 2)
    placebo = outcomes.kaplan_meier(PL_T, PL_E)
    assert outcomes.at(placebo, 100)["survival"] == 0  # the curve has reached 0
    table = outcomes.risk_table(curve, [0, 10, 20, 35, 36, math.nan])
    assert [r.get("at_risk") for r in table] == [21, 15, 8, 1, 0, None]
    assert [r.get("events") for r in table[:5]] == [0, 5, 7, 9, 9]
    assert "reason" in table[-1]


@pytest.mark.parametrize("x, df", [(3.841458820694124, 1), (5.991464547107979, 2),
                                   (7.814727903251178, 3), (9.487729036781154, 4),
                                   (18.307038053275146, 10)])
def test_the_chi_square_tail_at_the_tabled_5_percent_points(x, df):
    # the 95th percentiles of the chi-square distribution, as every statistical table lists them
    assert outcomes._chi2_tail(x, df) == pytest.approx(0.05, abs=1e-12)


@pytest.mark.parametrize("x", [0.01, 0.5, 2.0, 7.5, 30.0, 300.0])
def test_the_chi_square_tail_against_closed_forms(x):
    assert outcomes._chi2_tail(x, 1) == pytest.approx(math.erfc(math.sqrt(x / 2)), rel=1e-12)
    assert outcomes._chi2_tail(x, 2) == pytest.approx(math.exp(-x / 2), rel=1e-12)
    assert outcomes._chi2_tail(x, 4) == pytest.approx(math.exp(-x / 2) * (1 + x / 2), rel=1e-12)
    assert outcomes._chi2_tail(0, 3) == 1.0


@pytest.mark.parametrize("df", [1, 2, 5])
def test_the_chi_square_tail_at_infinity_and_nan(df):
    assert outcomes._chi2_tail(math.inf, df) == 0.0
    assert math.isnan(outcomes._chi2_tail(math.nan, df))


# ------------------------------------------------------------------------- endpoints

def event(day: str, name: str, type_: str | None = None) -> Entry:
    return Entry(kind="event", name=name, date=day,
                 details={"note": "synthetic", **({"type": type_} if type_ else {})})


def make(file_id: str, entries, kind: str = "synthetic", profile=None, cancer="breast"):
    f = new_file(file_id, f"Synthetic patient {file_id}", cancer, kind=kind, profile=profile,
                 now=NOW)
    return add_version(f, entries, "synthetic entries", now=NOW)


def lab(day: str) -> Entry:
    return Entry(kind="lab", name="CEA", date=day,
                 details={"analyte": "CEA", "value": 2.0, "unit": "ng/mL"})


def scan(day: str) -> Entry:
    return Entry(kind="imaging", name="CT", date=day, details={})


def test_a_death():
    f = make("SYN-1", [event("2024-01-10", "Synthetic diagnosis", "diagnosis"), lab("2024-02-01"),
                       event("2024-12-05", "Synthetic death", "death")])
    ep = outcomes.endpoints(f)
    assert ep["evidence"] == OBSERVED and "Censoring" in ep["text"]
    assert ep["origin"] == {"date": "2024-01-10", "entry_id": "e0001",
                            "how": "the diagnosis event", "fallback": False}
    assert ep["os"] == {"days": 330, "event": True, "censored_at": None,
                        "entry_ids": ["e0001", "e0003"], "how": ep["os"]["how"]}
    assert ep["pfs"]["days"] == 330 and ep["pfs"]["event"] and "death" in ep["pfs"]["how"]


def test_progression_then_death():
    f = make("SYN-2", [event("2024-01-10", "Synthetic diagnosis", "diagnosis"),
                       event("2024-07-01", "Synthetic progression", "progression"),
                       event("2025-01-10", "Synthetic death", "death")])
    ep = outcomes.endpoints(f)
    assert ep["progression"] == {"date": "2024-07-01", "entry_id": "e0002"}
    assert (ep["pfs"]["days"], ep["pfs"]["event"], ep["pfs"]["entry_ids"]) == (
        173, True, ["e0001", "e0002"])
    assert "progression" in ep["pfs"]["how"]
    assert (ep["os"]["days"], ep["os"]["event"]) == (366, True)


def test_no_events_is_censored_at_the_last_contact_and_the_last_scan():
    f = make("SYN-3", [event("2024-01-10", "Synthetic diagnosis", "diagnosis"), scan("2024-06-01"),
                       lab("2024-09-01"),
                       Entry(kind="treatment", name="Synthetic plan", date="2030-01-01",
                             status=PLANNED)])
    ep = outcomes.endpoints(f)
    assert ep["os"]["event"] is False and ep["os"]["censored_at"] == "2024-09-01"
    assert ep["os"]["days"] == 235 and "censored at the last contact" in ep["os"]["how"]
    assert ep["pfs"]["censored_at"] == "2024-06-01" and "last scan" in ep["pfs"]["how"]
    assert "no last contact event" in ep["last_contact"]["how"]
    no_scan = outcomes.endpoints(make("SYN-4", [event("2024-01-10", "Dx", "diagnosis"),
                                                event("2024-03-01", "Seen", "last contact")]))
    assert no_scan["pfs"]["censored_at"] == "2024-03-01"
    assert "may have gone unrecorded" in no_scan["pfs"]["how"]
    assert no_scan["last_contact"]["how"] == "the last contact event"
    later = outcomes.endpoints(make("SYN-5", [event("2024-01-10", "Dx", "diagnosis"),
                                              event("2024-03-01", "Seen", "last contact"),
                                              lab("2024-05-01")]))
    assert later["os"]["censored_at"] == "2024-05-01"
    assert "later than the recorded last contact" in later["last_contact"]["how"]


def test_the_origin_and_what_happens_without_one():
    f = make("SYN-6", [lab("2024-01-05"), Entry(kind="treatment", name="Synthetic drug",
                                                date="2024-02-01"), lab("2024-04-01")])
    ep = outcomes.endpoints(f)
    assert ep["origin"]["fallback"] and ep["origin"]["date"] == "2024-01-05"
    assert "no dated diagnosis event" in ep["origin"]["how"]
    tx = outcomes.endpoints(f, origin="treatment")
    assert tx["origin"]["date"] == "2024-02-01" and not tx["origin"]["fallback"]
    assert tx["os"]["days"] == 60
    empty = outcomes.endpoints(new_file("SYN-7", "Synthetic patient", "breast", kind="synthetic",
                                        now=NOW))
    assert empty == {"file": "SYN-7", "reason": "no dated entry to count time from"}
    assert "origin 'birth'" in outcomes.endpoints(f, origin="birth")["reason"]
    before = make("SYN-8", [event("2024-05-01", "Dx", "diagnosis"),
                            event("2024-01-01", "Death", "death")])
    assert "dated before the origin" in outcomes.endpoints(before)["reason"]


def test_an_undated_death_gives_no_numbers_for_either_endpoint():
    f = make("SYN-D1", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-03-01"),
                        event(None, "Synthetic death, date not given", "death")])
    ep = outcomes.endpoints(f)
    assert ep["os"] == {"reason": "the death event e0003 has no date"}
    assert ep["pfs"] == ep["os"] and ep["death"] is None
    r = outcomes.compare([f, *cohort()], "stage")
    why = {x["file"]: x["reason"] for x in r["left_out"]}
    assert why["SYN-D1"] == "overall survival: the death event e0003 has no date"
    assert "SYN-D1" not in [i for g in r["groups"] for i in g["files"]]
    assert "SYN-D1" in {x["file"] for x in outcomes.compare([f], "stage",
                                                           endpoint="pfs")["left_out"]}


def test_an_undated_progression_gives_no_progression_free_survival():
    f = make("SYN-D2", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-03-01"),
                        event(None, "Synthetic progression, date not given", "progression")])
    ep = outcomes.endpoints(f)
    assert ep["pfs"] == {"reason": "the progression event e0003 has no date"}
    assert ep["os"]["event"] is False and ep["os"]["censored_at"] == "2024-03-01"
    left = outcomes.compare([f], "stage", endpoint="pfs")
    assert left["left_out"] == [{"file": "SYN-D2", "reason": "progression-free survival: the "
                                                             "progression event e0003 has no date"}]
    assert outcomes.compare([f], lambda x: "all")["groups"][0]["n"] == 1  # OS still counts


def test_conflicting_records_are_named():
    two = make("SYN-C1", [event("2024-01-10", "Dx", "diagnosis"),
                          event("2024-06-01", "Death", "death"),
                          event("2024-07-01", "Death again", "death")])
    ep = outcomes.endpoints(two)
    assert "2 death events give different dates (2024-06-01, 2024-07-01)" in ep["os"]["reason"]
    assert ep["pfs"] == ep["os"]
    same = make("SYN-C2", [event("2024-01-10", "Dx", "diagnosis"),
                           event("2024-06-01", "Death", "death"),
                           event("2024-06-01", "Death, entered twice", "death")])
    assert outcomes.endpoints(same)["os"]["days"] == 143
    after = make("SYN-C3", [event("2024-01-10", "Dx", "diagnosis"),
                            event("2024-06-01", "Death", "death"),
                            event("2024-08-01", "Progression", "progression")])
    ep = outcomes.endpoints(after)
    assert ep["pfs"] == {"reason": "the progression of 2024-08-01 is dated after the death of "
                                   "2024-06-01"}
    assert ep["os"]["days"] == 143 and ep["os"]["event"]


def test_a_progression_on_or_before_the_origin():
    # from the diagnosis: a progression on that day or before contradicts the record
    for day in ("2024-01-10", "2023-12-01"):
        f = make("SYN-P1", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-05-01"),
                            event(day, "Synthetic progression", "progression")])
        ep = outcomes.endpoints(f)
        assert ep["pfs"] == {"reason": f"the progression of {day} is dated on or before the "
                                       "diagnosis of 2024-01-10"}
        assert ep["os"]["days"] == 112 and ep["os"]["event"] is False
    # from a treatment start: it came before the treatment, is left out and named
    g = make("SYN-P2", [event("2024-01-10", "Dx", "diagnosis"),
                        event("2024-02-01", "Synthetic progression", "progression"),
                        Entry(kind="treatment", name="Synthetic drug", date="2024-02-01"),
                        lab("2024-05-01")])
    tx = outcomes.endpoints(g, origin="treatment")
    assert tx["pfs"]["event"] is False and tx["pfs"]["censored_at"] == "2024-05-01"
    assert tx["pfs"]["how"].endswith("; a progression recorded on 2024-02-01, on or before the "
                                     "start, is not counted")
    assert tx["progression"] is None


def test_the_last_contact_never_passes_the_death_and_counts_end_dates():
    f = make("SYN-L1", [event("2024-01-10", "Dx", "diagnosis"),
                        event("2024-06-01", "Death", "death"), lab("2024-07-01"),
                        lab("2024-08-01")])
    last = outcomes.endpoints(f)["last_contact"]
    assert last == {"date": "2024-06-01", "entry_id": "e0002",
                    "how": "the death; 2 entries record a later date"}
    g = make("SYN-L2", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-02-01"),
                        Entry(kind="treatment", name="Synthetic drug", date="2024-02-01",
                              end_date="2024-09-01")])
    ep = outcomes.endpoints(g)
    assert ep["os"]["censored_at"] == "2024-09-01" and ep["os"]["entry_ids"][1] == "e0003"
    assert "by the end date it records" in ep["last_contact"]["how"]


def test_the_earliest_of_two_diagnoses_is_the_origin_and_it_says_so():
    f = make("SYN-O1", [event("2024-03-01", "Dx again", "diagnosis"),
                        event("2024-01-10", "Dx", "diagnosis"), lab("2024-04-01")])
    origin = outcomes.endpoints(f)["origin"]
    assert origin["date"] == "2024-01-10" and origin["entry_id"] == "e0002"
    assert origin["how"] == "the earliest of 2 diagnosis events"


def test_a_hand_edited_type_does_not_crash():
    odd = make("SYN-9", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-02-01")])
    bad = Entry(kind="event", name="odd", date="2024-03-01", details={"type": ["death"]},
                id="e0003")
    odd = replace(odd, entries=odd.entries + (bad,))  # as a hand edit would leave it
    ep = outcomes.endpoints(odd)
    assert ep["os"]["event"] is False and ep["os"]["censored_at"] == "2024-03-01"


# --------------------------------------------------------------------------- compare

def cohort(n_a: int = 3, n_b: int = 3, kind: str = "synthetic"):
    """Synthetic files: group A die at 100, 200, ... days, group B are alive at 400, 500, ..."""
    out = []
    for i in range(n_a):
        out.append(make(f"SYN-A{i}", [event("2024-01-01", "Dx", "diagnosis"),
                                      event(f"2024-{i + 2:02d}-15", "Seen", "last contact"),
                                      event(f"2024-{i + 5:02d}-01", "Death", "death")],
                        kind=kind, profile={"stage": "III", "responded": "no"}))
    for i in range(n_b):
        out.append(make(f"SYN-B{i}", [event("2024-01-01", "Dx", "diagnosis"),
                                      event(f"2025-{i + 2:02d}-01", "Seen", "last contact")],
                        kind=kind, profile={"stage": "I", "responded": "yes"}))
    return out


def test_compare_groups_by_a_profile_key():
    r = outcomes.compare(cohort(), "stage")
    assert [g["group"] for g in r["groups"]] == ["I", "III"]
    assert [g["n"] for g in r["groups"]] == [3, 3] and all(g["small"] for g in r["groups"])
    assert r["groups"][1]["events"] == 3 and r["groups"][0]["events"] == 0
    assert r["logrank"]["df"] == 1 and r["logrank"]["p"] < 0.05
    assert r["evidence"] == INFERENCE and r["synthetic"]
    assert "describes synthetic data" in r["text"] and "not a prediction" in r["text"]
    assert r["groups"][1]["median"]["median"] == outcomes.endpoints(
        cohort()[1])["os"]["days"]


def test_compare_says_what_it_left_out_and_never_mixes_synthetic_files():
    files = cohort() + [make("LOC-1", [event("2024-01-01", "Dx", "diagnosis"),
                                       event("2024-06-01", "Death", "death")], kind="local",
                             profile={"stage": "II"}),
                        make("LOC-2", [lab("2024-01-01")], kind="local"),
                        make("LOC-3", [lab("2024-01-01")], kind="local",
                             profile={"stage": ["a", "list"]})]
    r = outcomes.compare(files, "stage")
    assert not r["synthetic"] and [g["group"] for g in r["groups"]] == ["II"]
    why = {x["file"]: x["reason"] for x in r["left_out"]}
    assert all("never mixed" in why[f.id] for f in cohort())
    assert "no text, number or yes/no for profile stage" in why["LOC-2"]
    assert "LOC-3" in why and "8 files left out" in r["text"]
    assert "nothing to compare" in r["logrank"]["reason"]
    assert "Synthetic files are left out" in r["text"]


def test_compare_by_a_function_and_bad_arguments():
    def broken(f):
        raise KeyError("x")

    r = outcomes.compare(cohort(), lambda f: f.cancer)
    assert [g["group"] for g in r["groups"]] == ["breast"]
    assert all("cannot read it (KeyError)" in x["reason"]
               for x in outcomes.compare(cohort(), broken)["left_out"])
    assert "not one of os, pfs" in outcomes.compare(cohort(), "stage", endpoint="dfs")["reason"]
    assert "a profile key or a function" in outcomes.compare(cohort(), 3)["reason"]
    for bad in (0, -5, math.nan, "30"):
        assert "the landmark" in outcomes.compare(cohort(), "stage", landmark_days=bad)["reason"]
    assert outcomes.compare([], "stage")["groups"] == []


def seen_by_then(f) -> bool:
    """A grouping known only later: was the patient recorded as seen (a last contact event)?"""
    return any(e.details.get("type") == "last contact" for e in f.active)


def test_a_grouping_known_after_time_zero_needs_a_landmark():
    refused = outcomes.compare(cohort(), seen_by_then, after_origin=True)
    assert "immortal time bias" in refused["reason"] and "groups" not in refused
    assert "days after the origin" in refused["reason"] and "landmark_days" not in \
        refused["reason"]
    r = outcomes.compare(cohort(), seen_by_then, after_origin=True, landmark_days=120)
    # group A was seen by day 105 and died at days 121, 152 and 182; group B was first seen in
    # 2025, so at day 120 it is "no"
    assert r["landmark_days"] == 120 and "Landmark analysis" in r["text"]
    no, yes = r["groups"]
    assert (no["group"], yes["group"]) == ("no", "yes")
    assert [p["time"] for p in yes["curve"] if p["events"]] == [1, 32, 62]
    assert no["files"] == ["SYN-B0", "SYN-B1", "SYN-B2"]
    assert "entries dated up to each file's landmark" in r["text"]
    late = outcomes.compare(cohort(), seen_by_then, after_origin=True, landmark_days=160)
    gone = {x["file"]: x["reason"] for x in late["left_out"]}
    assert set(gone) == {"SYN-A0", "SYN-A1"}
    assert "event is on or before the landmark (day 160)" in gone["SYN-A0"]


def test_a_profile_key_known_after_time_zero_is_refused_even_with_a_landmark():
    # the profile is what the file says today: a response on day 200 would make a patient a
    # responder at a day-120 landmark
    for landmark in (None, 120):
        r = outcomes.compare(cohort(), "responded", after_origin=True, landmark_days=landmark)
        assert "groups" not in r and "has no date in the patient's course" in r["reason"]
        assert "needs a function of the file" in r["reason"]
    plain = outcomes.compare(cohort(), "stage", landmark_days=120)  # not flagged: allowed
    assert "cannot be checked as known at the landmark" in plain["text"]


def test_with_a_landmark_a_function_sees_only_what_was_known_then():
    seen = []

    def died_yet(f):
        seen.append(len(f.active))
        return any(e.details.get("type") == "death" for e in f.active)

    outcomes.compare(cohort(1, 1), died_yet, after_origin=True, landmark_days=60)
    assert seen == [2, 1]   # A0: diagnosis and a contact by day 60; its death is later


def test_at_the_landmark_a_treatment_stopped_later_is_still_running():
    f = make("SYN-T1", [event("2024-01-01", "Dx", "diagnosis"),
                        Entry(kind="treatment", name="Synthetic drug", date="2024-01-15",
                              end_date="2024-06-01"),
                        Entry(kind="treatment", name="Synthetic short course", date="2024-01-20",
                              end_date="2024-02-01"),
                        event("2025-01-01", "Seen", "last contact")])
    ends = {}

    def stopped(g):
        ends.update({e.name: e.end_date for e in g.active if e.kind == "treatment"})
        return "any"

    outcomes.compare([f], stopped, after_origin=True, landmark_days=60)
    assert ends == {"Synthetic drug": None, "Synthetic short course": "2024-02-01"}
    assert f.entries[1].end_date == "2024-06-01"   # the file itself is unchanged
