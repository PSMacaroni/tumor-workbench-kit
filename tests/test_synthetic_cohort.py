import json
import time
from collections import Counter
from itertools import pairwise

import pytest

from tumorkit import synthetic_cohort as sc
from tumorkit import timeline, workbench
from tumorkit.intake.labs_reference import canonical
from tumorkit.model import (
    EVENT_TYPES,
    LESION_ROLES,
    LESION_STATES,
    RELATIVE_ANCHOR,
    STOP_REASONS,
    PatientFile,
    add_version,
    by_date,
    day_of,
)
from tumorkit.store import Store


@pytest.fixture(scope="module")
def sixty():
    return sc.build(60)


@pytest.fixture(scope="module")
def seeds():
    """300 patients over five seeds, for the checks that rounding or a rare draw could break."""
    return [f for seed in range(5) for f in sc.build(60, seed=seed)]


def _dump(files):
    return json.dumps([f.to_dict() for f in files], sort_keys=True)


def _of(f, kind):
    return by_date(e for e in f.active if e.kind == kind)


def _events(f, type_):
    return [e for e in _of(f, "event") if e.details.get("type") == type_]


def test_the_cancers_and_their_data_files_say_they_are_made_up():
    assert sc.CANCERS == ("breast", "colorectal", "lung", "ovarian", "prostate")
    for cancer in sc.CANCERS:
        data = json.loads((sc.DATA / f"{cancer}.json").read_text(encoding="utf-8"))
        key, value = next(iter(data.items()))
        assert key == "synthetic" and "made up" in value.lower() and "not a statistic" in value
        assert data["cancer"] == cancer
        assert len(data["regimens"]) >= 2 and data["variants"] and data["sites"]


def test_the_same_seed_gives_byte_identical_files_and_another_seed_differs():
    a, b = sc.build(10, seed=3), sc.build(10, seed=3)
    assert _dump(a) == _dump(b)
    assert _dump(a) != _dump(sc.build(10, seed=4))
    assert sc.patient("lung", 2, seed=3) == a[7]  # cancers in turn: lung's second is the eighth


def test_every_file_loads_and_says_it_is_synthetic(sixty):
    for f in sixty:
        assert PatientFile.from_dict(json.loads(json.dumps(f.to_dict()))) == f
        assert f.kind == "synthetic" and f.title.startswith("Synthetic patient")
        assert f.dates == "relative" and f.anchor == RELATIVE_ANCHOR
        assert f.id.startswith("SYNC-") and f.profile["synthetic_course"] in sc.ARCHETYPES
        assert "archetype" not in f.profile
        assert [v.created for v in f.versions] == sorted(v.created for v in f.versions)
        assert len(f.versions) >= 6
    assert sixty[0].id == "SYNC-BREAST-001" and sixty[0].title == "Synthetic patient breast 1"
    assert len({f.id for f in sixty}) == 60


def test_every_registered_workbench_runs_on_40_patients(sixty):
    benches = workbench.load_all()  # at run time: other workbenches are still being added
    for f in sixty[:40]:
        for wb in benches.values():
            assert isinstance(wb.summary(f), dict)
            wb.findings(f)
            wb.alerts(f)
        d = timeline.diff(f, 1, len(f.versions))
        assert d["entries_added"]


def test_events_come_in_order_and_nothing_happens_after_death(sixty):
    for f in sixty:
        events = _of(f, "event")
        assert all(e.details["type"] in EVENT_TYPES for e in events)
        assert events[0].details["type"] == "diagnosis"
        assert events[0].date == min(e.date for e in f.active)
        ends = [e for e in events if e.details["type"] in ("death", "last contact")]
        assert len(ends) == 1 and ends[0] is events[-1]
        assert ends[0].date == max(e.date for e in f.active if e.date)
        assert ends[0].date > max(e.date for e in _of(f, "imaging"))  # after the last scan
        for t in _of(f, "treatment"):
            assert t.date < ends[0].date and (t.end_date is None or t.end_date <= ends[0].date)
        for p in _events(f, "progression"):  # every progression is a scan that reads it
            assert any(s.date == p.date and s.details["read"]["status"] == "progression"
                       for s in _of(f, "imaging"))


def test_treatment_lines_follow_each_other(sixty):
    stated = 0
    for f in sixty:
        lines = _of(f, "treatment")
        assert lines and all(t.details["drugs"] for t in lines)
        stated += all("line" in t.details for t in lines)
        for n, t in enumerate(lines, 1):
            assert t.details.get("line", n) == n
            assert t.name == " + ".join(t.details["drugs"])
        for before, after in pairwise(lines):  # a new line starts after the last one stopped
            assert before.end_date and before.end_date < after.date
            assert before.details["stopped_for"] in ("progression", "toxicity")
            if before.details["stopped_for"] == "progression":
                assert any(p.date == before.end_date for p in _events(f, "progression"))
        for t in lines:
            assert t.details.get("stopped_for") in (None, *STOP_REASONS)
            assert (t.end_date is None) == ("stopped_for" not in t.details)
        # a stopped line was recorded open first, then withdrawn and added back with its end
        assert len([e for e in f.entries if e.kind == "treatment"]) == len(lines) + sum(
            t.end_date is not None for t in lines)
    assert 0 < stated < 60  # some patients' records do not state the line


def test_lesion_ids_are_stable_across_scans(sixty):
    for f in sixty:
        scans = _of(f, "imaging")
        before = None
        for s in scans:
            lesions = s.details["lesions"]
            ids = [x["id"] for x in lesions]
            assert len(set(ids)) == len(ids) and all(x["role"] in LESION_ROLES for x in lesions)
            if before is not None:
                assert before <= set(ids)  # a lesion keeps its id; new ones are added
            before = set(ids)
        assert all(x["role"] != "new" for x in scans[0].details["lesions"])


def test_lesion_states_and_the_limits_on_targets(seeds):
    from tumorkit.workbench import response  # the engine's words, so the two cannot drift apart

    for f in seeds:
        scans = _of(f, "imaging")
        for s in scans:
            for x in s.details["lesions"]:
                assert x["state"] in LESION_STATES
                assert x["state"] in response.ROLE_STATES[x["role"]], (f.id, s.id, x)
                if x["role"] == "target":
                    assert (x["mm"] is None) == (x["state"] == "not evaluable")
        targets = [x for x in scans[0].details["lesions"] if x["role"] == "target"]
        organs = Counter("lymph node" if x["node"] else x["site"] for x in targets)
        assert 1 <= len(targets) <= 4 and max(organs.values()) <= 2, f.id  # nodes: one organ


def test_every_line_has_a_whole_scan_at_most_21_days_before_it_starts(seeds):
    for f in seeds:
        scans = _of(f, "imaging")
        for t in _of(f, "treatment"):
            start = day_of(f, t.date)
            assert any(0 <= start - day_of(f, s.date) <= 21 and all(
                x["mm"] is not None for x in s.details["lesions"] if x["role"] == "target")
                for s in scans), (f.id, t.name)
    assert any(t.details.get("stopped_for") == "toxicity" for f in seeds
               for t in _of(f, "treatment"))  # the switch the rule guards is in the sample


def test_second_line_scans_held_steady_read_stable_through_the_response_engine(seeds):
    """Within a course a lesion at its baseline is never new (response, 0a69fdd), so a scan the
    generator holds steady on line 2 is not progressive disease. A scan with a target left
    unmeasured on purpose may be not evaluable; every other one is stable disease or better."""
    from tumorkit.workbench import response

    better = (response.CR, response.PR, response.SD, response.NON_CR_NON_PD)
    seen = 0
    for f in seeds:
        lines = _of(f, "treatment")
        if len(lines) < 2:
            continue
        points = {t["date"]: t for t in response.timepoints(f)}
        for s in _of(f, "imaging"):
            if s.date <= lines[1].date or s.details["read"]["status"] == "progression":
                continue
            got = points[s.date]["response"]
            assert got != response.PD, (f.id, s.id, points[s.date]["rule"])
            if all(x["mm"] is not None for x in s.details["lesions"] if x["role"] == "target"):
                assert got in better, (f.id, s.id, got, points[s.date]["rule"])
            seen += 1
    assert seen > 100


def test_target_sums_stay_clear_of_the_recist_cut_offs(seeds):
    """A growth scan is at least 20% and 5 mm over the smallest sum since baseline or the last
    growth (whole mm, as recorded); any other scan is not; a stable patient never falls 30%."""
    for f in seeds:
        low = base = None
        for s in _of(f, "imaging"):
            mm = [x["mm"] for x in s.details["lesions"] if x["role"] == "target"]
            if None in mm:
                continue
            total = sum(mm)
            if base is None:
                low = base = total
                continue
            grew = total >= 1.2 * low and total >= low + 5
            assert grew == (s.details["read"]["status"] == "progression"), f.id
            if f.profile[sc.COURSE] == "stable for long":
                assert total > 0.7 * base
            low = total if grew else min(low, total)


def test_every_lab_has_a_unit_and_an_interval(sixty):
    for f in sixty:
        for e in _of(f, "lab"):
            assert e.details["unit"] and e.details["ref_source"]
            assert e.details["low"] is not None or e.details["high"] is not None


def test_the_marker_rises_before_the_scan_that_shows_growth(sixty):
    seen = 0
    for f in sixty:
        m = sc._data(f.cancer)["marker"]
        name = canonical(m["analyte"], 1, m["unit"])[0]
        values = [e for e in _of(f, "lab") if e.name == name]
        if len(values) < 2:
            continue
        for p in _events(f, "progression"):
            earlier = [e for e in values if e.date < p.date]
            at = next(e for e in values if e.date == p.date)
            assert earlier[-1].details["value"] < at.details["value"]
            assert earlier[-2].details["value"] < earlier[-1].details["value"]
            seen += 1
    assert seen > 10


def test_the_archetypes_read_as_their_names(sixty):
    assert set(Counter(f.profile[sc.COURSE] for f in sixty)) == set(sc.ARCHETYPES)
    for f in sixty:
        a, progressed = f.profile[sc.COURSE], len(_events(f, "progression"))
        if a in ("stable for long", "responds and stays"):
            assert progressed == 0 and _events(f, "last contact")
        elif a == "progresses early":
            assert progressed == 2 and _events(f, "death")
            first = _of(f, "imaging")[1]  # the first scan after baseline already shows growth
            assert first.details["read"]["status"] == "progression"
        else:
            assert progressed in (1, 2)
        if a == "responds and stays":
            assert _of(f, "treatment")[0].details["stopped_for"] == "completed"


def test_some_patients_lack_a_layer_on_purpose(sixty):
    def markers(f):
        m = sc._data(f.cancer)["marker"]
        return [e for e in _of(f, "lab") if e.name == canonical(m["analyte"], 1, m["unit"])[0]]

    assert any(not _of(f, "sequencing") for f in sixty)
    assert any(len(markers(f)) == 1 for f in sixty)
    assert any(x["mm"] is None for f in sixty for s in _of(f, "imaging") if s.details["lesions"]
               for x in s.details["lesions"] if x["role"] == "target")
    assert any(s.details["sample_type"] == "plasma" for f in sixty for s in _of(f, "sequencing"))


def test_each_cancer_occurs_when_asked_for(sixty):
    assert {f.cancer for f in sixty} == set(sc.CANCERS)
    two = sc.build(6, cancers=["Lung ", "prostate", "lung"])
    assert [f.id for f in two] == ["SYNC-LUNG-001", "SYNC-PROSTATE-001", "SYNC-LUNG-002",
                                   "SYNC-PROSTATE-002", "SYNC-LUNG-003", "SYNC-PROSTATE-003"]
    assert sc.build(0) == []


@pytest.mark.parametrize("call", [
    lambda: sc.patient("melanoma", 1), lambda: sc.patient("breast", 0),
    lambda: sc.patient("breast", True), lambda: sc.build(-1), lambda: sc.build(2.5),
    lambda: sc.build(3, cancers="breast"), lambda: sc.build(3, cancers=[]),
    lambda: sc.build(3, cancers=[None]),
    lambda: sc.build(3, cancers={"breast", "lung"})])
def test_bad_arguments_are_refused_with_a_reason(call):
    with pytest.raises(ValueError):
        call()


def test_write_keeps_a_patient_already_in_the_store(tmp_path):
    store = Store(tmp_path)
    ids = sc.write(store, 5, seed=1)
    assert ids == [f.id for f in sc.build(5, seed=1)] and store.problems() == {}
    first = store.load(ids[0])
    changed = add_version(first, withdraw=[first.active[0].id], event="withdrawn in the app")
    store.save(changed)
    assert sc.write(store, 5, seed=1) == [] and store.load(ids[0]) == changed
    assert sc.write(store, 5, seed=1, overwrite=True) == ids and store.load(ids[0]) == first


def test_the_command_line(tmp_path, capsys):
    folder = tmp_path / "files"
    with pytest.raises(SystemExit) as stop:
        sc.main([str(folder), "--help"])
    assert stop.value.code == 0 and "usage" in capsys.readouterr().out and not folder.exists()
    with pytest.raises(SystemExit) as stop:
        sc.main([str(folder), "--cancers", "breast,melanoma"])
    assert stop.value.code == 2 and "melanoma" in capsys.readouterr().err
    assert not folder.exists()
    sc.main([str(folder), "--n", "6", "--seed", "7", "--cancers", "breast,lung"])
    assert "wrote 6 synthetic patients" in capsys.readouterr().out
    saved = sorted(p.name for p in folder.glob("*.json"))
    assert saved == sorted(f"{f.id}.json" for f in sc.build(6, seed=7, cancers=["breast", "lung"]))
    before = {p.name: p.read_bytes() for p in folder.glob("*.json")}
    sc.main([str(folder), "--n", "6", "--seed", "7", "--cancers", "breast,lung"])
    assert "wrote 0 synthetic patients" in capsys.readouterr().out
    assert {p.name: p.read_bytes() for p in folder.glob("*.json")} == before


def test_200_patients_in_under_20_seconds():
    start = time.perf_counter()
    assert len(sc.build(200, seed=11)) == 200
    assert time.perf_counter() - start < 20
