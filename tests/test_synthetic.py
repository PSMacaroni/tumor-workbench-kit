import json

from tumorkit import intake, synthetic, timeline, workbench
from tumorkit.model import OBSERVED, add_version
from tumorkit.store import Store


def test_both_patients_build_with_nothing_refused():
    files = synthetic.build()  # a refused row raises inside build
    assert [f.id for f in files] == ["SYN-BREAST-001", "SYN-CRC-001"]
    for f in files:
        assert f.kind == "synthetic" and f.title.startswith("Synthetic patient")
        assert len(f.versions) >= 6 and f.dates == "calendar"
    assert synthetic.build() == files  # the same files every time


def test_the_breast_story_shows_what_it_should():
    breast = synthetic.build()[0]
    alerts = timeline.all_alerts(breast)
    assert all(a.evidence == OBSERVED for a in alerts)
    assert any(a.threshold and "EGTM" in a.threshold.cite for a in alerts)
    assert "first seen after the first sequenced sample" in {a.rule for a in alerts}
    assert any(a.opens[0] == "imaging" for a in alerts)      # the report that states progression
    assert any(a.opens[0] == "documents" for a in alerts)    # the two reports disagree on grade
    letrozole = [e for e in breast.entries if e.name == "Letrozole"]
    assert len(letrozole) == 2  # the first line was withdrawn and added back with its end date
    assert [e.end_date for e in breast.active if e.name == "Letrozole"] == ["2026-03-09"]
    assert breast.profile["stage"] == "IIB (pT2 pN1a M0)"
    assert breast.at(2).profile["stage"] == "cT2 cN0 (clinical)"


def test_the_colorectal_story_shows_what_it_should(tmp_path):
    crc = synthetic.build()[1]
    assert crc.profile["sex"] == "male" and crc.profile["birth_year"] == 1957
    assert "liver metastases" in crc.profile["diagnosis"]
    # CEA is above its interval, and no rise rule is shipped for this cancer
    assert not [a for a in timeline.all_alerts(crc) if a.opens[0] == "labs"]
    cea = [e for e in crc.active if e.kind == "lab" and e.name == "CEA"]
    assert [e.details["value"] for e in sorted(cea, key=lambda e: e.date)] == [86, 31, 9.6, 6.2]
    assert any(e.source == "typed" for e in cea)
    store = Store(tmp_path)
    assert synthetic.write(store) == ["SYN-BREAST-001", "SYN-CRC-001"] and store.problems() == {}
    saved = (tmp_path / "SYN-CRC-001.json").read_text(encoding="utf-8")
    for identifier in ("SYN-MRN-000001", "Example Street", "555-0100", "1957-04-09", '"Example"'):
        assert identifier not in saved
    assert json.loads(saved)["kind"] == "synthetic"


def test_write_keeps_a_patient_already_in_the_store(tmp_path, capsys):
    store = Store(tmp_path)
    assert synthetic.write(store) == ["SYN-BREAST-001", "SYN-CRC-001"]
    crc = store.load("SYN-CRC-001")
    changed = add_version(crc, withdraw=[crc.active[0].id], event="withdrawn in the app")
    store.save(changed)
    assert synthetic.write(store) == [] and store.load("SYN-CRC-001") == changed
    synthetic.main(["synthetic", str(tmp_path)])
    out = capsys.readouterr().out
    assert "kept SYN-BREAST-001" in out and "kept SYN-CRC-001" in out and "wrote" not in out
    assert store.load("SYN-CRC-001") == changed
    synthetic.main(["synthetic", str(tmp_path), "--force"])
    assert "wrote SYN-CRC-001" in capsys.readouterr().out
    assert store.load("SYN-CRC-001") == crc
    assert synthetic.write(store, overwrite=True) == ["SYN-BREAST-001", "SYN-CRC-001"]


def test_the_stories_are_found_by_their_story_json(tmp_path, monkeypatch):
    assert synthetic.stories() == [synthetic.EXAMPLES / "breast",
                                   synthetic.EXAMPLES / "colorectal"]
    for name in ("b", "a", "c"):
        (tmp_path / name).mkdir()
    for name in ("b", "a"):
        (tmp_path / name / "story.json").write_text("{}")
    monkeypatch.setattr(synthetic, "EXAMPLES", tmp_path)
    assert synthetic.stories() == [tmp_path / "a", tmp_path / "b"]  # name order; c has no story


def test_every_example_file_says_it_is_synthetic():
    files = [p for p in synthetic.EXAMPLES.rglob("*") if p.is_file()]
    assert len(files) > 20
    for p in files:
        text = p.read_text(encoding="utf-8")
        if p.suffix == ".json":
            first = next(iter(json.loads(text).items()))
            assert "synthetic" in json.dumps(first).lower(), p
        else:  # a VCF must open with ##fileformat, so it says so on its second line
            line = text.splitlines()[1 if p.suffix == ".vcf" else 0]
            assert "synthetic" in line.lower(), p


def test_every_route_and_workbench_is_registered():
    assert tuple(intake.load_all()) == intake.ROUTES
    assert tuple(workbench.load_all()) == workbench.WORKBENCHES
    for adapter in intake.ADAPTERS.values():
        assert adapter.title and callable(adapter.accepts) and callable(adapter.read)
