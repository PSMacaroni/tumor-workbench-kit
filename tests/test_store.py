import json

import pytest

from tumorkit.model import Entry, add_version
from tumorkit.store import Store


def test_new_save_load_and_ids(tmp_path):
    s = Store(tmp_path)
    a = s.new("First", "breast")
    b = s.new("Second", "colorectal", profile={"stage": "III"})
    assert (a.id, b.id) == ("P-0001", "P-0002") and s.ids() == ["P-0001", "P-0002"]
    assert s.next_id() == "P-0003"
    assert s.load("P-0002") == b and s.load("P-0002").profile == {"stage": "III"}
    c = add_version(a, [Entry(kind="event", name="Diagnosis", date="2026-01-05")], "one event")
    s.save(c)
    assert s.load("P-0001") == c and not list(tmp_path.glob("*.tmp"))
    with pytest.raises(KeyError):
        s.load("P-0404")


def test_a_bad_id_and_a_broken_file_do_not_break_the_store(tmp_path):
    s = Store(tmp_path)
    s.new("First", "breast")
    for bad in ("../etc", "a/b", "", ".hidden", "x" * 80):
        with pytest.raises(ValueError):
            s.load(bad)
    (tmp_path / "P-0009.json").write_text('{"id": "P-0009"}')
    (tmp_path / "P-0010.json").write_text("{not json")
    assert s.ids() == ["P-0001", "P-0009", "P-0010"]
    assert set(s.problems()) == {"P-0009", "P-0010"}
    assert s.new("Next", "breast").id == "P-0011"


def edited_lab(tmp_path, change) -> Store:
    """A store with one lab value, its saved file then edited by hand with ``change``."""
    from tumorkit.intake.labs_reference import lab_entry

    s = Store(tmp_path)
    s.save(add_version(s.new("First", "breast"), [lab_entry("CEA", 3.6, "ng/mL")], "v"))
    s.new("Second", "breast")
    path = tmp_path / "P-0001.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    change(data["entries"][0]["details"])
    path.write_text(json.dumps(data), encoding="utf-8")
    return s


@pytest.mark.parametrize("change", [lambda d: d.pop("value"), lambda d: d.update(value="3.6")])
def test_a_lab_edited_out_of_the_details_contract_is_a_problem(tmp_path, change):
    s = edited_lab(tmp_path, change)
    assert list(s.problems()) == ["P-0001"] and "entries[0].details.value" in s.problems()["P-0001"]
    assert s.load("P-0002").title == "Second"


def test_a_file_saved_under_another_name_is_a_problem(tmp_path):
    s = Store(tmp_path)
    a = s.new("First", "breast")
    (tmp_path / "P-0005.json").write_text((tmp_path / f"{a.id}.json").read_text())
    assert "P-0005" in s.problems()


def test_attach_is_named_by_content(tmp_path):
    s = Store(tmp_path)
    f = s.new("First", "breast")
    rel = s.attach(f.id, "scan of report.PDF", b"%PDF-1.7 example")
    assert rel.startswith("attachments/P-0001/") and rel.endswith(".pdf")
    assert s.attachment(rel) == b"%PDF-1.7 example"
    assert s.attach(f.id, "other name.pdf", b"%PDF-1.7 example") == rel
    with pytest.raises(ValueError):
        s.attachment("attachments/../P-0001.json")


def test_delete_removes_the_file_and_its_attachments(tmp_path):
    s = Store(tmp_path)
    f = s.new("First", "breast")
    rel = s.attach(f.id, "a.png", b"png")
    s.delete(f.id)
    assert s.ids() == [] and not (tmp_path / rel).exists()
