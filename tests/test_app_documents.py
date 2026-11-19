"""The Documents page through the shell (streamlit.testing AppTest): both synthetic patients, a
search, what the rules set aside, and a report edited by hand."""

import json

import pytest

pytest.importorskip("streamlit")

from test_app import SYNTHETIC_CHIP, run, shown  # noqa: E402

from tumorkit.intake import document, ingest  # noqa: E402
from tumorkit.model import new_file  # noqa: E402
from tumorkit.store import Store  # noqa: E402


def plain(at) -> str:
    return shown(at).replace("\\", "")  # without Markdown's escapes


def test_the_breast_patient_shows_facts_changes_and_the_marked_reports(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="documents")
    assert not at.exception and not at.error
    text = plain(at)
    assert SYNTHETIC_CHIP in shown(at)
    assert "stated differently" in text and "Changes from report to report" in text
    assert "Lumpectomy, left breast, 2024-04-15" in text        # a change's later report
    assert "The pathology reports state every core fact on the list." in text
    assert "<mark>Tumor size: 2.6 cm.</mark>" in text  # the sentence a fact came from
    assert "kit report rules" in text and "What the rules cannot see" in text


def test_a_search_marks_the_words_found(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="documents")
    at.text_input(key="documents-search-SYN-BREAST-001").input("estrogen").run()
    assert not at.exception
    text = plain(at)
    assert "**Estrogen** receptor: positive (95%, Allred 8)." in text
    assert "1 sentence found." in text


def test_the_colorectal_patient_says_no_core_list_is_shipped(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="documents")
    assert not at.exception and not at.error
    assert "No core list of report facts is shipped for colorectal cancer" in plain(at)


def test_set_aside_matches_and_missing_core_facts_are_shown(tmp_path, monkeypatch):
    s = Store(tmp_path)
    f = s.new("Synthetic patient for a test", "breast")
    r = document.read(b"Synthetic note. Possibly margins involved. Nottingham grade 2.",
                      filename="note.txt", date="2026-01-05", cancer="breast",
                      doc_type="pathology report")
    f, _ = ingest(f, r, "note", store=s)
    s.save(f)
    at = run(tmp_path, monkeypatch, patient=f.id, view="documents")
    assert not at.exception and not at.error
    text = plain(at)
    assert "Set aside by the rules" in text and "hedged" in text
    assert "The rules found no statement of Histologic type, Tumor size" in text
    assert "Margins" not in text.split("Core facts not found")[1].split("Search")[0]


def test_a_report_that_states_two_values_shows_both_and_says_it_was_amended(tmp_path, monkeypatch):
    s = Store(tmp_path)
    f = s.new("Synthetic patient for a test", "breast")
    r = document.read(b"Synthetic report. Addendum: ER positive was reported in error; the "
                      b"original result, ER negative, stands.", filename="r.txt",
                      date="2026-01-05", cancer="breast", doc_type="pathology report")
    f, _ = ingest(f, r, "report", store=s)
    s.save(f)
    at = run(tmp_path, monkeypatch, patient=f.id, view="documents")
    assert not at.exception and not at.error
    text = plain(at)
    assert text.count("two values in this report") == 2          # one chip on each value's row
    assert "ER: stated twice with different values in this report" in text
    assert "neither is picked. The report says it was amended: read it." in text


def test_a_report_edited_by_hand_does_not_stop_the_page(tmp_path, monkeypatch):
    s = Store(tmp_path)
    s.save(new_file("P-0001", "Synthetic patient for a test", "breast", kind="synthetic"))
    path = tmp_path / "P-0001.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    data["entries"] = [{"kind": "pathology", "name": "Excision *x*", "date": "2026-02-10",
                        "workbench": "documents", "id": "e0001",
                        "details": {"doc_type": 3, "text": "Grade 2.", "pages": "many",
                                    "facts": [{"name": "Grade", "value": "2", "sentence": ""}]}}]
    data["versions"].append({"n": 2, "created": "2026-02-11T00:00:00+00:00", "event": "edit",
                             "entry_ids": ["e0001"]})
    path.write_text(json.dumps(data), encoding="utf-8")
    at = run(tmp_path, monkeypatch, patient="P-0001", view="documents")
    assert not at.exception
    assert "Excision *x*" in plain(at)  # the file opened: the model let these details through


def test_the_report_is_shown_exactly_as_written(tmp_path, monkeypatch):
    s = Store(tmp_path)
    f = s.new("Synthetic patient for a test", "breast")
    text = (b"Synthetic report.\n\nDIAGNOSIS\n=========\n\n    indented <b>line</b>\n\n"
            b"See [x](https://example.org).\nKi-67: 20%.")
    f, _ = ingest(f, document.read(text, filename="r.txt", date="2026-01-05",
                                   cancer="breast"), "r", store=s)
    s.save(f)
    at = run(tmp_path, monkeypatch, patient=f.id, view="documents")
    assert not at.exception
    [block] = [line for line in shown(at).split("\n") if 'class="tk-report"' in line]
    # one line: no blank line can end the HTML block and hand the rest back to Markdown
    assert ("DIAGNOSIS&#10;=========&#10;&#10;    indented &lt;b&gt;line&lt;/b&gt;&#10;&#10;"
            "See [x](https://example.org).&#10;<mark>Ki-67: 20%.</mark></div>") in block
