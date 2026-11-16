import json
import time

from tumorkit.intake import Rejected, form


def test_form_validates_and_builds_entries():
    bad = {"analyte": "CEA", "value": "abc", "unit": "ng/mL", "date": "2026-01-05"}
    assert form.read(bad, form="lab value").entries == []
    r = form.read({"name": "Letrozole", "date": "2026-01-10", "end_date": "", "intent": "adjuvant"},
                  form="treatment line")
    assert (r.entries[0].kind, r.entries[0].name, r.entries[0].source) == (
        "treatment", "Letrozole", "typed")


def test_every_form_is_drawn_from_fields():
    assert set(form.FORMS) == {"profile", "lab value", "treatment line", "event", "note"}
    types = {f.type for fields in form.FORMS.values() for f in fields}
    assert types <= {"text", "number", "date", "choice", "long text"}


def test_refusals_name_the_field_and_the_reason():
    r = form.read({"value": "3,6", "date": "14/03/2026"}, form="lab value")
    assert r.entries == []
    assert {x.what for x in r.rejected} == {"Analyte", "Date"}
    assert any("required" in x.reason for x in r.rejected)


def test_a_lab_value_and_a_note():
    r = form.read({"analyte": "CEA", "value": "3,6", "unit": "ng/mL", "date": "2026-01-05"},
                  form="lab value")
    e = r.entries[0]
    assert (e.kind, e.date, e.details["value"], e.source) == ("lab", "2026-01-05", 3.6, "typed")
    r = form.read({"title": "Clinic note", "text": "Synthetic example. Feels well."}, form="note")
    e = r.entries[0]
    assert (e.kind, e.workbench, e.name, e.details["text"]) == (
        "document", "documents", "Clinic note", "Synthetic example. Feels well.")


def test_the_profile_form_fills_the_profile():
    r = form.read({"sex": "female", "birth_year": "1961", "diagnosis": "Synthetic diagnosis",
                   "stage": "II", "biomarkers": "ER: positive\nHER2: 1+\n"}, form="profile")
    assert r.profile == {"sex": "female", "birth_year": 1961, "diagnosis": "Synthetic diagnosis",
                         "stage": "II", "biomarkers": {"ER": "positive", "HER2": "1+"}}
    r = form.read({"sex": "sometimes", "biomarkers": "ER positive"}, form="profile")
    assert r.profile == {} and {x.what for x in r.rejected} == {"Sex", "Biomarkers"}


def test_a_treatment_cannot_end_before_it_starts():
    r = form.read({"name": "Letrozole", "date": "2026-03-01", "end_date": "2026-01-01"},
                  form="treatment line")
    assert r.entries == [] and "before" in r.rejected[0].reason


def test_bytes_and_an_unknown_form():
    data = json.dumps({"name": "Synthetic event", "date": "2026-02-01"}).encode()
    assert form.read(data, form="event").entries[0].kind == "event"
    assert form.read(b"[1, 2]", form="event").rejected
    which = "say which form: profile, lab value, treatment line, event or note"
    for r in (form.read({}, form="recipe"), form.read({"name": "x"})):
        assert r.entries == [] and r.rejected == [Rejected("form", which)]


def test_a_comma_before_three_digits_is_ambiguous():
    r = form.read({"analyte": "Synthetic marker", "value": "1,234"}, form="lab value")
    assert r.entries == [] and "ambiguous" in r.rejected[0].reason
    for typed, value in (("3,6", 3.6), ("0,125", 0.125), ("-00,125", -0.125)):
        r = form.read({"analyte": "Synthetic marker", "value": typed}, form="lab value")
        assert r.entries[0].details["value"] == value


def test_long_numbers_and_dates_are_refused_quickly_and_quoted_short():
    started = time.perf_counter()
    r = form.read({"analyte": "Synthetic marker", "value": "1" * 1_000_000 + "x"},
                  form="lab value")
    assert time.perf_counter() - started < 0.2
    assert r.entries == [] and "too long" in r.rejected[0].reason
    assert len(r.rejected[0].reason) < 120
    started = time.perf_counter()   # the pattern alone is linear too, without the length cap
    assert form._THOUSANDS.fullmatch("1" * 1_000_000 + "x") is None
    assert time.perf_counter() - started < 0.2
    r = form.read({"name": "Synthetic event", "date": "2026-01-01" + " " * 20 + "x" * 30},
                  form="event")
    assert "too long" in r.rejected[0].reason
    r = form.read({"sex": "y" * 500}, form="profile")
    assert "y" * 41 not in r.rejected[0].reason and "y" * 40 in r.rejected[0].reason
