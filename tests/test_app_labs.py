"""The labs page on the synthetic patients (streamlit.testing AppTest)."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from app.views import labs as view  # noqa: E402


def run(tmp_path, monkeypatch, patient):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    at = AppTest.from_file("../app/streamlit_app.py", default_timeout=60)
    at.query_params["patient"] = patient
    at.query_params["view"] = "labs"
    return at.run()


def text(at) -> str:
    """Every value and label in the main column, without Markdown's escapes."""
    out = []

    def walk(node):
        for attr in ("value", "label"):
            try:
                v = getattr(node, attr, None)
            except Exception:  # noqa: BLE001  an element without that field
                continue
            if v is not None:
                out.append(v.to_string() if hasattr(v, "to_string") else str(v))
        for child in getattr(node, "children", {}).values():
            walk(child)

    walk(at.main)
    for t in at.table:  # a wide table's to_string is cut short: read every cell
        out += [str(v) for row in t.value.itertuples(index=False) for v in row]
    return "\n".join(out).replace("\\", "")


def test_the_breast_page_shows_kinetics_windows_grades_and_egfr(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, "SYN-BREAST-001")
    assert not at.exception
    shown = text(at)
    for heading in ("Values over time", "Each analyte", "Kinetics", "Treatment windows",
                    "CTCAE v5.0 grades", "Kidney function", "All values"):
        assert heading in shown
    assert "doubling 779 days" in shown and "Letrozole" in shown   # a kinetics and a window row
    assert "Own range before treatment" not in shown  # no 3 values before the first treatment
    assert "Alkaline phosphatase increased, grade 1" in shown and "eGFR **91**" in shown
    assert "placeholder" in shown and "Inker et al" in shown
    assert len(at.get("vega_lite_chart")) >= 8  # the overview and one per analyte
    assert len(at.get("download_button")) == 1


def test_the_search_narrows_the_page_to_matching_analytes(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, "SYN-BREAST-001")
    at.text_input(key="labs-search").input("alkaline").run()
    assert not at.exception
    assert len(at.get("vega_lite_chart")) == 2   # the overview and alkaline phosphatase
    table = at.dataframe[0].value
    assert set(table["Analyte"]) == {"Alkaline phosphatase"} and len(table) == 6
    at.text_input(key="labs-search").input("zz[x]").run()
    assert not at.exception and "No analyte in this file matches 'zz[x]'" in text(at)


def test_the_colorectal_page_says_why_there_is_no_egfr(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, "SYN-CRC-001")
    assert not at.exception
    shown = text(at)
    assert "No eGFR: no dated creatinine value." in shown and "Anemia, grade 1" in shown
    assert "half-life 57 days" in shown


@pytest.mark.parametrize("dates", ["calendar", "relative"])
def test_the_own_range_band_and_a_grade_three_on_a_hand_made_file(tmp_path, monkeypatch, dates):
    from tumorkit.model import Entry, add_version, new_file
    from tumorkit.store import Store

    def anc(d, v):
        return Entry(kind="lab", name="Neutrophils (absolute)", date=d, workbench="labs",
                     result=f"{v} x10^9/L",
                     details={"analyte": "Neutrophils (absolute)", "value": v, "unit": "x10^9/L",
                              "low": 1.56, "high": 6.45, "ref_source": "the lab report",
                              "ref_cite": "", "known": True, "reported": f"{v} x10^9/L"})

    f = new_file("SYN-T-001", "Synthetic patient: test", "breast", kind="synthetic", dates=dates)
    f = add_version(f, [anc("2000-01-10", 3.1), anc("2000-01-20", 2.9), anc("2000-01-30", 3.3),
                        anc("2000-02-20", 0.8),
                        Entry(kind="treatment", name="Drug", date="2000-02-01",
                              end_date="2000-03-01", details={})], "synthetic values")
    Store(tmp_path).save(f)
    at = run(tmp_path, monkeypatch, "SYN-T-001")
    assert not at.exception
    shown = text(at)
    assert "Own range before treatment: median 3.1, 2.9 to 3.3 (3 values)" in shown
    assert "Neutrophil count decreased, grade 3" in shown and "3.3 on" in shown
    assert "grade 3" in shown.split("Look here first")[1].split("Values over time")[0]


def test_the_marker_rules_block_on_the_synthetic_patients(tmp_path, monkeypatch):
    shown = text(run(tmp_path, monkeypatch, "SYN-BREAST-001"))
    block = shown.split("Marker rules")[1].split("Treatment windows")[0]
    assert "EGTM breast" in block and "met, not confirmed" in block
    assert "drugs given alongside included" in shown and "count from the lines of" not in block
    assert "compares the latest two dated values and counts from no line" in block
    assert "second specimen within a month" in block and "not a radiological finding" in block
    crc = text(run(tmp_path, monkeypatch, "SYN-CRC-001"))
    assert "No marker rule is shipped for colorectal cancer" in crc and "PCWG3" in crc


def test_the_marker_rules_block_on_a_prostate_file(tmp_path, monkeypatch):
    from tumorkit.model import Entry, add_version, new_file
    from tumorkit.store import Store

    def psa(d, v):
        return Entry(kind="lab", name="PSA", date=d, workbench="labs", result=f"{v} ng/mL",
                     details={"analyte": "PSA", "value": v, "unit": "ng/mL", "low": None,
                              "high": None, "ref_source": "", "ref_cite": "", "known": True,
                              "reported": f"{v} ng/mL"})

    f = new_file("SYN-T-003", "Synthetic patient: test", "prostate", kind="synthetic")
    f = add_version(f, [psa("2025-12-25", 10), psa("2026-01-29", 6), psa("2026-02-26", 4.0),
                        psa("2026-04-23", 6.0), psa("2026-05-14", 6.5),
                        Entry(kind="treatment", name="Drug", date="2026-01-01", details={})],
                    "synthetic values")
    Store(tmp_path).save(f)
    at = run(tmp_path, monkeypatch, "SYN-T-003")
    assert not at.exception
    shown = text(at)
    block = shown.split("Marker rules")[1].split("Treatment windows")[0]
    assert "PCWG3 PSA after decline" in block and "met and confirmed" in block
    assert "does not apply" in block and "PSA doubling time inputs (PCWG3)" in block
    assert "count from the lines of therapy" in block
    assert "5 consecutive values of at least 0.2 ng/mL over 140 days meet PCWG3's inputs" in block
    first = shown.split("Look here first")[1].split("Values over time")[0]
    assert "castration-resistant prostate cancer) met and confirmed by the marker rule" in first


def test_a_spreadsheet_formula_in_the_csv_is_quoted():
    assert view._csv_safe("=HYPERLINK(1)") == "'=HYPERLINK(1)"
    assert view._csv_safe("-x") == "'-x" and view._csv_safe(-3) == -3
    assert view._csv_safe("CEA") == "CEA"
    assert view._csv_safe("\tx") == "'\tx" and view._csv_safe("\rx") == "'\rx"


def _file_with_treatment(end_date="2026-02-01"):
    from dataclasses import replace

    from tumorkit.model import Entry, add_version, new_file

    def alt(d, v):
        return Entry(kind="lab", name="ALT", date=d, workbench="labs", result=f"{v} U/L",
                     details={"analyte": "ALT", "value": v, "unit": "U/L", "low": 7.0,
                              "high": 45.0, "ref_source": "the lab report", "ref_cite": "",
                              "known": True, "reported": f"{v} U/L"})

    f = add_version(new_file("SYN-T-002", "Synthetic patient: test", "breast", kind="synthetic"),
                    [alt("2026-01-01", 30), alt("2026-03-01", 250),
                     Entry(kind="treatment", name="Drug", date="2026-01-10",
                           end_date="2026-02-01", details={})], "synthetic values")
    return replace(f, entries=tuple(replace(e, end_date=end_date) if e.kind == "treatment"
                                    else e for e in f.entries))


def test_the_band_legend_names_only_the_bands_drawn_and_carries_the_unit():
    import json

    from tumorkit.workbench import labs, labs_kinetics

    f = _file_with_treatment()
    points = labs.kinetics(f)["ALT"]["points"]
    spec = json.dumps(view._detail(f, points, None, labs_kinetics.windows(f), {}).to_dict())
    assert "reference interval" in spec and "own range before treatment" not in spec
    band = {"low": 20, "high": 30, "median": 25, "n": 3}
    spec = json.dumps(view._detail(f, points, band, [], {}).to_dict())
    assert "own range before treatment" in spec and '"Unit": "U/L"' in spec


def test_a_level_slope_has_no_doubling_time_in_the_kinetics_table():
    fit = {"slope_per_day": 1e-6, "time_ci": (1e5, None), "doubling_days": 693147.0,
           "half_life_days": None, "n": 3, "days": 60}
    k = {"unit": "U/L", "n": 3, "first": {"value": 1, "date": "2026-01-01"},
         "latest": {"value": 1, "date": "2026-03-01"}, "change": 0,
         "nadir": {"value": 1, "date": "2026-01-01"}, "peak": {"value": 1, "date": "2026-01-01"},
         "from_nadir_pct": 0, "fit": fit, "why_no_fit": "", "left_out": "", "split": ""}
    from tumorkit.model import new_file

    [row] = view._kinetics_rows(new_file("P-1", "Synthetic", "breast", kind="synthetic"),
                                {"X": k})
    assert row["Doubling or half-life"] == "" and row["95% interval"] == ""


def test_the_page_parts_take_a_hand_edited_end_date():
    from tumorkit.workbench import labs, labs_kinetics

    f = _file_with_treatment(end_date=5)
    windows = labs_kinetics.windows(f)
    points = labs.kinetics(f)["ALT"]["points"]
    view._detail(f, points, None, windows, {}).to_dict()
    assert view._window_rows(f, windows, ["ALT"])[0]["To"] == "`ongoing`"
    assert view._grade_rows(f, labs.grades(f))
