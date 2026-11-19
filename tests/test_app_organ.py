"""The organ function page draws (streamlit.testing AppTest): the script calls the view's
``render``; until the lead lists "organ" in ``WORKBENCHES``, each test adds it here."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from app.views import organ as organ_view  # noqa: E402
from tests.test_app import shown  # noqa: E402
from tests.test_workbench_organ import ADVICE, lab, liver_labs, make, tx  # noqa: E402
from tumorkit import workbench  # noqa: E402
from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app.views import organ
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
organ.render(store.load(os.environ["ORGAN_PATIENT"]), store)
"""


def run(tmp_path, monkeypatch, file):
    if "organ" not in workbench.WORKBENCHES:
        monkeypatch.setattr(workbench, "WORKBENCHES", (*workbench.WORKBENCHES, "organ"))
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    monkeypatch.setenv("ORGAN_PATIENT", file.id)
    Store(tmp_path).save(file)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def text(at) -> str:
    out = [shown(at)]
    for t in at.table:  # a wide table's to_string is cut short: read every cell
        out += [str(v) for row in t.value.itertuples(index=False) for v in row]
        out += [str(c) for c in t.value.columns]
    return "\n".join(out).replace("\\", "")


def test_the_three_blocks_with_an_alert(tmp_path, monkeypatch):
    f = make(tx(), *liver_labs("2026-02-01"), lab("Creatinine", 1.0, "mg/dL", "2026-01-10"),
             lab("Creatinine", 1.1, "mg/dL", "2026-02-10"),
             lab("Creatinine", 1.2, "mg/dL", "2026-03-10"),
             lab("Albumin", 4.0, "g/dL", "2026-02-01"))
    at = run(tmp_path, monkeypatch, f)
    assert not at.exception and not at.error
    page = text(at)
    for said in ("Look here first", "possible Hy's law case", "asks for review of other causes",
                 "Kidney", "KDIGO category", "Liver", "ALBI", "derived in hepatocellular "
                 "carcinoma", "Child-Pugh is not computed", "Hy's law laboratory screen",
                 "met on one date", "no other explanation", "weight", "model inference",
                 "observed", "placeholder", "Sources", "Johnson PJ", "KDIGO 2024"):
        assert said in page, said
    title = "Drug-Induced Liver Injury: Premarketing Clinical Evaluation"  # the guidance cited
    assert not ADVICE.search(page.replace(title, "")), ADVICE.search(page.replace(title, ""))
    assert at.get("vega_lite_chart") or at.get("arrow_vega_lite_chart")  # the eDISH plot


def test_a_paired_pattern_is_for_review_not_an_alert(tmp_path, monkeypatch):
    f = make(tx(), *liver_labs("2026-02-01", bili_day="2026-02-20"))
    page = text(run(tmp_path, monkeypatch, f))
    assert organ_view.REVIEW_HEAD in page and organ_view.NOT_ALERTED in page
    assert "No alert is raised here." not in page and "trust: " not in page
    assert page.index(organ_view.REVIEW_HEAD) < page.index("#### Kidney")


def test_a_file_without_labs(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make())
    assert not at.exception and "No lab results" in at.info[0].value
    assert "No alert is raised here." in text(at)
