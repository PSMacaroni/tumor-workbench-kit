"""The Evidence page (streamlit.testing AppTest) with a fake in place of the network: it shows
what will be sent before sending it, previews what is new, saves one version, finds nothing new
the second time, and with no network says so and changes nothing."""

import urllib.error
import urllib.parse
from datetime import date

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tumorkit import evidence, workbench  # noqa: E402
from tumorkit.store import Store  # noqa: E402
from tumorkit.workbench import evidence as bench  # noqa: E402

PATIENT = "SYN-BREAST-001"


class Fake:
    """CIViC and ClinicalTrials.gov answers of the real shapes; one item per lookup."""

    def __init__(self, error=None):
        self.error, self.calls = error, []

    def __call__(self, url, data=None, **kw):
        self.calls.append(url)
        if self.error is not None:
            raise self.error
        if "civicdb" in url:
            n = len(data["variables"]["profile"])
            return {"data": {"evidenceItems": {"nodes": [{
                "id": n, "name": f"EID{n}", "evidenceLevel": "C", "evidenceType": "PREDICTIVE",
                "significance": "RESISTANCE", "description": "A synthetic *curated* statement.",
                "molecularProfile": {"name": data["variables"]["profile"]},
                "disease": {"name": "Breast Cancer"}}]}}}
        if "ensembl" in url:
            return [{"most_severe_consequence": "missense_variant", "transcript_consequences": [
                {"impact": "MODERATE", "sift_score": 0.02, "sift_prediction": "deleterious"}]}]
        if url == evidence.trials.VERSION:
            return {"apiVersion": "2.0.5", "dataTimestamp": "2026-11-13T10:00:06"}
        term = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("query.term", [""])[0]
        return {"studies": [{"protocolSection": {
            "identificationModule": {"nctId": f"NCT{len(term):08d}",
                                     "briefTitle": "A synthetic trial"},
            "statusModule": {"overallStatus": "RECRUITING"},
            "conditionsModule": {"conditions": ["Breast Cancer"]}}}]}


@pytest.fixture
def app(tmp_path, monkeypatch):
    """The app at the evidence view, with the workbench in the list (the lead adds it to
    ``WORKBENCHES``) and a fake behind ``fetch_json``."""
    assert bench.WORKBENCH.key == "evidence"
    if "evidence" not in workbench.WORKBENCHES:
        monkeypatch.setattr(workbench, "WORKBENCHES", (*workbench.WORKBENCHES, "evidence"))
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))

    def start(fake):
        monkeypatch.setattr(evidence, "fetch_json", fake)
        at = AppTest.from_file("../app/streamlit_app.py", default_timeout=60)
        at.query_params["patient"], at.query_params["view"] = PATIENT, "evidence"
        return at.run()
    return start


def shown(at) -> str:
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
    return "\n".join(out)


def plain(at) -> str:
    """What is shown, without Markdown's escapes."""
    return shown(at).replace("\\", "")


def test_the_page_shows_what_will_be_sent_before_anything_is_sent(app):
    fake = Fake()
    at = app(fake)
    assert not at.exception and fake.calls == []
    text = shown(at)
    assert "gene: PIK3CA; change: p.H1047R; cancer: breast" in text
    assert "cancer: breast cancer; terms: PIK3CA H1047R" in text and "No evidence saved" in text
    (plan,) = [t.value for t in at.table if "Sends" in t.value.columns]
    sends = " ".join(plan["Sends"])
    assert "SYN-BREAST-001" not in sends and "Synthetic patient" not in sends
    assert set(plan["Service"]) == {"CIViC", r"ClinicalTrials\.gov"}  # escaped Markdown


def test_look_up_preview_save_then_nothing_new(app, tmp_path):
    fake = Fake()
    at = app(fake)
    before = len(Store(tmp_path).load(PATIENT).versions)
    at.button(key="ev-lookup").click().run()
    assert not at.exception and fake.calls
    assert "New (7)" in shown(at)  # 3 CIViC, 3 variant trials, 1 trial for the cancer
    assert len(Store(tmp_path).load(PATIENT).versions) == before  # nothing saved yet
    at.button(key="ev-save").click().run()
    assert not at.exception
    saved = Store(tmp_path).load(PATIENT)
    assert len(saved.versions) == before + 1
    assert sum(e.kind == "evidence" for e in saved.active) == 7
    text = shown(at)
    assert r"PIK3CA p\.H1047R" in text and "hypothesis" in text
    assert f"`{date.today().isoformat()}`" in text  # the day each item was fetched
    assert "conditions: Breast Cancer" in plain(at) and "registry data of 2026" in plain(at)
    assert "level C: case study" in plain(at)
    assert r"A synthetic \*curated\* statement" in text  # outside text escaped
    at.button(key="ev-lookup").click().run()
    assert "Already in the file (7)" in shown(at) and at.button(key="ev-save").disabled


def test_with_no_network_it_says_so_and_changes_nothing(app, tmp_path):
    at = app(Fake(urllib.error.URLError("down")))
    before = Store(tmp_path).load(PATIENT)
    at.button(key="ev-lookup").click().run()
    assert not at.exception
    assert any("No service answered" in w.value for w in at.warning)
    assert "CIViC: 3 asked, 0 answered, 3 failed, 0 items found" in plain(at)
    assert at.button(key="ev-save").disabled
    assert Store(tmp_path).load(PATIENT) == before


def test_a_service_can_be_left_out(app):
    fake = Fake()
    at = app(fake)
    at.checkbox(key="ev-src-trials").uncheck().run()
    at.button(key="ev-lookup").click().run()
    assert fake.calls and all("civicdb" in u for u in fake.calls)


def test_one_service_failing_is_not_called_no_service_answered(app):
    class Half(Fake):
        def __call__(self, url, data=None, **kw):
            if "civicdb" in url:
                raise TimeoutError
            return {"studies": []}

    at = app(Half())
    at.button(key="ev-lookup").click().run()
    assert not at.exception and not at.warning
    text = plain(at)
    assert "ClinicalTrials.gov: 4 asked, 4 answered, 0 failed, 0 items found" in text


def test_look_up_again_goes_past_the_cache(app):
    fake = Fake()
    at = app(fake)
    at.button(key="ev-lookup").click().run()
    first = len(fake.calls)
    at.button(key="ev-lookup").click().run()
    assert len(fake.calls) == first  # answered from the cache
    at.button(key="ev-again").click().run()
    assert not at.exception
    assert sum("civicdb" in u for u in fake.calls) == 6  # every variant asked again


def test_a_predicted_effect_is_shown_as_a_model_inference_with_its_predictors(app, tmp_path):
    at = app(Fake())
    at.checkbox(key="ev-src-trials").uncheck()
    at.checkbox(key="ev-src-civic").uncheck()
    at.checkbox(key="ev-src-vep").check().run()
    at.button(key="ev-lookup").click().run()
    at.button(key="ev-save").click().run()
    assert not at.exception
    text = plain(at)
    assert "-badge[model inference]" in text and "SIFT deleterious 0.02" in text
    saved = Store(tmp_path).load(PATIENT)
    assert sum(e.details.get("source") == "vep" for e in saved.active) == 3


def test_a_variant_not_written_as_hgvs_is_listed_as_not_sent(app, tmp_path):
    from tumorkit import synthetic
    from tumorkit.model import Entry, add_version

    store = Store(tmp_path)
    synthetic.write(store)
    store.save(add_version(store.load(PATIENT), [Entry(
        kind="sequencing", name="fusion panel", details={"variants": [
            {"gene": "EML4-ALK", "change": "fusion"}]})], "synthetic fusion"))
    fake = Fake()
    at = app(fake)
    assert not at.exception and fake.calls == []
    assert "Not sent and not looked up" in plain(at) and "`EML4-ALK fusion`" in plain(at)
