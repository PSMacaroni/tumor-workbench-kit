"""ClinicalTrials.gov: registered trials that mention a cancer and, when given, a variant (API v2,
no key; U.S. National Library of Medicine). A listed trial is one that mentions the terms: it is
not a match, and nothing here says a patient is eligible. Each item keeps the trial's own
conditions, so a reader can see what it is about, and the date the registry last processed its
data (``data_timestamp``), which the registry's terms ask an app to show."""

from __future__ import annotations

import re
import urllib.parse

from tumorkit.evidence import Lookup, ask, cut, fetch_json, item

API = "https://clinicaltrials.gov/api/v2/studies"
VERSION = "https://clinicaltrials.gov/api/v2/version"
ABOUT = {"name": "ClinicalTrials.gov", "url": "https://clinicaltrials.gov",
         "license": "ClinicalTrials.gov terms: free to use with attribution to ClinicalTrials.gov "
                    "(U.S. National Library of Medicine), showing the date its data were "
                    "processed; some records carry third-party copyright",
         "sends": "the file's cancer as a condition (a site gets \" cancer\" added: breast is "
                  "sent as \"breast cancer\"; a name that already names a tumor type, such as "
                  "melanoma, is sent as it is), a sequenced variant's gene and change (such as "
                  "BRAF V600E) and the trial statuses asked for, to the registry's public API v2; "
                  "then one request for the date of the registry's data"}
FIELDS = ("NCTId,BriefTitle,Phase,OverallStatus,Condition,InterventionName,"
          "EligibilityCriteria")
ELIGIBILITY = 800  # characters of the eligibility text kept: a cut to read, not the criteria
TUMOR_WORDS = ("cancer", "carcinoma", "leukemia", "leukaemia", "lymphoma", "tumor", "tumour",
               "neoplasm", "sarcoma", "myeloma")
_NCT = re.compile(r"NCT\d{8}")
_STATUS = re.compile(r"[A-Z_]{1,40}")


def condition(cancer: str) -> str:
    """The condition sent: a site's name with " cancer" added ("breast" -> "breast cancer"),
    a name that already names a tumor type unchanged ("melanoma", "colorectal cancer"), so the
    registry does not list breastfeeding or reconstruction studies for "breast"."""
    name = cancer.strip()
    low = name.lower()
    return name if any(w in low for w in TUMOR_WORDS) or low.endswith("oma") else f"{name} cancer"


def _phase(code: str) -> str:
    return {"NA": "not applicable", "EARLY_PHASE1": "early phase 1"}.get(
        code, code.replace("PHASE", "phase "))


def _names(values, n: int = 10) -> list[str]:
    """Up to ``n`` short texts from a list, anything else left out."""
    out = [cut(v, 120) for v in values if isinstance(v, str)] if isinstance(values, list) else []
    return [v for v in out if v][:n]


def _part(p: dict, key: str) -> dict:
    return p.get(key) if isinstance(p.get(key), dict) else {}


def _entry(study: dict, cancer: str, fetched: str, stamp: str):
    p = study.get("protocolSection")
    if not isinstance(p, dict):
        return None
    ident = _part(p, "identificationModule")
    nct = ident.get("nctId")
    if not isinstance(nct, str) or not _NCT.fullmatch(nct):
        return None
    title = cut(ident.get("briefTitle"), 300)
    phases = _names(_part(p, "designModule").get("phases"))
    phase = ", ".join(_phase(x) for x in phases) or "phase not stated"
    status = cut(_part(p, "statusModule").get("overallStatus"), 40).replace("_", " ").lower()
    arms = _part(p, "armsInterventionsModule").get("interventions")
    interventions = ([i.get("name") for i in arms if isinstance(i, dict)]
                     if isinstance(arms, list) else [])
    return item(ABOUT, "trials", nct, title or f"Registered trial {nct}",
                result=", ".join(x for x in (phase, status) if x), fetched=fetched,
                url=f"https://clinicaltrials.gov/study/{nct}", about={"cancer": cancer},
                title=title, phase=phase, status=status,
                conditions=_names(_part(p, "conditionsModule").get("conditions")),
                interventions=_names(interventions),
                eligibility=cut(_part(p, "eligibilityModule").get("eligibilityCriteria"),
                                ELIGIBILITY), data_timestamp=stamp)


def _studies_ok(answer) -> bool:
    return isinstance(answer, dict) and isinstance(answer.get("studies"), list) \
        and bool(answer["studies"])


def _with_stamp(fetch):
    """``fetch`` for a search that also asks, after a non-empty answer, when the registry last
    processed its data, and keeps the two together: ``{"answer", "stamp"}``. Cached as one, a
    search answered from the cache shows the date it was fetched with."""
    def call(url, **kw):
        answer, stamp = fetch(url, **kw), ""
        if _studies_ok(answer):
            try:
                version = fetch(VERSION)
            except Exception:  # noqa: BLE001  the date is a note, never the search's failure
                version = None
            stamp = cut(version.get("dataTimestamp"), 40) if isinstance(version, dict) else ""
        return {"answer": answer, "stamp": stamp}
    return call


def search(cancer: str, terms=(), *, status=("RECRUITING",), limit: int = 10, fetch=fetch_json,
           cache=None, today: str | None = None) -> Lookup:
    """Trials for ``cancer`` (sent as ``condition(cancer)``) that mention ``terms`` (such as
    "BRAF V600E"), with one of the ``status`` values, in the registry's own order."""
    if (not isinstance(cancer, str) or not cancer.strip() or isinstance(terms, str)
            or not all(isinstance(t, str) for t in terms)):
        return Lookup(error="ClinicalTrials.gov: a cancer name and a list of terms are needed")
    if isinstance(status, str) or not status or not all(
            isinstance(s, str) and _STATUS.fullmatch(s) for s in status):
        return Lookup(error="ClinicalTrials.gov: statuses are words such as RECRUITING")
    params = {"query.cond": condition(cancer), "filter.overallStatus": ",".join(status),
              "pageSize": max(1, min(int(limit), 100)), "fields": FIELDS, "format": "json"}
    words = " ".join(t.strip() for t in terms if t.strip())
    if words:
        params["query.term"] = words
    both, fetched, error = ask(_with_stamp(fetch), cache,
                               f"{API}?{urllib.parse.urlencode(params)}", today=today,
                               keep=lambda b: isinstance(b, dict) and _studies_ok(b.get("answer")))
    if error:
        return Lookup(error=f"ClinicalTrials.gov: {error}")
    both = both if isinstance(both, dict) else {}
    answer, stamp = both.get("answer"), cut(both.get("stamp"), 40)
    studies = answer.get("studies") if isinstance(answer, dict) else None
    if not isinstance(studies, list):
        return Lookup(error="ClinicalTrials.gov: the answer was not of the expected shape")
    what = cut(f"{params['query.cond']} {words}".strip(), 40)
    if not studies:
        return Lookup(notes=(f"no trial of the statuses asked for lists {what}",))
    items = [e for s in studies if isinstance(s, dict)
             for e in [_entry(s, cancer.strip(), fetched, stamp)] if e is not None]
    notes = [] if stamp else ["the date of the registry's data could not be read"]
    if len(items) < len(studies):
        notes.append(f"{len(studies) - len(items)} studies of an unexpected shape were left out")
    return Lookup(tuple(items), tuple(notes))


run = search  # what tumorkit.evidence.collect calls
