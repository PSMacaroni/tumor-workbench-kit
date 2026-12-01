"""Evidence: what public knowledge sources say about what a file holds, saved in the file.

Each connector (``civic``, ``trials``, ``vep``, ``pubmed``) asks one public service and returns a
``Lookup`` of entries of kind ``evidence``: reference material looked up for the file, with no
date, versioned like everything else, so it can be shown offline. Every item is a lead from the
literature for clinician review, never a recommendation.

What leaves the machine is only derived terms (a variant's gene and change, the file's cancer):
``queries`` builds them and nothing else from the file, and drops any gene, change or cancer name
whose shape is not that of one (a check on shape, not on meaning). ``fetch_json`` is the one
place that touches the network; every connector takes ``fetch=`` so tests pass a fake, and
``cache=`` so a service is not asked twice. A lookup never raises: a network error, a
timeout, a bad answer or a rate limit comes back in ``Lookup.error``.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, replace
from datetime import date
from pathlib import Path

from tumorkit import __version__, intake
from tumorkit.model import IMPLEMENTED, Entry, PatientFile

MAX_ANSWER = 5_000_000  # bytes; an answer larger than this is refused, not read
BUDGET = 60.0  # placeholder: seconds after which collect starts no new lookup; not measured
WITHDRAWN = "withdrawn earlier, not added again"
NOT_THIS_TIME = "not looked up this time: the time for one run was used up"
NONE_ANSWERED = ("No service answered (no network, or the services are down): nothing was "
                 "looked up and nothing in the file changed.")
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
         "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
         "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter"}
# The shape of a gene symbol as HGNC writes it: upper-case letters and digits, the "orf" of
# names such as C9orf72, a hyphenated part; at most 20 characters and no run of five digits
# (both checked in ``variants``). A shape check: an upper-case word or id of that shape passes.
_GENE = re.compile(r"[A-Z][A-Z0-9]{1,18}(orf\d{1,4})?(-[A-Z0-9]{1,8})?")
_DIGITS = re.compile(r"\d{5}")
# A change in HGVS, built from real amino-acid codes and real edit types: a protein change
# (p.V600E, p.Val600Glu, p.R213*, p.E746_A750del, p.E746_A750delinsQ, p.K103Nfs*5,
# p.K103Nfs*?) or a c./n. change (c.35G>A, c.1234+1G>A, c.-14G>A, c.5266dupC) or a g. change.
# A position starts with 1 to 9; a protein, c. or n. position has at most 6 digits, a g. one 9.
_AA = "(?:" + "|".join(THREE.values()) + "|[ACDEFGHIKLMNPQRSTVWY])"
_PPOS = r"[1-9]\d{0,5}"
_PROTEIN = (rf"(?:p\.)?{_AA}{_PPOS}(?:_{_AA}{_PPOS})?"
            rf"(?:{_AA}|\*|=|del|dup|(?:del)?ins{_AA}{{1,30}}"
            rf"|{_AA}?fs(?:\*|Ter)(?:\d{{1,4}}|\?)?)")
_EDIT = r"(?:[ACGT]>[ACGT]|del[ACGT]{0,50}|dup[ACGT]{0,50}|(?:del)?ins[ACGT]{1,50}|=)"
_CPOS = r"[-*]?[1-9]\d{0,5}(?:[+-][1-9]\d{0,5})?"
_GPOS = r"[1-9]\d{0,8}"
_DNA = rf"[cn]\.{_CPOS}(?:_{_CPOS})?{_EDIT}|g\.{_GPOS}(?:_{_GPOS})?{_EDIT}"
_CHANGE = re.compile(f"{_PROTEIN}|{_DNA}")
_CANCER = re.compile(r"[a-z][a-z' -]{0,59}")
_AA1 = "ACDEFGHIKLMNPQRSTVWY"  # the one-letter codes THREE holds: B, J, O, U, X and Z are none
_SUBSTITUTION = re.compile(rf"p\.([{_AA1}])(\d{{1,5}})([{_AA1}*])")


class BadAnswer(ValueError):
    """An answer that is not JSON, or too large to read. The message is the kit's own text."""


@dataclass(frozen=True)
class Lookup:
    items: tuple = ()   # Entry objects of kind "evidence"
    notes: tuple = ()   # things the person should know
    error: str = ""     # empty when the lookup worked


class _HttpsOnly(urllib.request.HTTPRedirectHandler):
    """Follows a redirect only to an https address, so a query never goes out in cleartext."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if not str(newurl).startswith("https://"):
            raise BadAnswer("the service redirected to an address that is not https")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


_opener = urllib.request.build_opener(_HttpsOnly())  # no cookie handler: no cookies kept


def fetch_json(url: str, *, data=None, headers=None, timeout: float = 20):
    """The JSON answer of a public service: GET, or POST of ``data`` as JSON. Sends a
    ``tumorkit/<version>`` User-Agent and nothing else about the machine or the person; keeps
    no cookies; follows redirects to https only. Raises on a network error, an HTTP error, or
    an answer that is not JSON."""
    if not url.startswith("https://"):
        raise ValueError("only https addresses are fetched")
    body = None if data is None else json.dumps(data).encode()
    sent = {"User-Agent": f"tumorkit/{__version__}", "Accept": "application/json"}
    if body is not None:
        sent["Content-Type"] = "application/json"
    request = urllib.request.Request(url, data=body, headers={**sent, **(headers or {})})
    with _opener.open(request, timeout=timeout) as answer:
        raw = answer.read(MAX_ANSWER + 1)
    if len(raw) > MAX_ANSWER:
        raise BadAnswer(f"the answer is larger than {MAX_ANSWER // 1_000_000} MB")
    try:
        return json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError, RecursionError):
        raise BadAnswer("the answer is not JSON (an error page or a bot check)") from None


class Cache:
    """Answers kept as JSON files named by a hash of the request, so a demo runs offline and a
    service is not asked twice. ``refresh=True`` asks the services again and keeps their new
    answers (the page's "Look up again"). ponytail: no expiry; refresh, or delete the folder."""

    def __init__(self, folder, refresh: bool = False):
        self.folder, self.refresh = Path(folder), refresh

    def _path(self, key: str) -> Path:
        return self.folder / (hashlib.sha256(key.encode()).hexdigest()[:32] + ".json")

    def get(self, key: str):
        """The value kept for ``key``, or None (always None when refreshing)."""
        if self.refresh:
            return None
        try:
            return json.loads(self._path(key).read_text(encoding="utf-8"))
        except (OSError, ValueError, RecursionError):
            return None

    def put(self, key: str, value) -> None:
        """Keep ``value``; a cache that cannot be written is skipped, never an error."""
        path = self._path(key)
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_name(path.name + ".tmp")
            tmp.write_text(json.dumps(value), encoding="utf-8")
            os.replace(tmp, path)
        except (OSError, TypeError, ValueError):
            pass


def reason(err: BaseException) -> str:
    """Why a request failed, in the kit's own words (no outside text is quoted)."""
    if isinstance(err, urllib.error.HTTPError):
        if err.code == 429:
            return "rate limited (HTTP 429); try again later"
        return f"the service answered HTTP {err.code}"
    if isinstance(err, TimeoutError) or (isinstance(err, urllib.error.URLError)
                                         and isinstance(err.reason, TimeoutError)):
        return "the request timed out"
    if isinstance(err, OSError):
        return "the service could not be reached (no network?)"
    if isinstance(err, BadAnswer):
        return str(err)
    if isinstance(err, ValueError):
        return "the answer could not be read"
    return f"the request failed ({type(err).__name__})"


def ask(fetch, cache, url: str, data=None, *, today: str | None = None,
        timeout: float | None = None, keep=None) -> tuple:
    """``(answer, fetched, error)`` for one request: from the cache when it holds the request,
    else from ``fetch``. ``fetched`` is the day the answer came from the service. An answer is
    cached only when ``keep(answer)`` is true (the right shape, not empty), so a wrong or empty
    answer is asked again next time, and a cached answer is used only when ``keep`` accepts it
    (an entry in an older form is a miss). ``timeout``, when given, is passed on to ``fetch``."""
    key = url if data is None else url + "\n" + json.dumps(data, sort_keys=True)
    hit = cache.get(key) if cache is not None else None
    if (isinstance(hit, dict) and "answer" in hit and isinstance(hit.get("fetched"), str)
            and (keep is None or keep(hit["answer"]))):  # an older or broken entry: a miss
        return hit["answer"], hit["fetched"], ""
    try:
        answer = (fetch(url, data=data) if timeout is None
                  else fetch(url, data=data, timeout=timeout))
    except Exception as err:  # noqa: BLE001  a lookup never raises
        return None, "", reason(err)
    fetched = today or date.today().isoformat()
    if cache is not None and keep is not None and keep(answer):
        cache.put(key, {"fetched": fetched, "answer": answer})
    return answer, fetched, ""


def cut(text, n: int) -> str:
    """Outside text as one line of at most ``n`` characters; "" for anything not text."""
    if not isinstance(text, str):
        return ""
    one = " ".join(text.split())
    return one if len(one) <= n else one[:n - 1].rstrip() + "…"


def item(service: dict, source: str, ref: str, statement: str, *, result: str = "",
         fetched: str = "", url: str = "", level: str = "", about: dict | None = None,
         **extra) -> Entry:
    """An evidence entry. ``service`` is the connector's ``ABOUT``; ``about`` is what the item
    is about: gene, change, cancer, drug (empty ones are left out); ``extra`` holds the
    source's own fields."""
    details = {"source": source, "ref": ref, "statement": statement, "url": url,
               "level": level, "about": {k: v for k, v in (about or {}).items() if v},
               "fetched": fetched, "license": service["license"], **extra}
    return Entry(kind="evidence", name=f"{service['name']} {ref}", result=result,
                 workbench="evidence", status=IMPLEMENTED, details=details,
                 source=service["name"])


def hgvs(gene: str, change: str) -> str | None:
    """``"BRAF", "p.V600E"`` -> ``"BRAF:p.Val600Glu"`` for one amino-acid substitution; None
    otherwise (a frameshift or a splice change needs its genomic position)."""
    m = _SUBSTITUTION.fullmatch(change)
    if not m or m.group(1) == "*":
        return None
    return f"{gene}:p.{THREE[m.group(1)]}{m.group(2)}{THREE[m.group(3)]}"


def variants(file: PatientFile) -> list[tuple]:
    """Each distinct sequenced (gene, change) of the active entries, in the order first seen.
    A gene or change whose shape is not a gene symbol's or an HGVS change's is left out: lower
    case or spaces in a gene, a run of five digits, a date, id, postcode or phone number in a
    change. This is a check on shape, not a name check: an upper-case word or id shaped like a
    gene symbol (SMITH, PT-0001) passes; the page shows every value before it is sent. Spaces
    around a gene or a change are stripped first: the stripped value is checked and sent."""
    return [pair for pair, ok in _checked(file) if ok]


def left_out(file: PatientFile) -> list[str]:
    """The variants ``variants`` leaves out, each as at most 40 characters, so the page can say
    which changes were not sent (``p.K103fs``, ``p.R213X``, a fusion, an id)."""
    return [cut(f"{gene} {change}", 40) for (gene, change), ok in _checked(file) if not ok]


def _checked(file: PatientFile) -> list[tuple]:
    """Each distinct sequenced (gene, change), stripped, with whether its shape passes."""
    out: dict[tuple, bool] = {}
    for e in file.active:
        found = e.details.get("variants") if e.kind == "sequencing" else None
        for v in found if isinstance(found, list) else []:
            gene = v.get("gene") if isinstance(v, dict) else None
            change = v.get("change") if isinstance(v, dict) else None
            if not (isinstance(gene, str) and isinstance(change, str)):
                continue
            gene, change = gene.strip(), change.strip()
            out.setdefault((gene, change), len(gene) <= 20 and bool(_GENE.fullmatch(gene))
                           and not _DIGITS.search(gene) and bool(_CHANGE.fullmatch(change)))
    return list(out.items())


def queries(file: PatientFile) -> list[dict]:
    """The lookups a file suggests, each ``{"source", "args", "why", "about"}``, built only from
    each distinct sequenced variant's gene and change and the file's cancer: never the file's
    id, title, dates, free text, facts or attachments. ``about`` is what the items found are
    filed under. A variant's trials come before the cancer's, so a trial found by both is filed
    under the variant."""
    cancer = file.cancer if _CANCER.fullmatch(file.cancer) else ""
    condition = trials.condition(cancer) if cancer else ""  # what the registry is sent
    out = []
    for gene, change in variants(file):
        short = change.removeprefix("p.")
        why, on = f"{gene} {change} was sequenced", {"gene": gene, "change": change}
        out.append({"source": "civic", "args": {"gene": gene, "change": change,
                                                 "cancer": cancer},
                    "why": why, "about": {**on, "cancer": cancer}})
        if cancer:
            out.append({"source": "trials", "args": {"cancer": condition,
                                                      "terms": [f"{gene} {short}"],
                                                      "status": ["RECRUITING"]},
                        "why": why, "about": {**on, "cancer": cancer}})
        name = hgvs(gene, change)
        if name:
            out.append({"source": "vep", "args": {"hgvs": name}, "why": why, "about": on})
        out.append({"source": "pubmed",
                    "args": {"terms": [t for t in (gene, short, cancer) if t]},
                    "why": why, "about": {**on, "cancer": cancer}})
    if cancer:
        out.append({"source": "trials", "args": {"cancer": condition, "terms": [],
                                                  "status": ["RECRUITING"]},
                    "why": "the file's cancer", "about": {"cancer": cancer}})
    return out


def collect(file: PatientFile, sources=("civic", "trials"), *, fetch=fetch_json, cache=None,
            today: str | None = None, budget: float = BUDGET) -> intake.Result:
    """The evidence the file's queries find, as a ``Result`` for ``intake.ingest`` (one
    version). Refused, each with the reason: an item the file already holds (the same source
    and ref), one withdrawn from it earlier, a lookup that failed, and the lookups not started
    once ``budget`` seconds have gone. The notes say what each service did."""
    result = intake.Result()
    keys = {e.id: (e.details.get("source"), e.details.get("ref"))
            for e in file.entries if e.kind == "evidence" and isinstance(e.details, dict)}
    active = {e.id for e in file.active}
    held = {k for i, k in keys.items() if i in active}
    withdrawn = {k for i, k in keys.items() if i not in active} - held
    for name in sources:
        if name not in SOURCES:
            result.rejected.append(intake.Rejected(f"source {str(name)[:40]}",
                                                   "not a known source"))
    seen, twice, tally, started = set(), 0, {}, time.monotonic()
    for query in queries(file):
        if query["source"] not in sources or query["source"] not in SOURCES:
            continue
        module = SOURCES[query["source"]]
        label = f"{module.ABOUT['name']} for {query['why']}"
        count = tally.setdefault(module.ABOUT["name"],
                                 {"asked": 0, "failed": 0, "items": 0, "skipped": 0})
        if time.monotonic() - started >= budget:
            count["skipped"] += 1
            result.rejected.append(intake.Rejected(label, NOT_THIS_TIME))
            continue
        count["asked"] += 1
        try:
            found = module.run(**query["args"], fetch=fetch, cache=cache, today=today)
        except Exception as err:  # noqa: BLE001  a connector's bug must not crash the page
            found = Lookup(error=f"{module.ABOUT['name']}: the lookup failed "
                                 f"({type(err).__name__})")
        if found.error:
            count["failed"] += 1
            result.rejected.append(intake.Rejected(label, found.error))
        result.notes.extend(f"{label}: {note}" for note in found.notes)
        for e in found.items:
            count["items"] += 1
            key = (e.details["source"], e.details["ref"])
            if key in held:
                result.rejected.append(intake.Rejected(e.name, intake.ALREADY))
            elif key in withdrawn:
                result.rejected.append(intake.Rejected(e.name, WITHDRAWN))
            elif key in seen:
                twice += 1
            else:
                seen.add(key)
                on = {k: v for k, v in {**e.details["about"], **query["about"]}.items() if v}
                result.entries.append(replace(e, details={**e.details, "about": on}))
    for name, c in tally.items():
        result.notes.append(
            f"{name}: {c['asked']} asked, {c['asked'] - c['failed']} answered, {c['failed']} "
            f"failed, {c['items']} items found"
            + (f", {c['skipped']} not looked up this time" if c["skipped"] else ""))
    if twice:
        result.notes.append(f"{twice} found by more than one lookup, kept once")
    asked = sum(c["asked"] for c in tally.values())
    if asked and all(c["failed"] == c["asked"] for c in tally.values()):
        result.notes.append(NONE_ANSWERED)
    return result


from tumorkit.evidence import civic, pubmed, trials, vep  # noqa: E402  they use the names above

SOURCES = {"civic": civic, "trials": trials, "vep": vep, "pubmed": pubmed}
