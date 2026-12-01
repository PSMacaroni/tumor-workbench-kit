"""Cohort: every patient file at once. With no file open: the counts, a search over every file
whose results open the file, and the table with filters. With a file open: the files like it
and where its lab values sit. Lookups over what the files record (``tumorkit.cohort``)."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from app import ui
from tumorkit import cohort, workbench
from tumorkit.model import count, show_date

SHOWN = 50  # search hits on the page
SYNTHETIC = ("Synthetic files are written by hand and describe no real person; they are compared "
             "only with other synthetic files.")


def _kind(kind: str) -> str:
    return "Synthetic" if kind == "synthetic" else kind


def _opens(file, entry_id: str) -> str:
    """The view a search hit opens: its entry's workbench, else the file."""
    e = file.entry(entry_id)
    return e.workbench if e is not None and e.workbench in workbench.load_all() else "file"


def _open_selected(ids: list[str]) -> None:
    rows = st.session_state["cohort-table"].selection.rows
    if rows:
        ui.go(patient=ids[rows[0]], view="file")


def _strip(files, rows) -> None:
    s = cohort.strip(files, rows)
    ui.strip([("Files", s["files"]),
              ("By cancer", " · ".join(f"{k} {n}" for k, n in s["by_cancer"].items()) or "none"),
              ("With open alerts", s["with_alerts"]),
              ("A workbench cannot read", s["problems"]),
              ("Synthetic", s["synthetic"]), ("Public", s["public"]), ("Local", s["local"])])
    st.caption("By stage, as each profile records it: "
               + ui.esc(" · ".join(f"{k} {n}" for k, n in s["by_stage"].items())))


def _search(files) -> None:
    query = st.text_input("Search every file", key="cohort-search",
                          placeholder="a gene, a drug, a fact, a word in a report or a profile")
    if not query.strip():
        return
    if len(query) > cohort.MAX_QUERY:
        st.caption(f"A search takes at most {cohort.MAX_QUERY} characters.")
        return
    hits = cohort.search(files, query, limit=SHOWN + 1)  # one more: are there more?
    more = len(hits) > SHOWN
    hits = hits[:SHOWN]
    if not hits:
        st.caption("No file holds that text.")
        return
    by_id = {f.id: f for f in files}
    for i, h in enumerate(hits):
        f = by_id[h["file"]]
        text, side = st.columns([12, 2])
        text.markdown(f"{ui.code(f.id)} {ui.synthetic_chip(f)} · {ui.esc(h['kind'])} · "
                      f"{ui.esc(h['matched'])}  \n{ui.esc(h['snippet'])}")
        ui.button("Open", f"cohort-hit-{i}", where=side, patient=f.id,
                  view="file" if h["entry"] == "profile" else _opens(f, h["entry"]))
    found = (f"more than {SHOWN} matches; the first {SHOWN} are shown" if more
             else count(len(hits), "match", "matches"))
    st.caption(f"The text as written, case aside: {found}.")


def _table(files, rows) -> None:
    by_id = {f.id: f for f in files}
    problems = [r for r in rows if r["problem"]]  # before the filters, so it stays in view
    a, b, c = st.columns([3, 3, 2])
    cancers = a.multiselect("Cancer", sorted({r["cancer"] for r in rows}), key="cohort-cancer")
    stages = b.multiselect("Stage", sorted({r["stage"] or cohort.NOT_RECORDED for r in rows}),
                           key="cohort-stage")
    alerts_only = c.checkbox("Has alerts", key="cohort-alerts")
    rows = [r for r in rows if (not cancers or r["cancer"] in cancers)
            and (not stages or (r["stage"] or cohort.NOT_RECORDED) in stages)
            and (not alerts_only or r["alerts"])]
    if rows:
        shown = pd.DataFrame([{
            "ID": r["id"], "Title": r["title"], "Kind": _kind(r["kind"]), "Cancer": r["cancer"],
            "Stage": r["stage"] or "", "Diagnosis": r["diagnosis"] or "",
            "Versions": r["versions"],
            "Last entry": (show_date(by_id[r["id"]], r["last_date"]) if r["last_date"]
                           else ""),
            "Entries": " · ".join(f"{k} {n}" for k, n in r["counts"].items()),
            "Open alerts": r["alerts"],
            "Top alert": (f"{r['top_alert']} ({ui.CONSEQUENCE[r['top_consequence']]})"
                          if r["top_alert"] else ""),
            "Lab flags": " · ".join(f"{k} {x['flag']}" for k, x in r["labs"].items()
                                    if x["flag"] in ("high", "low")),
        } for r in rows])
        shown["Open alerts"] = shown["Open alerts"].astype("Int64")  # a number; empty: unchecked
        ids = [r["id"] for r in rows]
        st.dataframe(shown, hide_index=True, width="stretch", key="cohort-table",
                     on_select=lambda: _open_selected(ids), selection_mode="single-row")
        st.caption("Select a row to open its file. Open alerts are every alert the workbenches "
                   "raise now; empty where a workbench cannot read the file. " + SYNTHETIC)
    else:
        st.caption("No file matches these filters.")
    if problems:
        st.markdown("#### Files a workbench cannot read")
        ui.table([{"File": ui.code(r["id"]), "Open alerts": "cannot check",
                   "Why": ui.esc(r["problem"])} for r in problems])


def _like(file, files) -> None:
    st.markdown("#### Patients like this one")
    st.caption(ui.esc(cohort.SIMILAR_NOTE) + " " + ui.source(cohort.WEIGHTS_SOURCE))
    by_id = {f.id: f for f in files}
    ui.table([{"File": f"{ui.code(r['file'])} {ui.synthetic_chip(by_id[r['file']])}",
               "Title": ui.esc(r["title"]), "Cancer": ui.esc(r["cancer"]),
               "Score": ui.esc(r["score"]),
               "Shared": ui.esc("; ".join(f"{x['feature']}: {', '.join(x['shared'])} "
                                          f"({x['points']})" for x in r["reasons"]))}
              for r in cohort.similar(files, file)],
             empty="No other file shares anything with this one.")


def _sits(file, files) -> None:
    st.markdown("#### Where this patient sits")
    st.caption(f"Each latest lab value among the files of {ui.esc(file.cancer)} cancer in this "
               f"store with a value in the same unit; at least {cohort.MIN_GROUP} must compare. "
               "Rank 1 is the lowest. A lookup, not a prognosis.")
    rows = []
    for analyte in cohort.latest_labs(file):
        p = cohort.position(files, file, analyte)
        value = f"{p['value']:g} {p['unit']}".strip()
        rows.append({"Analyte": ui.esc(analyte), "Value": ui.esc(value),
                     "Date": ui.code(show_date(file, p["date"])),
                     "Files": ui.esc(p["n"]),
                     "Rank": ui.esc(p["rank"]) if "rank" in p else "",
                     "Percentile": ui.esc(f"{p['percentile']:g}") if "rank" in p else "",
                     "Median": ui.esc(f"{p['median']:g}") if "rank" in p else "",
                     "Why no position": ui.esc(p.get("reason", ""))})
    ui.table(rows, empty="This file holds no lab values.")


def render(file, store) -> None:
    """The cohort page; ``file`` is None when no patient is open."""
    files = cohort.load(store)
    if file is not None:
        ui.header(file, "Cohort")
        files = [file] + [f for f in files if f.id != file.id]  # the open file as shown
        _like(file, files)
        _sits(file, files)
        return
    st.title("Cohort")
    st.markdown("Every patient file at once: counts, one search over every file, and the table.")
    skipped = len(store.ids()) - len(files)
    if skipped:
        st.caption(f"{count(skipped, 'file cannot', 'files cannot')} be read and "
                   f"{'is' if skipped == 1 else 'are'} left out; the patient list names "
                   f"{'it' if skipped == 1 else 'them'}.")
    if not files:
        st.caption("No patient files yet.")
        return
    rows = cohort.table(files)  # once: the strip and the table share it
    _strip(files, rows)
    _search(files)
    st.markdown("#### Every file")
    _table(files, rows)
