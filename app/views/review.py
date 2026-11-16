"""Review marks (tumorkit/review.py, docs/review.md): with a file open, each of its findings and
alerts with its latest mark, three buttons and a note box; with none, the ledger page: where
readers disagree, the latest marks and a CSV of every mark. ``mark_controls`` draws the buttons
for one finding or alert, so any workbench's page can put them under its findings."""

from __future__ import annotations

import csv
import io

import streamlit as st

from app import ui
from tumorkit import review
from tumorkit.model import now

BUTTONS = (("agree", "Agree"), ("disagree", "Disagree"), ("unsure", "Unsure"))
READER = "review-by"  # the "Marked by" field; accounts and sign-in are left out
LATEST = 50
NOT_TRAINED = ("Nothing trains on these marks and no rule changes because of them; a share "
               "disagreed is a count of readers' judgments, not a measured error rate.")
AS_MARKED = "Each text is the finding or alert as it read when it was marked."


def render(file, store) -> None:
    ledger = review.Ledger(store.root)
    if file is None:
        _ledger_page(ledger, store)
        return
    ui.header(file, "Review")
    st.caption("Mark each finding and alert as agreed, disagreed or unsure, with a note. The "
               "marks are kept beside the file and never change it, and a mark stays with its "
               "finding through new versions. " + NOT_TRAINED)
    st.text_input("Marked by", value="reader", key=READER, max_chars=40)
    rows = review.status(file, ledger)
    if not any(not r["stale"] for r in rows):
        st.caption("This file has no findings or alerts to mark.")
    for r in rows:
        if r["stale"]:
            continue
        with st.container(border=True):
            st.markdown(f"{ui.chip(r['what'])} {ui.evidence(r['evidence'])} {ui.esc(r['text'])}")
            mark_controls(file, r["item"], ledger, f"review-{r['what']}-{r['key']}")
    stale = [r for r in rows if r["stale"]]
    if stale:
        st.markdown("#### Marks on findings no longer produced")
        st.caption("The record or a rule changed since these marks were made. " + AS_MARKED)
        ui.table([{"Finding": ui.esc(r["text"]), "Mark": ui.esc(r["mark"].verdict),
                   "On version": ui.esc(r["mark"].version), "Note": ui.esc(r["mark"].note)}
                  for r in stale])


def said(mark, what: str = "") -> str:
    """The latest mark in one line of Markdown (outside text escaped). A finding and an alert
    that share a key share a mark; when it was made on the other one, the line says so."""
    if mark is None:
        return "Not marked yet."
    other = f" on the {ui.esc(mark.what)}" if what and mark.what != what else ""
    line = (f"Latest mark{other}: **{ui.esc(mark.verdict)}** by "
            f"{ui.esc(mark.by or 'no name')} at {ui.code(mark.at[:16])}, on version "
            f"{ui.esc(mark.version)}")
    return line + (f"  \nNote: {ui.esc(mark.note)}" if mark.note else "")


def mark_controls(file, item, ledger, key: str) -> None:
    """The latest mark on one finding or alert, a note box and the three buttons. ``key`` must
    be unique on the page."""
    what, item_key, text, wb = review.about(item)
    if not item_key:
        st.caption("This has no stable key, so it cannot be marked.")
        return
    st.caption(said(ledger.current(file.id).get(item_key), what))
    st.text_area("Note", key=f"{key}-note", height=68, max_chars=review.NOTE_CHARS,
                 placeholder="Note (optional)", label_visibility="collapsed")
    about = {"file_id": file.id, "key": item_key, "what": what, "version": file.latest.n,
             "workbench": wb, "text": text}
    for col, (verdict, label) in zip(st.columns(len(BUTTONS)), BUTTONS, strict=True):
        col.button(label, key=f"{key}-{verdict}", on_click=_mark,
                   args=(ledger, about, verdict, key))
    refused = st.session_state.pop(f"{key}-refused", None)
    if refused:
        st.error(ui.esc(f"The mark was not kept: {refused}"))


def _mark(ledger, about: dict, verdict: str, key: str) -> None:
    note = st.session_state.get(f"{key}-note") or ""
    by = (st.session_state.get(READER) or "reader").strip()
    try:
        ledger.add(review.Mark(**about, verdict=verdict, note=note, by=by, at=now()))
    except ValueError as err:
        st.session_state[f"{key}-refused"] = str(err)
        return
    st.session_state[f"{key}-note"] = ""  # the next mark starts with an empty note


def _ledger_page(ledger, store) -> None:
    st.title("Review marks")
    st.caption("What readers agreed or disagreed with, across every patient file. " + NOT_TRAINED)
    for file_id, why in ledger.problems().items():
        st.warning(ui.esc(f"The marks of {file_id}: {why}."))
    marks = [m for file_id in ledger.ids() for m in ledger.marks(file_id)]
    if not marks:
        st.caption("No marks yet. A patient file's Review page makes them.")
        return
    st.markdown("#### Where readers disagree")
    ui.table([{"Workbench": ui.esc(g["workbench"]), "Rule family": ui.code(g["family"]),
               "Agree": ui.esc(g["agree"]), "Disagree": ui.esc(g["disagree"]),
               "Unsure": ui.esc(g["unsure"]),
               "Share disagreed": ui.esc(g["share_disagreed"] if g["share_disagreed"] ==
                                         review.TOO_FEW else f"{g['share_disagreed']:.0%}")}
              for g in review.summary(marks)])
    st.caption("Each finding's latest mark counts once. Cut-off: "
               + ui.source(review.MIN_MARKS_SOURCE))
    st.markdown("#### Latest marks")
    st.caption(AS_MARKED)
    chips = {file_id: _file_chip(store, file_id) for file_id in ledger.ids()}
    ui.table([{"When": ui.code(m.at[:16]), "File": f"{ui.code(m.file_id)} {chips[m.file_id]}",
               "On": ui.esc(m.what),
               "Mark": ui.esc(m.verdict), "By": ui.esc(m.by), "Text": ui.esc(m.text),
               "Note": ui.esc(m.note)}
              for m in sorted(marks, key=lambda m: m.at, reverse=True)[:LATEST]])
    st.download_button("Download every mark (CSV)", _csv(marks), file_name="review-marks.csv",
                       mime="text/csv", key="review-csv")


def _file_chip(store, file_id: str) -> str:
    """The chip that says whether a file is synthetic, public or local; marks outlive a file."""
    try:
        return ui.synthetic_chip(store.load(file_id))
    except (KeyError, ValueError):
        return ui.chip("no such file")


def _csv(marks) -> str:
    rows = review.export_rows(marks)
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()
