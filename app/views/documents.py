"""Documents: the facts found in each report with the sentence behind each, facts two reports state
differently, how a fact changed from report to report, the core facts no report states, what the
rules set aside, a search over every report, and each report's text with its facts marked."""

from __future__ import annotations

import html

import streamlit as st

from app import ui
from tumorkit.intake import facts as rules
from tumorkit.model import QUEUED, by_date, count, show_date
from tumorkit.workbench import documents


def _marked(text: str, spans) -> str:
    """Markdown of one sentence with ``spans`` (whole words) in bold, each piece escaped."""
    return "".join(f"**{ui.esc(p)}**" if on else ui.esc(p)
                   for p, on in documents.highlight(text, spans))


def _report(text: str, spans) -> str:
    """The report exactly as written (no Markdown: an indented line, a row of "=" or a link
    stays text), escaped, white-space kept, the sentences facts came from marked. Each line
    break is written as ``&#10;``, so no blank line ends the HTML block and hands the rest of
    the report back to Markdown."""
    body = "".join(f"<mark>{html.escape(p)}</mark>" if on else html.escape(p)
                   for p, on in documents.highlight(text, spans))
    body = body.replace("\r\n", "\n").replace("\r", "\n").replace("\n", "&#10;")
    return f'<div class="tk-report" style="white-space: pre-wrap">{body}</div>'


def _str(value) -> str:
    return value if isinstance(value, str) else ""


def render(file, store) -> None:
    wb = ui.top(file, "documents", "Reports and notes: the facts the rules find in each, quoted "
                                   "with their sentence, facts two reports state differently, "
                                   "how a fact changed from report to report, and the core facts "
                                   "no report states.")
    docs = by_date(e for e in file.active if e.kind in documents.KINDS)
    if not docs:
        st.info("No documents in this file. Import a report as text or PDF on Import.")
        ui.bottom(file, wb)
        return
    all_facts = documents.facts(file)
    differ = {c["name"].lower() for c in documents.conflicts(file)}
    twice = {(w["entry_id"], w["name"].lower()) for w in documents.within(file)}
    st.markdown("#### Facts stated")
    ui.table([{"Fact": ui.esc(f["name"]) + (" " + ui.chip("stated differently", "orange")
                                             if f["name"].lower() in differ else "")
               + (" " + ui.chip("two values in this report", "orange")
                  if (f["entry_id"], f["name"].lower()) in twice else ""),
               "Value": ui.esc(f["value"]),
               "Document": ui.esc(file.entry(f["entry_id"]).name),
               "Date": ui.code(show_date(file, f["date"])),
               "Sentence": ui.esc(f["sentence"])} for f in all_facts],
             empty="The rules found no facts in these documents.")
    st.caption(f"{ui.evidence('observed')} each value is quoted from its document by text rules; "
               "the document is the record. Two values are shown side by side, never settled by "
               "a vote.")

    st.markdown("#### Changes from report to report")
    ui.table([{"Fact": ui.esc(c["field"]), "From": ui.esc(c["from"]), "To": ui.esc(c["to"]),
               "Earlier report": ui.esc(f"{file.entry(c['from_entry']).name}, "
                                        f"{show_date(file, c['from_date'])}"),
               "Later report": ui.esc(f"{file.entry(c['to_entry']).name}, "
                                      f"{show_date(file, c['to_date'])}")}
              for c in documents.changes(file)],
             empty="No fact changed between dated reports.")

    st.markdown("#### Core facts not found")
    core = rules.CORE.get(str(file.cancer or "").strip().lower())
    gaps, unclear = documents.missing(file), documents.unclear(file)
    if not core:
        st.caption(ui.esc(f"No core list of report facts is shipped for {file.cancer} cancer: "
                          "a list needs a cited source."))
    else:
        if gaps:
            st.markdown(ui.esc("The rules found no statement of " + ", ".join(gaps)
                               + " in this file's pathology reports."))
        if unclear:
            st.markdown(ui.esc(", ".join(unclear) + ": stated only with a negation, a hedge "
                               "or in another context (see set aside)."))
        if not gaps and not unclear:
            st.caption("The pathology reports state every core fact on the list.")
        st.caption(ui.esc(f"The core list is MuFFLe++'s list for a {file.cancer} pathology "
                          "report; margins, nodes examined, pT and pN are asked for only once a "
                          "report states a resection."))

    st.markdown("#### Search the reports")
    query = st.text_input("Words to find (every word, or a synonym: estrogen finds ER)",
                          key=f"documents-search-{file.id}", max_chars=200)
    if query:
        hits = documents.search(file, query)
        for h in hits[:50]:
            text = _str(file.entry(h["entry_id"]).details.get("text"))
            st.markdown(f"{ui.code(show_date(file, h['date']))} "
                        f"{ui.esc(file.entry(h['entry_id']).name)}: "
                        + _marked(text[h["start"]:h["end"]],
                                  [(a - h["start"], b - h["start"]) for a, b in h["spans"]]))
        st.caption(ui.esc(f"{count(len(hits), 'sentence', 'sentences')} found"
                          + (", the first 50 shown" if len(hits) > 50 else "") + "."))

    st.markdown("#### Documents")
    for e in docs:
        d = e.details
        pages = f", {d['pages']} pages" if isinstance(d.get("pages"), int) and d["pages"] else ""
        with st.expander(ui.esc(f"{show_date(file, e.date)} · {e.name} "
                                f"({_str(d.get('doc_type')) or e.kind}{pages})")):
            if e.status == QUEUED:
                st.info(ui.esc(f"Waiting for a reader: "
                               f"{_str(d.get('queued_reason')) or 'no text found'}."))
            version = _str(d.get("rules")) or "not recorded (read before the rule set had one)"
            st.caption(f"Entry {ui.code(e.id)} · from {ui.esc(e.source or 'not stated')} · "
                       f"rules {ui.esc(version)}")
            aside = d.get("set_aside")
            aside = [a for a in aside if isinstance(a, dict)] if isinstance(aside, list) else []
            if aside:
                st.markdown("Set aside by the rules (not read as facts):")
                ui.table([{"Fact": ui.esc(_str(a.get("name"))),
                           "Value": ui.esc(_str(a.get("value"))),
                           "Why": ui.esc(_str(a.get("why"))),
                           "Sentence": ui.esc(_str(a.get("sentence")))} for a in aside])
            text = _str(d.get("text"))
            spans = [(f["start"], f["end"]) for f in all_facts
                     if f["entry_id"] == e.id and f["start"] is not None]
            if text:
                st.caption("The report's text as written; the sentences facts were read from "
                           "are marked.")
                st.markdown(_report(text, spans), unsafe_allow_html=True)

    st.markdown("#### What the rules cannot see")
    st.markdown("\n".join(f"- {ui.esc(line)}" for line in documents.CANNOT_SEE))
    ui.bottom(file, wb)
