"""Evidence: what public sources say about the file's variants and cancer, saved in the file.
Nothing is sent before the person has seen which terms go to which service, and nothing is
saved before they have seen what is new, what the file already holds and what was refused."""

from __future__ import annotations

import re
from pathlib import Path

import streamlit as st

from app import ui
from tumorkit import evidence, intake
from tumorkit.workbench import evidence as bench

DEFAULT = ("civic", "trials")
HELD = (intake.ALREADY, evidence.WITHDRAWN)
_URL = re.compile(r"https://[A-Za-z0-9.-]+/[A-Za-z0-9._~:/?#=&%+,-]*")  # no spaces or brackets


def _text(d: dict, key: str) -> str:
    value = d.get(key)
    return value if isinstance(value, str) else ""


def _link(ref: str, url: str) -> str:
    """The ref, linked to its page when the address is a plain https one (``st.table`` renders
    a cell's Markdown, so the link can be followed)."""
    return f"[{ui.esc(ref)}]({url})" if _URL.fullmatch(url) else ui.code(ref)


def _saved(file) -> None:
    """What is saved, by what it is about, then by source, each with its own label."""
    groups = bench.groups(file)
    if not groups:
        st.caption("No evidence saved in this file yet.")
        return
    for topic, rows in groups.items():
        st.markdown(f"##### {ui.esc(topic)}")
        for key in dict.fromkeys(_text(e.details, "source") for e in rows):
            mine = [e for e in rows if _text(e.details, "source") == key]
            st.markdown(f"**{ui.esc(bench.source_name(mine[0]))}** "
                        f"{ui.evidence(bench.label(key))}")
            ui.table([{"Item": _link(_text(e.details, "ref"), _text(e.details, "url")),
                       "Level": ui.esc(_text(e.details, "level")),
                       "Summary": ui.esc(e.result),
                       "Details": ui.esc(bench.particulars(e)),
                       "Statement": ui.esc(_text(e.details, "statement")),
                       "Fetched": ui.code(_text(e.details, "fetched") or "not given")}
                      for e in mine])
            if key == "trials":
                st.caption("A listed trial mentions these terms. Eligibility is not assessed.")
            if key == "vep":
                st.caption("Predictions by other models (SIFT, PolyPhen, AlphaMissense), each "
                           "with its own call and score; not measured in this patient.")


def _sent(args: dict) -> str:
    """A query's arguments, as they are sent."""
    return "; ".join(f"{k}: {', '.join(v) if isinstance(v, list) else v}"
                     for k, v in args.items() if v)


def _preview(file, store, result) -> None:
    """What each service did; new, held, refused; then Save."""
    for note in result.notes:
        if note == evidence.NONE_ANSWERED:
            st.warning(note)
        else:
            st.caption(ui.esc(note))
    held = [r for r in result.rejected if r.reason in HELD]
    later = [r for r in result.rejected if r.reason == evidence.NOT_THIS_TIME]
    failed = [r for r in result.rejected if r.reason not in (*HELD, evidence.NOT_THIS_TIME)]
    st.markdown(f"##### New ({len(result.entries)})")
    ui.table([{"Item": ui.esc(e.name), "About": ui.esc(", ".join(e.details["about"].values())),
               "Summary": ui.esc(e.result), "Details": ui.esc(bench.particulars(e))}
              for e in result.entries], empty="Nothing new.")
    if held:
        st.markdown(f"##### Already in the file ({len(held)})")
        ui.table([{"Item": ui.esc(r.what), "Note": ui.esc(r.reason)} for r in held])
    if later:
        st.markdown(f"##### Not looked up this time ({len(later)})")
        ui.table([{"Lookup": ui.esc(r.what)} for r in later])
        st.caption("A run stops starting lookups after a set time (a placeholder of "
                   f"{evidence.BUDGET:g} seconds, not measured). Look up again for the rest.")
    st.markdown(f"##### Refused ({len(failed)})")
    ui.refused(failed)
    if not st.button("Save to the file", key="ev-save", type="primary",
                     disabled=not result.entries):
        return
    saved, _ = intake.ingest(file, result, "Evidence looked up", author=ui.AUTHOR, store=store)
    if saved is file:
        ui.flash("Nothing saved: everything found is already in the file.")
    else:
        store.save(saved)
        ui.flash(f"Saved as version {saved.latest.n}.")
    st.session_state.pop("ev-result", None)
    st.rerun()


def _lookup(file, store) -> None:
    """Which services, exactly what each is sent, then the lookup and its preview."""
    st.markdown("#### Look up evidence")
    chosen = [key for key, m in evidence.SOURCES.items()
              if st.checkbox(m.ABOUT["name"], value=key in DEFAULT, key=f"ev-src-{key}")]
    plan = [q for q in evidence.queries(file) if q["source"] in chosen]
    unsent = evidence.left_out(file)
    if unsent:
        st.caption("Not sent and not looked up, because they are not written as a gene symbol "
                   "and an HGVS change: " + ", ".join(ui.code(x) for x in unsent))
    if not plan:
        st.caption("Nothing to look up: choose a service. A file without a sequenced variant "
                   "can still list trials for its cancer.")
        return
    st.caption("Only these terms leave this machine, each to the service named. Nothing else "
               "from the file is sent: not its id, title, dates, text or attachments.")
    ui.table([{"Service": ui.esc(evidence.SOURCES[q["source"]].ABOUT["name"]),
               "Sends": ui.code(_sent(q["args"])), "Why": ui.esc(q["why"])} for q in plan])
    for key in chosen:
        m = evidence.SOURCES[key].ABOUT
        st.caption(ui.esc(f"{m['name']} is sent {m['sends']}. License: {m['license']}."))
    first, again = st.columns(2)
    ask = first.button("Look up evidence", key="ev-lookup")
    fresh = again.button("Look up again (ask the services, not the saved answers)",
                         key="ev-again")
    if ask or fresh:
        cache = evidence.Cache(Path(store.root) / "evidence-cache", refresh=fresh)
        with st.spinner("Asking the services"):
            result = evidence.collect(file, tuple(chosen), fetch=evidence.fetch_json,
                                      cache=cache)
        st.session_state["ev-result"] = (file.id, file.latest.n, result)
    held = st.session_state.get("ev-result")
    if held and held[:2] == (file.id, file.latest.n):
        _preview(file, store, held[2])


def render(file, store) -> None:
    wb = ui.top(file, "evidence", "What public sources say about this file's sequenced "
                                  "variants and its cancer: curated evidence, registered "
                                  "trials, predicted effects and papers. Each item is a lead "
                                  "for clinician review, not a recommendation.")
    st.markdown("#### Saved in the file")
    _saved(file)
    _lookup(file, store)
    ui.bottom(file, wb)
