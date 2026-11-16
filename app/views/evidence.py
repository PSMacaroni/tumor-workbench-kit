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
_URL = re.compile(r"https://[A-Za-z0-9.-]+/[A-Za-z0-9._~:/?#=&%+,-]*")  # no spaces or brackets


def _text(d: dict, key: str) -> str:
    value = d.get(key)
    return value if isinstance(value, str) else ""


def _link(ref: str, url: str) -> str:
    """The ref, linked to its page when the address is a plain https one."""
    return f"[{ui.esc(ref)}]({url})" if _URL.fullmatch(url) else ui.code(ref)


def _saved(file) -> None:
    """What is saved, by what it is about, then by source."""
    groups = bench.groups(file)
    if not groups:
        st.caption("No evidence saved in this file yet.")
        return
    for label, rows in groups.items():
        st.markdown(f"##### {ui.esc(label)}")
        for name in dict.fromkeys(bench.source_name(e) for e in rows):
            st.markdown(f"**{ui.esc(name)}** {ui.evidence('hypothesis')}")
            ui.table([{"Item": _link(_text(e.details, "ref"), _text(e.details, "url")),
                       "Level": ui.esc(_text(e.details, "level")),
                       "Summary": ui.esc(e.result),
                       "Statement": ui.esc(_text(e.details, "statement")),
                       "Fetched": ui.code(_text(e.details, "fetched") or "not given")}
                      for e in rows if bench.source_name(e) == name])
            if name == evidence.trials.ABOUT["name"]:
                st.caption("A listed trial mentions these terms. Eligibility is not assessed.")


def _sent(args: dict) -> str:
    """A query's arguments, as they are sent."""
    return "; ".join(f"{k}: {', '.join(v) if isinstance(v, list) else v}"
                     for k, v in args.items() if v)


def _preview(file, store, result) -> None:
    """New, already in the file, refused; then Save."""
    already = [r for r in result.rejected if r.reason == intake.ALREADY]
    failed = [r for r in result.rejected if r.reason != intake.ALREADY]
    if failed and not result.entries and not already:
        st.warning("No service answered (no network, or the service is down). Nothing was "
                   "looked up and nothing in the file changed.")
    st.markdown(f"##### New ({len(result.entries)})")
    ui.table([{"Item": ui.esc(e.name), "About": ui.esc(", ".join(e.details["about"].values())),
               "Summary": ui.esc(e.result)} for e in result.entries], empty="Nothing new.")
    if already:
        st.markdown(f"##### Already in the file ({len(already)})")
        ui.table([{"Item": ui.esc(r.what)} for r in already])
    st.markdown(f"##### Refused ({len(failed)})")
    ui.refused(failed)
    for note in result.notes:
        st.caption(ui.esc(note))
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
    if st.button("Look up evidence", key="ev-lookup"):
        cache = evidence.Cache(Path(store.root) / "evidence-cache")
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
