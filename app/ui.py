"""What the views share: the store, the theme, navigation, the file's header, the order of a
workbench page and the tables of findings, alerts and sources.

A workbench page follows one order on every view (adapted from MuFFLe++
app/workbenches/_page.py): title, what this is, look here first, the main view, details,
sources. ``top`` draws the first three, the view draws its main part, ``bottom`` the rest.
"""

from __future__ import annotations

import html
import os
import re
from datetime import date
from pathlib import Path

import pandas as pd
import streamlit as st

from tumorkit import synthetic, workbench
from tumorkit.model import PLACEHOLDER, by_date, show_date
from tumorkit.store import Store

APP = Path(__file__).resolve().parent
AUTHOR = "entered in the app"
EVIDENCE_COLOR = {"observed": "blue", "model inference": "violet", "hypothesis": "orange"}
TRUST_COLOR = {"strong": "green", "moderate": "orange", "weak": "red"}
CONSEQUENCE = {3: "changes the picture of the disease", 2: "may change care", 1: "asks for a look"}
_MD = re.compile(r"([\\`*_\[\]{}()<>#+\-.!|$~:])")


def store() -> Store:
    """The store at ``TUMORKIT_HOME``, else ``./workspace``; an empty one gets the synthetic
    patients."""
    s = Store(os.environ.get("TUMORKIT_HOME") or "workspace")
    if not s.ids():
        synthetic.write(s)
    return s


def theme() -> None:
    """The sheet in the page's first Markdown, so it applies with the first text."""
    css = re.sub(r"/\*.*?\*/", "", (APP / "theme.css").read_text(encoding="utf-8"), flags=re.S)
    st.markdown(f"<style>{css}</style>", unsafe_allow_html=True)


def esc(text) -> str:
    """Text shown as it is in Markdown: no emphasis, math, links or directives."""
    return _MD.sub(r"\\\1", str(text))


def code(text) -> str:
    """An id, a date or a variant in monospace (no escapes inside a code span). Backticks are
    dropped and whitespace runs, newlines included, become one space, so the text cannot leave
    the span."""
    return f"`{' '.join(str(text).replace('`', '').split())}`"


def chip(label: str, color: str = "gray") -> str:
    return f":{color}-badge[{esc(label)}]"


def evidence(label: str) -> str:
    return chip(label, EVIDENCE_COLOR.get(label, "gray"))


def source(src) -> str:
    """Where a threshold comes from, in Markdown. None is a rule on an observed fact."""
    if src is None:
        return "observed fact, no threshold"
    if src.kind == PLACEHOLDER:
        cite = f": {esc(src.cite)}" if src.cite else ""
        return f"{chip('placeholder', 'orange')} not validated{cite}"
    return f"{chip(src.kind, 'gray')} {esc(src.cite)}".strip()


def go(**query) -> None:
    """Open another screen: the address holds where the person is."""
    st.query_params.from_dict({k: v for k, v in query.items() if v})


def button(label: str, key: str, current: bool = False, where=st, **query) -> None:
    where.button(label, key=key, type="secondary" if current else "tertiary", on_click=go,
                 kwargs=query)


ACROSS = ("cohort", "review", "outcomes")  # pages over every file; with a file open, its part
LABELS = {"file": "File", "timeline": "Timeline", "import": "Import", "note": "Case note",
          "cohort": "Similar patients", "review": "Review", "outcomes": "Outcomes",
          "methods": "Methods and sources"}


def views() -> tuple:
    """A file's views: the file, one per registered workbench, the case note, the timeline,
    import, and the file's part of the pages that look across files."""
    return ("file", *workbench.load_all(), "note", "timeline", "import", *ACROSS)


def label_of(view: str) -> str:
    wb = workbench.load_all().get(view)
    return wb.title if wb else LABELS.get(view, view)


def sidebar(file, view: str) -> None:
    """The same navigation on every screen."""
    bar = st.sidebar
    button("All patients", "nav-patients",
           current=file is None and view not in ("methods", *ACROSS), where=bar)
    button("Cohort", "nav-all-cohort", current=file is None and view == "cohort", where=bar,
           view="cohort")
    button("Review marks", "nav-all-review", current=file is None and view == "review",
           where=bar, view="review")
    button("Outcomes", "nav-all-outcomes", current=file is None and view == "outcomes",
           where=bar, view="outcomes")
    if file is not None:
        bar.markdown(f"**{code(file.id)}** {synthetic_chip(file)}")
        for v in views():
            button(label_of(v), f"nav-{v}", current=v == view, where=bar, patient=file.id, view=v)
    bar.divider()
    button("Methods and sources", "nav-methods", current=view == "methods", where=bar,
           patient=file.id if file else None, view="methods")


def flash(text: str | None = None) -> None:
    """Say ``text`` on the next run, on whichever screen opens; without ``text``, show what the
    last run left (the shell calls this once per run)."""
    if text is not None:
        st.session_state["flash"] = text
    elif "flash" in st.session_state:
        st.success(esc(st.session_state.pop("flash")))


def synthetic_chip(file) -> str:
    return chip("Synthetic", "orange") if file.kind == "synthetic" else chip(file.kind)


def header(file, heading: str | None = None) -> None:
    """The file's title with its kind beside it, then the screen's heading."""
    line = (f"{code(file.id)} · {esc(file.cancer)} cancer · "
            f"{esc(len(file.versions))} versions, the latest of {code(file.latest.created[:10])}")
    if heading is None:
        st.title(f"{esc(file.title)} {synthetic_chip(file)}")
        st.caption(line)
    else:
        st.markdown(f"**{esc(file.title)}** {synthetic_chip(file)}  \n{line}")
        st.header(heading)


def table(rows: list[dict], empty: str = "None.") -> None:
    """A short list as a static table; each cell is Markdown (``esc`` plain text first)."""
    if not rows:
        st.caption(empty)
        return
    df = pd.DataFrame(rows)
    df = df[[c for c in df.columns if df[c].astype(str).str.strip().ne("").any()]]  # no blanks
    st.table(df, hide_index=True, border="horizontal")


def strip(pairs) -> None:
    """A row of labelled values (the profile)."""
    cells = "".join(
        f'<div class="tk-stat"><div class="tk-stat-label">{html.escape(str(k))}</div>'
        f'<div class="tk-stat-value">{html.escape(str(v))}</div></div>' for k, v in pairs)
    st.markdown(f'<div class="tk-strip">{cells}</div>', unsafe_allow_html=True)


NO_ALERTS = "No alert is raised here."  # says no more than the kit knows


def alerts(file, items, open_buttons: bool = False, key: str = "alert",
           empty: str = NO_ALERTS) -> None:
    """Alerts as a list: what, its evidence label and trust, the rule and the threshold's
    source. ``empty`` is said when there are none: a page that lists lines for review which are
    not alerts passes its own words, so it never says nothing needs attention above them."""
    if not items:
        st.caption(empty)
        return
    for i, a in enumerate(items):
        text, side = st.columns([12, 2]) if open_buttons else (st.container(), None)
        when = f" · {esc(show_date(file, a.date))}" if a.date else ""
        text.markdown(
            f"**{esc(a.what)}**  \n{evidence(a.evidence)} "
            f"{chip('trust: ' + a.trust, TRUST_COLOR[a.trust])} "
            f"{chip(CONSEQUENCE[a.consequence])}{when}")
        text.caption(f"Rule: {esc(a.rule)} · Threshold: {source(a.threshold)}"
                     + (f"  \nWhy this trust: {esc(a.why_trust)}" if a.why_trust else ""))
        wb, _entry = a.opens
        if side is not None and wb:
            button(f"Open {label_of(wb)}", f"{key}-{i}", where=side, patient=file.id, view=wb)


def findings(file, items, key: str = "findings") -> None:
    """Findings with their labels; ``key`` must start with "findings" and be unique on a page."""
    with st.container(key=key):
        table([{"Finding": esc(f.text), "Evidence": evidence(f.evidence),
                "Entries": " ".join(code(i) for i in f.entry_ids)} for f in items],
              empty="No findings.")


def sources(wb) -> None:
    table([{"Rule": esc(m["rule"]), "Applies to": esc(m["applies_to"]),
            "Status": chip(m["status"]), "Threshold": source(m["source"])}
           for m in wb.methods()], empty="This workbench states no rules.")


def top(file, key: str, about: str, empty: str = NO_ALERTS):
    """Title, what this is, look here first (``empty``: see ``alerts``). Returns the workbench."""
    wb = workbench.load_all()[key]
    header(file, wb.title)
    st.markdown(f"{esc(about)} {chip(wb.status)}")
    st.markdown("#### Look here first")
    alerts(file, wb.alerts(file), empty=empty)
    return wb


def bottom(file, wb) -> None:
    """Details (every finding with its label) and sources (the rules and thresholds)."""
    st.markdown("#### Details")
    findings(file, wb.findings(file))
    st.markdown("#### Sources")
    sources(wb)


def fields(form_fields, file, prefix: str, where=st) -> dict:
    """Widgets drawn from a form's ``Field`` list; returns their values as text (or None)."""
    relative = file is not None and file.dates == "relative"
    values = {}
    for f in form_fields:
        label = f.label + (" (required)" if f.required else "")
        kw = {"key": f"{prefix}-{f.key}", "help": f.help or None}
        if f.type == "choice":
            values[f.key] = where.selectbox(label, f.choices, index=None, **kw)
        elif f.type == "long text":
            values[f.key] = where.text_area(label, height=90, **kw)
        elif f.type == "date" and not relative:
            d = where.date_input(label, value=None, min_value=date(1900, 1, 1),
                                 max_value=date(2100, 12, 31), format="YYYY-MM-DD", **kw)
            values[f.key] = d.isoformat() if d else None
        elif f.type == "date":
            values[f.key] = where.text_input(label + ", day number", **kw)
        else:
            values[f.key] = where.text_input(label, **kw)
    return values


def refused(rows) -> None:
    table([{"What": esc(r.what), "Why it was refused": esc(r.reason)} for r in rows],
          empty="Nothing refused.")


def entries(file, rows) -> None:
    """Entries by date; an Until column when any has an end date (a treatment line's stop)."""
    until = any(e.end_date for e in rows)
    table([{"Date": code(show_date(file, e.date)),
            **({"Until": code(show_date(file, e.end_date)) if e.end_date else ""}
               if until else {}),
            "Kind": esc(e.kind), "Name": esc(e.name), "Result": esc(e.result)}
           for e in by_date(rows)], empty="None.")
