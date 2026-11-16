"""Patients: every file in the store, a search, a new file, and the files that cannot be read."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from app import ui
from tumorkit import overview
from tumorkit.intake import form
from tumorkit.store import Store


def _open_selected(ids: list[str]) -> None:
    rows = st.session_state["patients-table"].selection.rows
    if rows:
        ui.go(patient=ids[rows[0]], view="file")


def _new_patient(store) -> None:
    with st.form("new-patient"):
        a, b = st.columns(2)
        title = a.text_input("Title (required)", key="new-title",
                             help="a local description, never a name or an identifier")
        cancer = b.text_input("Cancer (required)", key="new-cancer", help="for example breast")
        c, d = st.columns(2)
        dates = c.radio("Dates", ("calendar", "relative"), horizontal=True, key="new-dates",
                        help="relative: the record gives days from a start point, shown as "
                             "day 120")
        anchor = d.date_input("Anchor date (optional, calendar files)", value=None,
                              key="new-anchor", format="YYYY-MM-DD",
                              help="the date day offsets count from; a relative file ignores it")
        st.markdown("**Profile**")
        cols, values = st.columns(3), {}
        for i, field in enumerate(form.FORMS["profile"]):
            values.update(ui.fields([field], None, "new", where=cols[i % 3]))
        if not st.form_submit_button("Create the file"):
            return
    if not title.strip() or not cancer.strip():
        st.error("A new file needs a title and a cancer.")
        return
    result = form.read(values, form="profile")
    if result.rejected:
        ui.refused(result.rejected)
        return
    relative = dates == "relative"
    try:
        made = store.new(title.strip(), cancer, kind="local", profile=result.profile,
                         dates=dates, anchor=anchor.isoformat() if anchor and not relative
                         else None, author=ui.AUTHOR)
    except ValueError as err:
        st.error(ui.esc(err))
        return
    if relative and anchor:
        ui.flash(f"{made.id} created. The anchor date was ignored: a relative file counts days "
                 "from a fixed start point of its own.")
    ui.go(patient=made.id, view="file")
    st.rerun()


@st.cache_data(max_entries=2000, show_spinner=False)
def _row(root: str, file_id: str, mtime_ns: int) -> dict:
    """One file's row of the list, or the reason it cannot be read. Cached on the file's path
    and modification time, so a keystroke in the search box runs no workbench."""
    try:
        f = Store(root).load(file_id)
    except (ValueError, KeyError) as err:  # the reasons Store.problems() gives
        return {"problem": str(err)}
    try:
        alerts = len(overview.queue(f))
    except Exception as err:  # noqa: BLE001  one file a workbench cannot read stops no other
        return {"problem": f"it loads, but a workbench cannot read it ({type(err).__name__}: "
                           f"{err})"}
    return {"row": {"ID": f.id, "Title": f.title,
                    "Kind": "Synthetic" if f.kind == "synthetic" else f.kind,
                    "Cancer": f.cancer, "Entries": len(f.active),
                    "Open alerts": alerts, "Updated": f.latest.created[:10]}}


def render(file, store) -> None:
    st.title("Patients")
    rows, problems = [], {}
    for file_id in store.ids():
        path = store.root / f"{file_id}.json"
        try:
            got = _row(str(store.root), file_id, path.stat().st_mtime_ns)
        except FileNotFoundError:  # removed since the folder was listed
            continue
        if "problem" in got:
            problems[file_id] = got["problem"]
        else:
            rows.append(got["row"])
    query = st.text_input("Search", placeholder="id, title or cancer", key="search",
                          label_visibility="collapsed").strip().lower()
    if query:
        rows = [r for r in rows if query in f"{r['ID']} {r['Title']} {r['Cancer']}".lower()]
    if rows:
        ids = [r["ID"] for r in rows]
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch", key="patients-table",
                     on_select=lambda: _open_selected(ids), selection_mode="single-row")
        st.caption("Select a row to open its file. Synthetic files are written by hand and "
                   "describe no real person.")
    else:
        st.caption("No file matches." if query else "No patient files yet.")
    if problems:
        st.markdown("#### Files that cannot be read")
        ui.table([{"File": ui.code(i), "Why": ui.esc(reason)} for i, reason in problems.items()])
        st.caption("Each is left as it is on disk; the other files load.")
    with st.expander("New patient"):
        _new_patient(store)
    ui.button("Import a study (cBioPortal files)", "import-study", view="import")
