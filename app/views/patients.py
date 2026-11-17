"""Patients: the worklist of every file in the store (what each holds, its open alerts, what
changed since you opened it), its search, filters and sort kept in the address, a new file, and
the files that cannot be read (``tumorkit.worklist``)."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from app import ui
from tumorkit import cohort, workbench, worklist
from tumorkit.intake import form
from tumorkit.model import FILE_KINDS, count
from tumorkit.review import Ledger
from tumorkit.store import Store

LIST = "worklist-address"  # the list's address parameters as this session last wrote them
SEEN = "worklist-seen"     # {file id: worklist.seen(row)} when a file was last opened
WIDGETS = {"query": "wl-q", "stages": "wl-stage", "genes": "wl-gene", "holds": "wl-holds",
           "kinds": "wl-kind", "open_only": "wl-open", "sort": "wl-sort", "reverse": "wl-rev"}
FILTERS = ("query", "stages", "genes", "holds", "kinds", "open_only")  # not the sort


def _open_selected(shown: list[dict]) -> None:
    rows = st.session_state["patients-table"].selection.rows
    if rows:
        r = shown[rows[0]]
        st.session_state.setdefault(SEEN, {})[r["id"]] = worklist.seen(r)
        ui.go(patient=r["id"], view="file")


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
def _row(root: str, file_id: str, mtime_ns: int, marks_ns: int) -> dict:
    """One file's worklist row, or the reason it cannot be read. Cached on the file's path and
    modification time and its review marks' modification time, so a keystroke in the search
    box or a change of filter runs no workbench."""
    try:
        f = Store(root).load(file_id)
    except (ValueError, KeyError) as err:  # the reasons Store.problems() gives
        return {"problem": str(err)}
    try:
        r = worklist.row(f, Ledger(root))
    except Exception as err:  # noqa: BLE001  one file that cannot be read stops no other
        return {"problem": f"it loads, but a workbench cannot read it ({type(err).__name__}: "
                           f"{str(err)[:40]})"}
    return {"problem": f"it loads, but {r['problem']}"} if r["problem"] else {"row": r}


def _mtime(path) -> int:
    """The modification time, or 0 when the file is missing or cannot be read (an unreadable
    reviews folder must not stop the list)."""
    try:
        return path.stat().st_mtime_ns
    except OSError:
        return 0


def _rows(store) -> tuple[list[dict], dict[str, str]]:
    rows, problems = [], {}
    for file_id in store.ids():
        mtime = _mtime(store.root / f"{file_id}.json")
        if not mtime:  # removed since the folder was listed
            continue
        got = _row(str(store.root), file_id, mtime,
                   _mtime(store.root / "reviews" / f"{file_id}.jsonl"))
        if "problem" in got:
            problems[file_id] = got["problem"]
        else:
            rows.append(got["row"])
    return rows, problems


def note_opened(file, store=None) -> None:
    """Record what ``file``'s worklist row holds now as seen in this session. The shell calls it
    whenever a file view opens, so every way to a file (the list, the sidebar, the cohort page, a
    link) records it. The row is the list's cached one: no workbench runs again for it."""
    store = store if store is not None else ui.store()
    mtime = _mtime(store.root / f"{file.id}.json")
    if not mtime:
        return
    got = _row(str(store.root), file.id, mtime,
               _mtime(store.root / "reviews" / f"{file.id}.jsonl"))
    st.session_state.setdefault(SEEN, {})[file.id] = (
        worklist.seen(got["row"]) if "row" in got else {"versions": len(file.versions),
                                                         "open": []})


def _active(state: dict) -> bool:
    """Whether any filter (not the sort) is away from its default."""
    return any(state[k] != worklist.DEFAULTS[k] for k in FILTERS)


def _clear() -> None:
    """Every filter back to its default; the sort and its direction stay."""
    defaults = worklist.from_address({})  # fresh lists, never DEFAULTS' own
    for k in FILTERS:
        st.session_state[WIDGETS[k]] = defaults[k]
    st.session_state[LIST] = worklist.to_address(
        {k: st.session_state.get(WIDGETS[k], defaults[k]) for k in ("sort", "reverse")})
    for k in FILTERS:
        if worklist.ADDRESS[k] in st.query_params:
            del st.query_params[worklist.ADDRESS[k]]


def _state(options: dict) -> dict:
    """The list's state for this run. A filter given in the address sets the widgets; coming
    back from a file (``ui.go`` keeps only patient and view) the list puts back the filters this
    session last wrote. The widgets are not bound to the address: the list writes it."""
    names = set(worklist.ADDRESS.values())
    params = {k: st.query_params[k] for k in st.query_params if k in names}
    mine = st.session_state.get(LIST)
    if not params and mine:
        st.query_params.update(mine)
        params = dict(mine)
    if params != mine or any(w not in st.session_state for w in WIDGETS.values()):
        given = worklist.from_address(params, options)
        for k, w in WIDGETS.items():
            st.session_state[w] = given[k]
    for k in ("stages", "genes", "holds", "kinds"):  # an option gone since (a file changed)
        w = WIDGETS[k]
        st.session_state[w] = [x for x in st.session_state[w] if x in options[k]]
    return params


def _controls(options: dict) -> dict:
    a, b, c = st.columns([5, 2, 1])
    a.text_input("Search", placeholder="id, title, cancer, stage, diagnosis, gene or test",
                 key=WIDGETS["query"], label_visibility="collapsed", max_chars=worklist.MAX_QUERY)
    b.selectbox("Sort by", worklist.SORTS, key=WIDGETS["sort"], label_visibility="collapsed")
    c.checkbox("Reverse", key=WIDGETS["reverse"])
    d, e, f, g, h = st.columns([2, 2, 3, 2, 2])
    d.multiselect("Stage", options["stages"], key=WIDGETS["stages"])
    e.multiselect("Gene", options["genes"], key=WIDGETS["genes"])
    f.multiselect("Holds", options["holds"], key=WIDGETS["holds"], format_func=ui.label_of)
    g.multiselect("Kind", options["kinds"], key=WIDGETS["kinds"])
    h.checkbox("Open alerts only", key=WIDGETS["open_only"])
    return {k: st.session_state[w] for k, w in WIDGETS.items()}


def _top(r: dict) -> str:
    top = worklist.top_open(r)
    if not top:
        return ""
    since = "; its words changed since it was marked" if top["changed_since_marked"] else ""
    return f"{top['what']} ({ui.CONSEQUENCE[top['consequence']]}{since})"


def _table(rows: list[dict]) -> None:
    seen = st.session_state.get(SEEN, {})
    df = pd.DataFrame([{
        "ID": r["id"], "Title": r["title"],
        "Kind": "Synthetic" if r["kind"] == "synthetic" else r["kind"],
        "Cancer": r["cancer"], "Stage": r["stage"] or "",
        "Holds": " · ".join(ui.label_of(k) for k in r["holds"]),
        "Open alerts": r["open"],
        "Changed since marked": r["changed_since_marked"],
        "Top open alert": _top(r),
        "Versions": r["versions"], "Last change": r["updated"][:10],
        "Changed since you opened it": worklist.changed_since(r, seen.get(r["id"])),
    } for r in rows])
    st.dataframe(df, hide_index=True, width="stretch", key="patients-table",
                 on_select=lambda: _open_selected(rows), selection_mode="single-row")


def render(file, store) -> None:
    st.title("Patients")
    rows, problems = _rows(store)
    options = {"stages": sorted({r["stage"] or cohort.NOT_RECORDED for r in rows}),
               "genes": sorted({g for r in rows for g in r["genes"]}),
               "holds": [k for k in workbench.load_all() if any(k in r["holds"] for r in rows)],
               "kinds": [k for k in FILE_KINDS if any(r["kind"] == k for r in rows)]}
    params = _state(options)
    state = _controls(options)
    address = worklist.to_address(state)
    if address != params:
        for name in set(params) - set(address):
            del st.query_params[name]
        st.query_params.update(address)
    st.session_state[LIST] = address
    shown = worklist.sort_rows(worklist.filter_rows(
        rows, query=state["query"], stages=state["stages"], genes=state["genes"],
        holds=state["holds"], open_only=state["open_only"], kinds=state["kinds"]),
        state["sort"], state["reverse"])
    active = _active(state)
    line, side = st.columns([8, 2]) if active else (st.container(), None)
    line.caption(f"{count(len(rows), 'file', 'files')} · {sum(bool(r['open']) for r in rows)} "
                 f"with open alerts · {sum(r['kind'] == 'synthetic' for r in rows)} synthetic"
                 + (f" · {len(shown)} shown" if active else ""))
    if side is not None:
        side.button("Clear filters", key="wl-clear", on_click=_clear, type="tertiary")
    if shown:
        _table(shown)
        st.caption("Select a row to open its file. Ordered by what the record holds, never by a "
                   "score. Open alerts: alerts without a review mark, or whose words changed "
                   "since they were marked (a mark of any verdict closes one; Changed since "
                   "marked counts those reopened). Changed since you opened it: since you last "
                   "had the file open, in this session only. Synthetic files are written by hand "
                   "and describe no real person.")
    else:
        st.caption("No file matches." if rows else "No patient files yet.")
    if problems:
        st.markdown("#### Files that cannot be read")
        ui.table([{"File": ui.code(i), "Why": ui.esc(reason)} for i, reason in problems.items()])
        st.caption("Each is left as it is on disk; the other files load.")
    with st.expander("New patient"):
        _new_patient(store)
    ui.button("Import a study (cBioPortal files)", "import-study", view="import")
