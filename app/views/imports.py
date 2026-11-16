"""Import: a file read by a route, values typed into a form, or an entry withdrawn. Nothing is
saved before the person has seen what would be accepted and what refused, with the reasons."""

from __future__ import annotations

import dataclasses
import re

import streamlit as st

from app import ui
from tumorkit import intake
from tumorkit.intake import form, image
from tumorkit.model import add_version, by_date, show_date

NOTICE = "Public or synthetic data only. Text and images are stored as they are."
DATED = ("variants", "document", "imaging_report", "image")  # routes that take a date option
DOC_TYPES = ("report", "pathology report", "note", "letter")


def _flash(text: str | None = None) -> None:
    """Say ``text`` on the next run (after a save), or show what the last run left."""
    if text is not None:
        st.session_state["import-flash"] = text
    elif "import-flash" in st.session_state:
        st.success(st.session_state.pop("import-flash"))


def _options(key: str, file) -> dict:
    """The route's own options, drawn as widgets."""
    out, relative = {}, file.dates == "relative"
    if key in DATED or (key == "dicom" and relative):
        if relative:
            day = st.text_input("Day (days from the file's start point)", key=f"opt-{key}-day")
            if day.strip():
                out["day"] = day.strip()
        elif key != "dicom":
            when = st.date_input("Date, when the file gives none", value=None,
                                 key=f"opt-{key}-date", format="YYYY-MM-DD")
            if when:
                out["date"] = when.isoformat()
    if key == "variants":
        out["sample"] = st.text_input("Sample name", key="opt-sample")
        panel = st.text_input("Panel genes, comma separated (empty: any gene)", key="opt-panel")
        genes = [g.strip() for g in panel.split(",") if g.strip()]
        out["panel"] = genes or None
    if key == "document":
        out["doc_type"] = st.selectbox("Kind of document", DOC_TYPES, key="opt-doc-type")
    if key in ("document", "imaging_report"):
        out["title"] = st.text_input("Title (empty: the file's name)", key=f"opt-{key}-title")
    if key == "image":
        out["what"] = st.selectbox("What the image shows", list(image.WHAT), key="opt-what")
    return out


def _preview(file, result) -> None:
    st.markdown(f"#### Accepted ({len(result.entries)})")
    ui.entries(file, result.entries)
    if result.profile:
        ui.table([{"Profile field": ui.esc(k), "Value": ui.esc(v)}
                  for k, v in result.profile.items()])
    st.markdown(f"#### Refused ({len(result.rejected)})")
    ui.refused(result.rejected)
    for note in result.notes:
        st.caption(ui.esc(note))


def _save(file, store, result, event: str, key: str) -> None:
    """A Save button: the result as one new version of the file."""
    if not st.button("Save to the file", key=key, type="primary",
                     disabled=not (result.entries or result.profile)):
        return
    new, duplicates = intake.ingest(file, result, event.strip() or "Imported", author=ui.AUTHOR,
                                    store=store)
    if new is file:
        _flash("Nothing saved: everything in it is already in the file.")
    else:
        store.save(new)
        same = f" {len(duplicates)} already in the file were left out." if duplicates else ""
        _flash(f"Saved as version {new.latest.n}.{same}")
    for done in ("import-example", "typed"):
        st.session_state.pop(done, None)
    st.session_state["upload-n"] = st.session_state.get("upload-n", 0) + 1
    st.rerun()


def _next_id(store) -> str:
    taken = [int(m.group(1)) for m in (re.fullmatch(r"P-(\d+)", i) for i in store.ids()) if m]
    return f"P-{max(taken, default=0) + 1:04d}"


def _save_new_file(store, new) -> None:
    st.markdown(f"#### A whole patient file: {ui.code(new.id)} {ui.synthetic_chip(new)}")
    st.markdown(f"**{ui.esc(new.title)}** · {ui.esc(new.cancer)} cancer · "
                f"{len(new.active)} entries, {len(new.versions)} versions")
    taken = new.id in store.ids()
    if taken:
        st.caption(f"{ui.code(new.id)} is taken here; it is saved under the next free id.")
    if st.button("Save as a new patient", key="save-import", type="primary"):
        if taken:
            new = dataclasses.replace(new, id=_next_id(store))
        store.save(new)
        ui.go(patient=new.id, view="file")
        st.rerun()


def _from_a_file(file, store) -> None:
    adapters = intake.load_all()
    routes = [k for k in adapters if k != "form"]
    up = st.file_uploader("Choose a file", key=f"upload-{st.session_state.get('upload-n', 0)}")
    examples = [k for k in routes if adapters[k].example]
    a, b = st.columns([4, 1], vertical_alignment="bottom")
    pick = a.selectbox("Or try an example (synthetic)", examples, key="example",
                       format_func=lambda k: f"{adapters[k].title}: {adapters[k].example_name}")
    if b.button("Try an example", key="try-example"):
        st.session_state["import-example"] = pick
    if up is not None:
        name, data, preferred = up.name, up.getvalue(), None
    elif "import-example" in st.session_state:
        preferred = st.session_state["import-example"]
        name, data = adapters[preferred].example_name, adapters[preferred].example
    else:
        return
    found = intake.detect(name, data)
    if not found:
        st.warning(f"No route recognises {name}. Choose one to see why it is refused.")
    choices = found or routes
    route = st.radio(f"Read {name} as", choices, horizontal=True, key=f"route-{name}",
                     index=choices.index(preferred) if preferred in choices else 0,
                     format_func=lambda k: adapters[k].title)
    adapter = adapters[route]
    options = _options(route, file)
    result = adapter.read(data, filename=name, file=file, **options)
    if result.new_file is not None:
        _save_new_file(store, result.new_file)
        return
    _preview(file, result)
    event = st.text_input("What arrived (becomes the version's event)", key=f"event-{name}",
                          value=f"{adapter.title}: {name}")
    _save(file, store, result, event, "save-import")


def _typed(file, store) -> None:
    which = st.selectbox("Form", list(form.FORMS), key="typed-form")
    with st.form(f"typed-{which}"):
        values = ui.fields(form.FORMS[which], file, f"typed-{which}")
        if st.form_submit_button("Check"):
            st.session_state["typed"] = (file.id, which, values)
    pending = st.session_state.get("typed")
    if not pending or pending[:2] != (file.id, which):
        st.caption("Check the values to see what would be saved.")
        return
    result = form.read(pending[2], form=which, file=file)
    _preview(file, result)
    event = st.text_input("What arrived (becomes the version's event)", key=f"typed-event-{which}",
                          value=f"Typed: {which}")
    _save(file, store, result, event, "save-typed")


def _withdraw(file, store) -> None:
    active = by_date(file.active)
    label = {e.id: f"{e.id} · {show_date(file, e.date)} · {e.kind} · {e.name} · {e.result[:60]}"
             for e in active}
    target = st.selectbox("Entry", list(label), index=None, format_func=label.get,
                          key="withdraw-entry", placeholder="choose an entry")
    reason = st.text_input("Why it is withdrawn (required; becomes the version's event)",
                           key="withdraw-reason")
    st.caption("Nothing is deleted: the entry stays in the file's history, and the Timeline shows "
               "the version that withdrew it.")
    if not st.button("Withdraw", key="withdraw"):
        return
    if not target or not reason.strip():
        st.error("Choose an entry and say why it is withdrawn.")
        return
    new = add_version(file, withdraw=[target], event=reason.strip(), author=ui.AUTHOR)
    store.save(new)
    _flash(f"{target} withdrawn in version {new.latest.n}.")
    for key in ("withdraw-entry", "withdraw-reason"):
        st.session_state.pop(key, None)
    st.rerun()


def render(file, store) -> None:
    ui.header(file, "Import")
    st.info(NOTICE)
    _flash()
    files, typed, withdraw = st.tabs(["From a file", "Typed entry", "Withdraw an entry"])
    with files:
        _from_a_file(file, store)
    with typed:
        _typed(file, store)
    with withdraw:
        _withdraw(file, store)
