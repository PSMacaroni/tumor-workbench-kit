"""Import: a file read by a route, values typed into a form, or an entry withdrawn. Nothing is
saved before the person has seen what would be added, what is already in the file and what is
refused, with the reasons."""

from __future__ import annotations

import dataclasses
from collections import Counter

import streamlit as st

from app import ui
from tumorkit import intake
from tumorkit.intake import Rejected, cbioportal, form, image
from tumorkit.model import add_version, by_date, count, show_date

NOTICE = "Public or synthetic data only. Text and images are stored as they are."
# routes that take a date option, besides any adapter that declares an Option of kind "date"
DATED = ("variants", "document", "imaging_report", "image")
DOC_TYPES = ("report", "pathology report", "note", "letter")


def _options(key: str, file) -> dict:
    """The route's own options, drawn as widgets: the ones drawn here by hand, then every
    ``Option`` its adapter declares that is not drawn yet."""
    out, relative = {}, file.dates == "relative"
    adapter = intake.ADAPTERS.get(key)
    declared = tuple(getattr(adapter, "options", ()))
    dated = key in DATED or any(o.kind == "date" for o in declared)
    if dated or (key == "dicom" and relative):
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
    for o in declared:  # a date option is the date or day widgets above
        if o.kind == "date" or o.name in out:
            continue
        wkey, tip = f"opt-{key}-{o.name}", o.help or None
        if o.kind == "number":
            value = st.number_input(o.label, value=None, key=wkey, help=tip, format="%g")
        elif o.kind == "choice":
            value = st.selectbox(o.label, list(o.choices), index=None, key=wkey, help=tip,
                                 placeholder="not stated")
        else:  # text, or genes as a comma list
            value = st.text_input(o.label, key=wkey, help=tip).strip()
        if o.kind == "genes":
            out[o.name] = [g.strip() for g in value.split(",") if g.strip()] or None
        elif value not in (None, ""):
            out[o.name] = value
    return out


def _preview(file, result) -> bool:
    """What a save would add, what is already in the file and what is refused, worked out by
    ``intake.ingest`` without a store (nothing is written). True when there is something new."""
    try:
        would, duplicates = intake.ingest(file, result, "preview")
    except ValueError as err:  # an entry the file would refuse
        st.error(ui.esc(f"This cannot be added to the file: {err}"))
        return False
    fresh = list(would.entries[len(file.entries):]) if would is not file else []
    patch = would.latest.profile if would is not file else {}
    st.markdown(f"#### Accepted and new ({len(fresh)})")
    ui.entries(file, fresh)
    if patch:
        ui.table([{"Profile field": ui.esc(k), "Value": ui.esc(v)} for k, v in patch.items()])
    if duplicates:
        st.markdown(f"#### Already in the file ({len(duplicates)})")
        ui.table([{"What": ui.esc(r.what), "Note": ui.esc(r.reason)} for r in duplicates])
    st.markdown(f"#### Refused ({len(result.rejected)})")
    ui.refused(result.rejected)
    for note in result.notes:
        st.caption(ui.esc(note))
    if would is file and (result.entries or result.profile):
        st.info("Nothing new: everything in it is already in the file, so there is nothing to "
                "save.")
    return would is not file


def _done() -> None:
    """Forget the import just saved, so its preview does not come back."""
    for key in ("import-example", "typed"):
        st.session_state.pop(key, None)
    st.session_state["upload-n"] = st.session_state.get("upload-n", 0) + 1


def _save(file, store, result, event: str, key: str, new: bool) -> None:
    """A Save button, enabled when there is something new: the result as one new version."""
    if not st.button("Save to the file", key=key, type="primary", disabled=not new):
        return
    saved, duplicates = intake.ingest(file, result, event.strip() or "Imported",
                                      author=ui.AUTHOR, store=store)
    if saved is file:
        ui.flash("Nothing saved: everything in it is already in the file.")
    else:
        store.save(saved)
        same = f" {len(duplicates)} already in the file were left out." if duplicates else ""
        ui.flash(f"Saved as version {saved.latest.n}.{same}")
    _done()
    st.rerun()


def _save_new_file(store, new) -> None:
    """A whole patient file, always saved under the store's next free id: the id it brought
    could be a record number, so it is neither kept nor shown (docs/privacy.md)."""
    st.markdown(f"#### A whole patient file {ui.synthetic_chip(new)}")
    st.markdown(f"**{ui.esc(new.title)}** · {ui.esc(new.cancer)} cancer · "
                f"{len(new.active)} entries, {len(new.versions)} versions")
    st.caption(f"It is saved as a new patient under the next free id here, "
               f"{ui.code(store.next_id())}; the id inside the file is not kept.")
    if not st.button("Save as a new patient", key="save-import", type="primary"):
        return
    target = dataclasses.replace(new, id=store.next_id())
    try:
        store.save(target)
    except (ValueError, OSError) as err:
        st.error(ui.esc(f"The file could not be saved: {err}"))
        return
    ui.flash(f"Saved as a new patient, {target.id}.")
    _done()
    ui.go(patient=target.id, view="file")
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
        st.warning(f"No route recognises {ui.esc(name)}. Choose one to see why it is refused.")
    choices = found or routes
    route = st.radio(f"Read {ui.esc(name)} as", choices, horizontal=True, key=f"route-{name}",
                     index=choices.index(preferred) if preferred in choices else 0,
                     format_func=lambda k: ui.esc(adapters[k].title))
    adapter = adapters[route]
    options = _options(route, file)
    result = adapter.read(data, filename=name, file=file, **options)
    if result.new_file is not None:
        _save_new_file(store, result.new_file)
        return
    new = _preview(file, result)
    event = st.text_input("What arrived (becomes the version's event)", key=f"event-{name}",
                          value=f"{adapter.title}: {name}")
    _save(file, store, result, event, "save-import", new)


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
    new = _preview(file, result)
    event = st.text_input("What arrived (becomes the version's event)", key=f"typed-event-{which}",
                          value=f"Typed: {which}")
    _save(file, store, result, event, "save-typed", new)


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
    ui.flash(f"{target} withdrawn in version {new.latest.n}.")
    for key in ("withdraw-entry", "withdraw-reason"):
        st.session_state.pop(key, None)
    st.rerun()


STUDY_ROWS = 200  # patients listed in a study's preview; the rest are counted


STUDY_KINDS = {"public data": "public", "synthetic (made up)": "synthetic"}


def _study_preview(study, kind: str, known: dict) -> None:
    """Patients found, entries per kind, the patients that are files already, what was refused
    and the study's notes."""
    chip = ui.chip("Synthetic", "orange") if kind == "synthetic" else ui.chip(kind)
    st.markdown(f"**{ui.esc(study.name or study.study_id or 'A study without meta_study.txt')}**"
                f" · {ui.esc(study.cancer or 'cancer not stated')} {chip}")
    if known:
        shown = ", ".join(list(known.values())[:STUDY_ROWS])
        st.info(ui.esc(f"{len(known)} of these patients are already files ({shown}): they are "
                       "left out."))
    elif study.patients and not study.study_id:
        st.warning(ui.esc(f"{cbioportal.NO_STUDY_ID[0].upper()}{cbioportal.NO_STUDY_ID[1:]}."))
    rows = []
    for pid, p in list(study.patients.items())[:STUDY_ROWS]:
        kinds = Counter(e.kind for r in p.results.values() for e in r.entries)
        rows.append({"Study patient id": ui.esc(pid),
                     "Entries": ui.esc(", ".join(f"{k} {n}" for k, n in kinds.items()) or "none"),
                     "Refused": ui.esc(len(p.rejected))})
    st.markdown(f"#### Patients found ({len(study.patients)})")
    ui.table(rows, empty="No patient found.")
    if len(study.patients) > STUDY_ROWS:
        st.caption(f"and {len(study.patients) - STUDY_ROWS} more")
    refused = study.rejected + [Rejected(f"{pid}: {r.what}", r.reason)
                                for pid, p in study.patients.items() for r in p.rejected]
    st.markdown(f"#### Refused ({len(refused)})")
    ui.refused(refused[:STUDY_ROWS])
    for note in study.notes:
        st.caption(ui.esc(note))


def _study(store) -> None:
    """A cBioPortal study: every file at once, its license stated, then one new file per
    patient. Nothing is saved before the person has seen the preview."""
    st.markdown("#### A cBioPortal study")
    st.caption("Choose all of a study's files together: meta_study.txt, the clinical, timeline "
               "and mutation files and their meta files. Each patient becomes a new file, its "
               "dates counted in days from diagnosis.")
    n = st.session_state.get("study-n", 0)
    ups = st.file_uploader("Choose the study's files", accept_multiple_files=True,
                           key=f"study-upload-{n}")
    if st.button("Try the synthetic example study", key="study-try"):
        st.session_state["study-example"] = True
    terms = st.text_input("The study's license or terms (required)", key="study-license",
                          help="Each public study carries its own terms, and some forbid "
                               "redistribution: copy them from the study's page.")
    cancer = st.text_input("Cancer (empty: the study's type_of_cancer)", key="study-cancer")
    example = not ups and st.session_state.get("study-example", False)
    if ups:
        files = {u.name: u.getvalue() for u in ups}
        kind = STUDY_KINDS[st.radio("This study is", list(STUDY_KINDS), key="study-kind",
                                    horizontal=True)]
    elif example:
        files, kind = dict(cbioportal.EXAMPLE), "synthetic"
        st.caption("The example is written by hand: it is saved as synthetic files.")
    else:
        st.caption("Choose the files to see what would be saved.")
        return
    study = cbioportal.read_study(files, license=terms, cancer=cancer.strip() or None)
    known = cbioportal.already(study, store) if study.patients else {}
    if study.patients or not study.unusable.startswith("no license"):
        _study_preview(study, kind, known)
    if study.unusable:
        st.error(ui.esc(f"Nothing can be saved: {study.unusable}."))
        return
    fresh = len(study.patients) - len(known)
    if not fresh:
        st.info("Every patient of this study is a file already: there is nothing to save.")
        return
    label = f"Save {count(fresh, 'patient', 'patients')} as new files"
    if not st.button(label, key="study-save", type="primary"):
        return
    ids = cbioportal.save(study, store, author=ui.AUTHOR, kind=kind)
    said = " ".join(f"{line[0].upper()}{line[1:]}." for line in study.saved)
    if any(line.startswith("saved ") for line in study.saved):  # stopped part-way
        st.error(ui.esc(said))
        return
    if not ids:
        st.error(ui.esc(f"Nothing was saved: {study.unusable or said}."))
        return
    ui.flash((f"Saved {count(len(ids), 'new patient file', 'new patient files')}, "
              f"{ids[0]} to {ids[-1]}." if len(ids) > 1 else
              f"Saved a new patient file, {ids[0]}.") + (f" {said}" if said else ""))
    st.session_state.pop("study-example", None)
    st.session_state["study-n"] = n + 1
    ui.go()
    st.rerun()


def render(file, store) -> None:
    if file is None:  # from the patient list: a study makes new files, so no file is open
        st.header("Import")
        st.info(NOTICE)
        _study(store)
        return
    ui.header(file, "Import")
    st.info(NOTICE)
    if file.kind == "synthetic":
        st.caption("This file is synthetic: only synthetic data belongs in it.")
    files, typed, withdraw = st.tabs(["From a file", "Typed entry", "Withdraw an entry"])
    with files:
        _from_a_file(file, store)
    with typed:
        _typed(file, store)
    with withdraw:
        _withdraw(file, store)
