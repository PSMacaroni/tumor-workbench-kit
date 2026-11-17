"""The app: a thin shell over tumorkit. The address says what is open:
``?patient=<id>&view=<file|a workbench|note|timeline|import|cohort|review|outcomes>``,
``?view=methods``, ``?view=cohort``, ``?view=review`` and ``?view=outcomes`` for the pages across
every file, ``?view=import`` to import a whole study, nothing for the patient list. A workbench's
view is the ``page`` its Workbench names ("app.views.labs:render"), so a new workbench needs no
change here.

    streamlit run app/streamlit_app.py     (patient files in $TUMORKIT_HOME, else ./workspace)
"""

import contextlib
import importlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:  # runs from a checkout without installing the package
    sys.path.insert(0, str(ROOT))

import streamlit as st  # noqa: E402

from app import ui  # noqa: E402
from app.views import (  # noqa: E402
    cohort,
    imports,
    methods,
    note,
    outcomes,
    patients,
    review,
    timeline,
)
from app.views import file as file_view  # noqa: E402
from tumorkit import workbench  # noqa: E402

st.set_page_config(page_title="Tumor workbench", layout="wide")
ui.theme()
store = ui.store()
view = st.query_params.get("view", "")
patient = st.query_params.get("patient", "")
# open with or without a patient; with none, import shows the form for a whole study
ACROSS = {"cohort": cohort.render, "review": review.render, "outcomes": outcomes.render,
          "import": imports.render}
SCREENS = {"file": file_view.render, "timeline": timeline.render, "import": imports.render,
           "note": note.render, **ACROSS}


def _page(key: str):
    """The render function a workbench's ``page`` names."""
    module, _, name = workbench.load_all()[key].page.partition(":")
    return getattr(importlib.import_module(module), name)


def _open(file_id: str):
    """The file, or None after saying why it cannot be opened."""
    try:
        return store.load(file_id)
    except KeyError:
        st.error(f"There is no patient file called {ui.esc(file_id)}.")
    except ValueError as err:
        st.error(ui.esc(f"The file {file_id} cannot be read: {err}"))
    return None


if view == "methods":
    opened = _open(patient) if patient else None
    ui.sidebar(opened, view)
    ui.flash()
    methods.render(opened, store)
elif not patient and view in ACROSS:
    ui.sidebar(None, view)
    ui.flash()
    try:
        ACROSS[view](None, store)
    except Exception as err:  # noqa: BLE001  a page that cannot read something in this store
        st.error(ui.esc(f"This page cannot be shown: {type(err).__name__}: {err}"))
elif not patient:
    ui.sidebar(None, view)
    ui.flash()
    if view:
        st.error(f"There is no view called {ui.esc(view)} without a patient file.")
    patients.render(None, store)
else:
    opened = _open(patient)
    ui.sidebar(opened, view or "file")
    ui.flash()
    if opened is not None:
        with contextlib.suppress(OSError):  # the list's bookkeeping never stops a file opening
            patients.note_opened(opened, store)  # the worklist's "changed since you opened it"
        render = SCREENS.get(view or "file")
        if render is None and view in workbench.load_all():
            render = _page(view)
        if render is None:
            st.error(f"There is no view called {ui.esc(view)}. The views are "
                     + ", ".join(ui.views()) + ".")
        else:
            try:
                render(opened, store)
            except Exception as err:  # noqa: BLE001  a page that cannot read this file's data
                st.error(ui.esc(f"This page cannot show the file {opened.id}: "
                                f"{type(err).__name__}: {err}"))
