# Adding a test type

A workbench is the kit's unit of depth: one kind of data, analyzed as far as a project wants to
take it. Adding one takes a logic module, one line in a list, a page, and tests. The example
reads body weight (the entries made by the route in `docs/adding-a-route.md`) and raises an alert
on weight loss. `tests/test_guides.py` runs the first two code blocks on this page.

## 1. Write the logic

`tumorkit/workbench/vitals.py`. Plain functions of a patient file; no app code.

```python
"""Vitals: body weight over time."""
from __future__ import annotations

from tumorkit.model import IMPLEMENTED, OBSERVED, PLACEHOLDER, Alert, Finding, Source
from tumorkit.workbench import Workbench, register

LOSS = 5.0  # percent
LOSS_SOURCE = Source(PLACEHOLDER, "5 percent between two weights: a placeholder, not a validated "
                                  "cutoff")


def weights(file) -> list:
    """The dated weight entries, oldest first."""
    rows = [e for e in file.active if e.kind == "record" and e.name == "weight" and e.date]
    return sorted(rows, key=lambda e: e.date)


def summary(file) -> dict:
    rows = weights(file)
    headline = f"{rows[-1].result} on {rows[-1].date}" if rows else "No weight recorded"
    return {"headline": headline, "lines": [f"{len(rows)} measurements"], "count": len(rows)}


def findings(file) -> list[Finding]:
    rows = weights(file)
    if not rows:
        return []
    last = rows[-1]
    return [Finding(key="vitals:weight:latest", text=f"Weight {last.result} on {last.date}",
                    evidence=OBSERVED, workbench="vitals", entry_ids=(last.id,),
                    detail={"value": last.details["value"], "unit": "kg"})]


def alerts(file) -> list[Alert]:
    rows = weights(file)
    if len(rows) < 2:
        return []
    before, after = rows[-2].details["value"], rows[-1].details["value"]
    drop = 100 * (before - after) / before
    if drop < LOSS:
        return []
    return [Alert(what=f"Weight fell {drop:.0f} percent, from {before:g} to {after:g} kg",
                  evidence=OBSERVED, rule=f"a fall of at least {LOSS:g} percent between two weights",
                  threshold=LOSS_SOURCE, date=rows[-1].date, trust="weak",
                  why_trust="the cutoff is a placeholder", consequence=1,
                  opens=("vitals", rows[-1].id), key="vitals:weight:fall")]


def methods() -> list[dict]:
    return [{"rule": f"weight fall of at least {LOSS:g} percent", "source": LOSS_SOURCE,
             "status": IMPLEMENTED, "applies_to": "any cancer"}]


WORKBENCH = register(Workbench(
    key="vitals", title="Vitals", kinds=("record",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.vitals:render"))
```

What the contract asks of every workbench:

- Read `file.active`, never `file.entries`, so a withdrawn entry stops counting.
- `summary` returns a headline, a few lines and a count. It feeds the overview card.
- Every `Finding` has a `key` that stays the same from one version to the next
  (`vitals:weight:latest`) and is unique within a file's findings. The comparison of two versions
  matches findings by it. Give an `Alert` a `key` the same way, so the comparison can tell an
  alert that is still raised from one that was cleared and raised again. Put a number
  in `detail["value"]`, and its `detail["uncertainty"]` if there is one, and the comparison will
  say whether a change is inside or beyond it.
- Every `Finding` and `Alert` says whether it is `OBSERVED`, `INFERENCE` or `HYPOTHESIS`. The
  types refuse anything else. A model's output is an inference, never an observation.
- Every threshold is a `Source`. The 5 percent above is made up, so it is a `PLACEHOLDER`, the
  alert's trust is weak, and the Methods page will show it as a placeholder. A threshold from a
  guideline or a paper names it in `cite`. An alert that rests on an observed fact with no
  threshold has `threshold=None`.
- A rule that comes from a source about one cancer checks `file.cancer` before it applies.
- Text is plain words about what was observed. It never recommends a treatment.

## 2. Test it

```python
from tumorkit.model import Entry, add_version, new_file
from tumorkit.workbench import vitals


def file_with(*values):
    file = new_file("P-0001", "Example", "breast")
    entries = [Entry(kind="record", name="weight", date=f"2026-0{m}-05", result=f"{v:g} kg",
                     details={"value": v, "unit": "kg"}) for m, v in enumerate(values, start=1)]
    return add_version(file, entries, "weights")


def test_a_fall_of_five_percent_raises_an_alert_labeled_placeholder():
    assert vitals.alerts(file_with(72, 70)) == []
    alert = vitals.alerts(file_with(72, 66))[0]
    assert alert.threshold.kind == "placeholder" and alert.trust == "weak"


def test_the_card_and_the_finding():
    file = file_with(72, 66)
    assert vitals.summary(file)["count"] == 2
    assert vitals.findings(file)[0].key == "vitals:weight:latest"
```

## 3. Add its name to `WORKBENCHES`

In `tumorkit/workbench/__init__.py`, add `"vitals"` to `WORKBENCHES`. The overview card, the
attention queue, the comparison of versions and the Methods page pick it up from the registry.

## 4. Write its page

`app/views/vitals.py`. A view is one function, `render(file, store)`. `ui.top` draws the title,
what the page is for and the alerts to look at first. `ui.bottom` draws the findings with their
labels and the rules with their sources. The view adds only what is its own in between.

```python
"""Vitals: body weight over time."""
import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import vitals


def render(file, store) -> None:
    wb = ui.top(file, "vitals", "Body weight over time, and a fall between two weights.")
    rows = vitals.weights(file)
    if not rows:
        st.info("No weight in this file. Import a vitals CSV on Import.")
        ui.bottom(file, wb)
        return
    ui.table([{"Date": ui.code(show_date(file, e.date)), "Weight": ui.esc(e.result)}
              for e in rows])
    ui.bottom(file, wb)
```

The shell finds the view through the workbench's `page` string, so the sidebar, the file page's
card and its "Open" button need no change. Two rules for a view: text that came from a file or
was typed by a person goes through `ui.esc` before it is shown, and every finding on the page
keeps its evidence label (`ui.bottom` does this for the workbench's own findings).

## 5. Aim for depth

The four workbenches in the kit are starters. What makes a project worth showing is one
workbench taken far: its own pipeline, its own checks, honest limits. Two rules from the project
this kit came out of: a combined result must not hide a weak part, and every part must still
work when a kind of data is missing from a patient's file.
