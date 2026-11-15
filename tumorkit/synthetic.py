"""The two synthetic patients, built by playing the stories in ``tumorkit/examples`` through the
intake routes: one version per step, in the order things happened. A step that a route refuses
stops the build, so this is also an end-to-end check of the routes.

    python -m tumorkit.synthetic <folder>     writes both files into a store (default: workspace)

Both patients are written by hand and are not real people. Their files say so: ``kind`` is
"synthetic" and the title starts with "Synthetic patient".
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

from tumorkit import intake
from tumorkit.model import PatientFile, add_version, new_file
from tumorkit.store import Store

EXAMPLES = Path(__file__).resolve().parent / "examples"
STORIES = ("breast", "colorectal")
AUTHOR = "synthetic story"


def _correct(file: PatientFile, step: dict) -> PatientFile:
    """Withdraw one active entry and add it back with some fields changed, as one version."""
    wanted = step["correct"]
    old = next(e for e in file.active
               if e.kind == wanted["kind"] and e.name == wanted["name"])
    return add_version(file, [replace(old, id="", **wanted["set"])], step["event"], AUTHOR,
                       withdraw=[old.id], now=step["created"])


def play(folder: Path) -> PatientFile:
    """The patient file a story folder describes (see ``story.json`` in it)."""
    story = json.loads((folder / "story.json").read_text(encoding="utf-8"))
    adapters = intake.load_all()
    file = new_file(story["id"], story["title"], story["cancer"], kind="synthetic",
                    profile=story.get("profile"), author=AUTHOR, now=story["started"])
    for step in story["steps"]:
        if "correct" in step:
            file = _correct(file, step)
            continue
        what = step.get("file", step["route"])
        if step["route"] == "form":
            result = adapters["form"].read(step["values"], form=step["form"], file=file)
        else:
            result = adapters[step["route"]].read(
                (folder / step["file"]).read_bytes(), filename=step["file"], file=file,
                **step.get("options", {}))
        refused = list(result.rejected)
        result.profile.update(step.get("profile", {}))
        file, duplicates = intake.ingest(file, result, step["event"], AUTHOR, now=step["created"])
        refused += duplicates
        if refused:
            raise ValueError(f"{story['id']}, {what}: " + "; ".join(
                f"{r.what}: {r.reason}" for r in refused))
    return file


def build() -> list[PatientFile]:
    return [play(EXAMPLES / name) for name in STORIES]


def write(store: Store) -> list[str]:
    """Save both patients into ``store`` and return their ids."""
    files = build()
    for file in files:
        store.save(file)
    return [file.id for file in files]


def main(argv: list[str]) -> None:
    root = argv[1] if len(argv) > 1 else "workspace"
    for file_id in write(Store(root)):
        print(f"wrote {file_id} (synthetic) to {root}")


if __name__ == "__main__":
    main(sys.argv)
