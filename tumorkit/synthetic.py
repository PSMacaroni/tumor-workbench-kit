"""The synthetic patients, built by playing the stories in ``tumorkit/examples`` (every folder
with a ``story.json``) through the intake routes: one version per step, in the order things
happened. A step that a route refuses stops the build, so this is also an end-to-end check of the
routes.

    python -m tumorkit.synthetic <folder>          writes the patients not yet in a store
                                                   (default: workspace) and keeps the others
    python -m tumorkit.synthetic <folder> --force  writes them all again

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


def stories() -> list[Path]:
    """Every folder under ``EXAMPLES`` that holds a ``story.json``, in name order."""
    return sorted(p.parent for p in EXAMPLES.glob("*/story.json"))


def build() -> list[PatientFile]:
    return [play(folder) for folder in stories()]


def write(store: Store, overwrite: bool = False) -> list[str]:
    """Save the patients into ``store`` and return the ids written. A patient already in the
    store is kept as it is (with what was imported or withdrawn in it) unless ``overwrite``."""
    there = set(store.ids())
    written = []
    for file in build():
        if overwrite or file.id not in there:
            store.save(file)
            written.append(file.id)
    return written


def main(argv: list[str]) -> None:
    args = [a for a in argv[1:] if a != "--force"]
    root = args[0] if args else "workspace"
    store = Store(root)
    written = write(store, overwrite="--force" in argv[1:])
    for file in build():
        if file.id in written:
            print(f"wrote {file.id} (synthetic) to {root}")
        else:
            print(f"kept {file.id}: already in {root} (--force writes it again)")


if __name__ == "__main__":
    main(sys.argv)
