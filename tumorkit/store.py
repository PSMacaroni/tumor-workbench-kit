"""Patient files on disk: one JSON file per patient under a folder, attachments beside them.

ponytail: one writer. A save rewrites the whole file and there is no lock, which is right for one
person on one machine. Two writers need a lock file or SQLite.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
from pathlib import Path

from tumorkit.model import PatientFile, new_file

FILE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")  # what a file id may be
_ID = FILE_ID
_ATTACHMENT = re.compile(
    r"attachments/[A-Za-z0-9][A-Za-z0-9._-]{0,63}/[0-9a-f]{16}(\.[a-z0-9]{1,8})?")
_AUTO = re.compile(r"P-(\d+)")
_LAST = ".last_id"  # the highest P-number this store has given out, so none is given twice


def attachment_path(file_id: str, name: str, data: bytes) -> str:
    """Where ``Store.attach`` keeps ``data``, relative to the store: the content's hash plus the
    extension of ``name``, never ``name`` itself. Pure, so a duplicate can be found before
    anything is written."""
    ext = re.sub(r"[^a-z0-9]", "", Path(name).suffix.lower())[:8]
    digest = hashlib.sha256(data).hexdigest()[:16]
    return f"attachments/{file_id}/{digest}" + (f".{ext}" if ext else "")


class Store:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def _path(self, file_id: str) -> Path:
        # a file id becomes a file name, so it is checked before it touches the disk
        if not isinstance(file_id, str) or not _ID.fullmatch(file_id):
            raise ValueError(
                f"{file_id!r} is not a file id (letters, digits, dot, dash, underscore)")
        return self.root / f"{file_id}.json"

    def ids(self) -> list[str]:
        """Every file in the folder, readable or not (see ``problems``)."""
        return sorted(p.stem for p in self.root.glob("*.json"))

    def load(self, file_id: str) -> PatientFile:
        path = self._path(file_id)
        if not path.exists():
            raise KeyError(file_id)
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            file = PatientFile.from_dict(data)
        except (json.JSONDecodeError, UnicodeDecodeError) as err:
            raise ValueError(f"{path.name} is not valid JSON ({err})") from None
        except RecursionError:
            raise ValueError(f"{path.name} is nested too deeply to read") from None
        if file.id != file_id:
            raise ValueError(f"id: the file says {file.id!r} but is saved as {path.name}")
        return file

    def save(self, file: PatientFile) -> None:
        path = self._path(file.id)
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(json.dumps(file.to_dict(), indent=1, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, path)  # the old file stays whole if the write is interrupted
        self._remember(file.id)

    def new(self, title: str, cancer: str, kind: str = "local", profile: dict | None = None,
            dates: str = "calendar", anchor: str | None = None, author: str = "") -> PatientFile:
        """A saved new file under the next free id, P-0001, P-0002, ..."""
        file = new_file(self.next_id(), title, cancer, kind=kind, dates=dates, anchor=anchor,
                        profile=profile, author=author)
        self.save(file)
        return file

    def next_id(self) -> str:
        """The next id of the form P-0001 (for a new file, and for an imported one, whose own
        id is not kept). An id is never given twice, even after its file is deleted: what is
        kept beside the files by id (review marks, attachments) must not pass to a new patient."""
        return f"P-{self._last() + 1:04d}"

    def _last(self) -> int:
        """The highest P-number given out so far: the counter file, or the files themselves when
        the counter is missing or damaged (a store written before the counter existed)."""
        taken = [int(m.group(1)) for m in map(_AUTO.fullmatch, self.ids()) if m]
        try:
            counted = int((self.root / _LAST).read_text(encoding="ascii").strip())
        except (OSError, ValueError):
            counted = 0
        return max([counted, *taken])

    def _remember(self, file_id: str) -> None:
        m = _AUTO.fullmatch(file_id)
        if m and int(m.group(1)) >= self._last():
            (self.root / _LAST).write_text(m.group(1), encoding="ascii")

    def attach(self, file_id: str, name: str, data: bytes) -> str:
        """Keep ``data`` beside the file and return its path relative to the store
        (``attachment_path``)."""
        self._path(file_id)
        rel = attachment_path(file_id, name, data)
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return rel

    def attachment(self, rel: str) -> bytes:
        if not isinstance(rel, str) or not _ATTACHMENT.fullmatch(rel):
            raise ValueError(f"{rel!r} is not an attachment path")
        return (self.root / rel).read_bytes()

    def delete(self, file_id: str) -> None:
        path = self._path(file_id)
        if path.exists():
            self._remember(file_id)  # also for a store written before the counter existed
        path.unlink(missing_ok=True)
        shutil.rmtree(self.root / "attachments" / file_id, ignore_errors=True)

    def problems(self) -> dict[str, str]:
        """File id to the reason it cannot be read, for every file that cannot."""
        out = {}
        for file_id in self.ids():
            try:
                self.load(file_id)
            except (ValueError, KeyError) as err:
                out[file_id] = str(err)
        return out
