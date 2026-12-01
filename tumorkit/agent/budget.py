"""A hard spending cap for language-model calls.

Before a call, ``reserve`` holds its worst-case cost and refuses it with ``OverBudget`` if what
was spent, plus what is held, plus this would pass the cap. After the call, ``settle`` swaps the
hold for the real cost. So the cap is checked before a call, never after.

The ledger is a SQLite database (standard library): one row per reservation, its ``actual``
filled in when settled. ``reserve`` reads the total and inserts its row inside one
``BEGIN IMMEDIATE`` transaction, which takes the database's write lock, so two processes or two
``Budget`` objects on one path cannot pass the cap together, on Linux and on Windows. Keep the
ledger on a local disk: SQLite's locks are not reliable on network shares.

A ledger that cannot be read refuses to spend; it is never reset to zero. The database is made
only when the file does not exist, so an emptied (zero-byte) or foreign file refuses too. A
ledger held by another process past the 30-second wait is reported busy. Deleting the file does
reset it, as with any file.
"""

from __future__ import annotations

import math
import sqlite3
from collections.abc import Iterator
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from pathlib import Path

_TABLE = ("CREATE TABLE IF NOT EXISTS ledger (id INTEGER PRIMARY KEY, "
          "reserved REAL NOT NULL CHECK (reserved >= 0), actual REAL CHECK (actual >= 0), "
          "at TEXT NOT NULL)")


class OverBudget(RuntimeError):
    """A call refused: it could pass the cap, or the ledger cannot be read."""


def _amount(x, what: str) -> float:
    """A finite, non-negative number of dollars, or ValueError."""
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0:
        raise ValueError(f"{what}: a finite amount of 0 or more dollars is needed")
    return float(x)


class Budget:
    def __init__(self, path, cap_usd: float):
        self.path = Path(path)
        self.cap = _amount(cap_usd, "cap_usd")
        if not self.path.exists():  # create the ledger now, so later opens never create one
            with self._ledger():
                pass

    @contextmanager
    def _ledger(self) -> Iterator[sqlite3.Connection]:
        """One transaction holding the write lock; a ledger that cannot be read is OverBudget.
        An existing file is opened without creating anything, so an emptied or foreign file
        (no ledger table) refuses to spend instead of starting again at zero."""
        try:
            new = not self.path.exists()
            if new:
                self.path.parent.mkdir(parents=True, exist_ok=True)
            uri = self.path.resolve().as_uri() + ("?mode=rwc" if new else "?mode=rw")
            with closing(sqlite3.connect(uri, uri=True, timeout=30,
                                         isolation_level=None)) as db:
                db.execute("BEGIN IMMEDIATE")
                try:
                    if new:
                        db.execute(_TABLE)
                    yield db
                except BaseException:
                    db.execute("ROLLBACK")
                    raise
                db.execute("COMMIT")
        except (sqlite3.Error, OSError) as err:
            busy = isinstance(err, sqlite3.OperationalError) and (
                "locked" in str(err) or "busy" in str(err))
            what = "is busy (another process holds it)" if busy else f"cannot be read ({err})"
            raise OverBudget(f"the ledger {self.path.name} {what}; refusing to spend") from None

    def _totals(self, db) -> tuple[float, float]:
        spent, held = db.execute(
            "SELECT COALESCE(SUM(actual), 0), "
            "COALESCE(SUM(CASE WHEN actual IS NULL THEN reserved ELSE 0 END), 0) "
            "FROM ledger").fetchone()
        for x in (spent, held):
            if not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0:
                raise OverBudget(f"the ledger {self.path.name} holds a total that is not a "
                                 "finite amount; refusing to spend")
        return float(spent), float(held)

    def reserve(self, worst_case_usd: float) -> int:
        """Hold ``worst_case_usd`` for one call and return the token that settles it."""
        amount = _amount(worst_case_usd, "worst_case_usd")
        with self._ledger() as db:
            spent, held = self._totals(db)
            if spent + held + amount > self.cap:
                raise OverBudget(f"spending cap: ${spent:.4f} spent and ${held:.4f} held of "
                                 f"${self.cap:.2f}; this call could cost up to ${amount:.4f}")
            now = datetime.now(timezone.utc).isoformat(timespec="seconds")
            return db.execute("INSERT INTO ledger (reserved, at) VALUES (?, ?)",
                              (amount, now)).lastrowid

    def settle(self, token: int, actual_usd: float) -> None:
        """Swap a hold for what the call cost (0 for a call that was not billed)."""
        amount = _amount(actual_usd, "actual_usd")
        if isinstance(token, bool) or not isinstance(token, int):
            raise ValueError("token: the number reserve returned is needed")
        with self._ledger() as db:
            done = db.execute("UPDATE ledger SET actual = ? WHERE id = ? AND actual IS NULL",
                              (amount, token)).rowcount
        if not done:
            raise ValueError("token: no open reservation with this number")

    def spent(self) -> float:
        with self._ledger() as db:
            return self._totals(db)[0]

    def remaining(self) -> float:
        """The cap less what was spent and what is held."""
        with self._ledger() as db:
            spent, held = self._totals(db)
        return max(0.0, self.cap - spent - held)
