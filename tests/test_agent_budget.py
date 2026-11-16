"""The spending cap: checked with the worst case before a call, held across processes, and a
ledger that cannot be read refuses to spend."""

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from tumorkit.agent.budget import Budget, OverBudget

ROOT = Path(__file__).resolve().parents[1]


def test_the_cap_holds_under_two_reservations(tmp_path):
    b = Budget(tmp_path / "ledger.sqlite", 1.0)
    b.reserve(0.6)
    with pytest.raises(OverBudget):
        b.reserve(0.5)
    assert b.remaining() == pytest.approx(0.4)
    assert b.spent() == 0


def test_settle_lowers_the_hold(tmp_path):
    b = Budget(tmp_path / "ledger.sqlite", 1.0)
    token = b.reserve(0.6)
    b.settle(token, 0.1)
    assert b.spent() == pytest.approx(0.1)
    assert b.remaining() == pytest.approx(0.9)
    b.reserve(0.5)  # fits now
    with pytest.raises(ValueError):
        b.settle(token, 0.1)  # settled already


def test_two_budgets_on_one_path_share_the_cap(tmp_path):
    a, b = Budget(tmp_path / "l.sqlite", 1.0), Budget(tmp_path / "l.sqlite", 1.0)
    a.reserve(0.7)
    with pytest.raises(OverBudget):
        b.reserve(0.4)
    assert b.remaining() == pytest.approx(0.3)


def test_two_processes_cannot_pass_the_cap_together(tmp_path):
    path = tmp_path / "ledger.sqlite"
    code = ("import sys, time\nfrom tumorkit.agent.budget import Budget, OverBudget\n"
            "b = Budget(sys.argv[1], 1.0)\ntime.sleep(max(0, float(sys.argv[2]) - time.time()))\n"
            "n = 0\nfor _ in range(30):\n"
            "    try:\n        b.reserve(0.125)\n        n += 1\n"
            "    except OverBudget:\n        pass\nprint(n)\n")
    env = {**os.environ, "PYTHONPATH": str(ROOT), "PYTHONDONTWRITEBYTECODE": "1"}
    start = str(time.time() + 2)  # both start reserving at the same moment
    procs = [subprocess.Popen([sys.executable, "-B", "-c", code, str(path), start], env=env,
                              stdout=subprocess.PIPE, text=True) for _ in range(2)]
    counts = [int(p.communicate(timeout=120)[0]) for p in procs]
    assert sum(counts) == 8  # 8 x 0.125 = the cap exactly; never one more
    assert Budget(path, 1.0).remaining() == pytest.approx(0.0, abs=1e-9)


def test_a_corrupt_ledger_refuses_to_spend(tmp_path):
    path = tmp_path / "ledger.sqlite"
    path.write_bytes(b"this is not a database, and it is long enough to have a header" * 4)
    b = Budget(path, 1.0)
    with pytest.raises(OverBudget, match="cannot be read"):
        b.reserve(0.01)
    with pytest.raises(OverBudget):
        b.remaining()


def test_an_emptied_ledger_does_not_start_again_at_zero(tmp_path):
    path = tmp_path / "ledger.sqlite"
    b = Budget(path, 1.0)
    b.reserve(0.9)
    path.write_bytes(b"")  # truncated to zero bytes
    for again in (b, Budget(path, 1.0)):
        with pytest.raises(OverBudget, match="cannot be read"):
            again.reserve(0.9)
    assert path.stat().st_size == 0  # nothing was created in it


@pytest.mark.parametrize("amount", [-0.1, float("nan"), float("inf"), "0.1", True, None])
def test_bad_amounts_are_refused(tmp_path, amount):
    b = Budget(tmp_path / "ledger.sqlite", 1.0)
    with pytest.raises(ValueError):
        b.reserve(amount)
    token = b.reserve(0.1)
    with pytest.raises(ValueError):
        b.settle(token, amount)
    with pytest.raises(ValueError):
        Budget(tmp_path / "other.sqlite", amount)
