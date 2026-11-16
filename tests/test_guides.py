"""The worked examples in the two "adding" guides are run here, so the guides cannot go stale."""
import re
import sys
import types
from pathlib import Path

import pytest

from tumorkit import intake, workbench

DOCS = Path(__file__).resolve().parent.parent / "docs"


def blocks(name):
    """The python code blocks of a guide, in order: the module, then its tests."""
    text = (DOCS / name).read_text(encoding="utf-8")
    return re.findall(r"```python\n(.*?)```", text, re.S)


def load(code, name, package, monkeypatch):
    module = types.ModuleType(name)
    monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setattr(package, name.rsplit(".", 1)[1], module, raising=False)
    exec(compile(code, name, "exec"), module.__dict__)  # noqa: S102  the guide's own example
    return module


def run_tests(code, tmp_path):
    space = {}
    exec(compile(code, "guide tests", "exec"), space)  # noqa: S102
    tests = [fn for key, fn in space.items() if key.startswith("test_")]
    assert tests
    for fn in tests:
        fn(tmp_path) if fn.__code__.co_argcount else fn()


def test_the_route_guide_works(monkeypatch, tmp_path):
    monkeypatch.setattr(intake, "ADAPTERS", dict(intake.ADAPTERS))  # keep the registry clean
    module_code, test_code = blocks("adding-a-route.md")[:2]
    load(module_code, "tumorkit.intake.vitals_csv", intake, monkeypatch)
    assert intake.ADAPTERS["vitals_csv"].example
    run_tests(test_code, tmp_path)


def test_the_view_in_the_workbench_guide_uses_helpers_that_exist():
    pytest.importorskip("streamlit")
    from app import ui
    view = blocks("adding-a-workbench.md")[2]
    compile(view, "guide view", "exec")
    used = set(re.findall(r"\bui\.([a-z_]+)\(", view))
    assert used and all(hasattr(ui, name) for name in used), used


def test_the_workbench_guide_works(monkeypatch, tmp_path):
    monkeypatch.setattr(workbench, "REGISTRY", dict(workbench.REGISTRY))
    module_code, test_code = blocks("adding-a-workbench.md")[:2]
    load(module_code, "tumorkit.workbench.vitals", workbench, monkeypatch)
    assert workbench.for_kind("record").key == "vitals"
    run_tests(test_code, tmp_path)
