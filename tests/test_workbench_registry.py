from tumorkit import workbench
from tumorkit.model import IMPLEMENTED
from tumorkit.workbench import Workbench


def test_register_and_for_kind(monkeypatch):
    monkeypatch.setattr(workbench, "REGISTRY", {})
    wb = workbench.register(Workbench(
        key="fake", title="Fake", kinds=("lab", "event"), status=IMPLEMENTED,
        summary=lambda f: {"headline": "", "lines": [], "count": 0},
        findings=lambda f: [], alerts=lambda f: []))
    assert workbench.for_kind("event") is wb and workbench.for_kind("imaging") is None
    assert wb.methods() == [] and wb.page == ""
