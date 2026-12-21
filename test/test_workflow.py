"""Checks that analyses.yml defines the project's workflow.

Run with `pixi run test`. Defining the workflow reads every module listed in
analyses.yml, checks its settings against the module's schema, and makes the
targets; nothing runs.
"""

import hashlib
import importlib.util
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def helpers():
    path = ROOT / "_gwfmodule.py"
    name = "_gwfmodule_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sys.modules[name] = module
    return sys.modules[name]


def config():
    return yaml.safe_load((ROOT / "analyses.yml").read_text()) or {}


@pytest.mark.parametrize("key", sorted(config().get("modules") or {}))
def test_module_is_checked_out(key):
    path = ROOT / config()["modules"][key]["path"]
    assert path.is_dir() and any(path.glob("*_workflow.py")), (
        f"{path.relative_to(ROOT)} has no module: run `git submodule update --init`")


def test_workflow_is_defined(monkeypatch):
    # Submodules with uncommitted changes would make the definition refuse.
    monkeypatch.setenv("GWF_ALLOW_DIRTY", "1")
    gwf, targets = helpers().workflow_from_yaml(ROOT / "analyses.yml", root=ROOT)
    assert set(targets) == set(config().get("modules") or {})
    names = [t.name for t in gwf.targets.values()]
    assert len(names) == len(set(names))
