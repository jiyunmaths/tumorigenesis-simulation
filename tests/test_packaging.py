"""What an installed wheel needs: the GUI assets and the command entry points."""
import fnmatch
import importlib
from pathlib import Path

import pytest

tomllib = pytest.importorskip("tomllib")
ROOT = Path(__file__).resolve().parents[1]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text())


def test_every_gui_asset_is_package_data():
    patterns = PROJECT["tool"]["setuptools"]["package-data"]["tumorsim.gui"]
    static = ROOT / "tumorsim" / "gui"
    for f in (static / "static").iterdir():
        rel = f.relative_to(static).as_posix()
        assert any(fnmatch.fnmatch(rel, p) for p in patterns), f"{rel} would not be installed"


def test_gui_package_and_assets_are_found():
    include = PROJECT["tool"]["setuptools"]["packages"]["find"]["include"]
    assert any(fnmatch.fnmatch("tumorsim.gui", p) for p in include)
    assert any(fnmatch.fnmatch("tumorsim.cli", p) for p in include)


def test_entry_points_resolve():
    scripts = PROJECT["project"]["scripts"]
    assert {"tumorsim-gui", "tumorsim-evolution", "tumorsim-homeostasis"} <= set(scripts)
    for target in scripts.values():
        module, func = target.split(":")
        assert module.startswith("tumorsim.")                # inside the installed package
        assert callable(getattr(importlib.import_module(module), func))
