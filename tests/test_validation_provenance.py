"""Provenance git des validations (correction de M5.1, revue de Firas sur la PR #27, point 4).

Le premier chemin de `working_tree_modified` perdait son premier caractère : `strip()` de
toute la sortie de `git status --porcelain` retirait la colonne d'état vide de la première
ligne. Le module est chargé par son chemin (aucune dépendance tierce, testable sans réseau).
"""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _provenance() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "validation_provenance", ROOT / "validation" / "provenance.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_first_path_keeps_its_first_character() -> None:
    porcelain = " M src/pepforge/build/__init__.py\n?? tests/test_x.py\nM  docs/a.md"
    assert _provenance().modified_paths(porcelain) == [
        "docs/a.md",
        "src/pepforge/build/__init__.py",
        "tests/test_x.py",
    ]


def test_a_rename_gives_the_new_path() -> None:
    assert _provenance().modified_paths("R  old.py -> new.py") == ["new.py"]


def test_git_output_keeps_the_leading_status_column(tmp_path: Path) -> None:
    if subprocess.run(["git", "--version"], capture_output=True, check=False).returncode:
        pytest.skip("git absent")  # pragma: no cover
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / "a.txt").write_text("1\n", encoding="utf-8")
    env = ["-c", "user.name=t", "-c", "user.email=t@example.invalid"]
    subprocess.run(["git", "-C", str(tmp_path), "add", "a.txt"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), *env, "commit", "-q", "-m", "init"], check=True)
    (tmp_path / "a.txt").write_text("2\n", encoding="utf-8")
    provenance = _provenance()
    output = provenance.git_output(tmp_path, "status", "--porcelain")
    assert output == " M a.txt"
    assert provenance.modified_paths(output) == ["a.txt"]


def test_module04_uses_the_shared_helper() -> None:
    text = (ROOT / "validation" / "module04_checks.py").read_text(encoding="utf-8")
    assert "modified_paths(" in text
    assert "line[3:]" not in text
    assert ".stdout.strip()" not in text
