"""Garde `__debug__` des scripts de validation (décision de Firas du 24 décembre 2026, 18 h 07).

Sous `python -O` (ou `PYTHONOPTIMIZE`), aucune instruction `assert` n'est exécutée. Un script
de validation dont un verdict dépend d'une assertion écrirait alors « réussi » sans que la
vérification ait eu lieu. `validation/assertion_guard.require_assertions` refuse ce lancement
par une erreur nommée ; ces tests vérifient qu'elle le fait, et que le périmètre déclaré
couvre tous les scripts concernés, y compris ceux qui gagneraient une assertion plus tard.

`src/pepforge` n'est pas touché : la décision du même jour (14 h 12 UTC) laisse ses 32 `assert`
inchangés.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
VALIDATION = ROOT / "validation"

sys.path.insert(0, str(VALIDATION))
from assertion_guard import AssertionsDisabledError, require_assertions  # noqa: E402

GUARDED: dict[str, str] = {
    "etape_a_junctions.py": "assert isinstance(exc.report, …) avant la table des jonctions",
    "etape_b_selection.py": "deux assert isinstance(exc.report, …) avant `observed` et `outcome`",
    "module03_mutations.py": (
        "assert src.count(old) == 1 : sans lui, un défaut non injecté serait compté détecté"
    ),
    "module03_structures.py": "assert isinstance(exc.report, …) avant le rapport comparé",
    "module04_checks.py": (
        "quatre assert (route, objectif, composant) avant audit(), judge_cap() et level_verdict()"
    ),
    "module05r_rotamers.py": "assert residue is not None avant la comparaison des χ",
    "module06_charmm36m.py": (
        "les 26 assert des fonctions de contrat importées de tests/contracts.py"
    ),
    "module10_prepare.py": "assert isinstance(sections, dict) à la relecture du rapport",
}
"""Scripts dont un verdict dépend d'au moins une assertion, avec la raison de chacun."""

EXCLUDED: dict[str, str] = {
    "module05_pro_figure2a.py": (
        "n'écrit aucun verdict : il mesure l'écart à la figure 2A de Ho et al. 2005, écrit un "
        "texte et une superposition, et rend toujours 0 ; son unique assert est une garde de "
        "type sur `Image.load()`"
    ),
}
"""Scripts porteurs d'une assertion laissés hors du périmètre, avec la raison (Firas : « si un
script écrit un verdict sans dépendre d'aucune assertion, dis-le au lieu de l'inclure »)."""

_SUBPROCESS = (
    "import sys\n"
    "sys.path.insert(0, sys.argv[1])\n"
    "from assertion_guard import AssertionsDisabledError, require_assertions\n"
    "print(f'optimize={sys.flags.optimize}', flush=True)\n"
    "try:\n"
    "    require_assertions('module04_checks.py')\n"
    "except AssertionsDisabledError as error:\n"
    "    print(f'{type(error).__name__}: {error}')\n"
    "else:\n"
    "    print('AUCUN REFUS')\n"
)


def _run(arguments: list[str], environment: dict[str, str]) -> subprocess.CompletedProcess[str]:
    done = subprocess.run(
        [sys.executable, *arguments, "-c", _SUBPROCESS, str(VALIDATION)],
        cwd=ROOT,
        env={
            **os.environ,
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONIOENCODING": "utf-8",
            **environment,
        },
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
        check=False,
    )
    assert done.returncode == 0, done.stdout + done.stderr
    return done


def test_the_guard_lets_a_normal_run_through() -> None:
    """Assertions exécutées : la garde ne fait rien, et la suite tourne dans ce mode."""
    assert __debug__
    assert require_assertions(__file__) is None


def test_the_guard_refuses_a_run_under_dash_o() -> None:
    """`python -O` : erreur nommée, script nommé, et aucun verdict annoncé."""
    done = _run(["-O"], {})
    lines = done.stdout.splitlines()
    assert lines[0] == "optimize=1", done.stdout
    assert lines[1].startswith("AssertionsDisabledError: module04_checks.py : "), done.stdout
    assert "Aucun verdict n'est écrit" in lines[1], done.stdout


def test_the_guard_refuses_a_run_under_pythonoptimize() -> None:
    """`PYTHONOPTIMIZE=1` : même refus, c'est la variable qui se transmet aux sous-processus."""
    done = _run([], {"PYTHONOPTIMIZE": "1"})
    lines = done.stdout.splitlines()
    assert lines[0] == "optimize=1", done.stdout
    assert lines[1].startswith("AssertionsDisabledError: module04_checks.py : "), done.stdout


def test_the_error_is_named_and_not_a_bare_runtime_error() -> None:
    """L'erreur porte un nom lisible, exigé par la décision de Firas."""
    assert AssertionsDisabledError.__name__ == "AssertionsDisabledError"
    assert issubclass(AssertionsDisabledError, RuntimeError)


def _module(path: Path) -> ast.Module:
    return ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def _bare_assert_lines(tree: ast.Module) -> list[int]:
    return sorted(node.lineno for node in ast.walk(tree) if isinstance(node, ast.Assert))


def _imported_modules(tree: ast.Module) -> set[str]:
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            names.add(node.module)
        elif isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
    return names


def _tests_helpers() -> dict[str, Path]:
    """Modules d'aide de `tests/`, importables par un script de validation qui insère ce dossier
    dans `sys.path` (`module06_charmm36m.py`, `module09_protocol.py` et `module10_prepare.py` le
    font). Leurs `assert` ne sont réécrits par pytest que dans un lancement de pytest : dans un
    script de validation, ils disparaissent sous `-O`."""
    tests = ROOT / "tests"
    return {path.stem: path for path in tests.glob("*.py") if not path.name.startswith("test_")}


def _helpers_with_assertions(tree: ast.Module) -> list[str]:
    """Aides de `tests/` importées, directement ou par une autre aide, qui portent un `assert`."""
    helpers = _tests_helpers()
    found: list[str] = []
    seen: set[str] = set()
    queue = sorted(_imported_modules(tree) & set(helpers))
    while queue:
        name = queue.pop()
        if name in seen:
            continue
        seen.add(name)
        helper = _module(helpers[name])
        if _bare_assert_lines(helper):
            found.append(f"tests/{name}.py")
        queue.extend(sorted((_imported_modules(helper) & set(helpers)) - seen))
    return sorted(found)


def _assertion_reasons(path: Path, tree: ast.Module) -> list[str]:
    """Pourquoi un verdict de ce script dépendrait d'une assertion : les siennes, celles d'une aide
    de `tests/` qu'il importe. Les scripts frères de `validation/` ne sont pas suivis : tout frère
    porteur d'une assertion appelle lui-même la garde (test précédent), qui refuse le lancement dès
    son import, et aucun script exclu n'est importé (vérifié ici aussi)."""
    reasons = []
    lines = _bare_assert_lines(tree)
    if lines:
        reasons.append(f"{path.name} : assert aux lignes {lines}")
    reasons.extend(f"{path.name} importe {helper}" for helper in _helpers_with_assertions(tree))
    return reasons


def _guard_call_lines(tree: ast.Module) -> list[int]:
    return [node.lineno for node in tree.body if _is_guard_call(node)]


def _is_guard_call(node: ast.stmt) -> bool:
    if not isinstance(node, ast.Expr) or not isinstance(node.value, ast.Call):
        return False
    function = node.value.func
    return isinstance(function, ast.Name) and function.id == "require_assertions"


def _is_prelude(node: ast.stmt) -> bool:
    """Ce qui peut précéder la garde : la docstring, les imports, les ajouts à `sys.path`."""
    if isinstance(node, ast.Import | ast.ImportFrom):
        return True
    if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
        return isinstance(node.value.value, str)
    if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
        return ast.unparse(node.value.func) in {"sys.path.insert", "sys.path.append"}
    return False


def _statements_before_guard(tree: ast.Module) -> list[ast.stmt]:
    before: list[ast.stmt] = []
    for node in tree.body:
        if _is_guard_call(node):
            return before
        before.append(node)
    return before


def _scripts() -> list[Path]:
    return sorted(path for path in VALIDATION.glob("*.py") if path.name != "assertion_guard.py")


@pytest.mark.parametrize("name", sorted(GUARDED))
def test_each_script_of_the_scope_calls_the_guard_before_anything_else(name: str) -> None:
    """La garde est appelée au niveau du module, avant toute définition du script."""
    path = VALIDATION / name
    assert path.is_file(), name
    tree = _module(path)
    calls = _guard_call_lines(tree)
    assert len(calls) == 1, f"{name} : {len(calls)} appel(s) à require_assertions"
    late = [node for node in _statements_before_guard(tree) if not _is_prelude(node)]
    assert late == [], (
        f"{name} : garde appelée trop tard, après la ligne {late[0].lineno}"
        if late
        else f"{name} : garde appelée trop tard"
    )
    imports = {
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.ImportFrom) and node.module == "assertion_guard"
        for alias in node.names
    }
    assert "require_assertions" in imports, f"{name} : garde non importée de assertion_guard"


def test_no_other_validation_script_depends_on_an_assertion() -> None:
    """Tout script porteur d'une assertion est soit dans le périmètre, soit exclu avec sa raison.

    C'est ce test qui empêche qu'une assertion ajoutée plus tard à un script de validation passe
    sans garde : le périmètre est déclaré ici, pas deviné à l'exécution.
    """
    unexpected: list[str] = []
    imported_excluded: list[str] = []
    for path in _scripts():
        tree = _module(path)
        reasons = _assertion_reasons(path, tree)
        if reasons and path.name not in GUARDED and path.name not in EXCLUDED:
            unexpected.extend(reasons)
        imported = _imported_modules(tree)
        imported_excluded.extend(
            f"{path.name} importe {name}" for name in sorted(EXCLUDED) if name[:-3] in imported
        )
    assert unexpected == [], "dépendance à une assertion hors périmètre : " + ", ".join(unexpected)
    assert imported_excluded == [], "script exclu importé : " + ", ".join(imported_excluded)


def test_the_declared_scope_matches_the_scripts_on_disk() -> None:
    """Un script du périmètre qui perdrait ses assertions, ou disparaîtrait, est signalé."""
    names = {path.name for path in _scripts()}
    assert set(GUARDED) <= names, sorted(set(GUARDED) - names)
    assert set(EXCLUDED) <= names, sorted(set(EXCLUDED) - names)
    for name in GUARDED:
        tree = _module(VALIDATION / name)
        assert _assertion_reasons(VALIDATION / name, tree), (
            f"{name} : plus aucune assertion, retirer la garde ou corriger le périmètre"
        )
    for name, reason in EXCLUDED.items():
        tree = _module(VALIDATION / name)
        assert _bare_assert_lines(tree), (
            f"{name} : plus d'assertion, retirer l'exclusion ({reason})"
        )
        assert _guard_call_lines(tree) == [], f"{name} : exclu mais appelle la garde"
