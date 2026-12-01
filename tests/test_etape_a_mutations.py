"""Tests de l'exécuteur des défauts injectés de l'étape A (A4.1).

Les campagnes de bout en bout tournent sur un mini-dépôt construit dans `tmp_path`,
dont le paquet s'appelle lui aussi `pepforge` : si l'isolement échouait,
l'installation editable ferait importer le vrai PepForge, et le greffon le verrait.
Aucun test ne mute le dépôt réel.
"""

from __future__ import annotations

import ast
import importlib.util
import io
import json
import os
import re
import shutil
import signal
import socket
import stat
import subprocess
import sys
import textwrap
import time
from pathlib import Path
from types import ModuleType, SimpleNamespace
from typing import Any

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
EXECUTOR = REPO / "validation" / "etape_a_mutations.py"


def _load() -> ModuleType:
    spec = importlib.util.spec_from_file_location("etape_a_mutations", EXECUTOR)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["etape_a_mutations"] = module
    spec.loader.exec_module(module)
    return module


em = _load()

DEMO_SOURCE = '''\
"""Paquet de démonstration (mini-dépôt des tests de l'exécuteur)."""

import time

DEMO = True
LABEL = "jonction A:ALA1–A:GLY2, écart × 4σ"


def is_atypical(deviation: float, bound: float = 4.0) -> bool:
    return abs(deviation) > bound


def unused() -> int:
    return 1


def wait() -> int:
    return 0
'''

DEMO_TESTS = """\
import pytest
import yaml

from pepforge import DEMO, LABEL, is_atypical, wait


def test_strict_bound():
    assert not is_atypical(4.0)
    assert is_atypical(4.01)


def test_label():
    assert LABEL.startswith("jonction")


def test_far_outlier():
    assert is_atypical(-9.0)


def test_label_exact():
    assert LABEL == "jonction A:ALA1–A:GLY2, écart × 4σ"


def test_wait():
    assert wait() == 0


def test_refuses_nan():
    with pytest.raises(ValueError):
        float("x")


def test_demo():
    assert DEMO
"""


def _make_repo(root: Path, *, git: bool = False) -> Path:
    (root / "src" / "pepforge").mkdir(parents=True)
    (root / "src" / "pepforge" / "__init__.py").write_text(DEMO_SOURCE, encoding="utf-8")
    (root / "tests").mkdir()
    (root / "tests" / "test_demo.py").write_text(DEMO_TESTS, encoding="utf-8")
    (root / "pyproject.toml").write_text(
        '[tool.pytest.ini_options]\ntestpaths = ["tests"]\n', encoding="utf-8"
    )
    if git:
        for command in (
            ["git", "init", "-q"],
            ["git", "add", "."],
            ["git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "demo"],
        ):
            subprocess.run(command, cwd=root, check=True, capture_output=True)
    return root


@pytest.fixture
def demo(tmp_path: Path) -> Path:
    return _make_repo(tmp_path / "repo")


def _mutant(**fields: Any) -> Any:
    base: dict[str, Any] = {
        "id": "T-01",
        "family": "F1",
        "arbitration": "4σ strict (A0)",
        "file": "src/pepforge/__init__.py",
        "original": "abs(deviation) > bound",
        "replacement": "abs(deviation) >= bound",
        "tests": ["tests/test_demo.py::test_strict_bound"],
    }
    base.update(fields)
    return base


def _catalogue(*mutants: dict[str, Any], stage: str = "A4.3") -> Any:
    return em.parse_catalogue(
        {"stage": stage, "subset": ["tests/test_demo.py"], "mutants": list(mutants)}
    )


def _run(repo: Path, *mutants: dict[str, Any], timeout: float = 60.0, **kw: Any) -> list[Any]:
    return list(em.campaign(_catalogue(*mutants), repo, timeout=timeout, **kw))


# --- Catalogue ----------------------------------------------------------------------


def test_the_empty_catalogue_of_a4_1_is_accepted() -> None:
    catalogue = em.parse_catalogue({"stage": "A4.1", "subset": ["tests/x.py"], "mutants": []})
    assert catalogue.stage is em.Stage.A4_1
    assert catalogue.mutants == ()


def test_a4_1_refuses_any_mutant() -> None:
    with pytest.raises(em.CatalogueError, match=r"A4\.1"):
        _catalogue(_mutant(), stage="A4.1")


def test_a4_2_accepts_a_catalogue_without_results() -> None:
    assert len(_catalogue(_mutant(), stage="A4.2").mutants) == 1


@pytest.mark.parametrize("stage", [None, "A4", "A5", "a4.3"])
def test_an_unknown_stage_is_refused(stage: str | None) -> None:
    with pytest.raises(em.CatalogueError, match="étape"):
        em.parse_catalogue({"stage": stage, "subset": ["tests/x.py"], "mutants": []})


@pytest.mark.parametrize("field", ["id", "family", "arbitration", "file", "original"])
def test_a_required_field_is_enforced(field: str) -> None:
    entry = _mutant()
    del entry[field]
    with pytest.raises(em.CatalogueError, match=field):
        _catalogue(entry)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"tests": []}, "au moins un test"),
        ({"tests": "tests/test_demo.py"}, "au moins un test"),
        ({"replacement": "abs(deviation) > bound"}, "différer"),
        ({"equivalent": "  "}, "justification"),
        ({"requires": ["gpu"]}, "requires"),
        ({"file": "tests/test_demo.py"}, "src/"),
        ({"file": "src/../tests/test_demo.py"}, "src/"),
        ({"file": "/etc/passwd"}, "src/"),
        ({"unexpected": 1}, "inconnus"),
    ],
)
def test_a_malformed_mutant_is_refused(change: dict[str, Any], message: str) -> None:
    with pytest.raises(em.CatalogueError, match=message):
        _catalogue(_mutant(**change))


def test_duplicate_identifiers_are_refused() -> None:
    with pytest.raises(em.CatalogueError, match="double"):
        _catalogue(_mutant(), _mutant(original="return 1", replacement="return 2"))


def test_the_subset_and_the_mutant_list_are_required() -> None:
    with pytest.raises(em.CatalogueError, match="subset"):
        em.parse_catalogue({"stage": "A4.1", "subset": [], "mutants": []})
    with pytest.raises(em.CatalogueError, match="mutants"):
        em.parse_catalogue({"stage": "A4.1", "subset": ["tests/x.py"]})


# --- Synchronisation et couverture -------------------------------------------------


def test_a_synchronised_catalogue_has_no_problem(demo: Path) -> None:
    assert em.check_sync(_catalogue(_mutant()), demo) == []


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        ({"original": "abs(deviation) < bound", "replacement": "x"}, "trouvé 0 fois"),
        ({"original": "return", "replacement": "raise"}, "trouvé 3 fois"),
        ({"tests": ["tests/test_demo.py::test_missing"]}, "introuvable"),
        ({"tests": ["tests/test_absent.py::test_strict_bound"]}, "introuvable"),
        ({"tests": ["tests/test_demo.py::TestX::test_strict_bound"]}, "introuvable"),
        ({"file": "src/pepforge/absent.py"}, "fichier absent"),
    ],
)
def test_a_stale_catalogue_is_reported(demo: Path, change: dict[str, Any], expected: str) -> None:
    problems = em.check_sync(_catalogue(_mutant(**change)), demo)
    assert len(problems) == 1
    assert expected in problems[0]


def test_a_parametrised_or_class_test_is_found(demo: Path) -> None:
    (demo / "tests" / "test_class.py").write_text(
        "class TestX:\n    def test_y(self):\n        assert True\n", encoding="utf-8"
    )
    tests = ["tests/test_class.py::TestX::test_y", "tests/test_demo.py::test_strict_bound[4.0]"]
    assert em.check_sync(_catalogue(_mutant(tests=tests)), demo) == []


def test_a_missing_subset_file_is_reported(demo: Path) -> None:
    catalogue = em.parse_catalogue(
        {"stage": "A4.1", "subset": ["tests/test_absent.py"], "mutants": []}
    )
    assert em.check_sync(catalogue, demo) == [
        "sous-ensemble : fichier de tests absent tests/test_absent.py [absent]"
    ]


@pytest.mark.parametrize("stage", ["A4.1", "A4.2"])
def test_coverage_is_not_required_before_a4_3(stage: str) -> None:
    mutants = () if stage == "A4.1" else (_mutant(),)
    assert em.check_coverage(_catalogue(*mutants, stage=stage), None) == []


def test_coverage_is_required_from_a4_3() -> None:
    catalogue = _catalogue(_mutant())
    assert em.check_coverage(catalogue, None) == ["étape A4.3 : aucun fichier de résultats"]
    assert em.check_coverage(catalogue, {"mutants": []}) == ["T-01 : absent des résultats"]
    assert em.check_coverage(catalogue, {"mutants": [{"id": "T-01"}, {"id": "Z"}]}) == [
        "Z : résultat sans défaut au catalogue"
    ]
    assert em.check_coverage(catalogue, {"mutants": [{"id": "T-01"}]}) == []


# --- Copie, mutation et UTF-8 -------------------------------------------------------


def test_a_mutant_is_applied_to_the_copy_only(demo: Path, tmp_path: Path) -> None:
    before = (demo / "src" / "pepforge" / "__init__.py").read_bytes()
    copy = em.make_copy(demo, tmp_path / "copy")
    em.apply_mutant(copy, _catalogue(_mutant()).mutants[0])
    assert (demo / "src" / "pepforge" / "__init__.py").read_bytes() == before
    assert b"abs(deviation) >= bound" in (copy / "src" / "pepforge" / "__init__.py").read_bytes()


def test_non_ascii_text_is_matched_and_written_in_utf8(demo: Path, tmp_path: Path) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    before = (demo / "src" / "pepforge" / "__init__.py").read_bytes()
    mutant = _mutant(original="A:ALA1–A:GLY2, écart × 4σ", replacement="A:ALA1–A:GLY3, écart × 5σ")
    em.apply_mutant(copy, _catalogue(mutant).mutants[0])
    written = (copy / "src" / "pepforge" / "__init__.py").read_bytes()
    assert "A:ALA1–A:GLY3, écart × 5σ".encode() in written
    assert written == before.replace("GLY2, écart × 4σ".encode(), "GLY3, écart × 5σ".encode())


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"])
def test_line_endings_are_preserved_byte_for_byte(tmp_path: Path, newline: bytes) -> None:
    """Fichier LF ou CRLF (extraction git sous Windows) : seul le défaut change d'octets."""
    copy = tmp_path / "copy"
    (copy / "src").mkdir(parents=True)
    source = b"def wait() -> int:\n    return 0\n\nLABEL = '\xc3\xa9'\n".replace(b"\n", newline)
    target = copy / "src" / "m.py"
    target.write_bytes(source)
    mutant = _mutant(
        file="src/m.py",
        original="def wait() -> int:\n    return 0",
        replacement="def wait() -> int:\n    return 1",
    )
    em.apply_mutant(copy, _catalogue(mutant).mutants[0])
    assert target.read_bytes() == source.replace(b"return 0", b"return 1")


def test_mixed_line_endings_are_refused(tmp_path: Path) -> None:
    (tmp_path / "src").mkdir()
    (tmp_path / "src" / "m.py").write_bytes(b"a = 1\r\nb = 2\n")
    mutant = _mutant(file="src/m.py", original="a = 1", replacement="a = 2")
    with pytest.raises(em.CatalogueError, match="mixtes"):
        em.apply_mutant(tmp_path, _catalogue(mutant).mutants[0])


def test_a_mutant_cannot_escape_the_copy(tmp_path: Path) -> None:
    mutant = em.Mutant("X", "F1", "a", "src/../../outside.py", "a", "b", ("tests/t.py",))
    with pytest.raises(em.IsolationError, match="hors de la copie"):
        em.apply_mutant(tmp_path / "copy", mutant)


def test_every_file_and_process_access_names_utf8() -> None:
    """Aucune lecture, écriture ni sous-processus texte ne dépend de l'encodage local."""
    tree = ast.parse(EXECUTOR.read_text(encoding="utf-8"))
    calls = [
        (node.func.attr, node)
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr in {"read_text", "write_text", "run", "open"}
        and ast.unparse(node.func) != "os.open"  # descripteur brut, sans texte
    ]
    assert len(calls) >= 6
    for name, call in calls:
        assert "encoding" in {k.arg for k in call.keywords}, (name, call.lineno)
    # Les descripteurs ne sont jamais ouverts en mode texte : octets seulement,
    # encodés ou décodés explicitement en UTF-8.
    fdopens = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call) and ast.unparse(node.func) == "os.fdopen"
    ]
    assert len(fdopens) >= 2
    for call in fdopens:
        mode = call.args[1]
        assert isinstance(mode, ast.Constant) and "b" in str(mode.value), call.lineno
    codecs = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr in {"decode", "encode"}
    ]
    assert len(codecs) >= 3
    for call in codecs:
        assert [ast.unparse(a) for a in call.args] == ["ENCODING"], call.lineno


def test_the_copy_ignores_bytecode_and_matches_src(demo: Path, tmp_path: Path) -> None:
    cache = demo / "src" / "pepforge" / "__pycache__"
    cache.mkdir()
    (cache / "x.pyc").write_bytes(b"stale")
    copy = em.make_copy(demo, tmp_path / "copy")
    assert not (copy / "src" / "pepforge" / "__pycache__").exists()
    assert em.tree_digest(copy / "src") == em.tree_digest(demo / "src")


def test_the_digest_sees_any_change(demo: Path) -> None:
    before = em.tree_digest(demo / "src")
    target = demo / "src" / "pepforge" / "__init__.py"
    target.write_bytes(target.read_bytes() + b" ")
    assert em.tree_digest(demo / "src") != before


# --- Intégrité du dépôt réel --------------------------------------------------------


def test_guarded_detects_a_change_of_the_real_tree(demo: Path) -> None:
    with pytest.raises(em.IntegrityError), em.guarded(demo):
        (demo / "src" / "pepforge" / "new.py").write_text("x = 1\n", encoding="utf-8")


def test_an_error_during_a_campaign_leaves_the_repository_intact(
    demo: Path, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _make_repo(tmp_path / "git_repo", git=True)
    repo = tmp_path / "git_repo"
    before = em.snapshot(repo)
    assert before.status == ""
    monkeypatch.setenv("TMPDIR", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()
    monkeypatch.setattr(em.tempfile, "tempdir", None)
    calls = {"n": 0}
    real = em.run_pytest

    def interrupted(*args: Any, **kwargs: Any) -> Any:
        calls["n"] += 1
        if calls["n"] == 2:  # après la référence, au premier défaut
            raise KeyboardInterrupt
        return real(*args, **kwargs)

    monkeypatch.setattr(em, "run_pytest", interrupted)
    with pytest.raises(KeyboardInterrupt):
        _run(repo, _mutant())
    assert em.snapshot(repo) == before
    assert list((tmp_path / "tmp").iterdir()) == []  # copies temporaires effacées


def test_a_killed_campaign_leaves_the_repository_intact(tmp_path: Path) -> None:
    """Interruption brutale (SIGKILL) pendant qu'un défaut s'exécute."""
    if sys.platform == "win32":
        _skip("groupe de processus POSIX (os.killpg)")
    repo = _make_repo(tmp_path / "git_repo", git=True)
    before = em.snapshot(repo)
    temp = tmp_path / "tmp"
    temp.mkdir()
    script = textwrap.dedent(
        f"""
        import sys
        sys.path.insert(0, {str(EXECUTOR.parent)!r})
        import etape_a_mutations as em
        catalogue = em.parse_catalogue({{
            "stage": "A4.3", "subset": ["tests/test_demo.py"],
            "mutants": [{{"id": "SLOW", "family": "F1", "arbitration": "a",
                "file": "src/pepforge/__init__.py",
                "original": "def wait() -> int:\\n    return 0",
                "replacement": "def wait() -> int:\\n    time.sleep(30)\\n    return 0",
                "tests": ["tests/test_demo.py::test_wait"]}}]}})
        em.campaign(catalogue, __import__("pathlib").Path({str(repo)!r}), timeout=60)
        """
    )
    env = dict(os.environ, TMPDIR=str(temp))
    process = subprocess.Popen([sys.executable, "-c", script], env=env, start_new_session=True)
    deadline = time.monotonic() + 30
    while not any(temp.glob(f"{em.WORKSPACE_PREFIX}*/etape_a_SLOW_*")):
        assert time.monotonic() < deadline, "le défaut n'a pas démarré"
        time.sleep(0.05)
    time.sleep(1.0)  # pytest tourne dans la copie mutée
    os.killpg(process.pid, signal.SIGKILL)
    process.wait(timeout=10)
    assert em.snapshot(repo) == before
    (leftover,) = temp.iterdir()  # un SIGKILL empêche le nettoyage : un seul répertoire
    assert leftover.name.startswith(em.WORKSPACE_PREFIX)
    assert (leftover / em.WORKSPACE_MARKER).is_file()  # identifiable
    # Au lancement suivant, il est reconnu abandonné (verrou libre) et supprimé.
    assert em.clean_stale_workspaces(temp) == em.Leftovers((leftover,), ())
    assert list(temp.iterdir()) == []


# --- Origine du code exécuté --------------------------------------------------------


def test_the_tests_run_the_code_of_the_copy(demo: Path, tmp_path: Path) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    plugins = em.write_guard(tmp_path)
    report = em.run_pytest(copy, ["tests/test_demo.py"], plugins=plugins, timeout=60)
    assert report.returncode == 0
    assert Path(report.origin) == (copy / "src" / "pepforge" / "__init__.py").resolve()
    assert len(report.tests) == 7


def test_the_editable_install_never_runs_silently(demo: Path, tmp_path: Path) -> None:
    """Sans la copie en tête de `sys.path`, le vrai PepForge (installé -e) serait importé."""
    copy = em.make_copy(demo, tmp_path / "copy")
    plugins = em.write_guard(tmp_path)
    with pytest.raises(em.IsolationError, match="hors de la copie"):
        em.run_pytest(
            copy,
            ["tests/test_demo.py"],
            plugins=plugins,
            timeout=60,
            env_override={"PYTHONPATH": str(plugins)},
        )


def test_the_plugin_alone_stops_pytest_outside_the_copy(demo: Path, tmp_path: Path) -> None:
    """Première garde : le greffon arrête pytest avant tout test (code de sortie 97)."""
    copy = em.make_copy(demo, tmp_path / "copy")
    plugins = em.write_guard(tmp_path)
    report = tmp_path / "report.json"
    env = em.environment(copy, plugins, report)
    env["PYTHONPATH"] = str(plugins)
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-q",
            "-p",
            em.GUARD_MODULE,
            "-p",
            "no:cacheprovider",
            "--rootdir",
            str(copy),
            "-c",
            str(copy / "pyproject.toml"),
            "tests/test_demo.py",
        ],
        cwd=copy,
        env=env,
        capture_output=True,
        encoding="utf-8",
        check=False,
    )
    assert completed.returncode == em.GUARD_EXIT
    data = json.loads(report.read_text(encoding="utf-8"))
    assert data["tests"] == []
    assert copy.resolve() not in Path(data["origin"]).parents


def test_the_runner_alone_refuses_an_origin_outside_the_copy(tmp_path: Path) -> None:
    """Seconde garde, indépendante du greffon."""
    copy = tmp_path / "copy"
    (copy / "src" / "pepforge").mkdir(parents=True)
    inside = str(copy / "src" / "pepforge" / "__init__.py")
    assert em.verify_origin(copy, inside, 0) == inside
    for origin, code in [
        (str(REPO / "src" / "pepforge" / "__init__.py"), 0),
        (None, 0),
        (inside, 97),
    ]:
        with pytest.raises(em.IsolationError):
            em.verify_origin(copy, origin, code)


def test_a_real_package_exists_outside_the_copy() -> None:
    """Condition du test précédent : un vrai PepForge est importable hors de toute copie."""
    spec = importlib.util.find_spec("pepforge")
    assert spec is not None and spec.origin is not None


# --- Classement ---------------------------------------------------------------------


def _report(*tests: tuple[str, str, bool], returncode: int = 1, **kw: Any) -> Any:
    reports = tuple(
        em.TestReport(nodeid=n, when="call", outcome=o, exception=None, relevant=r)
        for n, o, r in tests
    )
    fields = {"timed_out": False, "origin": "/copy/x", "collect_errors": ()}
    fields.update(kw)
    return em.RunReport(returncode=returncode, tests=reports, **fields)


def test_classify_killed_needs_a_relevant_failure() -> None:
    assert em.classify(_report(("a", "failed", True)), None)[0] is em.Outcome.KILLED
    crash = _report(("a", "failed", False))
    assert em.classify(crash, _report(returncode=0))[0] is em.Outcome.CRASHED
    assert em.classify(crash, _report(("b", "failed", True)))[0] is em.Outcome.KILLED_ELSEWHERE


@pytest.mark.parametrize("returncode", [2, 3, 4, 5])
def test_classify_an_invalid_run_is_never_detected(returncode: int) -> None:
    outcome, _ = em.classify(_report(("a", "failed", True), returncode=returncode), None)
    assert outcome is em.Outcome.INVALID
    collected = _report(("a", "failed", True), collect_errors=("tests/x.py",))
    assert em.classify(collected, None)[0] is em.Outcome.INVALID


def test_classify_timeout_and_survivor() -> None:
    assert em.classify(_report(timed_out=True), None)[0] is em.Outcome.TIMEOUT
    passed = _report(("a", "passed", False), returncode=0)
    assert em.classify(passed, _report(timed_out=True))[0] is em.Outcome.TIMEOUT
    assert em.classify(passed, passed)[0] is em.Outcome.SURVIVED


# --- Campagnes de bout en bout sur le mini-dépôt ------------------------------------


def test_a_campaign_classifies_every_outcome(demo: Path) -> None:
    before = em.snapshot(demo)
    mutants = [
        _mutant(id="KILLED"),
        _mutant(id="ELSEWHERE", tests=["tests/test_demo.py::test_label"]),
        _mutant(
            id="SURVIVED",
            original="def unused() -> int:\n    return 1",
            replacement="def unused() -> int:\n    return 2",
        ),
        _mutant(
            id="CRASHED",
            original="return abs(deviation) > bound",
            replacement="return abs(deviation) > bound.missing",
            tests=["tests/test_demo.py::test_far_outlier"],
        ),
        _mutant(id="SYNTAX", original="DEMO = True", replacement="DEMO = = True"),
        _mutant(id="IMPORT", original="DEMO = True", replacement="DEMOS = True"),
        _mutant(
            id="RAISES",
            original="def wait() -> int:\n    return 0",
            replacement="def wait() -> int:\n    return 1",
            tests=["tests/test_demo.py::test_wait"],
        ),
        _mutant(id="EQUIVALENT", equivalent="aucun effet observable : justification écrite"),
        _mutant(id="NETWORK", requires=["network"]),
    ]
    results = {r.id: r for r in _run(demo, *mutants)}
    assert {k: v.outcome.value for k, v in results.items()} == {
        "KILLED": "killed",
        "ELSEWHERE": "killed_elsewhere",
        "SURVIVED": "survived",
        "CRASHED": "crashed",
        "SYNTAX": "invalid",
        "IMPORT": "invalid",
        "RAISES": "killed",
        "EQUIVALENT": "equivalent",
        "NETWORK": "not_evaluable",
    }
    assert results["KILLED"].failing == ("tests/test_demo.py::test_strict_bound",)
    assert results["ELSEWHERE"].failing == ("tests/test_demo.py::test_strict_bound",)
    assert results["CRASHED"].failing == (
        "tests/test_demo.py::test_far_outlier",
        "tests/test_demo.py::test_strict_bound",
    )  # désigné d'abord, puis le sous-ensemble, sans doublon
    assert results["EQUIVALENT"].detail == "aucun effet observable : justification écrite"
    assert results["CRASHED"].detail == em.CRASH_DETAIL  # crash ordinaire, pas une garde
    assert em.snapshot(demo) == before


def test_a_network_mutant_runs_when_the_network_is_declared(demo: Path) -> None:
    (result,) = _run(demo, _mutant(requires=["network"]), available=frozenset({"network"}))
    assert result.outcome is em.Outcome.KILLED


def test_a_slow_mutant_is_a_timeout(demo: Path) -> None:
    slow = _mutant(
        id="SLOW",
        original="def wait() -> int:\n    return 0",
        replacement="def wait() -> int:\n    time.sleep(20)\n    return 0",
        tests=["tests/test_demo.py::test_wait"],
    )
    started = time.monotonic()
    (result,) = em.campaign(_catalogue(slow), demo, timeout=8)
    assert result.outcome is em.Outcome.TIMEOUT
    assert time.monotonic() - started < 19


def test_pytest_raises_without_exception_is_a_relevant_failure(demo: Path) -> None:
    mutant = _mutant(
        id="RAISES",
        file="src/pepforge/__init__.py",
        original="DEMO = True",
        replacement="DEMO = True\nfloat = lambda value: 0.0",
        tests=["tests/test_demo.py::test_refuses_nan"],
    )
    # Le défaut ne touche pas le float() du test (portée du module de test) : survit.
    (result,) = _run(demo, mutant)
    assert result.outcome is em.Outcome.SURVIVED
    copy = em.make_copy(demo, demo.parent / "copy")
    (copy / "tests" / "test_demo.py").write_text(
        DEMO_TESTS.replace('float("x")', "is_atypical(1.0)"), encoding="utf-8"
    )
    report = em.run_pytest(
        copy,
        ["tests/test_demo.py::test_refuses_nan"],
        plugins=em.write_guard(demo.parent),
        timeout=60,
    )
    (entry,) = report.tests
    assert entry.outcome == "failed"
    assert entry.relevant  # « DID NOT RAISE » : échec explicite de pytest


def test_a_failing_reference_stops_the_campaign(demo: Path) -> None:
    (demo / "tests" / "test_demo.py").write_text(
        DEMO_TESTS + "\n\ndef test_broken():\n    assert False\n", encoding="utf-8"
    )
    with pytest.raises(em.CatalogueError, match="référence non mutée"):
        _run(demo, _mutant())


def test_the_results_document_is_traceable(demo: Path) -> None:
    results = _run(demo, _mutant(), _mutant(id="EQ", equivalent="justifié"))
    document = em.results_document(results, demo, 1.23)
    assert document["counts"]["killed"] == 1
    assert document["counts"]["equivalent"] == 1
    assert document["detected"] == 1
    assert document["python"] == sys.version.split()[0]
    assert [m["id"] for m in document["mutants"]] == ["T-01", "EQ"]


def test_the_guard_plugin_is_valid_python() -> None:
    compile(em.GUARD_SOURCE, "etape_a_guard.py", "exec")


# --- Isolation des chemins (revue de Firas du 29 novembre 2026) ---------------------

UNSAFE_TEST_PATHS = [
    "/tmp/tests/test_demo.py",  # absolu POSIX
    "C:/repo/tests/test_demo.py",  # lecteur Windows
    "C:tests/test_demo.py",  # lecteur Windows sans racine
    "tests\\test_demo.py",  # barre oblique inverse
    "tests/../src/pepforge/__init__.py",  # remontée
    "../tests/test_demo.py",
    "tests/sub/../../outside.py",
    "tests/./test_demo.py",  # composante '.'
    "tests//test_demo.py",  # composante vide
    "tests",  # répertoire seul
    "src/test_demo.py",  # hors de tests/
    "testsx/test_demo.py",
    "tests/test_demo.txt",  # extension
    "--rootdir=/",  # option pytest
    "-p",
    "",
]


@pytest.mark.parametrize("path", UNSAFE_TEST_PATHS)
def test_an_unsafe_designated_test_is_refused(path: str) -> None:
    with pytest.raises(em.CatalogueError):
        _catalogue(_mutant(tests=[f"{path}::test_strict_bound"]))


@pytest.mark.parametrize(
    ("path", "reason"),
    [
        ("/tmp/tests/test_demo.py", "absolu"),
        ("C:/repo/tests/test_demo.py", "absolu"),
        ("C:tests/test_demo.py", "absolu"),
        ("tests\\test_demo.py", "barre oblique inverse"),
        ("tests/../src/x.py", "'..'"),
        ("tests/./test_demo.py", "'.'"),
        ("tests//test_demo.py", "composante vide"),
        ("src/test_demo.py", "hors de tests/"),
        ("--rootdir=x", "hors de tests/"),
        ("tests/test_demo.txt", "extension"),
        ("", "chemin vide"),
    ],
)
def test_each_path_rule_is_enforced_by_its_own_check(path: str, reason: str) -> None:
    with pytest.raises(em.CatalogueError, match=re.escape(reason)):
        em.relative_path(path, "tests", ".py", "essai")


def test_resolve_inside_requires_the_named_base(demo: Path) -> None:
    """Le fichier existe dans la copie mais hors de la base demandée : refusé."""
    with pytest.raises(em.IsolationError, match="hors de la copie"):
        em.resolve_inside(demo, em.PurePosixPath("src/pepforge/__init__.py"), "tests")
    with pytest.raises(em.IsolationError, match="hors de la copie"):
        em.resolve_inside(demo, em.PurePosixPath("tests"), "tests")


@pytest.mark.parametrize("path", UNSAFE_TEST_PATHS)
def test_an_unsafe_subset_file_is_refused(path: str) -> None:
    with pytest.raises(em.CatalogueError):
        em.parse_catalogue({"stage": "A4.1", "subset": [path], "mutants": []})


@pytest.mark.parametrize(
    "nodeid",
    [
        "tests/test_demo.py::",
        "tests/test_demo.py::test-bad",
        "tests/test_demo.py::test_x[a]::test_y",
        "tests/test_demo.py::test_x[unclosed",
        "tests/test_demo.py::1test",
    ],
)
def test_a_malformed_test_identifier_is_refused(nodeid: str) -> None:
    with pytest.raises(em.CatalogueError, match="identifiant de test invalide"):
        _catalogue(_mutant(tests=[nodeid]))


@pytest.mark.parametrize(
    "path",
    ["/etc/x.py", "C:/src/x.py", "src\\pepforge\\x.py", "src/./x.py", "src//x.py", "src"],
)
def test_an_unsafe_mutated_file_is_refused(path: str) -> None:
    with pytest.raises(em.CatalogueError, match="src/"):
        _catalogue(_mutant(file=path))


def _skip(reason: str) -> None:
    """Saut nommé : le motif porte l'identifiant du test, relevé dans la CI."""
    current = os.environ.get("PYTEST_CURRENT_TEST", "?").removesuffix(" (call)")
    pytest.skip(f"{reason} ({current})")


def _symlink(link: Path, target: Path) -> None:
    try:
        link.symlink_to(target, target_is_directory=target.is_dir())
    except (OSError, NotImplementedError) as error:  # Windows sans privilège
        _skip(f"lien symbolique impossible ici : {error}")


def test_a_symlinked_test_file_pointing_outside_is_refused(demo: Path, tmp_path: Path) -> None:
    outside = tmp_path / "outside_test.py"
    outside.write_text("def test_strict_bound():\n    assert True\n", encoding="utf-8")
    _symlink(demo / "tests" / "test_link.py", outside)
    catalogue = _catalogue(_mutant(tests=["tests/test_link.py::test_strict_bound"]))
    (problem,) = em.check_sync(catalogue, demo)
    assert "introuvable" in problem
    with pytest.raises(em.IsolationError, match="lien symbolique"):
        em.resolve_inside(demo, em.PurePosixPath("tests/test_link.py"), "tests")


def test_a_symlink_inside_the_copy_is_refused_too(demo: Path) -> None:
    """Même vers un fichier de la copie : le trajet doit être sans lien symbolique."""
    _symlink(demo / "tests" / "test_alias.py", demo / "tests" / "test_demo.py")
    with pytest.raises(em.IsolationError, match="lien symbolique"):
        em.resolve_inside(demo, em.PurePosixPath("tests/test_alias.py"), "tests")


def test_a_symlinked_tests_directory_is_refused(tmp_path: Path) -> None:
    repo = _make_repo(tmp_path / "real")
    fake = tmp_path / "fake"
    fake.mkdir()
    shutil.copytree(repo / "src", fake / "src")
    _symlink(fake / "tests", repo / "tests")
    catalogue = em.parse_catalogue(
        {"stage": "A4.1", "subset": ["tests/test_demo.py"], "mutants": []}
    )
    (problem,) = em.check_sync(catalogue, fake)
    assert "lien symbolique" in problem


def test_a_symlinked_subset_file_is_refused(demo: Path, tmp_path: Path) -> None:
    outside = tmp_path / "outside_test.py"
    outside.write_text("def test_x():\n    assert True\n", encoding="utf-8")
    _symlink(demo / "tests" / "test_link.py", outside)
    catalogue = em.parse_catalogue(
        {"stage": "A4.1", "subset": ["tests/test_link.py"], "mutants": []}
    )
    (problem,) = em.check_sync(catalogue, demo)
    assert "lien symbolique" in problem


def test_a_symlinked_mutated_file_is_refused(demo: Path, tmp_path: Path) -> None:
    outside = tmp_path / "outside.py"
    outside.write_text("abs(deviation) > bound\n", encoding="utf-8")
    _symlink(demo / "src" / "pepforge" / "link.py", outside)
    mutant = _catalogue(_mutant(file="src/pepforge/link.py")).mutants[0]
    (problem,) = em.check_sync(_catalogue(_mutant(file="src/pepforge/link.py")), demo)
    assert "lien symbolique" in problem
    with pytest.raises(em.IsolationError):
        em.apply_mutant(demo, mutant)
    assert outside.read_text(encoding="utf-8") == "abs(deviation) > bound\n"


@pytest.mark.parametrize(
    "target",
    [
        "tests/../src/pepforge/__init__.py",
        "/tmp/x/tests/test_demo.py",
        "--rootdir=/",
        "tests/test_absent.py",
    ],
)
def test_pytest_never_runs_a_target_outside_the_copy(
    demo: Path, tmp_path: Path, target: str
) -> None:
    """Contrôle à l'exécution, même pour une cible qui n'est pas passée par le catalogue."""
    copy = em.make_copy(demo, tmp_path / "copy")
    plugins = em.write_guard(tmp_path)
    with pytest.raises(em.IsolationError):
        em.run_pytest(copy, [target], plugins=plugins, timeout=60)
    assert not (plugins / "report.json").exists()  # pytest n'a pas été lancé


def test_pytest_never_runs_without_a_target(demo: Path, tmp_path: Path) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    with pytest.raises(em.IsolationError, match="aucune cible"):
        em.run_pytest(copy, [], plugins=em.write_guard(tmp_path), timeout=60)


def test_pytest_refuses_a_symlinked_target_in_the_copy(demo: Path, tmp_path: Path) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    outside = tmp_path / "outside_test.py"
    outside.write_text("def test_x():\n    assert True\n", encoding="utf-8")
    _symlink(copy / "tests" / "test_link.py", outside)
    plugins = em.write_guard(tmp_path)
    with pytest.raises(em.IsolationError, match="lien symbolique"):
        em.run_pytest(copy, ["tests/test_link.py::test_x"], plugins=plugins, timeout=60)
    assert not (plugins / "report.json").exists()


def test_the_results_path_is_confined(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    results = root / "validation" / "results"
    results.mkdir(parents=True)
    allowed = results / "etape_a_mutations.yaml"
    assert em.results_path(allowed, root) == allowed.resolve()
    refused = [
        tmp_path / "elsewhere.yaml",
        results / ".." / "etape_a_mutations.yaml",
        results / "sub" / "etape_a_mutations.yaml",
        results / "etape_a_mutations.py",
        root / "src" / "pepforge" / "__init__.yaml",
    ]
    for path in refused:
        with pytest.raises(em.IsolationError):
            em.results_path(path, root)


def test_a_symlinked_results_file_is_refused(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    results = root / "validation" / "results"
    results.mkdir(parents=True)
    outside = tmp_path / "outside.yaml"
    outside.write_text("x: 1\n", encoding="utf-8")
    _symlink(results / "etape_a_mutations.yaml", outside)
    with pytest.raises(em.IsolationError, match="lien symbolique"):
        em.results_path(results / "etape_a_mutations.yaml", root)


def test_main_refuses_an_unauthorised_results_path(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    target = tmp_path / "x.yaml"
    assert em.main(["--results", str(target), "--check-only"]) == 2
    assert "refusé" in capsys.readouterr().out
    assert not target.exists()


def test_main_accepts_the_default_results_path() -> None:
    assert em.main(["--check-only"]) == 0


# --- Corrections finales de A4.1 : liens du répertoire des résultats, extensions, causes ---


def _tree_state(directory: Path) -> dict[str, bytes]:
    """Contenu exact (octets) de tous les fichiers sous `directory`."""
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def test_a_symlinked_results_directory_is_refused_and_nothing_is_written(
    tmp_path: Path,
) -> None:
    """Scénario imposé : `validation/results/` remplacé par un lien vers l'extérieur."""
    root = tmp_path / "repo"
    (root / "validation").mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "etape_a_mutations.yaml").write_text("témoin: 1\n", encoding="utf-8")
    before = _tree_state(outside)
    _symlink(root / "validation" / "results", outside)
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    with pytest.raises(em.PathRefusalError, match="lien symbolique") as refusal:
        em.results_path(target, root)
    assert refusal.value.cause is em.PathCause.SYMLINK
    with pytest.raises(em.PathRefusalError):
        em.write_results({"mutants": []}, target, root)
    with pytest.raises(em.PathRefusalError):
        em.write_results({"mutants": []}, root / "validation" / "results" / "nouveau.yaml", root)
    assert _tree_state(outside) == before


@pytest.mark.parametrize("linked", ["validation", "root"])
def test_a_symlinked_parent_of_the_results_is_refused(tmp_path: Path, linked: str) -> None:
    real = tmp_path / "real"
    (real / "validation" / "results").mkdir(parents=True)
    before = _tree_state(real)
    if linked == "root":
        root = tmp_path / "repo"
        _symlink(root, real)
    else:
        root = tmp_path / "repo"
        root.mkdir()
        _symlink(root / "validation", real / "validation")
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    # Chaque couche est vérifiée seule : le contrôle du chemin, puis l'écriture
    # (dont l'ouverture confinée refuserait aussi le lien).
    with pytest.raises(em.PathRefusalError, match="lien symbolique") as refusal:
        em.results_path(target, root)
    assert refusal.value.cause is em.PathCause.SYMLINK
    with pytest.raises(em.PathRefusalError, match="lien symbolique") as refusal:
        em.write_results({"mutants": []}, target, root)
    assert refusal.value.cause is em.PathCause.SYMLINK
    assert _tree_state(real) == before


def test_write_results_writes_only_an_authorised_file(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    results = root / "validation" / "results"
    results.mkdir(parents=True)
    written = em.write_results({"mutants": []}, results / "etape_a_mutations.yaml", root)
    assert yaml.safe_load(written.read_text(encoding="utf-8")) == {"mutants": []}
    assert sorted(p.name for p in results.iterdir()) == ["etape_a_mutations.yaml"]


@pytest.mark.parametrize(
    ("path", "cause"),
    [
        ("validation/Results/etape_a_mutations.yaml", "CASE"),
        ("validation/autre/etape_a_mutations.yaml", "OUTSIDE"),
        ("validation/results/etape_a_mutations.yml", "EXTENSION"),
        ("validation/results/etape_a_mutations", "EXTENSION"),
    ],
)
def test_a_results_refusal_names_its_real_cause(tmp_path: Path, path: str, cause: str) -> None:
    root = tmp_path / "repo"
    (root / "validation" / "results").mkdir(parents=True)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.results_path(root / path, root)
    assert refusal.value.cause is em.PathCause[cause]
    assert f"[{em.PathCause[cause].value}]" in str(refusal.value)


def test_a_missing_results_directory_is_reported_absent(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    (root / "validation").mkdir(parents=True)
    with pytest.raises(em.PathRefusalError, match="absent") as refusal:
        em.results_path(root / "validation" / "results" / "x.yaml", root)
    assert refusal.value.cause is em.PathCause.ABSENT


def test_a_mutated_python_file_is_accepted() -> None:
    assert _catalogue(_mutant(file="src/pepforge/geometry.py")).mutants[0].file == (
        "src/pepforge/geometry.py"
    )


@pytest.mark.parametrize(
    "path",
    [
        "src/pepforge/data/reference.yaml",
        "src/pepforge/notes.txt",
        "src/pepforge/module",
        "src/pepforge/module.pyc",
        "src/pepforge/module.py.bak",
        "src/pepforge/.py",
        "src/pepforge/module.PY",
    ],
)
def test_a_mutated_file_must_be_a_python_file(path: str) -> None:
    """Le chemin est bien dans `src/` : seule l'extension le fait refuser."""
    with pytest.raises(em.CatalogueError, match=r"extension \.py attendue"):
        _catalogue(_mutant(file=path))


@pytest.mark.parametrize(
    ("relative", "cause"),
    [
        ("tests/Test_demo.py", "CASE"),
        ("Tests/test_demo.py", "CASE"),
        ("src/pepforge/__init__.py", "OUTSIDE"),
        ("tests/../tests/test_demo.py", "OUTSIDE"),
    ],
)
def test_resolve_inside_names_the_real_cause(demo: Path, relative: str, cause: str) -> None:
    with pytest.raises(em.PathRefusalError) as refusal:
        em.resolve_inside(demo, em.PurePosixPath(relative), "tests")
    assert refusal.value.cause is em.PathCause[cause]


def test_resolve_inside_names_a_symlink_as_such(demo: Path, tmp_path: Path) -> None:
    outside = tmp_path / "outside_test.py"
    outside.write_text("def test_x():\n    assert True\n", encoding="utf-8")
    _symlink(demo / "tests" / "test_link.py", outside)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.resolve_inside(demo, em.PurePosixPath("tests/test_link.py"), "tests")
    assert refusal.value.cause is em.PathCause.SYMLINK


def test_a_missing_file_is_not_mistaken_for_a_case_difference(demo: Path) -> None:
    """Fichier absent sans variante de casse : chemin rendu, l'appelant le dit absent."""
    path = em.resolve_inside(demo, em.PurePosixPath("tests/test_absent.py"), "tests")
    assert not path.exists()


@pytest.mark.parametrize(
    ("target", "cause"),
    [("tests/test_absent.py", "ABSENT"), ("tests/Test_demo.py", "CASE")],
)
def test_pytest_refusals_name_their_real_cause(
    demo: Path, tmp_path: Path, target: str, cause: str
) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    plugins = em.write_guard(tmp_path)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.run_pytest(copy, [target], plugins=plugins, timeout=60)
    assert refusal.value.cause is em.PathCause[cause]
    assert not (plugins / "report.json").exists()


@pytest.mark.parametrize(
    ("nodeid", "expected"),
    [
        ("tests/Test_demo.py::test_strict_bound", "différence de casse"),
        ("tests/test_absent.py::test_strict_bound", "fichier de tests absent [absent]"),
        ("tests/test_demo.py::test_nowhere", "« test_nowhere » absent de tests/test_demo.py"),
    ],
)
def test_a_stale_designated_test_names_its_real_cause(
    demo: Path, nodeid: str, expected: str
) -> None:
    (problem,) = em.check_sync(_catalogue(_mutant(tests=[nodeid])), demo)
    assert problem.startswith(f"T-01 : test désigné introuvable {nodeid} : ")
    assert expected in problem


@pytest.mark.parametrize(
    ("file", "cause"),
    [("src/Pepforge/__init__.py", "CASE"), ("src/pepforge/absent.py", "ABSENT")],
)
def test_applying_a_mutant_names_its_real_cause(
    demo: Path, tmp_path: Path, file: str, cause: str
) -> None:
    copy = em.make_copy(demo, tmp_path / "copy")
    mutant = _catalogue(_mutant(file=file)).mutants[0]
    with pytest.raises(em.PathRefusalError) as refusal:
        em.apply_mutant(copy, mutant)
    assert refusal.value.cause is em.PathCause[cause]
    assert (copy / "src" / "pepforge" / "__init__.py").read_text(encoding="utf-8") == (DEMO_SOURCE)


# --- Audit final de la PR #11 : jonctions, TOCTOU, interruptions ----------------------


def _junction(link: Path, target: Path) -> None:
    """Jonction Windows (`mklink /J`, sans privilège) ; ailleurs, test sauté et signalé."""
    current = os.environ.get("PYTEST_CURRENT_TEST", "?").removesuffix(" (call)")
    if sys.platform != "win32":
        pytest.skip(f"jonctions : Windows seulement ({current})")
    created = subprocess.run(
        ["cmd", "/c", "mklink", "/J", str(link), str(target)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if created.returncode != 0 or not link.exists():
        pytest.skip(f"jonction impossible ici ({current}) : {created.stdout} {created.stderr}")


def test_a_reparse_point_is_a_link_without_is_junction(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """La détection lit l'attribut de réanalyse, jamais `Path.is_junction` (absent en 3.11)."""

    def forbidden(self: Path) -> bool:
        raise AssertionError("Path.is_junction ne doit pas être utilisé")

    monkeypatch.setattr(Path, "is_junction", forbidden, raising=False)
    junction = SimpleNamespace(
        st_mode=stat.S_IFDIR | 0o755, st_file_attributes=stat.FILE_ATTRIBUTE_REPARSE_POINT
    )
    plain = SimpleNamespace(st_mode=stat.S_IFDIR | 0o755, st_file_attributes=0)
    monkeypatch.setattr(em.os, "lstat", lambda path: junction)
    assert em._is_link(tmp_path)
    monkeypatch.setattr(em.os, "lstat", lambda path: plain)
    assert not em._is_link(tmp_path)


def test_link_detection_on_real_entries(tmp_path: Path) -> None:
    (tmp_path / "dir").mkdir()
    (tmp_path / "file").write_text("x", encoding="utf-8")
    assert not em._is_link(tmp_path / "dir")
    assert not em._is_link(tmp_path / "file")
    assert not em._is_link(tmp_path / "absent")
    _symlink(tmp_path / "link", tmp_path / "dir")
    assert em._is_link(tmp_path / "link")


def _junction_scenario(tmp_path: Path, linked: str) -> tuple[Path, Path]:
    """Racine du dépôt et cible extérieure, la composante `linked` étant une jonction."""
    outside = tmp_path / "outside"
    root = tmp_path / "repo"
    if linked == "results":
        outside.mkdir()
        (outside / "etape_a_mutations.yaml").write_text("témoin: 1\n", encoding="utf-8")
        (root / "validation").mkdir(parents=True)
        _junction(root / "validation" / "results", outside)
    elif linked == "validation":
        (outside / "results").mkdir(parents=True)
        (outside / "results" / "etape_a_mutations.yaml").write_text("témoin: 1\n", encoding="utf-8")
        root.mkdir()
        _junction(root / "validation", outside)
    else:
        (outside / "validation" / "results").mkdir(parents=True)
        witness = outside / "validation" / "results" / "etape_a_mutations.yaml"
        witness.write_text("témoin: 1\n", encoding="utf-8")
        _junction(root, outside)
    return root, outside


@pytest.mark.parametrize("linked", ["results", "validation", "root"])
def test_a_junction_on_a_results_component_is_refused(tmp_path: Path, linked: str) -> None:
    """Windows (3.11 compris) : cible extérieure, jonction, tentative, refus, contenu intact."""
    root, outside = _junction_scenario(tmp_path, linked)
    before = _tree_state(outside)
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    with pytest.raises(em.PathRefusalError, match="lien symbolique") as refusal:
        em.results_path(target, root)
    assert refusal.value.cause is em.PathCause.SYMLINK
    for name in ("etape_a_mutations.yaml", "nouveau.yaml"):
        with pytest.raises(em.PathRefusalError):
            em.write_results({"mutants": []}, root / "validation" / "results" / name, root)
    assert _tree_state(outside) == before


def test_a_junction_on_the_tests_directory_is_refused(tmp_path: Path) -> None:
    repo = _make_repo(tmp_path / "real")
    fake = tmp_path / "fake"
    fake.mkdir()
    _junction(fake / "tests", repo / "tests")
    with pytest.raises(em.PathRefusalError) as refusal:
        em.resolve_inside(fake, em.PurePosixPath("tests/test_demo.py"), "tests")
    assert refusal.value.cause is em.PathCause.SYMLINK


def _mode(monkeypatch: pytest.MonkeyPatch, secure: bool) -> None:
    if secure and not em.SECURE_DIR_FD:
        _skip("dir_fd et O_NOFOLLOW absents")
    monkeypatch.setattr(em, "SECURE_DIR_FD", secure)


def _secure_modes() -> list[Any]:
    return [
        pytest.param(
            True,
            id="dir_fd",
        ),
        pytest.param(False, id="verification"),
    ]


def _results_repo(tmp_path: Path) -> tuple[Path, Path]:
    root = tmp_path / "repo"
    (root / "validation" / "results").mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "témoin.yaml").write_bytes("témoin: 1\n".encode())  # octets exacts
    return root, outside


@pytest.mark.parametrize("secure", _secure_modes())
def test_writing_the_results_works_in_both_modes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    _mode(monkeypatch, secure)
    root, _ = _results_repo(tmp_path)
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    target.write_text("ancien contenu bien plus long que le nouveau\n" * 20, encoding="utf-8")
    em.write_results({"mutants": []}, target, root)
    assert yaml.safe_load(target.read_text(encoding="utf-8")) == {"mutants": []}


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_results_directory_swapped_after_the_check_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    """TOCTOU : `validation/results/` remplacé par un lien entre le contrôle et l'ouverture."""
    _mode(monkeypatch, secure)
    root, outside = _results_repo(tmp_path)
    results = root / "validation" / "results"
    real_check = em.results_path

    def check_then_swap(path: Path, root: Path = em.REPO) -> Path:
        checked: Path = real_check(path, root)
        results.rename(results.with_name("results_old"))
        _symlink(results, outside)
        return checked

    monkeypatch.setattr(em, "results_path", check_then_swap)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.write_results({"mutants": []}, results / "etape_a_mutations.yaml", root)
    assert refusal.value.cause is em.PathCause.SYMLINK
    assert (outside / "témoin.yaml").read_text(encoding="utf-8") == "témoin: 1\n"
    created = outside / "etape_a_mutations.yaml"
    if secure:
        assert sorted(p.name for p in outside.iterdir()) == ["témoin.yaml"]
    else:
        # Limite documentée du mode sans dir_fd (Windows) : l'ouverture ordinaire suit
        # le lien et crée un fichier vide à l'extérieur ; il est nommé dans le refus,
        # rien n'y est écrit et il n'est pas supprimé.
        assert created.read_bytes() == b""
        assert "fichier vide créé" in str(refusal.value)
        assert os.path.realpath(created) in str(refusal.value)


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_results_file_swapped_after_the_check_is_never_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    _mode(monkeypatch, secure)
    root, outside = _results_repo(tmp_path)
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    real_check = em.results_path

    def check_then_swap(path: Path, root: Path = em.REPO) -> Path:
        checked: Path = real_check(path, root)
        _symlink(target, outside / "témoin.yaml")
        return checked

    monkeypatch.setattr(em, "results_path", check_then_swap)
    with pytest.raises(em.PathRefusalError):
        em.write_results({"mutants": []}, target, root)
    assert _tree_state(outside) == {"témoin.yaml": "témoin: 1\n".encode()}


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_mutated_file_swapped_after_the_check_is_never_written(
    demo: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    """TOCTOU dans `apply_mutant` : le fichier devient un lien vers l'extérieur."""
    _mode(monkeypatch, secure)
    copy = em.make_copy(demo, tmp_path / "copy")
    outside = tmp_path / "outside.py"
    outside.write_text(DEMO_SOURCE, encoding="utf-8")
    victim = copy / "src" / "pepforge" / "__init__.py"
    real_open = em.open_confined

    def swap_then_open(top: Path, parts: Any, flags: int, **kw: Any) -> int:
        # Tous les contrôles de chemin sont passés : le remplacement survient juste
        # avant l'ouverture.
        victim.unlink()
        _symlink(victim, outside)
        fd: int = real_open(top, parts, flags, **kw)
        return fd

    mutant = _catalogue(_mutant()).mutants[0]
    monkeypatch.setattr(em, "open_confined", swap_then_open)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.apply_mutant(copy, mutant)
    assert refusal.value.cause in {em.PathCause.SYMLINK, em.PathCause.REDIRECT}
    assert outside.read_text(encoding="utf-8") == DEMO_SOURCE


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_mutant_is_applied_in_both_modes(
    demo: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    _mode(monkeypatch, secure)
    copy = em.make_copy(demo, tmp_path / "copy")
    em.apply_mutant(copy, _catalogue(_mutant()).mutants[0])
    text = (copy / "src" / "pepforge" / "__init__.py").read_text(encoding="utf-8")
    assert "abs(deviation) >= bound" in text
    assert text == DEMO_SOURCE.replace("abs(deviation) > bound", "abs(deviation) >= bound")


def _abandoned(temp: Path, name: str, **marker: Any) -> Path:
    """Répertoire laissé par une instance morte : marqueur et verrou, verrou libre."""
    entry = temp / f"{em.WORKSPACE_PREFIX}{name}"
    entry.mkdir()
    data = {"tool": em.WORKSPACE_TOOL, "pid": 1, "host": socket.gethostname()} | marker
    (entry / em.WORKSPACE_MARKER).write_text(json.dumps(data), encoding="utf-8")
    (entry / em.WORKSPACE_LOCK).write_bytes(b"0")
    (entry / "pristine").mkdir()
    return entry


def test_a_workspace_is_marked_locked_and_removed(tmp_path: Path) -> None:
    with em.workspace(tmp_path) as base:
        assert base.parent == tmp_path and base.name.startswith(em.WORKSPACE_PREFIX)
        marker = json.loads((base / em.WORKSPACE_MARKER).read_text(encoding="utf-8"))
        assert marker["tool"] == em.WORKSPACE_TOOL and marker["pid"] == os.getpid()
        assert marker["host"] == socket.gethostname()
    assert list(tmp_path.iterdir()) == []
    with pytest.raises(RuntimeError), em.workspace(tmp_path):
        raise RuntimeError("interruption")
    assert list(tmp_path.iterdir()) == []


def test_an_active_workspace_is_never_cleaned(tmp_path: Path) -> None:
    with em.workspace(tmp_path) as base:
        leftovers = em.clean_stale_workspaces(tmp_path)
        assert leftovers.removed == ()
        ((path, reason),) = leftovers.kept
        assert path == base and reason.startswith("instance active")
        assert (base / em.WORKSPACE_MARKER).is_file()


def test_the_workspace_of_a_killed_process_is_cleaned_on_next_launch(tmp_path: Path) -> None:
    """Processus tué (SIGKILL sous POSIX, TerminateProcess sous Windows) : verrou libéré."""
    script = textwrap.dedent(
        f"""
        import sys, time
        from pathlib import Path
        sys.path.insert(0, {str(EXECUTOR.parent)!r})
        import etape_a_mutations as em
        with em.workspace(Path({str(tmp_path)!r})) as base:
            print(base, flush=True)
            time.sleep(120)
        """
    )
    process = subprocess.Popen(
        [sys.executable, "-c", script], stdout=subprocess.PIPE, text=True, encoding="utf-8"
    )
    assert process.stdout is not None
    base = Path(process.stdout.readline().strip())
    assert em.clean_stale_workspaces(tmp_path).kept[0][0] == base  # encore vivant
    process.kill()
    process.wait(timeout=30)
    process.stdout.close()
    assert base.is_dir() and (base / em.WORKSPACE_MARKER).is_file()
    assert em.clean_stale_workspaces(tmp_path) == em.Leftovers((base,), ())
    assert not base.exists()


def test_unrecognised_directories_are_kept(tmp_path: Path) -> None:
    temp = tmp_path / "tmp"
    temp.mkdir()
    unmarked = temp / f"{em.WORKSPACE_PREFIX}starting"
    unmarked.mkdir()
    foreign = _abandoned(temp, "foreign", tool="autre-outil")
    remote = _abandoned(temp, "remote", host="autre-machine")
    unrelated = temp / "etape_a_ancien"
    unrelated.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "témoin").write_text("x", encoding="utf-8")
    stale = _abandoned(temp, "stale")
    _symlink(temp / f"{em.WORKSPACE_PREFIX}link", outside)
    leftovers = em.clean_stale_workspaces(temp)
    assert leftovers.removed == (stale,)
    reasons = {path.name: reason for path, reason in leftovers.kept}
    assert reasons.pop(unmarked.name).startswith("sans marqueur, récent")
    assert reasons == {
        foreign.name: "marqueur d'un autre outil",
        remote.name: "créé sur une autre machine ('autre-machine') : verrou non vérifiable",
        f"{em.WORKSPACE_PREFIX}link": "pas un répertoire ordinaire",
    }
    for kept in (unmarked, foreign, remote, unrelated):
        assert kept.is_dir()
    assert _tree_state(outside) == {"témoin": b"x"}


def test_a_campaign_cleans_abandoned_workspaces_first(
    demo: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    temp = tmp_path / "tmp"
    temp.mkdir()
    stale = _abandoned(temp, "stale")
    (result,) = _run(demo, _mutant(), temp_root=temp)
    assert result.outcome is em.Outcome.KILLED
    assert f"copie d'une campagne interrompue supprimée : {stale}" in capsys.readouterr().out
    assert list(temp.iterdir()) == []


def test_verify_opened_detects_a_replaced_file(tmp_path: Path) -> None:
    """Le descripteur ouvert doit désigner le fichier présent au chemin contrôlé."""
    (tmp_path / "d").mkdir()
    target = tmp_path / "d" / "f.yaml"
    target.write_text("a\n", encoding="utf-8")
    other = tmp_path / "d" / "g.yaml"
    other.write_text("b\n", encoding="utf-8")
    fd = os.open(target, os.O_RDONLY)
    try:
        em._verify_opened(fd, tmp_path, ["d", "f.yaml"])  # même fichier : accepté
        # Le chemin désigne un autre fichier que l'objet ouvert (Windows interdit de
        # remplacer un fichier ouvert : on compare donc à un autre chemin).
        with pytest.raises(em.PathRefusalError) as refusal:
            em._verify_opened(fd, tmp_path, ["d", "g.yaml"])
        assert refusal.value.cause is em.PathCause.REDIRECT
    finally:
        os.close(fd)


def test_verify_opened_refuses_a_directory(tmp_path: Path) -> None:
    if sys.platform == "win32":
        _skip("os.open refuse un répertoire")
    (tmp_path / "d").mkdir()
    fd = os.open(tmp_path / "d", os.O_RDONLY)
    try:
        with pytest.raises(em.PathRefusalError, match="n'est pas un fichier"):
            em._verify_opened(fd, tmp_path, ["d"])
    finally:
        os.close(fd)


@pytest.mark.parametrize(
    "name",
    [
        "validation/results/etape_a_mutations.txt",
        "validation/results/etape_a_mutations",
        "validation/Results/etape_a_mutations.yaml",
        "validation/etape_a_mutations.yaml",
        "ailleurs.yaml",
    ],
)
def test_write_results_writes_nothing_that_results_path_refuses(tmp_path: Path, name: str) -> None:
    root = tmp_path / "repo"
    (root / "validation" / "results").mkdir(parents=True)
    with pytest.raises(em.PathRefusalError):
        em.write_results({"mutants": []}, root / name, root)
    assert _tree_state(tmp_path) == {}


# --- Revue de 14 h 24 UTC : causes exactes, répertoires sans marqueur, fermeture ------


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_results_directory_replaced_by_a_file_is_not_called_a_link(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    """`ENOTDIR` sans aucun lien : `validation/results` devenu un fichier ordinaire."""
    _mode(monkeypatch, secure)
    root, outside = _results_repo(tmp_path)
    results = root / "validation" / "results"
    real_check = em.results_path

    def check_then_replace(path: Path, root: Path = em.REPO) -> Path:
        checked: Path = real_check(path, root)
        results.rmdir()
        results.write_bytes(b"fichier ordinaire\n")
        return checked

    monkeypatch.setattr(em, "results_path", check_then_replace)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.write_results({"mutants": []}, results / "etape_a_mutations.yaml", root)
    assert refusal.value.cause is em.PathCause.NOT_A_DIRECTORY
    assert "lien" not in str(refusal.value)
    assert results.read_bytes() == b"fichier ordinaire\n"
    assert _tree_state(outside) == {"témoin.yaml": "témoin: 1\n".encode()}


@pytest.mark.parametrize("secure", _secure_modes())
def test_a_results_file_replaced_by_a_directory_is_named_as_such(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, secure: bool
) -> None:
    _mode(monkeypatch, secure)
    root, _ = _results_repo(tmp_path)
    target = root / "validation" / "results" / "etape_a_mutations.yaml"
    real_check = em.results_path

    def check_then_replace(path: Path, root: Path = em.REPO) -> Path:
        checked: Path = real_check(path, root)
        target.mkdir()
        return checked

    monkeypatch.setattr(em, "results_path", check_then_replace)
    with pytest.raises(em.PathRefusalError) as refusal:
        em.write_results({"mutants": []}, target, root)
    assert refusal.value.cause is em.PathCause.NOT_A_FILE
    assert target.is_dir() and list(target.iterdir()) == []


def test_diagnose_reports_a_reverted_change_as_a_redirection(tmp_path: Path) -> None:
    (tmp_path / "d").mkdir()
    (tmp_path / "d" / "f.yaml").write_bytes(b"")
    refusal = em._diagnose(tmp_path, ["d", "f.yaml"], OSError(20, "Not a directory"))
    assert refusal.cause is em.PathCause.REDIRECT


def test_is_link_under_a_regular_file_is_a_refusal_not_an_oserror(tmp_path: Path) -> None:
    """Comportement voulu : jamais d'`OSError` brut, jamais « pas un lien » par défaut."""
    (tmp_path / "file").write_bytes(b"x")
    with pytest.raises(em.PathRefusalError) as refusal:
        em._is_link(tmp_path / "file" / "child")
    assert refusal.value.cause is em.PathCause.NOT_A_DIRECTORY
    assert em._is_link(tmp_path / "absent" / "child") is False  # simplement absent


def test_is_link_on_an_unreadable_entry_is_a_refusal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def denied(path: Any) -> Any:
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(em.os, "lstat", denied)
    with pytest.raises(em.PathRefusalError) as refusal:
        em._is_link(tmp_path)
    assert refusal.value.cause is em.PathCause.INACCESSIBLE


def test_results_under_a_regular_file_are_refused_with_the_right_cause(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    root.mkdir()
    (root / "validation").write_bytes(b"pas un repertoire")
    with pytest.raises(em.PathRefusalError) as refusal:
        em.results_path(root / "validation" / "results" / "etape_a_mutations.yaml", root)
    assert refusal.value.cause is em.PathCause.NOT_A_DIRECTORY


def _age(entries: Any) -> None:
    """Vieillit des répertoires de deux heures (l'horloge de fichiers de Windows est grossière)."""
    past = time.time() - 7200
    for entry in entries:
        os.utime(entry, (past, past))


def _unmarked(temp: Path, name: str, *, lock: bool = True, extra: bool = False) -> Path:
    """Répertoire d'une instance morte entre `mkdtemp` et l'écriture du marqueur."""
    entry = temp / f"{em.WORKSPACE_PREFIX}{name}"
    entry.mkdir()
    if lock:
        (entry / em.WORKSPACE_LOCK).write_bytes(b"0")
    if extra:
        (entry / "pristine").mkdir()
    return entry


def test_an_old_unmarked_workspace_is_removed_only_if_safe(tmp_path: Path) -> None:
    temp = tmp_path / "tmp"
    temp.mkdir()
    bare = _unmarked(temp, "bare", lock=False)
    locked_free = _unmarked(temp, "lockfree")
    unknown = _unmarked(temp, "unknown", extra=True)
    held = _unmarked(temp, "held")
    fd = os.open(held / em.WORKSPACE_LOCK, os.O_RDWR | getattr(os, "O_BINARY", 0))
    try:
        assert em._lock(fd)
        recent = em.clean_stale_workspaces(temp)
        assert recent.removed == ()
        assert all("récent" in reason for _, reason in recent.kept if _ != unknown)
        _age(temp.iterdir())
        old = em.clean_stale_workspaces(temp)
        assert sorted(old.removed) == sorted([bare, locked_free])
        reasons = {path.name: reason for path, reason in old.kept}
        assert reasons == {
            unknown.name: "sans marqueur, contenu inconnu",
            held.name: "instance active",
        }
        em._unlock(fd)
    finally:
        os.close(fd)
    assert unknown.is_dir() and held.is_dir()


def test_a_failing_removal_never_masks_the_original_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def failing(entry: Path) -> None:
        raise OSError(32, "fichier utilisé par un autre processus (simulé)")

    monkeypatch.setattr(em, "_remove_entry", failing)
    with pytest.raises(ValueError, match="erreur d'origine"), em.workspace(tmp_path) as base:
        (base / "pristine").mkdir()
        raise ValueError("erreur d'origine")
    assert f"conservé, marqué, supprimé au prochain lancement : {base}" in capsys.readouterr().err
    assert (base / em.WORKSPACE_MARKER).is_file()
    monkeypatch.undo()
    assert em.clean_stale_workspaces(tmp_path) == em.Leftovers((base,), ())


def test_a_failing_final_removal_leaves_an_unmarked_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def failing(path: Any, *args: Any, **kwargs: Any) -> None:
        raise OSError(32, "répertoire utilisé (simulé)")

    with em.workspace(tmp_path) as base:
        monkeypatch.setattr(em.os, "rmdir", failing)
    assert "conservé sans marqueur, supprimé au prochain lancement" in capsys.readouterr().err
    monkeypatch.undo()
    assert base.is_dir() and list(base.iterdir()) == []
    assert em.clean_stale_workspaces(tmp_path).kept[0][1].startswith("sans marqueur, récent")
    _age([base])
    assert em.clean_stale_workspaces(tmp_path).removed == (base,)


def test_the_marker_is_removed_before_the_lock_is_released(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Un nettoyage lancé à l'instant où le propriétaire libère son verrou ne supprime rien."""
    real_unlock = em._unlock
    seen: list[Any] = []

    def unlock_then_clean(fd: int) -> None:
        real_unlock(fd)
        if not seen:
            seen.append(em.clean_stale_workspaces(tmp_path))

    with em.workspace(tmp_path):
        monkeypatch.setattr(em, "_unlock", unlock_then_clean)
    (concurrent,) = seen
    assert concurrent.removed == ()


def test_the_marker_is_read_again_once_the_lock_is_held(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Propriétaire qui termine entre la lecture du marqueur et la prise du verrou."""
    entry = _abandoned(tmp_path, "closing")
    real_lock = em._lock

    def owner_finishes_then_lock(fd: int) -> bool:
        (entry / em.WORKSPACE_MARKER).unlink(missing_ok=True)
        result: bool = real_lock(fd)
        return result

    monkeypatch.setattr(em, "_lock", owner_finishes_then_lock)
    leftovers = em.clean_stale_workspaces(tmp_path)
    assert leftovers.removed == ()
    assert leftovers.kept == ((entry, "instance en cours de fermeture"),)
    assert entry.is_dir()


def test_apply_mutant_never_creates_a_file(
    demo: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Seul `write_results` ouvre avec `create=True` ; `apply_mutant` jamais."""
    calls: list[bool] = []
    real_open = em.open_confined

    def recording(top: Path, parts: Any, flags: int, **kw: Any) -> int:
        calls.append(kw["create"])
        fd: int = real_open(top, parts, flags, **kw)
        return fd

    monkeypatch.setattr(em, "open_confined", recording)
    copy = em.make_copy(demo, tmp_path / "copy")
    em.apply_mutant(copy, _catalogue(_mutant()).mutants[0])
    assert calls == [False]
    tree = ast.parse(EXECUTOR.read_text(encoding="utf-8"))
    creators = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and ast.unparse(node.func) == "open_confined"
        and any(k.arg == "create" and ast.unparse(k.value) == "True" for k in node.keywords)
    ]
    assert len(creators) == 1
    writer = next(
        n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == "write_results"
    )
    assert creators[0] in list(ast.walk(writer))


def test_an_unrelated_open_error_is_not_disguised(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Erreur sans rapport avec un changement de chemin : propagée telle quelle."""
    (tmp_path / "d").mkdir()
    (tmp_path / "d" / "f.yaml").write_bytes(b"")
    real_open = os.open

    def denied(path: Any, flags: int, *args: Any, **kwargs: Any) -> int:
        if str(path).endswith("f.yaml"):
            raise PermissionError(13, "Permission denied")
        return real_open(path, flags, *args, **kwargs)

    monkeypatch.setattr(em.os, "open", denied)
    with pytest.raises(PermissionError):
        em.open_confined(tmp_path, ["d", "f.yaml"], os.O_RDONLY, create=False, secure_dirs=False)


# --- Revue de 15 h 03 UTC : signalement, ancêtres, âge négatif ----------------------


def _ascii_stderr(monkeypatch: pytest.MonkeyPatch) -> io.BytesIO:
    """Console stricte en ASCII (le cas d'une console cp1252 devant un caractère hors table)."""
    raw = io.BytesIO()
    stream = io.TextIOWrapper(raw, encoding="ascii", errors="strict", write_through=True)
    monkeypatch.setattr(em.sys, "stderr", stream)
    return raw


def test_a_report_on_an_ascii_console_never_masks_the_original_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    temp = tmp_path / "répertoire_ü–"
    temp.mkdir()
    raw = _ascii_stderr(monkeypatch)

    def failing(entry: Path) -> None:
        raise OSError(32, "fichier utilisé (simulé)")

    monkeypatch.setattr(em, "_remove_entry", failing)
    with pytest.raises(ValueError, match="erreur d'origine"), em.workspace(temp) as base:
        (base / "pristine").mkdir()
        raise ValueError("erreur d'origine")
    written = raw.getvalue().decode("ascii")
    assert "r\\xe9pertoire de travail conserv\\xe9" in written
    assert "r\\xe9pertoire_\\xfc\\u2013" in written  # chemin échappé, non perdu


def test_a_report_on_a_broken_stream_is_abandoned_silently_not_raised(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    class Broken(io.StringIO):
        def write(self, text: str) -> int:
            raise RuntimeError("flux inutilisable")

    em._report("message", Broken())  # ne lève pas


def test_is_link_climbs_to_the_first_existing_ancestor(tmp_path: Path) -> None:
    """`a/b/c` avec `a` fichier ordinaire : `NOT_A_DIRECTORY`, jamais « absent »."""
    (tmp_path / "a").write_bytes(b"fichier")
    with pytest.raises(em.PathRefusalError) as refusal:
        em._is_link(tmp_path / "a" / "b" / "c")
    assert refusal.value.cause is em.PathCause.NOT_A_DIRECTORY
    (tmp_path / "d").mkdir()
    assert em._is_link(tmp_path / "d" / "b" / "c") is False  # simple absence


def test_is_link_climbs_ancestors_with_the_windows_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Sous Windows, `a/b/c` avec `a` fichier donne `FileNotFoundError` : simulé ici."""
    (tmp_path / "a").write_bytes(b"fichier")
    real_lstat = os.lstat

    def windows_lstat(path: Any) -> Any:
        try:
            return real_lstat(path)
        except NotADirectoryError as error:
            raise FileNotFoundError(2, "Le chemin d'accès spécifié est introuvable") from error

    monkeypatch.setattr(em.os, "lstat", windows_lstat)
    with pytest.raises(em.PathRefusalError) as refusal:
        em._is_link(tmp_path / "a" / "b" / "c")
    assert refusal.value.cause is em.PathCause.NOT_A_DIRECTORY


def test_a_future_dated_unmarked_directory_stays_recent(tmp_path: Path) -> None:
    """Horloge de fichiers en avance : âge négatif, donc « récent », donc conservé."""
    entry = _unmarked(tmp_path, "future")
    future = time.time() + 7200
    os.utime(entry, (future, future))
    for min_age in (em.UNMARKED_MIN_AGE, 0.0):
        leftovers = em.clean_stale_workspaces(tmp_path, unmarked_min_age=min_age)
        assert leftovers.removed == ()
        ((path, reason),) = leftovers.kept
        assert path == entry and reason.startswith("sans marqueur, récent (-")
    assert entry.is_dir()


# --- Étape A4.2 : fichier de données mutable, gardes du code, cas paramétrés --------
# Arbitrages de Firas du 29 novembre 2026 : Q-A42-1 a, Q-A42-3 a, Q-A42-6 a.

DATA_FILE = "src/pepforge/residues/data/structure_geometry.yaml"

DATA_YAML = """\
# Données de démonstration (mini-dépôt), sans valeur scientifique.
reference:
  bound: 4.0
"""

GUARDED_SOURCE = '''\
"""Code de démonstration : une garde interne et une lecture de données."""

from pathlib import Path

import yaml

DATA = Path(__file__).parent / "residues" / "data" / "structure_geometry.yaml"


def checked(value: int) -> int:
    assert value >= 0, "garde : valeur négative"
    return value


def bound() -> float:
    return float(yaml.safe_load(DATA.read_text(encoding="utf-8"))["reference"]["bound"])


def square(value: int) -> int:
    return value * value
'''

GUARDED_TESTS = """\
import pytest

from pepforge.guarded import bound, checked, square


def test_checked_accepts_zero():
    assert checked(0) == 0


def test_checked_refuses_negative():
    with pytest.raises(AssertionError, match="garde"):
        checked(-1)


def test_bound():
    assert bound() == 4.0


@pytest.mark.parametrize("value, expected", [(1, 1), (2, 4), (3, 9)])
def test_square(value, expected):
    assert square(value) == expected
"""


@pytest.fixture
def guarded_demo(demo: Path) -> Path:
    data = demo / DATA_FILE
    data.parent.mkdir(parents=True)
    data.write_text(DATA_YAML, encoding="utf-8")
    (demo / "src" / "pepforge" / "guarded.py").write_text(GUARDED_SOURCE, encoding="utf-8")
    (demo / "tests" / "test_guarded.py").write_text(GUARDED_TESTS, encoding="utf-8")
    return demo


def _data_mutant(**fields: Any) -> Any:
    base = _mutant(
        id="Y-01",
        file=DATA_FILE,
        original="bound: 4.0",
        replacement="bound: 4.5",
        tests=["tests/test_guarded.py::test_bound"],
    )
    base.update(fields)
    return base


def test_the_only_mutable_data_file_is_accepted() -> None:
    assert {DATA_FILE} == set(em.MUTABLE_DATA)
    (mutant,) = _catalogue(_data_mutant()).mutants
    assert mutant.file == DATA_FILE


@pytest.mark.parametrize(
    "path",
    [
        "src/pepforge/residues/data/covalent_geometry.yaml",  # autre fichier de données
        "src/pepforge/residues/data/standard_amino_acids.yaml",
        "src/pepforge/residues/data/Structure_geometry.yaml",  # casse
        "src/pepforge/residues/data/STRUCTURE_GEOMETRY.YAML",
        "src/pepforge/residues/data/structure_geometry.yml",  # extension voisine
        "src/pepforge/residues/data/structure_geometry.yaml/",  # composante vide
        "src/pepforge/residues/data",  # répertoire
        "src/pepforge/residues/data/../data/structure_geometry.yaml",  # remontée
        "src\\pepforge\\residues\\data\\structure_geometry.yaml",  # barre inverse
        "/src/pepforge/residues/data/structure_geometry.yaml",  # absolu
        "tests/data/structure_geometry.yaml",  # hors de src/
        "src/pepforge/structure_geometry.yaml",  # même nom, autre répertoire
    ],
)
def test_any_other_data_path_is_refused(path: str) -> None:
    with pytest.raises(em.CatalogueError, match="sont mutables"):
        _catalogue(_data_mutant(file=path))


def test_a_mutated_data_value_is_killed_by_its_test(guarded_demo: Path) -> None:
    before = em.snapshot(guarded_demo)
    (result,) = _run(guarded_demo, _data_mutant())
    assert result.outcome is em.Outcome.KILLED
    assert result.failing == ("tests/test_guarded.py::test_bound",)
    assert em.snapshot(guarded_demo) == before
    assert (guarded_demo / DATA_FILE).read_text(encoding="utf-8") == DATA_YAML


@pytest.mark.parametrize(
    "replacement", ["bound: [4.0", "bound: 4.0\n  bound: : :", "bound: {4.0", "\tbound: 4.0"]
)
def test_an_unreadable_mutated_yaml_is_invalid(guarded_demo: Path, replacement: str) -> None:
    (result,) = _run(guarded_demo, _data_mutant(replacement=replacement))
    assert result.outcome is em.Outcome.INVALID
    assert result.detail.startswith("Y-01 : YAML muté illisible (")
    assert result.failing == ()
    assert result.outcome not in em.DETECTED


def test_an_unreadable_yaml_is_never_written_to_the_copy(
    guarded_demo: Path, tmp_path: Path
) -> None:
    copy = em.make_copy(guarded_demo, tmp_path / "copy")
    (mutant,) = _catalogue(_data_mutant(replacement="bound: [4.0")).mutants
    with pytest.raises(em.UnreadableDataError, match="YAML muté illisible"):
        em.apply_mutant(copy, mutant)
    assert (copy / DATA_FILE).read_text(encoding="utf-8") == DATA_YAML


def test_a_python_file_is_never_checked_as_yaml(guarded_demo: Path, tmp_path: Path) -> None:
    """Le contrôle YAML ne vise que `MUTABLE_DATA` : un `.py` muté reste traité par pytest."""
    copy = em.make_copy(guarded_demo, tmp_path / "copy")
    (mutant,) = _catalogue(_mutant(original="DEMO = True", replacement="DEMO = [True")).mutants
    em.apply_mutant(copy, mutant)
    assert "DEMO = [True" in (copy / "src" / "pepforge" / "__init__.py").read_text(encoding="utf-8")


def test_the_data_file_gets_the_same_isolation_checks(guarded_demo: Path, tmp_path: Path) -> None:
    outside = tmp_path / "outside.yaml"
    outside.write_text(DATA_YAML, encoding="utf-8")
    (guarded_demo / DATA_FILE).unlink()
    _symlink(guarded_demo / DATA_FILE, outside)
    catalogue = _catalogue(_data_mutant())
    (problem,) = em.check_sync(catalogue, guarded_demo)
    assert "lien symbolique" in problem
    with pytest.raises(em.IsolationError):
        em.apply_mutant(guarded_demo, catalogue.mutants[0])
    assert outside.read_text(encoding="utf-8") == DATA_YAML


def test_a_missing_data_file_is_reported(guarded_demo: Path) -> None:
    (guarded_demo / DATA_FILE).unlink()
    (problem,) = em.check_sync(_catalogue(_data_mutant()), guarded_demo)
    assert f"[{em.PathCause.ABSENT.value}]" in problem


def test_an_assertion_raised_in_src_is_a_guard_not_a_detection(guarded_demo: Path) -> None:
    mutant = _mutant(
        id="GUARD",
        file="src/pepforge/guarded.py",
        original="    return value\n",
        replacement="    assert value > 0, 'garde : zéro'\n    return value\n",
        tests=["tests/test_guarded.py::test_checked_accepts_zero"],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.CRASHED
    assert result.detail == em.GUARD_DETAIL
    assert result.detail != em.CRASH_DETAIL
    assert result.failing == ("tests/test_guarded.py::test_checked_accepts_zero",)


def test_the_plugin_records_the_guard_of_the_code(guarded_demo: Path, tmp_path: Path) -> None:
    copy = em.make_copy(guarded_demo, tmp_path / "copy")
    source = copy / "src" / "pepforge" / "guarded.py"
    source.write_text(
        GUARDED_SOURCE.replace(
            "    return value\n", "    assert False, 'garde'\n    return value\n"
        ),
        encoding="utf-8",
    )
    report = em.run_pytest(
        copy,
        ["tests/test_guarded.py::test_checked_accepts_zero"],
        plugins=em.write_guard(tmp_path),
        timeout=60,
    )
    (entry,) = report.tests
    assert (entry.outcome, entry.exception, entry.relevant, entry.guard) == (
        "failed",
        "AssertionError",
        False,
        True,
    )
    assert report.guard_failures() == ("tests/test_guarded.py::test_checked_accepts_zero",)
    assert report.relevant_failures() == ()


@pytest.mark.parametrize(
    ("ident", "original", "replacement"),
    [
        # Garde supprimée : `pytest.raises(AssertionError)` ne voit rien (« DID NOT RAISE »).
        ("NO_RAISE", '    assert value >= 0, "garde : valeur négative"\n', ""),
        # Message changé : la correspondance de `pytest.raises(match=…)` échoue.
        ("NO_MATCH", "garde : valeur négative", "valeur négative"),
    ],
)
def test_an_assertion_expected_by_pytest_raises_is_still_a_detection(
    guarded_demo: Path, ident: str, original: str, replacement: str
) -> None:
    mutant = _mutant(
        id=ident,
        file="src/pepforge/guarded.py",
        original=original,
        replacement=replacement,
        tests=["tests/test_guarded.py::test_checked_refuses_negative"],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.KILLED
    assert result.failing == ("tests/test_guarded.py::test_checked_refuses_negative",)


def test_an_assertion_in_the_test_itself_is_still_killed(guarded_demo: Path) -> None:
    mutant = _mutant(
        id="ASSERT",
        file="src/pepforge/guarded.py",
        original="return value * value",
        replacement="return value + value",
        tests=["tests/test_guarded.py::test_square"],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.KILLED


def test_the_failed_parametrised_case_is_named(guarded_demo: Path) -> None:
    """Q-A42-6 a : désignation au niveau de la fonction, rapport au niveau du cas."""
    mutant = _mutant(
        id="PARAM",
        file="src/pepforge/guarded.py",
        original="return value * value",
        replacement="return value * value if value != 3 else 0",
        tests=["tests/test_guarded.py::test_square"],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.KILLED
    assert result.failing == ("tests/test_guarded.py::test_square[3-9]",)
    document = em.results_document([result], guarded_demo, 0.0)
    assert document["mutants"][0]["failing"] == ["tests/test_guarded.py::test_square[3-9]"]


def test_main_prints_the_failed_parametrised_case(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    result = em.MutantResult(
        "PARAM", em.Outcome.KILLED, "désigné", ("tests/test_guarded.py::test_square[3-9]",)
    )
    catalogue = em.Catalogue(stage=em.Stage.A4_3, subset=("tests/x.py",), mutants=())
    monkeypatch.setattr(em, "load_catalogue", lambda path: catalogue)
    monkeypatch.setattr(em, "check_sync", lambda catalogue: [])
    monkeypatch.setattr(em, "campaign", lambda *a, **k: [result])
    written: list[Any] = []
    monkeypatch.setattr(em, "write_results", lambda document, output: written.append(document))
    assert em.main([]) == 0
    assert "tests/test_guarded.py::test_square[3-9]" in capsys.readouterr().out
    assert written and written[0]["mutants"][0]["failing"] == [
        "tests/test_guarded.py::test_square[3-9]"
    ]


@pytest.mark.parametrize(
    ("failing", "guards", "expected"),
    [
        (("a",), set(), "échecs par exception hors assertion seulement"),
        (("a",), {"a"}, "arrêté par une garde du code (assertion levée dans src/)"),
        (
            ("a", "b"),
            {"b"},
            "arrêté par une garde du code (assertion levée dans src/) pour 1 test(s) ; "
            "échecs par exception hors assertion seulement pour les autres",
        ),
    ],
)
def test_the_crash_label_separates_guards_from_ordinary_crashes(
    failing: tuple[str, ...], guards: set[str], expected: str
) -> None:
    assert em.crash_detail(failing, guards) == expected


def test_a_guard_met_only_in_the_subset_is_named(guarded_demo: Path) -> None:
    """La garde rencontrée au second passage (sous-ensemble) est nommée elle aussi."""
    mutant = _mutant(
        id="GUARD_SUBSET",
        file="src/pepforge/guarded.py",
        original="    return value\n",
        replacement="    assert value > 0, 'garde : zéro'\n    return value\n",
        tests=["tests/test_guarded.py::test_bound"],
    )
    catalogue = em.parse_catalogue(
        {
            "stage": "A4.3",
            "subset": ["tests/test_demo.py", "tests/test_guarded.py"],
            "mutants": [mutant],
        }
    )
    (result,) = em.campaign(catalogue, guarded_demo, timeout=60)
    assert result.outcome is em.Outcome.CRASHED
    assert result.detail == em.GUARD_DETAIL
    assert result.failing == ("tests/test_guarded.py::test_checked_accepts_zero",)


def _guard_namespace(monkeypatch: pytest.MonkeyPatch, root: Path) -> dict[str, Any]:
    monkeypatch.setenv(em.ROOT_ENV, str(root))
    namespace: dict[str, Any] = {"__name__": "etape_a_guard_test"}
    exec(compile(em.GUARD_SOURCE, "etape_a_guard.py", "exec"), namespace)
    return namespace


def _excinfo(path: Path | None, error: type[BaseException]) -> Any:
    frames = [] if path is None else [SimpleNamespace(path=path)]
    return SimpleNamespace(
        traceback=frames,
        errisinstance=lambda kind: issubclass(error, kind),
    )


@pytest.mark.parametrize(
    ("where", "error", "expected"),
    [
        ("copy/src/pepforge/guarded.py", AssertionError, (False, True)),  # garde du code
        ("copy/src/pepforge/sub/deep.py", AssertionError, (False, True)),
        ("copy/tests/test_guarded.py", AssertionError, (True, False)),  # assertion du test
        ("site/_pytest/raises.py", AssertionError, (False, False)),  # aucune frame de la copie
        ("other/src/pepforge/guarded.py", AssertionError, (False, False)),  # src/ d'ailleurs
        ("copy/tests/test_guarded.py", ValueError, (False, False)),  # crash ordinaire
        ("copy/src/pepforge/guarded.py", ValueError, (False, False)),
        (None, AssertionError, (False, False)),  # frame introuvable : jamais détecté
    ],
)
def test_the_innermost_frame_decides_the_guard(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    where: str | None,
    error: type[BaseException],
    expected: tuple[bool, bool],
) -> None:
    """Q-A42-3 a : seule la frame la plus interne compte, et seule celle de `src/`."""
    namespace = _guard_namespace(monkeypatch, tmp_path / "copy")
    report = SimpleNamespace(when="call", failed=True)
    path = None if where is None else tmp_path / where
    assert namespace["_classify"](report, _excinfo(path, error)) == expected


def test_only_the_innermost_frame_counts(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    namespace = _guard_namespace(monkeypatch, tmp_path)
    report = SimpleNamespace(when="call", failed=True)
    excinfo = _excinfo(tmp_path / "tests" / "test_x.py", AssertionError)
    excinfo.traceback = [
        SimpleNamespace(path=tmp_path / "tests" / "test_x.py"),
        SimpleNamespace(path=tmp_path / "src" / "pepforge" / "x.py"),
    ]
    assert namespace["_classify"](report, excinfo) == (False, True)
    excinfo.traceback.reverse()
    assert namespace["_classify"](report, excinfo) == (True, False)


def test_a_passing_or_setup_report_is_never_relevant(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    namespace = _guard_namespace(monkeypatch, tmp_path)
    excinfo = _excinfo(tmp_path / "tests" / "t.py", AssertionError)
    for report in (
        SimpleNamespace(when="call", failed=False),
        SimpleNamespace(when="setup", failed=True),
    ):
        assert namespace["_classify"](report, excinfo) == (False, False)
    assert namespace["_classify"](SimpleNamespace(when="call", failed=True), None) == (
        False,
        False,
    )


@pytest.mark.parametrize(
    ("frames", "expected"),
    [
        # Test, puis pytest (« DID NOT RAISE », `match` en échec) : détection.
        (["copy/tests/test_x.py", "site/_pytest/raises.py"], (True, False)),
        # Test, src/, puis dépendance tierce qui affirme : garde du code.
        (["copy/tests/test_x.py", "copy/src/pepforge/x.py", "site/dep.py"], (False, True)),
        # Test, helper de tests/ : détection.
        (["copy/tests/test_x.py", "copy/tests/helpers.py"], (True, False)),
        # Test qui appelle directement une dépendance qui affirme : détection par le test.
        (["copy/tests/test_x.py", "site/dep.py"], (True, False)),
        # src/ qui appelle un helper ailleurs dans src/ : garde.
        (["copy/tests/test_x.py", "copy/src/a.py", "copy/src/b.py"], (False, True)),
    ],
)
def test_frames_outside_the_copy_are_skipped(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    frames: list[str],
    expected: tuple[bool, bool],
) -> None:
    """Revue de Firas du 29 novembre 2026 (18 h 01 UTC) : dépendance appelée depuis src/."""
    namespace = _guard_namespace(monkeypatch, tmp_path / "copy")
    excinfo = _excinfo(None, AssertionError)
    excinfo.traceback = [SimpleNamespace(path=tmp_path / frame) for frame in frames]
    report = SimpleNamespace(when="call", failed=True)
    assert namespace["_classify"](report, excinfo) == expected


GUARD_CASES_SOURCE = """\
import fakedep


def guarded(value):
    assert value >= 0, "garde : valeur négative"
    return value


def via_dependency(value):
    return fakedep.check(value)
"""

GUARD_CASES_TESTS = """\
import pytest

from helpers import assert_equal
from pepforge.cases import guarded, via_dependency


def test_raises_catches_the_guard():
    with pytest.raises(AssertionError, match="garde"):
        guarded(-1)


def test_raises_without_the_guard():
    with pytest.raises(AssertionError, match="garde"):
        guarded(1)


def test_helper_assertion():
    assert_equal(guarded(2), 3)


def test_dependency_assertion_from_src():
    assert via_dependency(-1) == -1


def test_guard_assertion_from_src():
    assert guarded(-1) == -1
"""


def test_the_three_cases_of_the_review_of_18h01(demo: Path, tmp_path: Path) -> None:
    """pytest.raises sur une garde de src/, helper de tests/, dépendance tierce appelée par src/."""
    copy = em.make_copy(demo, tmp_path / "copy")
    (copy / "src" / "pepforge" / "cases.py").write_text(GUARD_CASES_SOURCE, encoding="utf-8")
    (copy / "tests" / "helpers.py").write_text(
        "def assert_equal(value, expected):\n    assert value == expected\n", encoding="utf-8"
    )
    (copy / "tests" / "conftest.py").write_text(
        "import pathlib, sys\n\nsys.path.insert(0, str(pathlib.Path(__file__).parent))\n",
        encoding="utf-8",
    )
    (copy / "tests" / "test_cases.py").write_text(GUARD_CASES_TESTS, encoding="utf-8")
    (tmp_path / "plugins").mkdir()
    plugins = em.write_guard(tmp_path / "plugins")
    # Dépendance tierce hors de la copie, sur PYTHONPATH comme le greffon.
    (plugins / "fakedep.py").write_text(
        "def check(value):\n    assert value >= 0, 'fakedep'\n    return value\n", encoding="utf-8"
    )
    report = em.run_pytest(copy, ["tests/test_cases.py"], plugins=plugins, timeout=60)
    seen = {t.nodeid.split("::")[1]: (t.outcome, t.relevant, t.guard) for t in report.tests}
    assert seen == {
        "test_raises_catches_the_guard": ("passed", False, False),
        "test_raises_without_the_guard": ("failed", True, False),  # DID NOT RAISE : détection
        "test_helper_assertion": ("failed", True, False),  # helper de tests/ : détection
        "test_dependency_assertion_from_src": ("failed", False, True),  # garde du code
        "test_guard_assertion_from_src": ("failed", False, True),  # garde du code
    }


def test_a_guard_beside_a_detection_is_kept_in_the_results(guarded_demo: Path) -> None:
    """Comme F2-28 : un test désigné arrêté par une garde, un autre qui détecte."""
    mutant = _mutant(
        id="MIXED",
        file="src/pepforge/guarded.py",
        original='assert value >= 0, "garde : valeur négative"',
        replacement='assert value > 0, "zéro refusé"',
        tests=[
            "tests/test_guarded.py::test_checked_accepts_zero",
            "tests/test_guarded.py::test_checked_refuses_negative",
        ],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.KILLED
    assert result.failing == ("tests/test_guarded.py::test_checked_refuses_negative",)
    assert result.guarded == ("tests/test_guarded.py::test_checked_accepts_zero",)
    document = em.results_document([result], guarded_demo, 0.0)
    assert document["mutants"][0]["guarded"] == ["tests/test_guarded.py::test_checked_accepts_zero"]


# --- Étape A4.3 : traçabilité (conditions 2 et 3 de Firas, 29 novembre 2026) -------


def test_the_results_record_every_version_and_duration(demo: Path) -> None:
    results = _run(demo, _mutant())
    document = em.results_document(results, demo, 12.34)
    assert set(document["versions"]) == {"python", "pytest", "gemmi", "PyYAML"}
    assert all(document["versions"].values())
    assert document["versions"]["pytest"] == pytest.__version__
    assert document["versions"]["PyYAML"] == yaml.__version__
    assert document["seconds"] == 12.3
    assert document["platform"] == sys.platform and document["platform_detail"]
    assert document["mutants"][0]["seconds"] > 0
    assert document["third_party_watched"]["packages"] == ["gemmi", "yaml"]


def test_the_plugin_and_the_executor_watch_the_same_packages(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    namespace = _guard_namespace(monkeypatch, tmp_path)
    assert namespace["THIRD_PARTY"] == em.THIRD_PARTY == ("gemmi", "yaml")
    assert all(namespace["_THIRD_PARTY_DIRS"][name] for name in em.THIRD_PARTY)


def test_a_crossed_third_party_frame_is_named(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    namespace = _guard_namespace(monkeypatch, tmp_path / "copy")
    namespace["_THIRD_PARTY_DIRS"] = {"gemmi": [tmp_path / "site" / "gemmi"], "yaml": []}
    excinfo = _excinfo(None, ValueError)
    excinfo.traceback = [
        SimpleNamespace(path=tmp_path / "copy" / "tests" / "test_x.py"),
        SimpleNamespace(path=tmp_path / "site" / "gemmi" / "__init__.py"),
    ]
    assert namespace["_third_party"](excinfo) == ["gemmi"]
    excinfo.traceback = excinfo.traceback[:1]
    assert namespace["_third_party"](excinfo) == []
    assert namespace["_third_party"](None) == []


def test_a_failure_through_pyyaml_is_reported(guarded_demo: Path) -> None:
    mutant = _mutant(
        id="YAML_CROSS",
        file="src/pepforge/guarded.py",
        original='yaml.safe_load(DATA.read_text(encoding="utf-8"))',
        replacement='yaml.safe_load("reference: [")',
        tests=["tests/test_guarded.py::test_bound"],
    )
    (result,) = _run(guarded_demo, mutant)
    assert result.outcome is em.Outcome.CRASHED  # erreur de PyYAML, pas une assertion
    assert result.third_party == (("tests/test_guarded.py::test_bound", ("yaml",)),)
    document = em.results_document([result], guarded_demo, 0.0)
    assert document["mutants"][0]["third_party"] == {"tests/test_guarded.py::test_bound": ["yaml"]}


def test_a_failure_without_third_party_frames_reports_none(guarded_demo: Path) -> None:
    (result,) = _run(guarded_demo, _data_mutant())
    assert result.outcome is em.Outcome.KILLED
    assert result.third_party == ()


def test_a_third_party_crossing_seen_only_in_the_subset_is_reported(guarded_demo: Path) -> None:
    mutant = _mutant(
        id="YAML_SUBSET",
        file="src/pepforge/guarded.py",
        original='yaml.safe_load(DATA.read_text(encoding="utf-8"))',
        replacement='yaml.safe_load("reference: [")',
        tests=["tests/test_guarded.py::test_checked_accepts_zero"],
    )
    catalogue = em.parse_catalogue(
        {
            "stage": "A4.3",
            "subset": ["tests/test_demo.py", "tests/test_guarded.py"],
            "mutants": [mutant],
        }
    )
    (result,) = em.campaign(catalogue, guarded_demo, timeout=60)
    assert result.outcome is em.Outcome.CRASHED
    assert result.third_party == (("tests/test_guarded.py::test_bound", ("yaml",)),)


def test_the_console_counts_only_executed_defects() -> None:
    """Libellé demandé par Firas (29 novembre 2026, 20 h 07 UTC) : 103/108, pas 103/111."""
    results = (
        [em.MutantResult(f"K{i}", em.Outcome.KILLED, "") for i in range(103)]
        + [em.MutantResult(f"S{i}", em.Outcome.SURVIVED, "") for i in range(5)]
        + [em.MutantResult(f"E{i}", em.Outcome.EQUIVALENT, "") for i in range(3)]
    )
    assert em.detection_line(103, results) == "103/108 exécutés (3 équivalents non exécutés)"
    unavailable = [*results, em.MutantResult("N", em.Outcome.NOT_EVALUABLE, "")]
    assert em.detection_line(103, unavailable) == (
        "103/108 exécutés (3 équivalents non exécutés), 1 non évaluables"
    )


# --- A4.4 : comparaison de deux fichiers de résultats (Q-A44-1 à Q-A44-10) ---------

REFERENCE_RESULTS = REPO / "validation" / "results" / "etape_a_mutations.yaml"
DISPATCH = REPO / ".github" / "workflows" / "etape-a-mutations.yml"


def _entry(mutant_id: str, outcome: str = "killed", **fields: Any) -> dict[str, Any]:
    entry: dict[str, Any] = {
        "id": mutant_id,
        "outcome": outcome,
        "detail": "test désigné en échec sur une assertion",
        "failing": ["tests/test_a.py::test_one"],
        "guarded": [],
        "third_party": {},
        "seconds": 0.5,
    }
    entry.update(fields)
    return entry


def _doc(*entries: dict[str, Any], **header: Any) -> dict[str, Any]:
    document: dict[str, Any] = {
        "commit": "a" * 40,
        "platform": "linux",
        "platform_detail": "Linux",
        "python": "3.13.18",
        "versions": {"python": "3.13.18", "pytest": "9.1.1", "gemmi": "0.7.5", "PyYAML": "6.0.3"},
        "seconds": 80.1,
        "mutants": list(entries),
    }
    document.update(header)
    return document


def _fields(differences: list[Any]) -> list[tuple[str, str, bool]]:
    return [(d.id, d.field, d.blocking) for d in differences]


def test_the_reference_results_compared_with_themselves_have_no_difference() -> None:
    reference = em.load_results(REFERENCE_RESULTS)
    assert len(reference["mutants"]) == 111
    assert em.compare_results(reference, reference) == []


def test_an_outcome_difference_is_blocking() -> None:
    differences = em.compare_results(
        _doc(_entry("F1-01")), _doc(_entry("F1-01", "survived", failing=[]))
    )
    assert _fields(differences) == [("F1-01", "outcome", True)]
    assert (differences[0].left, differences[0].right) == ("killed", "survived")


@pytest.mark.parametrize("side", ["left", "right"])
def test_a_defect_present_on_one_side_only_is_blocking(side: str) -> None:
    both, one = _doc(_entry("F1-01"), _entry("F1-02")), _doc(_entry("F1-01"))
    left, right = (one, both) if side == "left" else (both, one)
    differences = em.compare_results(left, right)
    assert _fields(differences) == [("F1-02", "présence", True)]
    assert {differences[0].left, differences[0].right} == {"présent", "absent"}


def test_other_failing_tests_with_the_same_outcome_are_presented_without_blocking() -> None:
    left = _doc(_entry("F1-01", failing=["tests/test_a.py::test_one"]))
    right = _doc(_entry("F1-01", failing=["tests/test_a.py::test_two"]))
    assert _fields(em.compare_results(left, right)) == [("F1-01", "failing", False)]


def test_the_order_of_failing_tests_is_not_a_difference() -> None:
    names = ["tests/test_a.py::test_one", "tests/test_a.py::test_two"]
    left = _doc(_entry("F1-01", failing=names))
    right = _doc(_entry("F1-01", failing=names[::-1]))
    assert em.compare_results(left, right) == []


def test_a_killed_elsewhere_difference_is_named_as_such() -> None:
    left = _doc(_entry("F1-01", "killed_elsewhere", failing=["tests/test_b.py::test_x"]))
    right = _doc(_entry("F1-01", "killed_elsewhere", failing=["tests/test_b.py::test_y"]))
    assert _fields(em.compare_results(left, right)) == [("F1-01", "killed_elsewhere", False)]


def test_a_guarded_difference_is_presented_without_blocking() -> None:
    left = _doc(_entry("F2-28", guarded=["tests/test_a.py::test_guard"]))
    right = _doc(_entry("F2-28", guarded=[]))
    differences = em.compare_results(left, right)
    assert _fields(differences) == [("F2-28", "guarded", False)]
    assert differences[0].right == "—"


def test_a_third_party_difference_is_presented_without_blocking() -> None:
    left = _doc(_entry("F1-01"))
    right = _doc(_entry("F1-01", third_party={"tests/test_a.py::test_one": ["gemmi"]}))
    differences = em.compare_results(left, right)
    assert _fields(differences) == [("F1-01", "third_party", False)]
    assert "gemmi" in differences[0].right


def test_another_motive_for_an_equivalent_is_blocking() -> None:
    left = _doc(_entry("EQ-01", "equivalent", detail="motif A", failing=[]))
    right = _doc(_entry("EQ-01", "equivalent", detail="motif B", failing=[]))
    assert _fields(em.compare_results(left, right)) == [("EQ-01", "detail", True)]


def test_durations_commit_and_platform_are_never_compared_and_versions_only_reported() -> None:
    left = _doc(_entry("F1-01", seconds=0.5))
    right = _doc(
        _entry("F1-01", seconds=9.9),
        commit="b" * 40,
        platform="win32",
        platform_detail="Windows-2022",
        seconds=900.0,
        versions={"python": "3.13.9", "pytest": "9.1.1", "gemmi": "0.7.5", "PyYAML": "6.0.3"},
    )
    differences = em.compare_results(left, right)
    assert _fields(differences) == [("(en-tête)", "version python", False)]
    assert (differences[0].left, differences[0].right) == ("3.13.18", "3.13.9")


@pytest.mark.parametrize(
    ("windows", "linux"),
    [
        ("tests\\test_a.py::test_one", "tests/test_a.py::test_one"),
        ("tests\\sub\\test_a.py::Test::test_one[x]", "tests/sub/test_a.py::Test::test_one[x]"),
    ],
)
def test_windows_separators_are_normalized(windows: str, linux: str) -> None:
    assert em.normalize_nodeid(windows) == linux
    left = _doc(_entry("F1-01", failing=[windows]))
    right = _doc(_entry("F1-01", failing=[linux]))
    assert em.compare_results(left, right) == []


@pytest.mark.parametrize(
    ("escaped", "plain"),
    [
        ("tests/t.py::test_x[seuil \\xe9]", "tests/t.py::test_x[seuil é]"),
        ("tests/t.py::test_x[\\u03c9 sans source]", "tests/t.py::test_x[ω sans source]"),
        ("tests/t.py::test_x[\\U0001d70e]", "tests/t.py::test_x[\U0001d70e]"),
        ("tests/t.py::test_x[é]", "tests/t.py::test_x[é]"),  # NFD contre NFC
    ],
)
def test_non_ascii_parameter_ids_are_normalized(escaped: str, plain: str) -> None:
    """Condition 3 de Firas (29 novembre 2026, 21 h 06 UTC) : \\xe9, ω échappé ou non."""
    assert em.normalize_nodeid(escaped) == em.normalize_nodeid(plain) == plain
    left = _doc(_entry("F5-02", failing=[escaped]))
    right = _doc(_entry("F5-02", failing=[plain]))
    assert em.compare_results(left, right) == []


def test_normalization_never_merges_distinct_cases() -> None:
    assert em.normalize_nodeid("tests/t.py::test_x[\\xe9]") != em.normalize_nodeid(
        "tests/t.py::test_x[e]"
    )
    # Hors des crochets, rien n'est décodé : un nom de fonction reste tel quel.
    assert em.normalize_nodeid("tests/t.py::test_\\xe9") == "tests/t.py::test_\\xe9"
    left = _doc(_entry("F5-02", failing=["tests/t.py::test_x[\\xe9]"]))
    right = _doc(_entry("F5-02", failing=["tests/t.py::test_x[e]"]))
    assert _fields(em.compare_results(left, right)) == [("F5-02", "failing", False)]


@pytest.mark.parametrize(
    "mutants",
    [
        [_entry("F1-01"), _entry("F1-01")],
        [{"outcome": "killed"}],
        [{"id": "F1-01"}],
    ],
    ids=["doublon", "sans identifiant", "sans issue"],
)
def test_a_malformed_results_file_is_refused(mutants: list[dict[str, Any]]) -> None:
    with pytest.raises(em.CatalogueError):
        em.compare_results(_doc(*mutants), _doc(_entry("F1-01")))


def _write_results(path: Path, document: dict[str, Any]) -> Path:
    path.write_text(yaml.safe_dump(document, allow_unicode=True), encoding="utf-8")
    return path


def test_the_compare_option_exit_codes_and_writes_nothing(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    same = _write_results(tmp_path / "a.yaml", _doc(_entry("F1-01")))
    other_tests = _write_results(
        tmp_path / "b.yaml", _doc(_entry("F1-01", failing=["tests/test_a.py::test_two"]))
    )
    other_outcome = _write_results(tmp_path / "c.yaml", _doc(_entry("F1-01", "survived")))
    before = sorted((p.name, p.stat().st_mtime_ns) for p in tmp_path.iterdir())
    assert em.main(["--compare", str(same), str(same)]) == 0
    assert "0 écarts bloquants, 0 écarts à présenter" in capsys.readouterr().out
    assert em.main(["--compare", str(same), str(other_tests)]) == 3
    assert "à présenter" in capsys.readouterr().out
    assert em.main(["--compare", str(same), str(other_outcome)]) == 1
    assert "BLOQUANT" in capsys.readouterr().out
    assert em.main(["--compare", str(same), str(tmp_path / "absent.yaml")]) == 2
    assert "comparaison impossible" in capsys.readouterr().out
    assert sorted((p.name, p.stat().st_mtime_ns) for p in tmp_path.iterdir()) == before


def test_the_ci_results_files_are_accepted_by_the_executor() -> None:
    for name in ("etape_a_mutations_linux_ci.yaml", "etape_a_mutations_windows.yaml"):
        path = REPO / "validation" / "results" / name
        assert em.results_path(path) == path


def test_the_dispatch_workflow_is_manual_read_only_and_pinned_to_the_reference() -> None:
    """Arbitrages Q-A44-1 à Q-A44-3 et conditions 2 et 4 de Firas (21 h 06 UTC)."""
    text = DISPATCH.read_text(encoding="utf-8")
    workflow = yaml.safe_load(text)
    assert workflow[True] == {"workflow_dispatch": None}  # « on » : lancement manuel seul
    assert workflow["permissions"] == {"contents": "read"}
    assert "secrets." not in text
    job = workflow["jobs"]["campagne"]
    matrix = {e["os"]: e["results"] for e in job["strategy"]["matrix"]["include"]}
    assert matrix == {
        "ubuntu-latest": "etape_a_mutations_linux_ci.yaml",
        "windows-latest": "etape_a_mutations_windows.yaml",
    }
    assert REFERENCE_RESULTS.name not in matrix.values()
    versions = em.load_results(REFERENCE_RESULTS)["versions"]
    exact = next(s for s in job["steps"] if s.get("id") == "exact")
    assert exact["with"]["python-version"] == versions["python"]
    install = next(s for s in job["steps"] if s.get("name") == "Versions installées")["run"]
    for name in ("pytest", "gemmi", "PyYAML"):
        assert f'"{name}=={versions[name]}"' in install
    campaign = next(s for s in job["steps"] if s.get("name") == "Campagne")["run"]
    assert "--timeout" not in campaign and "--network" not in campaign
    # Remarque 2 de Firas (A4.4b) : `pip freeze` dans le journal (tee) et dans l'artifact.
    assert 'pip freeze | tee "$RUNNER_TEMP/pip-freeze.txt"' in install
    upload = next(
        s for s in job["steps"] if str(s.get("uses", "")).startswith("actions/upload-artifact")
    )
    assert "${{ runner.temp }}/pip-freeze.txt" in upload["with"]["path"].splitlines()


@pytest.mark.parametrize(
    ("written", "value"),
    [
        ("tests/t.py::test_x[a\\\\xe9b]", "tests/t.py::test_x[a\\xe9b]"),
        ("tests/t.py::test_x[\\\\u03c9]", "tests/t.py::test_x[\\u03c9]"),
        ("tests/t.py::test_x[\\\\\\xe9]", "tests/t.py::test_x[\\é]"),
        ("tests/t.py::test_x[C:\\\\tmp]", "tests/t.py::test_x[C:\\tmp]"),
        ("tests/t.py::test_x[a\\tb]", "tests/t.py::test_x[a\tb]"),  # tabulation écrite par pytest
    ],
)
def test_a_literal_backslash_written_by_pytest_is_never_decoded_as_an_escape(
    written: str, value: str
) -> None:
    """Remarque 1 de Firas (29 novembre 2026, 22 h 13 UTC), corrigée en A4.4b.

    pytest écrit une barre oblique inverse littérale « \\\\ » : `a\\\\xe9b` désigne le
    texte `a\\xe9b` (quatre caractères après `a`), jamais `a\\éb`. Ce cas ne se produit
    pas avec le catalogue actuel (aucun « \\\\ » dans les trois fichiers de résultats),
    mais la normalisation doit le traiter juste.
    """
    assert em.normalize_nodeid(written) == value
    escaped_e = "tests/t.py::test_x[a\\xe9b]"  # « aéb » écrit par pytest
    assert em.normalize_nodeid("tests/t.py::test_x[a\\\\xe9b]") != em.normalize_nodeid(escaped_e)
