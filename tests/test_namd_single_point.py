"""Tests de M7.2a : énergie en point unique de NAMD, peptide libre dans le vide (étape X1).

Construits sur les journaux **réels** de NAMD 3.0.3 relevés en M7.2a.0 avec la table des
réglages acceptée par Firas le 15 décembre 2026 (`tests/data/engines/m7_2a/releves/`, copies
octet pour octet, SHA-256 contrôlés) : lecture du bloc STRUCTURE SUMMARY seul (piège
« SUMMARY OF PARAMETERS »), un `FAIL` par catégorie de NAMD, verdict de `energy.single_point`.

Le test V (`test_v_*`, marqueur `external`) compare la sortie de PepForge à celle des scripts
écrits à la main hors de PepForge (`tests/reference/test_v_m7_2a/`, relus et acceptés par
Firas) : égalité des chaînes imprimées ; une différence est un échec, jamais un ajustement.
"""

from __future__ import annotations

import dataclasses
import hashlib
import os
import re
import shutil
from collections.abc import Callable
from decimal import Decimal
from functools import cache
from pathlib import Path
from typing import TypeVar

import pytest
import yaml

import pepforge.engines.namd_single_point as sp_module
from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import CONTROLS, NAMD_OPTION, audit, unavailable
from pepforge.config import InputRoute, PrepConfig, SimulationGoal, ValidationLevel
from pepforge.core.protonation import ProtonationResult
from pepforge.core.structure import Structure
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_single_point import (
    CONFIG_NAME,
    NAMD_LOG,
    OUTPUT_DIR,
    PRM_NAME,
    SinglePointRun,
    load_single_point_table,
    non_finite_columns,
    read_namd_log,
    run_single_point,
    write_namd_config,
)
from pepforge.engines.namd_tools import NamdToolchain, RunStatus, RunVerdict, classify_output
from pepforge.engines.psf import read_psf
from pepforge.engines.psfgen import OUTPUT_PDB, OUTPUT_PSF, parameter_source
from pepforge.exceptions import (
    ConfigurationError,
    QualityCheckError,
    ReferenceDataError,
    StructureFormatError,
)
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.base import ParameterSet
from pepforge.forcefields.charmm36m import frozen_file_sha256
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.io import parse_sequence
from pepforge.pipeline.script_expectations import MISSING_PARAMETERS
from pepforge.pipeline.single_point_checks import (
    ENERGY_SINGLE_POINT,
    expected_counts,
    judge_single_point,
    with_namd_parameters,
)
from pepforge.pipeline.stage import StageContext, run_stage
from pepforge.pipeline.stages import ProtonationStage
from pepforge.pipeline.topology_checks import (
    NAMD_NOT_REQUESTED,
    TOPOLOGY_CHECKS,
    TOPOLOGY_CONTROLS,
    DeclaredFiles,
    TopologyInput,
    TopologyStage,
    stage_checks,
)
from pepforge.report.journal import Journal

HERE = Path(__file__).parent
DATA = HERE / "data" / "engines" / "m7_2a"
RELEVES = DATA / "releves"
TEST_V = HERE / "reference" / "test_v_m7_2a"
PEPTIDES = HERE / "data" / "engines" / "m7_0" / "peptides"
TOPPAR = HERE.parent / "src" / "pepforge" / "forcefields" / "data" / "charmm36m"
RTF = TOPPAR / "top_all36_prot.rtf"
PRM = TOPPAR / "par_all36m_prot.prm"
LINUX = "Linux-x86_64-multicore"
FREE = SimulationGoal.FREE_PEPTIDE
LEVEL1 = ValidationLevel.NUMERIC_COHERENCE

T = TypeVar("T")

CASES = {1: "H-GGG-OH", 10: "Ac-RGDS-NH2", 12: "Ac-GGG-NHMe"}


def _outcome(call: Callable[[], T]) -> tuple[T | None, BaseException | None]:
    try:
        return call(), None
    except Exception as error:  # le type est jugé par l'assertion du test
        return None, error


def _text(name: str) -> str:
    return (RELEVES / f"{name}.log").read_text(encoding="utf-8")


def _verdict(name: str) -> RunVerdict:
    returncode = int((RELEVES / f"{name}.rc").read_text(encoding="ascii").strip())
    return classify_output("namd3", returncode, _text(name), RELEVES / f"{name}.log")


def _run(name: str) -> SinglePointRun:
    verdict = _verdict(name)
    if verdict.status is not RunStatus.PASS:
        return SinglePointRun(verdict, outputs={})
    return SinglePointRun(verdict, log=read_namd_log(_text(name)), outputs={})


def _config(level: ValidationLevel = LEVEL1) -> PrepConfig:
    return PrepConfig(ph=7.4, protonation={}, goal=FREE, validation_level=level)


@cache
def _protonated(sequence: str) -> ProtonationResult:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(config=_config(), workdir=Path("."))
    return ProtonationStage().run(peptide, context)


@cache
def _parameters(sequence: str) -> ParameterSet:
    return Charmm36mAdapter().parametrize(_protonated(sequence))


@cache
def _expected(sequence: str) -> ExpectedTopology:
    return expected_topology(_parameters(sequence), read_rtf(RTF))


@cache
def _structure(sequence: str, conformation: str) -> Structure:
    return (
        PeptideBuilder(
            conformation, _protonated(sequence), proline_puckers=None, rotamers=RotamerPolicy.rule()
        )
        .construct(parse_sequence(sequence, notation="one_letter"), Journal())
        .structure
    )


def _psf_charge(case: int) -> Decimal:
    return read_psf(PEPTIDES / f"cas{case:02d}.psf").net_charge


# ------------------------------------------------------------------- données versionnées


@pytest.mark.parametrize("folder", [DATA, TEST_V])
def test_versioned_logs_match_their_sha256(folder: Path) -> None:
    for line in (folder / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split(maxsplit=1)
        content = (folder / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(content).hexdigest() == digest, name


# ------------------------------------------------------------------------ configuration


def test_settings_table_equals_the_m7_2a0_relevés_line_for_line(tmp_path: Path) -> None:
    """La configuration écrite porte les réglages des relevés de M7.2a.0 (cas01_a.namd), dans
    le même ordre ; seuls changent les noms de fichiers.

    Une seule ligne s'y ajoute depuis M10.1, `seed 7`, juste après `temperature 0` : la graine
    déclarée avec sa source dans `namd_single_point.yaml` (arbitrage de Firas du 23 décembre
    2026, Q-M10.0-3 (a)). Le relevé de M7.2a.0 n'est pas retouché — c'est un relevé, pas une
    attente — et l'ajout est écrit ici, à sa place, pour que la comparaison reste ligne à ligne.
    """
    namd = write_namd_config(
        tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters")
    )
    written = [
        line.split()
        for line in namd.config.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    relevé = [line.split() for line in (RELEVES / "cas01_a.namd").read_text().splitlines()]
    renamed = {
        "cas01.psf": OUTPUT_PSF,
        "cas01.pdb": OUTPUT_PDB,
        "sp_cas01_a": f"{OUTPUT_DIR}/point_unique",
    }
    relevé = [[renamed.get(w, w) for w in words] for words in relevé]
    relevé.insert(relevé.index(["temperature", "0"]) + 1, ["seed", "7"])
    assert written == relevé
    assert namd.parameters == tmp_path / PRM_NAME
    assert namd.parameters_sha256 == hashlib.sha256(PRM.read_bytes()).hexdigest()
    assert (tmp_path / OUTPUT_DIR).is_dir()


def test_config_never_writes_1_4scaling_and_cites_each_source(tmp_path: Path) -> None:
    text = write_namd_config(
        tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters")
    ).config.read_text(encoding="utf-8")
    assert not re.search(r"^1-4scaling", text, re.MULTILINE | re.IGNORECASE)
    lines = text.splitlines()
    for setting in load_single_point_table().settings:
        index = next(i for i, line in enumerate(lines) if line.split()[:1] == [setting.keyword])
        assert lines[index - 1].startswith(f"# {setting.keyword} : "), setting.keyword
        assert lines[index].split() == [setting.keyword, setting.value]
    assert "temperature        0" in lines
    assert sum(line.startswith("# limitation : ") for line in lines) == 3


def test_parameter_copy_with_another_sha256_is_refused(tmp_path: Path) -> None:
    changed = tmp_path / "autre.prm"
    changed.write_bytes(PRM.read_bytes() + b"\n")
    _, error = _outcome(
        lambda: write_namd_config(
            tmp_path / "w", OUTPUT_PSF, OUTPUT_PDB, changed, frozen_file_sha256("parameters")
        )
    )
    assert type(error) is ReferenceDataError
    assert "différent de la valeur figée" in str(error)


def test_frozen_sha256_of_an_undeclared_role_is_named() -> None:
    _, error = _outcome(lambda: frozen_file_sha256("inconnu"))
    assert type(error) is ReferenceDataError
    assert "'inconnu' non déclaré" in str(error)


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        (lambda raw: raw["settings"].append(dict(raw["settings"][0])), "mot-clé en double"),
        (
            lambda raw: raw["settings"].append(
                {"keyword": "1-4scaling", "value": "1.0", "source": "x"}
            ),
            "1-4scaling n'est jamais écrit",
        ),
        (lambda raw: raw["settings"][0].update(source=" "), "réglage sans source"),
        (lambda raw: raw.pop("judged_counts"), "entrée mal formée"),
    ],
)
def test_malformed_settings_table_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    edit: Callable[[dict[str, object]], object],
    message: str,
) -> None:
    raw = yaml.safe_load(sp_module.DATA_FILE.read_text(encoding="utf-8"))
    edit(raw)
    path = tmp_path / "table.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    monkeypatch.setattr(sp_module, "DATA_FILE", path)
    load_single_point_table.cache_clear()
    try:
        _, error = _outcome(load_single_point_table)
    finally:
        load_single_point_table.cache_clear()
    assert type(error) is ReferenceDataError
    assert message in str(error)


# ---------------------------------------------------------------------- lecture du journal


def test_counts_are_read_in_structure_summary_only_never_summary_of_parameters() -> None:
    """Point 4 de l'accord M7.2a.0 (Firas, 15 décembre 2026) : le journal porte les deux
    blocs ; « Info: 132 BONDS » et « Info: 370 ANGLES » (entrées du .prm) précèdent le bloc
    STRUCTURE SUMMARY et ne sont jamais lus comme des comptes."""
    text = _text("cas01_a")
    parameters = text.index("Info: SUMMARY OF PARAMETERS:")
    structure = text.index("Info: STRUCTURE SUMMARY:")
    assert parameters < text.index("Info: 132 BONDS") < text.index("Info: 370 ANGLES") < structure
    log = read_namd_log(text)
    assert log.counts["BONDS"] == 23 and log.counts["ANGLES"] == 39
    assert {k: log.counts[k] for k in expected_counts(_expected("H-GGG-OH"))} == {
        "ATOMS": 24,
        "BONDS": 23,
        "ANGLES": 39,
        "DIHEDRALS": 47,
        "IMPROPERS": 5,
        "CROSSTERMS": 1,
    }
    assert log.total_charge == "2.23517e-08"
    assert log.energy_columns()["TOTAL"] == "70.5359"


def test_without_structure_summary_the_parameter_block_is_never_read() -> None:
    text = _text("cas01_a").replace("Info: STRUCTURE SUMMARY:", "Info: AUTRE BLOC:")
    _, error = _outcome(lambda: read_namd_log(text))
    assert type(error) is StructureFormatError
    assert "0 blocs « STRUCTURE SUMMARY »" in str(error)


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        (
            "Info: STRUCTURE SUMMARY:",
            "Info: STRUCTURE SUMMARY:\nInfo: STRUCTURE SUMMARY:",
            "2 blocs",
        ),
        ("Info: *****************************", "Info: (fin retirée)", "sans fin"),
        ("Info: TOTAL CHARGE = 2.23517e-08 e", "Info: (charge retirée)", "TOTAL CHARGE"),
        ("Info: 23 BONDS", "Info: 23 BONDS\nInfo: 23 BONDS", "compte BONDS en double"),
        ("ETITLE:", "XTITLE:", "ETITLE: ou ENERGY: absente"),
        ("ENERGY:       0", "ENERGY:       1", "hors du pas 0"),
    ],
)
def test_malformed_log_is_a_named_error(old: str, new: str, message: str) -> None:
    text = _text("cas01_a")
    assert old in text
    _, error = _outcome(lambda: read_namd_log(text.replace(old, new, 1)))
    assert type(error) is StructureFormatError
    assert message in str(error)


def test_two_energy_lines_are_refused_for_run_0() -> None:
    text = _text("cas01_a")
    line = next(x for x in text.splitlines() if x.startswith("ENERGY:"))
    _, error = _outcome(lambda: read_namd_log(text.replace(line, f"{line}\n{line}")))
    assert type(error) is StructureFormatError
    assert "2 lignes ENERGY:" in str(error)


@pytest.mark.parametrize("value", ["nan", "inf", "-inf", "NaN", "abc"])
def test_non_finite_energy_column_is_named(value: str) -> None:
    log = read_namd_log(_text("cas01_a"))
    energy = list(log.energy)
    energy[log.etitle.index("ELECT")] = value
    assert non_finite_columns(dataclasses.replace(log, energy=tuple(energy))) == [f"ELECT={value}"]


def test_column_count_differing_from_etitle_is_named() -> None:
    """Campagne M7.2a.1, C12 (arbitrage de Firas du 15 décembre 2026) : sans la garde, `zip`
    strict lèverait une `ValueError` non nommée ; aucune exception n'est admise."""
    log = read_namd_log(_text("cas01_a"))
    bad, error = _outcome(
        lambda: non_finite_columns(dataclasses.replace(log, energy=log.energy[:-1]))
    )
    assert error is None, f"{type(error).__name__} : {error}"
    assert bad == ["14 colonnes pour 15 titres"]


def test_two_etitle_lines_are_refused_for_run_0() -> None:
    """Campagne M7.2a.1, C08 : garde « une seule ligne ETITLE: », comme pour ENERGY:."""
    text = _text("cas01_a")
    line = next(x for x in text.splitlines() if x.startswith("ETITLE:"))
    _, error = _outcome(lambda: read_namd_log(text.replace(line, f"{line}\n{line}")))
    assert type(error) is StructureFormatError
    assert "2 lignes ETITLE: (une seule attendue pour run 0)" in str(error)


# ------------------------------------------------------------ verdict de energy.single_point


def test_pass_on_the_real_log_reports_lines_without_judging_them() -> None:
    result = judge_single_point(_run("cas01_a"), _expected("H-GGG-OH"), _psf_charge(1))
    assert result.check_id == ENERGY_SINGLE_POINT and result.status is Status.PASS, result.message
    assert result.details["ENERGY"].startswith("ENERGY:       0         7.0363")
    assert result.details["ETITLE"].split()[1:3] == ["TS", "BOND"]
    assert "CMAP" in result.details["DIHED"]
    assert "non interprétés" in result.details["KINETIC"]
    unjudged = result.details["lignes_non_jugées"].split(" | ")
    assert "Info: 0 EXCLUSIONS" in unjudged and "Info: TOTAL MASS = 189.173 amu" in unjudged
    assert not any(line.startswith(("Info: 24 ATOMS", "Info: TOTAL CHARGE")) for line in unjudged)


@pytest.mark.parametrize(("case", "log"), [(1, "cas01_a"), (10, "cas10_a")])
def test_the_relevés_pass_against_their_expected_topology(case: int, log: str) -> None:
    result = judge_single_point(_run(log), _expected(CASES[case]), _psf_charge(case))
    assert result.status is Status.PASS, result.message


def test_counts_differing_from_the_expected_topology_fail_by_name() -> None:
    result = judge_single_point(_run("cas01_a"), _expected("Ac-RGDS-NH2"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert "ATOMS 24 relu, 63 attendu" in result.message
    assert "CROSSTERMS 1 relu, 3 attendu" in result.message


def test_one_missing_count_fails_as_absent() -> None:
    run = _run("cas01_a")
    assert run.log is not None
    counts = {k: v for k, v in run.log.counts.items() if k != "CROSSTERMS"}
    changed = dataclasses.replace(run, log=dataclasses.replace(run.log, counts=counts))
    result = judge_single_point(changed, _expected("H-GGG-OH"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert result.message.endswith("CROSSTERMS absent relu, 1 attendu")


@pytest.mark.parametrize(
    ("charge", "ok"), [(Decimal("0.001"), True), (Decimal("0.0011"), False), (Decimal(1), False)]
)
def test_total_charge_is_compared_to_the_psf_within_the_tolerance(
    charge: Decimal, ok: bool
) -> None:
    result = judge_single_point(_run("cas01_a"), _expected("H-GGG-OH"), charge)
    assert (result.status is Status.PASS) is ok, result.message
    if not ok:
        assert "TOTAL CHARGE 2.23517e-08 relu" in result.message
        assert "tolérance 0.001" in result.message


@pytest.mark.parametrize("value", ["nan", "garbage"])
def test_unreadable_total_charge_fails(value: str) -> None:
    run = _run("cas01_a")
    assert run.log is not None
    changed = dataclasses.replace(run, log=dataclasses.replace(run.log, total_charge=value))
    result = judge_single_point(changed, _expected("H-GGG-OH"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert f"TOTAL CHARGE {value} relu" in result.message


def test_non_finite_column_fails_the_control() -> None:
    run = _run("cas01_a")
    assert run.log is not None
    energy = ("0", "nan", *run.log.energy[2:])
    changed = dataclasses.replace(run, log=dataclasses.replace(run.log, energy=energy))
    result = judge_single_point(changed, _expected("H-GGG-OH"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert "colonnes ENERGY: non finies ou illisibles : BOND=nan" in result.message


@pytest.mark.parametrize(
    ("log", "category"),
    [
        ("E12_parametres_absents", "input_missing"),
        ("E13_liaison_sans_parametre", "missing_parameters"),
        ("E14_cmap_sans_parametre", "missing_parameters"),
        ("E15_pdb_trop_court", "atom_count_mismatch"),
        ("E17_psf_format_charmm", "psf_format"),
        ("E18_option_obsolete", "unexpected_warning"),
        ("temperature_absente_cas01", "tool_crash"),
    ],
)
def test_one_fail_per_namd_category_with_code_line_and_log(log: str, category: str) -> None:
    """Un `FAIL` par catégorie, sur le journal de l'erreur provoquée (M7.0, rejouée en
    M7.2a.0) : catégorie, code, ligne exacte, journal ; fichiers non vérifiés par NAMD."""
    run = _run(log)
    result = judge_single_point(run, _expected("Ac-GGG-NHMe"), _psf_charge(12))
    assert result.status is Status.FAIL
    assert result.details["catégorie"] == category
    assert result.details["code"] == str(run.verdict.returncode)
    assert result.details["ligne"] == run.verdict.line
    assert result.details["journal"] == str(RELEVES / f"{log}.log")
    assert "fichiers conservés, non vérifiés par NAMD" in result.message


def test_e16_pdb_in_another_order_is_not_caught_by_namd() -> None:
    """E16 (fait de M7.0, rejoué en M7.2a.0) : NAMD lit en silence un `.pdb` dans un autre
    ordre ; ses comptes sont justes. La garde est la relecture de psfgen (E16 de M7.1), et
    PepForge ne donne à NAMD que le `.pdb` écrit par psfgen."""
    result = judge_single_point(
        _run("E16_pdb_autre_ordre"), _expected("Ac-GGG-NHMe"), _psf_charge(12)
    )
    assert result.status is Status.PASS


def test_skipped_namd_is_a_named_not_executed_fail() -> None:
    skipped = RunVerdict("namd3", RunStatus.SKIPPED, reason="outil absent : non déclaré")
    result = judge_single_point(SinglePointRun(skipped), _expected("H-GGG-OH"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert result.message.endswith(
        "non exécuté : namd3 : SKIPPED ; outil absent : non déclaré, aucun journal NAMD produit"
    )


def test_unreadable_pass_log_fails_never_repaired() -> None:
    run = SinglePointRun(_verdict("cas01_a"), read_error="StructureFormatError : x")
    result = judge_single_point(run, _expected("H-GGG-OH"), _psf_charge(1))
    assert result.status is Status.FAIL
    assert "journal NAMD illisible : StructureFormatError : x" in result.message


@pytest.mark.parametrize(
    ("log", "status"),
    [("E13_liaison_sans_parametre", Status.FAIL), ("E14_cmap_sans_parametre", Status.FAIL)],
)
def test_namd_missing_parameters_also_fails_script_missing_parameters(
    log: str, status: Status
) -> None:
    passed = CheckResult(MISSING_PARAMETERS, Status.PASS, "aucun terme sans entrée")
    run = _run(log)
    result = with_namd_parameters(passed, run)
    assert result.status is status
    assert result.message.endswith(f"NAMD : ligne « {run.verdict.line} »")


@pytest.mark.parametrize("log", ["cas01_a", "E15_pdb_trop_court", "E18_option_obsolete"])
def test_other_namd_verdicts_never_change_script_missing_parameters(log: str) -> None:
    passed = CheckResult(MISSING_PARAMETERS, Status.PASS, "aucun terme sans entrée")
    result = with_namd_parameters(passed, _run(log))
    assert result.status is Status.PASS and result.message == passed.message
    assert result.details["verdict_NAMD"] == _verdict(log).describe()


def test_script_missing_parameters_without_namd_says_so() -> None:
    passed = CheckResult(MISSING_PARAMETERS, Status.PASS, "aucun terme sans entrée")
    result = with_namd_parameters(passed, None)
    assert result.status is Status.PASS
    assert result.details["verdict_NAMD"] == "NAMD non lancé (M7.2a)"


# ------------------------------------------------------------------ écrivain et lancement


def test_single_point_without_option_launches_nothing(tmp_path: Path) -> None:
    _, error = _outcome(lambda: NamdWriter().single_point(tmp_path))
    assert type(error) is ConfigurationError
    assert "option désactivée" in str(error)


def _fake_namd(monkeypatch: pytest.MonkeyPatch, log: str, outputs: bool = True) -> list[list[str]]:
    calls: list[list[str]] = []

    def run(self: NamdToolchain, tool: str, args: list[str], cwd: Path, name: str) -> RunVerdict:
        calls.append([tool, *args])
        assert not (cwd / name).exists(), "ancien journal non retiré"
        assert not any((cwd / OUTPUT_DIR).iterdir()), "anciennes sorties non retirées"
        shutil.copyfile(RELEVES / f"{log}.log", cwd / name)
        if outputs:
            (cwd / OUTPUT_DIR / "point_unique.coor").write_bytes(b"coor")
        return dataclasses.replace(_verdict(log), log=cwd / name)

    monkeypatch.setattr(NamdToolchain, "run", run)
    return calls


def test_run_single_point_launches_once_with_p1_and_clears_old_outputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    write_namd_config(tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))
    (tmp_path / NAMD_LOG).write_text("ancien", encoding="utf-8")
    (tmp_path / OUTPUT_DIR / "point_unique.vel").write_bytes(b"ancien")
    calls = _fake_namd(monkeypatch, "cas01_a")
    run = run_single_point(NamdToolchain(platform=LINUX, namd3=tmp_path / "namd3"), tmp_path)
    assert calls == [["namd3", "+p1", CONFIG_NAME]]
    assert run.verdict.status is RunStatus.PASS and run.log is not None
    assert run.outputs == {f"{OUTPUT_DIR}/point_unique.coor": hashlib.sha256(b"coor").hexdigest()}


def test_run_single_point_unreadable_pass_log_is_reported(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    write_namd_config(tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))

    def fake(self: NamdToolchain, tool: str, args: list[str], cwd: Path, name: str) -> RunVerdict:
        (cwd / name).write_text("journal tronqué\n", encoding="utf-8")
        return RunVerdict("namd3", RunStatus.PASS, returncode=0, log=cwd / name)

    monkeypatch.setattr(NamdToolchain, "run", fake)
    run = run_single_point(NamdToolchain(platform=LINUX, namd3=tmp_path / "namd3"), tmp_path)
    assert run.log is None
    assert run.read_error is not None and run.read_error.startswith("StructureFormatError")


# ------------------------------------------------------------------------ étape du pipeline


def test_level_0_never_requests_the_single_point() -> None:
    assert stage_checks(ValidationLevel.FILE_CONFORMITY) == TOPOLOGY_CHECKS
    ids = [c.check_id for c in stage_checks(LEVEL1)]
    assert ids == [*TOPOLOGY_CONTROLS, ENERGY_SINGLE_POINT]


def _data(sequence: str) -> TopologyInput:
    return TopologyInput(
        _structure(sequence, "alpha_helix"), _protonated(sequence), _parameters(sequence)
    )


def test_level_1_without_option_fails_not_executed(tmp_path: Path) -> None:
    context = StageContext(config=_config(), workdir=tmp_path)
    with pytest.raises(QualityCheckError):
        run_stage(TopologyStage(NamdWriter()), _data("Ac-RGDS-NH2"), context, stage_checks(LEVEL1))
    produced = {r.check_id: r for r in context.check_results[TopologyStage.name]}
    energy = produced[ENERGY_SINGLE_POINT]
    assert energy.status is Status.FAIL
    assert energy.message.endswith(
        "non exécuté : option psfgen et NAMD désactivée, aucun journal NAMD produit"
    )


def test_level_1_with_declared_files_fails_not_executed(tmp_path: Path) -> None:
    context = StageContext(config=_config(), workdir=tmp_path)
    declared = DeclaredFiles(PEPTIDES / "cas10.psf", PEPTIDES / "cas10.pdb")
    output = TopologyStage(NamdWriter(), declared).run(_data("Ac-RGDS-NH2"), context)
    results = {r.check_id: r for r in output.results}
    assert all(results[c].status is Status.PASS for c in TOPOLOGY_CONTROLS)
    assert results[ENERGY_SINGLE_POINT].status is Status.FAIL
    assert results[ENERGY_SINGLE_POINT].message.endswith(
        "non exécuté : fichiers déclarés, NAMD non lancé, aucun journal NAMD produit"
    )


def _fake_toolchain(monkeypatch: pytest.MonkeyPatch, namd_log: str) -> NamdToolchain:
    """psfgen factice : copie les fichiers de M7.0 du cas 10 ; NAMD factice : journal relevé."""

    def run(self: NamdToolchain, tool: str, args: list[str], cwd: Path, name: str) -> RunVerdict:
        if tool == "psfgen":
            shutil.copyfile(PEPTIDES / "cas10.psf", cwd / OUTPUT_PSF)
            shutil.copyfile(PEPTIDES / "cas10.pdb", cwd / OUTPUT_PDB)
            (cwd / name).write_text("journal factice\n", encoding="utf-8")
            return RunVerdict("psfgen", RunStatus.PASS, returncode=0, log=cwd / name)
        shutil.copyfile(RELEVES / f"{namd_log}.log", cwd / name)
        return dataclasses.replace(_verdict(namd_log), log=cwd / name)

    monkeypatch.setattr(NamdToolchain, "run", run)
    return NamdToolchain(platform=LINUX, psfgen=Path("psfgen"), namd3=Path("namd3"))


def test_level_1_with_option_judges_the_single_point(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    context = StageContext(config=_config(), workdir=tmp_path)
    output = run_stage(
        TopologyStage(NamdWriter(toolchain)), _data("Ac-RGDS-NH2"), context, stage_checks(LEVEL1)
    )
    results = {r.check_id: r for r in output.results}
    assert results[ENERGY_SINGLE_POINT].status is Status.PASS
    assert results[MISSING_PARAMETERS].details["verdict_NAMD"].startswith("namd3 : PASS")
    assert {"namd_config", "parameters_prm"} <= set(output.files.files)
    events = [e for e in context.journal.entries if e.action == "namd_single_point"]
    assert len(events) == 1
    # Q-M10.0-4 (a) : le journal garde le verdict brut et renvoie au contrôle qui le juge.
    assert events[0].parameters["verdict"].startswith("namd3 : PASS")
    # G6 (campagne de M10.1) : une clé absente est vue par une assertion, jamais une KeyError.
    assert events[0].parameters.get("control") == ENERGY_SINGLE_POINT
    assert events[0].parameters.get("verdict_status") == "PASS"
    assert ENERGY_SINGLE_POINT in str(events[0].parameters.get("verdict_note"))


def test_level_1_namd_missing_parameters_fails_both_controls(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolchain = _fake_toolchain(monkeypatch, "E13_liaison_sans_parametre")
    context = StageContext(config=_config(), workdir=tmp_path)
    output = TopologyStage(NamdWriter(toolchain)).run(_data("Ac-RGDS-NH2"), context)
    results = {r.check_id: r for r in output.results}
    assert results[ENERGY_SINGLE_POINT].status is Status.FAIL
    assert results[ENERGY_SINGLE_POINT].details["catégorie"] == "missing_parameters"
    assert results[MISSING_PARAMETERS].status is Status.FAIL
    assert "UNABLE TO FIND BOND PARAMETERS" in results[MISSING_PARAMETERS].message


def test_level_0_with_namd_declared_does_not_launch_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    context = StageContext(config=_config(ValidationLevel.FILE_CONFORMITY), workdir=tmp_path)
    # Passage 4 de la campagne (F02) : au niveau 0, aucune erreur n'est admise, pas même la
    # garde de `run_stage` contre un `energy.single_point` produit sans contrôle.
    output, error = _outcome(
        lambda: run_stage(
            TopologyStage(NamdWriter(toolchain)),
            _data("Ac-RGDS-NH2"),
            context,
            stage_checks(ValidationLevel.FILE_CONFORMITY),
        )
    )
    assert error is None, f"{type(error).__name__} : {error}"
    assert output is not None
    assert ENERGY_SINGLE_POINT not in {r.check_id for r in output.results}
    assert NAMD_NOT_REQUESTED in output.files.notes
    assert not (tmp_path / "namd" / NAMD_LOG).exists()


# ---------------------------------------------------------------- test V (NAMD réel, external)


def _section(path: Path, start: str, end: str) -> list[str]:
    lines = path.read_text(encoding="ascii").splitlines()
    first = next(i for i, line in enumerate(lines) if start in line)
    last = next(i for i in range(first + 1, len(lines)) if end in lines[i])
    return lines[first:last]


def _independent_log(path: Path) -> dict[str, str]:
    """Lecture indépendante : lignes après « Info: STRUCTURE SUMMARY: », par expression."""
    text = path.read_text(encoding="utf-8")
    summary = text[text.index("Info: STRUCTURE SUMMARY:") :]
    summary = summary[: summary.index("Info: *****")]
    found = {m[1]: m[0] for m in re.findall(r"^Info: (\d+) ([A-Z]+)$", summary, re.M)}
    found["TOTAL CHARGE"] = re.findall(r"^Info: TOTAL CHARGE = (\S+) e$", summary, re.M)[0]
    found["ETITLE"] = re.findall(r"^ETITLE:.*$", text, re.M)[0]
    found["ENERGY"] = re.findall(r"^ENERGY:.*$", text, re.M)[0]
    return found


def _coordinates(path: Path) -> list[tuple[Decimal, ...]]:
    return [
        tuple(Decimal(line[c : c + 8]) for c in (30, 38, 46))
        for line in path.read_text(encoding="ascii").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]


@pytest.mark.external
@pytest.mark.parametrize(
    ("sequence", "conformation", "reference", "log", "inspection"),
    [
        (
            "Ac-GGG-NHMe",
            "extended",
            "gggnme_v",
            "namd_gggnme.log",
            "Ac-GGG-NHMe_pH7.4_extended.pdb",
        ),
        (
            "Ac-RGDS-NH2",
            "alpha_helix",
            "rgds_v",
            "namd_rgds.log",
            "Ac-RGDS-NH2_pH7.4_alpha_helix.pdb",
        ),
    ],
)
def test_v_pepforge_equals_the_hand_written_scripts(
    tmp_path: Path, sequence: str, conformation: str, reference: str, log: str, inspection: str
) -> None:
    """Test V (accepté par Firas le 15 décembre 2026) : égalité des chaînes imprimées de la
    ligne ENERGY:, des six comptes, de TOTAL CHARGE et de la section des atomes du `.psf`
    (sans REMARKS, qui portent date et chemin). Une différence est un échec, jamais un
    ajustement. Coordonnées : celles du `.pdb` d'inspection du module 5, relues dans le `.pdb`
    de psfgen, en égalité numérique à 3 décimales (règle du zéro signé, décision de Firas du
    15 décembre 2026, limitée aux coordonnées : voir le commentaire plus bas)."""
    psfgen, namd3 = os.environ.get("PEPFORGE_PSFGEN"), os.environ.get("PEPFORGE_NAMD3")
    if not psfgen or not namd3:
        pytest.skip("PEPFORGE_PSFGEN ou PEPFORGE_NAMD3 non déclaré : outils figés introuvables")
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(psfgen), namd3=Path(namd3))
    for tool in ("psfgen", "namd3"):
        skipped = toolchain.check(tool)
        assert skipped is None, skipped.describe() if skipped else ""
    writer = NamdWriter(toolchain)
    writer.write_topology(_structure(sequence, conformation), _parameters(sequence), tmp_path)
    run = writer.single_point(tmp_path)
    assert run.verdict.status is RunStatus.PASS, run.verdict.describe()
    assert run.log is not None
    # Journal écrit à la main lu par un lecteur indépendant de `read_namd_log` (revue high).
    hand = _independent_log(TEST_V / log)
    assert run.log.energy_line == hand["ENERGY"]
    assert run.log.etitle_line == hand["ETITLE"]
    assert run.log.total_charge == hand["TOTAL CHARGE"]
    for key in expected_counts(_expected(sequence)):
        assert str(run.log.counts[key]) == hand[key], key
    assert _section(tmp_path / OUTPUT_PSF, "!NATOM", "!NBOND") == _section(
        TEST_V / f"{reference}.psf", "!NATOM", "!NBOND"
    )
    # Règle du zéro signé (décision de Firas du 15 décembre 2026), limitée aux coordonnées :
    # « -0.000 » et « 0.000 » sont la même coordonnée, donc les coordonnées sont comparées
    # comme nombres à 3 décimales (Decimal). Fait relevé en M7.2a.1 : PepForge écrit « -0.000 »
    # là où le .pdb d'inspection porte « 0.000 » (5 coordonnées pour Ac-GGG-NHMe, 1 pour
    # Ac-RGDS-NH2). La ligne ENERGY:, les comptes, TOTAL CHARGE et la section des atomes du
    # .psf restent comparés octet pour octet (assertions ci-dessus).
    ours = _coordinates(tmp_path / OUTPUT_PDB)
    assert ours == _coordinates(TEST_V / f"{reference}.pdb")
    assert sorted(ours) == sorted(_coordinates(TEST_V / inspection))
    result = judge_single_point(
        run, _expected(sequence), read_psf(tmp_path / OUTPUT_PSF).net_charge
    )
    assert result.status is Status.PASS, result.message


# ------------------------------------------------------- revue high de M7.2a (15 décembre 2026)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("/tmp/m72a0", "/home/me/error-analysis/warning"),
        ("vm  root", "error-box  fatal"),
    ],
)
def test_environment_echo_lines_are_never_flagged(old: str, new: str) -> None:
    """Un mot « error », « warning » ou « fatal » dans le dossier de travail, la machine ou
    l'utilisateur imprimés par NAMD ne fait pas échouer un passage normal."""
    text = _text("cas01_a")
    assert old in text
    assert classify_output("namd3", 0, text.replace(old, new)).status is RunStatus.PASS


def test_a_flagged_tool_line_is_still_flagged() -> None:
    text = _text("cas01_a") + "Warning: ligne ajoutée\n"
    verdict = classify_output("namd3", 0, text)
    assert verdict.category == "unexpected_warning"
    assert verdict.line == "Warning: ligne ajoutée"


def test_another_parameter_file_writes_no_copy(tmp_path: Path) -> None:
    changed = tmp_path / "autre.prm"
    changed.write_bytes(PRM.read_bytes() + b"\n")
    workdir = tmp_path / "w"
    write_namd_config(workdir, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))
    _, error = _outcome(
        lambda: write_namd_config(
            workdir, OUTPUT_PSF, OUTPUT_PDB, changed, frozen_file_sha256("parameters")
        )
    )
    assert type(error) is ReferenceDataError
    assert "aucune copie écrite" in str(error)
    assert not (workdir / PRM_NAME).exists()
    assert not (workdir / CONFIG_NAME).exists()


def test_a_new_pass_removes_the_previous_namd_outputs(tmp_path: Path) -> None:
    write_namd_config(tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))
    (tmp_path / NAMD_LOG).write_text("ancien", encoding="utf-8")
    (tmp_path / OUTPUT_DIR / "point_unique.coor").write_bytes(b"ancien")
    write_namd_config(tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))
    assert not (tmp_path / NAMD_LOG).exists()
    assert not any((tmp_path / OUTPUT_DIR).iterdir())


@pytest.mark.parametrize("keyword", ["paratypecharmm", "PARATYPECHARMM"])
def test_parameters_line_follows_paratypecharmm_whatever_its_case(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, keyword: str
) -> None:
    raw = yaml.safe_load(sp_module.DATA_FILE.read_text(encoding="utf-8"))
    raw["settings"][0]["keyword"] = keyword
    path = tmp_path / "table.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    monkeypatch.setattr(sp_module, "DATA_FILE", path)
    load_single_point_table.cache_clear()
    try:
        config = write_namd_config(
            tmp_path / "w", OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters")
        ).config
    finally:
        load_single_point_table.cache_clear()
    lines = config.read_text(encoding="utf-8").splitlines()
    index = next(i for i, line in enumerate(lines) if line.startswith(keyword))
    assert lines[index + 1] == f"parameters         {PRM_NAME}"


def test_table_without_paratypecharmm_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = yaml.safe_load(sp_module.DATA_FILE.read_text(encoding="utf-8"))
    raw["settings"] = [s for s in raw["settings"] if s["keyword"] != "paraTypeCharmm"]
    path = tmp_path / "table.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    monkeypatch.setattr(sp_module, "DATA_FILE", path)
    load_single_point_table.cache_clear()
    try:
        _, error = _outcome(load_single_point_table)
    finally:
        load_single_point_table.cache_clear()
    assert type(error) is ReferenceDataError
    assert "paraTypeCharmm absent" in str(error)


def test_namd_missing_parameters_also_rewrites_the_produced_face() -> None:
    passed = CheckResult(
        MISSING_PARAMETERS,
        Status.PASS,
        "aucun terme sans entrée",
        details={"face_produite": "absents 0"},
    )
    run = _run("E13_liaison_sans_parametre")
    result = with_namd_parameters(passed, run)
    assert result.details["face_produite"] == (
        f"absents 0 ; NAMD : missing_parameters, ligne « {run.verdict.line} »"
    )


def test_journal_names_the_controls_actually_judged(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    context = StageContext(config=_config(), workdir=tmp_path)
    TopologyStage(NamdWriter(toolchain)).run(_data("Ac-RGDS-NH2"), context)
    entry = next(e for e in context.journal.entries if e.action == "topology_checks")
    assert entry.reason.startswith("13 contrôles sur le .psf relu")


def test_stage_checks_is_exported_by_the_pipeline() -> None:
    import pepforge.pipeline as pipeline

    assert pipeline.stage_checks is stage_checks
    assert pipeline.SINGLE_POINT_CHECK in stage_checks(LEVEL1)


# ------------------------------------- arbitrage de Firas sur la campagne et la revue (15/12)


def test_a_classified_namd_fail_never_reads_its_log(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """D04 : le journal d'un `FAIL` classé n'est pas lu comme celui d'un passage réussi."""
    write_namd_config(tmp_path, OUTPUT_PSF, OUTPUT_PDB, PRM, frozen_file_sha256("parameters"))
    _fake_namd(monkeypatch, "E13_liaison_sans_parametre", outputs=False)
    run = run_single_point(NamdToolchain(platform=LINUX, namd3=tmp_path / "namd3"), tmp_path)
    assert run.verdict.status is RunStatus.FAIL
    assert run.log is None
    assert run.read_error is None


def test_two_prm_files_in_the_parameter_set_are_refused() -> None:
    """D08 : un seul `.prm` copié pour NAMD ; deux sont refusés par une erreur nommée."""
    parameters = _parameters("GGG")
    prm = next(f for f in parameters.parameter_files if f.path and f.path.suffix == ".prm")
    doubled = dataclasses.replace(parameters, parameter_files=(*parameters.parameter_files, prm))
    _, error = _outcome(lambda: parameter_source(doubled))
    assert type(error) is ConfigurationError
    assert "NAMD : 2 fichier(s) .prm dans le ParameterSet, un attendu" in str(error)


def test_total_charge_exactly_at_the_tolerance_passes() -> None:
    """E06 : écart d'exactement 0,001 accepté (`<=`, même règle que CHARGE_TOLERANCE)."""
    run = _run("cas01_a")
    assert run.log is not None
    charge = Decimal(run.log.total_charge) + Decimal("0.001")
    result = judge_single_point(run, _expected("H-GGG-OH"), charge)
    assert result.status is Status.PASS, result.message


def test_level_1_with_psfgen_skipped_names_psfgen_in_the_not_executed_fail(
    tmp_path: Path,
) -> None:
    """F06 : psfgen `SKIPPED` au niveau 1 ; la raison nomme psfgen, pas l'option désactivée."""
    toolchain = NamdToolchain(
        platform=LINUX, psfgen=tmp_path / "psfgen-absent", namd3=tmp_path / "namd3-absent"
    )
    context = StageContext(config=_config(), workdir=tmp_path)
    output = TopologyStage(NamdWriter(toolchain)).run(_data("Ac-RGDS-NH2"), context)
    energy = next(r for r in output.results if r.check_id == ENERGY_SINGLE_POINT)
    assert energy.status is Status.FAIL
    assert "non exécuté : psfgen : SKIPPED ; " in energy.message
    assert energy.message.endswith(": fichiers non vérifiés, aucun journal NAMD produit")
    assert "option psfgen et NAMD désactivée" not in energy.message


def test_namd_total_charge_is_compared_to_the_charge_read_on_the_psf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """F08 (règle de N04) : la charge comparée à TOTAL CHARGE est relue sur le `.psf`, jamais
    tirée du `.rtf`. Relecture de M7.1 neutralisée, `.psf` dont une charge diffère de 1."""
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    psf = (PEPTIDES / "cas10.psf").read_text(encoding="ascii")
    old = "       1 P    1    ARG  CAY  CT3   -0.270000"
    assert psf.count(old) == 1
    changed = tmp_path / "cas10_charge.psf"
    changed.write_text(psf.replace(old, old.replace("-0.270000", " 0.730000")), encoding="ascii")
    run = NamdToolchain.run

    def psfgen(self: NamdToolchain, tool: str, args: list[str], cwd: Path, name: str) -> RunVerdict:
        verdict = run(self, tool, args, cwd, name)
        if tool == "psfgen":
            shutil.copyfile(changed, cwd / OUTPUT_PSF)
        return verdict

    monkeypatch.setattr(NamdToolchain, "run", psfgen)
    monkeypatch.setattr("pepforge.engines.namd.verify_psfgen_outputs", lambda *a: [])
    context = StageContext(config=_config(), workdir=tmp_path)
    output = TopologyStage(NamdWriter(toolchain)).run(_data("Ac-RGDS-NH2"), context)
    energy = next(r for r in output.results if r.check_id == ENERGY_SINGLE_POINT)
    assert energy.status is Status.FAIL
    assert "TOTAL CHARGE" in energy.message and "tolérance 0.001" in energy.message


def test_energy_single_point_is_available_and_requires_the_namd_option() -> None:
    """G01 et revue (arbitrage de Firas du 15 décembre 2026) : disponible depuis M7.2a, sans
    étape en attente, mais `unavailable` l'annonce tant que l'option NAMD n'est pas active."""
    control = next(c for c in CONTROLS if c.control_id == ENERGY_SINGLE_POINT)
    assert control.available is True
    assert control.pending_step is None
    assert control.required_option == NAMD_OPTION == "option psfgen et NAMD"
    without = {c.control_id for c in unavailable(LEVEL1, InputRoute.SEQUENCE, FREE)}
    with_option = {
        c.control_id
        for c in unavailable(
            LEVEL1, InputRoute.SEQUENCE, FREE, enabled_options=frozenset({NAMD_OPTION})
        )
    }
    assert ENERGY_SINGLE_POINT in without
    assert ENERGY_SINGLE_POINT not in with_option
    # Étape 9 (M9.1) : point unique PME du système solvaté et minimisation demandent la même
    # option ; geometry.after_minimization est au niveau 2 depuis M9.3.1 (Q-M9.3-9 (a)).
    assert without - with_option == {
        ENERGY_SINGLE_POINT,
        "energy.single_point_pme",
        "energy.minimization",
    }
    other = {c.control_id for c in unavailable(LEVEL1, enabled_options=frozenset({"autre"}))}
    assert ENERGY_SINGLE_POINT in other


def test_audit_names_the_namd_option_for_a_missing_single_point() -> None:
    results = {r.check_id: r for r in audit(LEVEL1, [], InputRoute.SEQUENCE, FREE)}
    energy = results[ENERGY_SINGLE_POINT]
    assert energy.status is Status.FAIL
    assert energy.message.endswith(
        "demandé mais non exécuté par cette préparation (demande l'option psfgen et NAMD)"
    )
    assert results["energy.minimization"].message.endswith(
        "demandé mais non exécuté par cette préparation (demande l'option psfgen et NAMD)"
    )
    # Depuis M9.3.1, la géométrie après minimisation est au niveau 2 (Q-M9.3-9 (a)) : l'audit
    # du niveau 1 ne la demande plus.
    assert "geometry.after_minimization" not in results


def test_level_1_without_the_single_point_check_is_refused_by_run_stage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Garde demandée par Firas (15 décembre 2026) : au niveau 1, `energy.single_point` est
    jugé, ou rapporté `FAIL` « non exécuté » par l'audit. Avec les seuls `TOPOLOGY_CHECKS`,
    `run_stage` refuse l'étape avant tout enregistrement ; l'audit ne voit rien de l'étape."""
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    context = StageContext(config=_config(), workdir=tmp_path)
    _, error = _outcome(
        lambda: run_stage(
            TopologyStage(NamdWriter(toolchain)), _data("Ac-RGDS-NH2"), context, TOPOLOGY_CHECKS
        )
    )
    assert type(error) is ConfigurationError
    assert "sans contrôle passé à run_stage (energy.single_point)" in str(error)
    assert TopologyStage.name not in context.check_results
    produced = [r for found in context.check_results.values() for r in found]
    results = {r.check_id: r for r in audit(LEVEL1, produced, InputRoute.SEQUENCE, FREE)}
    assert results[ENERGY_SINGLE_POINT].status is Status.FAIL
    assert "demandé mais non exécuté" in results[ENERGY_SINGLE_POINT].message


def test_the_topology_output_declares_all_its_results_to_run_stage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolchain = _fake_toolchain(monkeypatch, "cas10_a")
    context = StageContext(config=_config(), workdir=tmp_path)
    output = TopologyStage(NamdWriter(toolchain)).run(_data("Ac-RGDS-NH2"), context)
    assert output.stage_results == output.results
    assert ENERGY_SINGLE_POINT in {r.check_id for r in output.stage_results}
