"""Étape 9 (M9.1 et M9.2) : protocole NAMD écrit, relu et jugé.

Arbitrages de Firas du 21 décembre 2026 (cadrage de l'étape 9, section 9 ; présentation M9.0,
section 12). Système : `data/engines/m8_1` (H-CG-OH dans la boîte synthétique) ; journaux et
trajectoires réels : `data/engines/m9_1` (relevé hors CI, `releve_m9_1.py`, NAMD 3.0.3 figé,
+p1) et `data/engines/m9_0` (erreurs provoquées en M9.0). ProtocolSpec de TEST
(`protocol_test_spec.py`) : aucune valeur d'étude.
"""

from __future__ import annotations

import gzip
import hashlib
import math
import os
import re
import shutil
import struct
import subprocess
from array import array
from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from box_margin_reference import compare, edge_cases, frame_of, reference_image_distance
from pepforge.checks.base import Status
from pepforge.checks.levels import CONTROLS, NAMD_OPTION, ValidationLevel, audit
from pepforge.cli.main import main as cli_main
from pepforge.config import (
    Engine,
    InputRoute,
    PrepConfig,
    ProtocolSpec,
    SimulationGoal,
    SolvationSpec,
    SourcedValue,
)
from pepforge.engines import namd_protocol
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd_log import read_run_log
from pepforge.engines.namd_protocol import (
    MANIFEST,
    PRODUCTION_BLOCKED,
    TEST_HEADER,
    Manifest,
    TilingRecord,
    build_phases,
    load_protocol_table,
    plan_protocol,
    read_manifest,
    read_namd_config,
    write_protocol,
)
from pepforge.engines.namd_tools import RunStatus, RunVerdict
from pepforge.engines.namd_trajectory import DcdFrame, read_dcd, read_xst
from pepforge.engines.psf import read_psf
from pepforge.exceptions import (
    ConfigurationError,
    ReferenceDataError,
    StructureFormatError,
    UnsupportedFeatureError,
)
from pepforge.pipeline import protocol_checks
from pepforge.pipeline.geometry_checks import GEOMETRY_CONTROL
from pepforge.pipeline.protocol_checks import (
    BOX_MARGIN,
    LONG_RANGE,
    MINIMIZATION_CONTROL,
    PROTOCOL_CONTROLS,
    PROTOCOL_FILES,
    REPLICAS,
    RUN_LOGS,
    SINGLE_POINT_CONTROL,
    STABILITY,
    TILING,
    TIMESTEP_CONSTRAINTS,
    PhaseRun,
    ProtocolStage,
    analyse_equilibration,
    blocking_levels,
    check_run,
    image_distance,
    judge_minimization,
    judge_protocol,
    launch_phase,
    protocol_stage_checks,
    tiling_fraction,
)
from pepforge.pipeline.solvation_checks import SolvationOutput
from pepforge.pipeline.stage import StageContext, run_stage
from pepforge.report import Journal
from protocol_test_spec import TEST, make_test_spec

DATA = Path(__file__).parent / "data" / "engines"
M8_1 = DATA / "m8_1"
M9_1 = DATA / "m9_1"
M9_0 = DATA / "m9_0"
WATER_PRM = (
    Path(__file__).parent.parent
    / "src/pepforge/forcefields/data/charmm36m_derived/water_ions_parameters.prm"
)
LINUX = "Linux-x86_64-multicore"
PHASES_RUN = ("point_unique", "minimisation", "nvt_r1", "npt_r1")


def _system_files() -> EngineFiles:
    return EngineFiles(
        Engine.NAMD,
        {
            "topology": M8_1 / "systeme.psf",
            "coordinates": M8_1 / "systeme.pdb",
            "cell": M8_1 / "cellule.namd",
            "water_ions_prm": WATER_PRM,
        },
        solvated=True,
    )


def _write(tmp_path: Path, spec: ProtocolSpec | None = None, **kw: object) -> Path:
    outdir = tmp_path / "protocole"
    write_protocol(
        _system_files(),
        spec or make_test_spec(),
        outdir,
        Journal(),
        tiling=kw.get("tiling"),  # type: ignore[arg-type]
    )
    return outdir


def _with_runs(tmp_path: Path, outputs: bool = True) -> Path:
    """Protocole écrit sur le système de M8.1, journaux réels de M9.1 copiés à côté."""
    outdir = _write(tmp_path)
    for phase in PHASES_RUN:
        if phase == "minimisation":
            data = gzip.decompress((M9_1 / "minimisation.log.gz").read_bytes())
            (outdir / "minimisation.log").write_bytes(data)
        else:
            shutil.copyfile(M9_1 / f"{phase}.log", outdir / f"{phase}.log")
        shutil.copyfile(M9_1 / f"{phase}.rc", outdir / f"{phase}.rc")
    for name in ("nvt_r1.xst", "nvt_r1.dcd", "npt_r1.xst", "npt_r1.dcd"):
        shutil.copyfile(M9_1 / name, outdir / "sorties" / name)
    if outputs:
        for phase in ("nvt_r1", "npt_r1"):
            for ext in ("coor", "vel", "xsc"):
                (outdir / "sorties" / f"{phase}.{ext}").write_text("releve\n", encoding="ascii")
    return outdir


def _by_id(results: tuple[object, ...]) -> dict[str, object]:
    return {r.check_id: r for r in results}  # type: ignore[attr-defined]


# ------------------------------------------------------------------ données versionnées


def test_m9_1_releve_matches_its_sha256() -> None:
    lines = (M9_1 / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    assert len(lines) == 15
    for line in lines:
        digest, name = line.split()
        assert hashlib.sha256((M9_1 / name).read_bytes()).hexdigest() == digest, name


def test_table_sources_and_excluded_settings() -> None:
    table = load_protocol_table()
    keywords = [s.keyword for s in table.base]
    assert "pairlistdist" not in keywords and "temperature" not in keywords
    assert all(s.source.strip() for s in (*table.base, *table.common, *table.dynamics))
    assert {"margin", "reassignFreq", "1-4scaling"} <= set(table.not_written)
    assert table.minimization_rule.last_steps == 1000
    assert str(table.minimization_rule.max_fraction) == "0.01"
    assert table.equilibration.tiling_max_fraction == 0.01


# ------------------------------------------------------------------ ProtocolSpec et plan


def test_empty_spec_lists_every_decision_and_plan_refuses() -> None:
    spec = ProtocolSpec()
    assert len(spec.missing_decisions()) == len(ProtocolSpec.LABELS)
    with pytest.raises(ConfigurationError, match="protocole incomplet"):
        plan_protocol(spec)


def test_prepconfig_protocol_round_trip() -> None:
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, protocol=make_test_spec())
    again = PrepConfig.from_dict(yaml.safe_load(yaml.safe_dump(config.to_dict())))
    assert again.protocol == config.protocol


def test_sourced_value_refuses_empty_source_and_none() -> None:
    with pytest.raises(ConfigurationError, match="sans justification"):
        SourcedValue(4, "  ")
    with pytest.raises(ConfigurationError, match="valeur absente"):
        SourcedValue(None, "source")


def test_pme_order_missing_is_refused_q25() -> None:
    """Q-M9-25 : write_protocol refuse d'écrire une configuration sans PMEInterpOrder."""
    spec = make_test_spec(pme_interp_order=None)
    assert "ordre d'interpolation PME" in " ".join(spec.missing_decisions()) or (
        spec.missing_decisions()
    )
    with pytest.raises(ConfigurationError, match="protocole incomplet"):
        plan_protocol(spec)


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("nvt_ps", 0.003, "nombre entier de pas"),
        ("replicas", 1, "au moins deux répliques"),
        ("pairlistdist_angstrom", 11.0, "< cutoff"),
        ("timestep_fs", -2.0, "strictement positive"),
        ("minimization_steps", 10000.0, "entier attendu"),
        ("replicas", True, "entier attendu"),
        ("temperature_kelvin", "trois cents", "nombre illisible"),
        ("throughput_reference", 3, "texte attendu"),
    ],
)
def test_plan_refuses_named(field: str, value: object, message: str) -> None:
    spec = make_test_spec(**{field: SourcedValue(value, TEST)})
    with pytest.raises(ConfigurationError, match=message):
        plan_protocol(spec)


@pytest.mark.parametrize(
    ("seeds", "message"),
    [
        ([{"nvt": 1, "npt": 2, "production": 3}], "une entrée par réplique"),
        (
            [{"nvt": 1, "npt": 2, "production": 3}, {"nvt": 1, "npt": 5, "production": 6}],
            "graines répétées",
        ),
        (
            [{"nvt": 1, "npt": 2, "production": 3}, {"nvt": 4, "npt": 5}],
            "nvt, npt, production",
        ),
        (
            [{"nvt": 1, "npt": 2, "production": 3}, {"nvt": 4, "npt": 0, "production": 6}],
            "entier positif",
        ),
    ],
)
def test_seeds_refused_q20(seeds: object, message: str) -> None:
    with pytest.raises(ConfigurationError, match=message):
        plan_protocol(make_test_spec(seeds=SourcedValue(seeds, TEST)))


def test_restraints_other_than_none_unsupported_q6() -> None:
    with pytest.raises(UnsupportedFeatureError, match="Solution Builder"):
        plan_protocol(make_test_spec(position_restraints=SourcedValue("backbone", TEST)))


def test_steps_are_exact() -> None:
    plan = plan_protocol(make_test_spec())
    assert plan.steps == {"minimization": 10000, "nvt": 100, "npt": 200, "production": 100}
    assert plan.is_test


# ------------------------------------------------------------------ écriture


def test_written_configs_round_trip_and_sources(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    plan = plan_protocol(make_test_spec())
    for phase in build_phases(plan, M8_1 / "cellule.namd"):
        text = (outdir / f"{phase.name}.namd").read_text(encoding="utf-8")
        assert read_namd_config(outdir / f"{phase.name}.namd") == phase.expected()
        assert TEST_HEADER in text
        for keyword, _, source in phase.keywords:
            assert f"# {keyword} : {source}" in text or source in text
    names = sorted(p.name for p in outdir.glob("*.namd"))
    assert "production_r1.namd" in names and "production_r2.namd" in names


def test_study_protocol_never_writes_production_q16(tmp_path: Path) -> None:
    spec = replace(make_test_spec(), purpose="study")
    outdir = _write(tmp_path, spec)
    assert not list(outdir.glob("production_*.namd"))
    manifest = read_manifest(outdir)
    assert any(PRODUCTION_BLOCKED in note for note in manifest.data["notes"])
    assert manifest.data["test_header"] is None
    assert (
        _by_id(judge_protocol(outdir, spec, M8_1 / "cellule.namd"))[PROTOCOL_FILES].status
        is Status.PASS
    )  # type: ignore[attr-defined]


def test_dynamics_settings_as_arbitrated(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    nvt = dict(read_namd_config(outdir / "nvt_r1.namd"))
    npt = dict(read_namd_config(outdir / "npt_r1.namd"))
    point = dict(read_namd_config(outdir / "point_unique.namd"))
    minim = dict(read_namd_config(outdir / "minimisation.namd"))
    assert nvt["rigidBonds"] == "all" and nvt["timestep"] == "2.0"
    assert nvt["langevinHydrogen"] == "on" and nvt["langevinDamping"] == "5.0"
    assert nvt["temperature"] == "300.0" and nvt["seed"] == "11"
    assert "reassignFreq" not in nvt and "margin" not in nvt and "1-4scaling" not in nvt
    assert npt["useGroupPressure"] == "yes" and npt["langevinPistonPeriod"] == "200.0"
    assert npt["langevinPistonDecay"] == "100.0" and npt["langevinPistonTarget"] == "1.01325"
    assert npt["seed"] == "12" and "temperature" not in npt
    assert npt["binVelocities"] == "sorties/nvt_r1.vel"
    assert npt["FFTWUseWisdom"] == "no" and npt["PMEInterpOrder"] == "4"
    assert npt["outputPairlists"] == "10" and npt["pairlistdist"] == "14.0"
    assert point["temperature"] == "0" and point["run"] == "0"
    assert minim["minimize"] == "10000" and "rigidBonds" not in minim


def test_toppar_prm_sha_checked(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import pepforge.engines.namd_protocol as module

    monkeypatch.setattr(module, "load_frozen_prm_sha256", lambda: "0" * 64)
    with pytest.raises(ReferenceDataError, match="SHA-256"):
        _write(tmp_path)


def test_missing_roles_refused(tmp_path: Path) -> None:
    files = _system_files()
    files = replace(files, files={k: v for k, v in files.files.items() if k != "cell"})
    with pytest.raises(ConfigurationError, match="cell"):
        write_protocol(files, make_test_spec(), tmp_path / "p", Journal(), tiling=None)


def test_scripts_stop_at_first_failure(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    shell = (outdir / "lancer.sh").read_text(encoding="utf-8")
    assert "check-run" in shell and "|| exit 1" in shell and "--platform " + LINUX in shell
    ps1 = (outdir / "lancer.ps1").read_bytes()
    assert ps1.isascii() and b"\r\n" in ps1 and b"Win64-multicore" in ps1


# ------------------------------------------------------------------ protocol.* (niveau 0)


def test_protocol_controls_pass_on_written_files(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    results = judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd")
    assert [r.check_id for r in results] == list(PROTOCOL_CONTROLS)
    assert all(r.status is Status.PASS for r in results), [r.message for r in results]


@pytest.mark.parametrize(
    ("phase", "old", "new", "control"),
    [
        ("nvt_r1.namd", "rigidBonds             all", "rigidBonds             water", None),
        ("npt_r1.namd", "seed                   12", "seed                   11", None),
        ("nvt_r1.namd", "PME                    yes", "PME                    no", None),
        ("npt_r1.namd", "useGroupPressure       yes", "useGroupPressure       no", None),
    ],
)
def test_protocol_files_fails_on_a_changed_keyword(
    tmp_path: Path, phase: str, old: str, new: str, control: str | None
) -> None:
    outdir = _write(tmp_path)
    path = outdir / phase
    text = path.read_text(encoding="utf-8")
    lines = [line for line in text.splitlines() if line.split()[:1] == old.split()[:1]]
    assert lines, old
    target = lines[0]
    changed = target.split()[0] + " " + new.split()[-1]
    path.write_text(text.replace(target, changed), encoding="utf-8")
    results = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))
    assert results[PROTOCOL_FILES].status is Status.FAIL  # type: ignore[attr-defined]
    assert phase.removesuffix(".namd") in results[PROTOCOL_FILES].message  # type: ignore[attr-defined]


def test_protocol_files_fails_on_added_and_removed_keyword(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    path = outdir / "nvt_r1.namd"
    path.write_text(path.read_text(encoding="utf-8") + "margin 2.0\n", encoding="utf-8")
    results = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))
    assert "en trop" in results[PROTOCOL_FILES].message  # type: ignore[attr-defined]
    outdir2 = _write(tmp_path / "b")
    path2 = outdir2 / "npt_r1.namd"
    text = "\n".join(
        line
        for line in path2.read_text(encoding="utf-8").splitlines()
        if "outputPairlists" not in line
    )
    path2.write_text(text + "\n", encoding="utf-8")
    results = _by_id(judge_protocol(outdir2, make_test_spec(), M8_1 / "cellule.namd"))
    assert "manquants" in results[PROTOCOL_FILES].message  # type: ignore[attr-defined]


def test_protocol_files_fails_on_copied_file_change_and_extra_config(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    with (outdir / "systeme.pdb").open("a", encoding="ascii") as handle:
        handle.write("REMARK change\n")
    (outdir / "autre.namd").write_text("run 0\n", encoding="ascii")
    message = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        PROTOCOL_FILES
    ].message  # type: ignore[attr-defined]
    assert "systeme.pdb : SHA-256" in message and "autre.namd" in message


def test_protocol_files_fails_when_script_order_changes(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    path = outdir / "lancer.sh"
    text = path.read_text(encoding="utf-8")
    path.write_text(text.replace("lancer nvt_r2\n", ""), encoding="utf-8")
    message = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        PROTOCOL_FILES
    ].message  # type: ignore[attr-defined]
    assert "lancer.sh : phases lancées" in message


def test_revue_script_guard_removed_is_seen(tmp_path: Path) -> None:
    """Revue du 22 décembre 2026 : une modification d'un script qui ne change ni l'ordre des
    phases ni la ligne `check-run` (ici la garde du SHA-256 de namd3) est vue, parce que le
    script est comparé au contenu écrit par PepForge, octet pour octet."""
    outdir = _write(tmp_path)
    path = outdir / "lancer.sh"
    text = path.read_text(encoding="utf-8")
    path.write_text(text.replace('ATTENDU="', 'ATTENDU="0'), encoding="utf-8", newline="\n")
    outcome = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        PROTOCOL_FILES
    ]
    assert outcome.status is Status.FAIL
    assert "lancer.sh : contenu différent" in outcome.message  # type: ignore[attr-defined]


def test_revue_non_numeric_timestep_is_a_failure_not_a_traceback(tmp_path: Path) -> None:
    """Revue du 22 décembre 2026 : un `timestep` non numérique écrit à la main fait échouer le
    contrôle, au lieu d'arrêter le jugement sur une exception de `decimal`."""
    outdir = _write(tmp_path)
    path = outdir / "nvt_r1.namd"
    path.write_text(
        re.sub(
            r"^timestep( +)2\.0$",
            r"timestep\1deux",
            path.read_text(encoding="utf-8"),
            flags=re.M,
        ),
        encoding="utf-8",
        newline="\n",
    )
    outcome = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        TIMESTEP_CONSTRAINTS
    ]
    assert outcome.status is Status.FAIL
    assert "timestep ['deux']" in outcome.message  # type: ignore[attr-defined]


def test_revue_check_run_without_psf_names_the_file(tmp_path: Path) -> None:
    """Revue du 22 décembre 2026 : `pepforge check-run` sans `systeme.psf` rend une erreur
    nommée, jamais une trace Python."""
    outdir = _write(tmp_path)
    (outdir / "systeme.psf").unlink()
    with pytest.raises(ConfigurationError) as caught:
        check_run(outdir, "nvt_r1", "Linux-x86_64-multicore")
    assert "systeme.psf absent du dossier du protocole" in str(caught.value)


def test_protocol_judged_against_spec_not_manifest(tmp_path: Path) -> None:
    """L'attendu vient du ProtocolSpec : un manifeste réécrit avec la configuration ne suffit
    pas."""
    outdir = _write(tmp_path)
    other = make_test_spec(temperature_kelvin=SourcedValue(310.0, TEST))
    results = _by_id(judge_protocol(outdir, other, M8_1 / "cellule.namd"))
    assert results[PROTOCOL_FILES].status is Status.FAIL  # type: ignore[attr-defined]


def test_without_manifest_all_four_not_executed(tmp_path: Path) -> None:
    outdir = _write(tmp_path)
    (outdir / MANIFEST).unlink()
    results = judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd")
    assert all(r.status is Status.FAIL and "non exécuté" in r.message for r in results)


def test_controls_in_catalogue_at_level_0() -> None:
    ids = {c.control_id: c for c in CONTROLS}
    for cid in (PROTOCOL_FILES, TIMESTEP_CONSTRAINTS, LONG_RANGE, REPLICAS):
        assert ids[cid].level is ValidationLevel.FILE_CONFORMITY
    for cid in (SINGLE_POINT_CONTROL, MINIMIZATION_CONTROL):
        assert ids[cid].level is ValidationLevel.NUMERIC_COHERENCE
    for cid in (RUN_LOGS, STABILITY, TILING, BOX_MARGIN):
        assert ids[cid].level is ValidationLevel.STRUCTURAL_COHERENCE
        assert ids[cid].required_option == "sorties d'équilibration déclarées"
    # Q-M9.3-9 (a) : jugé par ProtocolStage après la minimisation, au niveau 2, avec l'option.
    geometry = ids["geometry.after_minimization"]
    assert geometry.level is ValidationLevel.STRUCTURAL_COHERENCE
    assert geometry.available is True
    assert geometry.required_option == NAMD_OPTION
    # Q-M9.3-15 (a) : renvoyé à l'étape 11.
    assert ids["dynamics.short_stability"].available is False
    assert ids["dynamics.short_stability"].pending_step == "11 (aza-β³)"


def test_audit_reports_equilibration_controls_as_requested_not_executed() -> None:
    results = _by_id(
        tuple(
            audit(
                ValidationLevel.STRUCTURAL_COHERENCE,
                [],
                InputRoute.SEQUENCE,
                SimulationGoal.FREE_PEPTIDE,
            )
        )
    )
    message = results[STABILITY].message  # type: ignore[attr-defined]
    assert results[STABILITY].status is Status.FAIL  # type: ignore[attr-defined]
    assert "demande l'sorties d'équilibration déclarées" in message


# ------------------------------------------------------------------ journaux


def test_read_run_log_counts_pairlist_lines_q21() -> None:
    log = read_run_log((M9_0 / "npt_cas10.log").read_text(encoding="utf-8"))
    assert log.pairlist_lines == 76
    assert log.pairlist_warnings == 134
    # « Info: Pairlistdist is too small for N computes » : comptées à part (relevé M9.1)
    assert log.pairlistdist_small_lines == 76
    assert log.read_values["margin"] == "0.495"
    assert log.patch_grid == (2, 2, 2)


def test_read_run_log_refuses_two_etitles_and_conflicting_values() -> None:
    text = (M9_1 / "nvt_r1.log").read_text(encoding="utf-8")
    with pytest.raises(StructureFormatError, match="ETITLE"):
        read_run_log(text + "\nETITLE: TS BOND\n")
    with pytest.raises(StructureFormatError, match="seed imprimé deux fois"):
        read_run_log(text + "\nInfo: RANDOM NUMBER SEED     99\n")


def test_non_finite_energy_rows_reported() -> None:
    text = (M9_1 / "nvt_r1.log").read_text(encoding="utf-8")
    row = next(line for line in text.splitlines() if line.startswith("ENERGY:"))
    bad = row.replace(row.split()[2], "nan", 1)
    log = read_run_log(text.replace(row, bad, 1))
    assert log.bad_rows == (bad,)


# ------------------------------------------------------------------ check-run (niveaux 1 et 2)


def test_check_run_on_the_real_releve(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    point = check_run(outdir, "point_unique", LINUX)
    assert point.check_id == SINGLE_POINT_CONTROL and point.status is Status.PASS, point.message
    minim = check_run(outdir, "minimisation", LINUX)
    assert minim.check_id == MINIMIZATION_CONTROL and minim.status is Status.PASS, minim.message
    assert minim.details["potentiel_final"] == "-9474.7453"
    assert "sans verdict" in minim.details["reducing_gradient"]
    for phase in ("nvt_r1", "npt_r1"):
        outcome = check_run(outdir, phase, LINUX)
        assert outcome.check_id == RUN_LOGS and outcome.status is Status.PASS, outcome.message
        assert "sans verdict" in outcome.details["pairlist"]


def test_check_run_fails_on_modified_config(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    path = outdir / "nvt_r1.namd"
    path.write_text(path.read_text(encoding="utf-8").replace("seed ", "seed 5 #"), encoding="utf-8")
    outcome = check_run(outdir, "nvt_r1", LINUX)
    assert outcome.status is Status.FAIL and "modifié depuis l'écriture" in outcome.message


def test_check_run_fails_without_outputs_or_rc(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path, outputs=False)
    outcome = check_run(outdir, "nvt_r1", LINUX)
    assert outcome.status is Status.FAIL and "sorties/nvt_r1.coor absente" in outcome.message
    (outdir / "npt_r1.rc").unlink()
    outcome = check_run(outdir, "npt_r1", LINUX)
    assert outcome.status is Status.FAIL and "npt_r1.rc absent" in outcome.message


def test_check_run_read_back_detects_a_different_seed(tmp_path: Path) -> None:
    """Q-M9-28 : une valeur écrite relue différente dans le journal = FAIL."""
    outdir = _with_runs(tmp_path)
    log = outdir / "npt_r1.log"
    log.write_text(
        log.read_text(encoding="utf-8").replace(
            "Info: RANDOM NUMBER SEED     12", "Info: RANDOM NUMBER SEED     13"
        ),
        encoding="utf-8",
    )
    outcome = check_run(outdir, "npt_r1", LINUX)
    assert outcome.status is Status.FAIL and "seed imprimé 13, configuration 12" in outcome.message


def test_check_run_read_back_detects_target_pressure(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    log = outdir / "npt_r1.log"
    text = log.read_text(encoding="utf-8").replace("PRESSURE IS 1.01325 BAR", "PRESSURE IS 1 BAR")
    log.write_text(text, encoding="utf-8")
    outcome = check_run(outdir, "npt_r1", LINUX)
    assert "target_pressure imprimé 1, configuration 1.01325" in outcome.message


def test_check_run_unexpected_warning_fails(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    log = outdir / "nvt_r1.log"
    log.write_text(log.read_text(encoding="utf-8") + "Warning: inattendu\n", encoding="utf-8")
    outcome = check_run(outdir, "nvt_r1", LINUX)
    assert outcome.status is Status.FAIL and "unexpected_warning" in outcome.message


def test_check_run_win64_banner_never_read_fails(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    outcome = check_run(outdir, "nvt_r1", "Win64-multicore")
    assert outcome.status is Status.FAIL and "bannière jamais relevée" in outcome.message


def _run(phase: str, text: str) -> PhaseRun:
    return PhaseRun(phase, RunVerdict("namd3", RunStatus.PASS, returncode=0), text)


def _minimization_log(potentials: list[float]) -> str:
    head = "Info: RANDOM NUMBER SEED     7\nETITLE:      TS           BOND          POTENTIAL\n"
    rows = "".join(f"ENERGY: {k:8d} 1.0 {p:.4f}\n" for k, p in enumerate(potentials))
    return head + rows


def test_minimization_rule_q26() -> None:
    steps = 3000
    converged = [100.0 - 99.0 * (1 - math.exp(-k / 50)) for k in range(steps + 1)]
    assert (
        judge_minimization(_run("m", _minimization_log(converged)), steps, "7").status
        is Status.PASS
    )
    slow = [100.0 - 0.05 * k for k in range(steps + 1)]
    outcome = judge_minimization(_run("m", _minimization_log(slow)), steps, "7")
    assert outcome.status is Status.FAIL and "derniers pas" in outcome.message
    rising = [float(k) for k in range(steps + 1)]
    outcome = judge_minimization(_run("m", _minimization_log(rising)), steps, "7")
    assert "non inférieur à l'initial" in outcome.message
    gap = _minimization_log(converged).replace("ENERGY:      500 ", "ENERGIE:     500 ")
    assert "énergie absente aux pas [500]" in judge_minimization(_run("m", gap), steps, "7").message
    outcome = judge_minimization(_run("m", _minimization_log(converged[:500])), 499, "7")
    assert outcome.status is Status.FAIL
    assert "moins que les 1000 derniers pas" in outcome.message


def test_minimization_boundary_is_strict() -> None:
    """Baisse des 1 000 derniers pas égale à 1 % de la baisse totale : FAIL (« inférieure »)."""
    steps = 2000
    exact = [100.0] + [1.99] * (steps - 1) + [1.0]
    outcome = judge_minimization(_run("m", _minimization_log(exact)), steps, "7")
    assert outcome.details["baisse_totale"] == "99.0000"
    assert outcome.details["baisse_derniers_pas"] == "0.9900"
    assert outcome.status is Status.FAIL
    exact[-1] = 1.0001
    outcome = judge_minimization(_run("m", _minimization_log(exact)), steps, "7")
    assert outcome.status is Status.PASS, outcome.message


# ------------------------------------------------------------------ trajectoires et niveau 2


def test_read_dcd_and_xst_on_releve() -> None:
    natom, frames = read_dcd(M9_1 / "npt_r1.dcd")
    assert natom == len(read_psf(M8_1 / "systeme.psf").atoms)
    assert len(frames) == 10 and all(f.cell is not None for f in frames)
    xst = read_xst(M9_1 / "npt_r1.xst")
    assert len(xst) >= 20 and xst[0].cubic_side() > 28.0


def test_read_dcd_refuses_truncated_file(tmp_path: Path) -> None:
    data = (M9_1 / "nvt_r1.dcd").read_bytes()
    path = tmp_path / "t.dcd"
    path.write_bytes(data[:-10])
    with pytest.raises(StructureFormatError):
        read_dcd(path)


def _frame(points: list[tuple[float, float, float]], side: float) -> DcdFrame:
    return DcdFrame(
        (side, side, side),
        array("f", [p[0] for p in points]),
        array("f", [p[1] for p in points]),
        array("f", [p[2] for p in points]),
    )


def test_tiling_fraction_on_a_perfect_lattice_and_a_shifted_one() -> None:
    period, side = 5.0, 20.0
    points = [(x * 1.0, y * 1.0, 0.5) for x in range(0, 5) for y in range(0, 5)]
    tiled = [
        (x + dx * period, y + dy * period, z)
        for x, y, z in points
        for dx in range(4)
        for dy in range(4)
    ]
    frame = _frame(tiled, side)
    oxygens = list(range(len(tiled)))
    assert tiling_fraction(frame, oxygens, side, period, 0.1) == 1.0
    moved = [(x + 0.37 * (k % 3), y + 0.21 * (k % 5), z) for k, (x, y, z) in enumerate(tiled)]
    assert tiling_fraction(_frame(moved, side), oxygens, side, period, 0.1) < 1.0


def test_image_distance_uses_the_minimum_image() -> None:
    frame = _frame([(0.0, 0.0, 0.0), (3.0, 0.0, 0.0)], 30.0)
    assert image_distance(frame, [0, 1], 30.0) == pytest.approx(27.0)


def test_analyse_equilibration_on_releve(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    results = _by_id(analyse_equilibration(outdir, 1, LINUX))
    for cid in (RUN_LOGS, TILING, BOX_MARGIN):
        assert results[cid].status is Status.PASS, results[cid].message  # type: ignore[attr-defined]
    assert "aucun motif périodique" in results[TILING].message  # type: ignore[attr-defined]
    assert "sans verdict" in results[STABILITY].details["pression"]  # type: ignore[attr-defined]
    # La NPT du relevé dure 0,4 ps sur un système de test minuscule : la règle de stabilité de
    # Firas échoue, elle est appliquée telle quelle (aucun ajustement, comme pour le cas 1 de
    # M9.0). Le cas qui réussit est `test_stability_passes_on_a_settled_log`.
    assert results[STABILITY].status is Status.FAIL  # type: ignore[attr-defined]


def _settle(outdir: Path) -> None:
    """Journal de NPT dont TEMP, VOLUME et POTENTIAL ne dérivent plus (bruit de 0,01)."""
    path = outdir / "npt_r1.log"
    lines = path.read_text(encoding="utf-8").splitlines()
    etitle = next(line.split()[1:] for line in lines if line.startswith("ETITLE:"))
    columns = {name: etitle.index(name) for name in ("TEMP", "VOLUME", "POTENTIAL")}
    bases = {"TEMP": 300.0, "VOLUME": 29000.0, "POTENTIAL": -9000.0}
    for rank, k in enumerate(k for k, line in enumerate(lines) if line.startswith("ENERGY:")):
        words = lines[k].split()
        for name, column in columns.items():
            words[column + 1] = f"{bases[name] + (rank % 2) * 0.01:.4f}"
        lines[k] = " ".join(words)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_stability_passes_on_a_settled_log(tmp_path: Path) -> None:
    """La règle de stabilité réussit quand les trois colonnes ne dérivent plus."""
    outdir = _with_runs(tmp_path)
    _settle(outdir)
    outcome = _by_id(analyse_equilibration(outdir, 1, LINUX))[STABILITY]
    assert outcome.status is Status.PASS, outcome.message  # type: ignore[attr-defined]


def test_analyse_equilibration_failed_logs_leave_others_not_executed(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    (outdir / "npt_r1.rc").write_text("1\n", encoding="ascii")
    results = _by_id(analyse_equilibration(outdir, 1, LINUX))
    assert results[RUN_LOGS].status is Status.FAIL  # type: ignore[attr-defined]
    for cid in (STABILITY, TILING, BOX_MARGIN):
        assert "non exécuté" in results[cid].message  # type: ignore[attr-defined]


def test_stability_rule_fails_on_a_drift(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    log = outdir / "npt_r1.log"
    lines = log.read_text(encoding="utf-8").splitlines()
    etitle = next(line.split()[1:] for line in lines if line.startswith("ETITLE:"))
    column = etitle.index("TEMP")
    rows = [k for k, line in enumerate(lines) if line.startswith("ENERGY:")]
    for rank, k in enumerate(rows):
        words = lines[k].split()
        words[column + 1] = f"{280.0 + rank:.4f}"
        lines[k] = " ".join(words)
    log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    result = _by_id(analyse_equilibration(outdir, 1, LINUX))[STABILITY]
    assert result.status is Status.FAIL and "TEMP" in result.message  # type: ignore[attr-defined]


def test_tiling_declared_is_judged(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    manifest = outdir / MANIFEST
    data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    data["tiling"] = {"period_angstrom": 18.856, "source": "test"}
    manifest.write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")
    result = _by_id(analyse_equilibration(outdir, 1, LINUX))[TILING]
    assert result.status is Status.PASS and "f(0.1 Å)" in result.message  # type: ignore[attr-defined]


def test_analyse_refuses_a_trajectory_of_another_system(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue M9.1 : un DCD dont le nombre d'atomes diffère du .psf n'est jamais jugé."""
    outdir = _with_runs(tmp_path)
    real = protocol_checks.read_dcd
    monkeypatch.setattr(
        protocol_checks, "read_dcd", lambda path: (real(path)[0] - 1, real(path)[1])
    )
    results = _by_id(analyse_equilibration(outdir, 1, LINUX))
    for cid in (TILING, BOX_MARGIN):
        assert results[cid].status is Status.FAIL  # type: ignore[attr-defined]
        assert "trajectoire d'un autre système" in results[cid].message  # type: ignore[attr-defined]


def test_box_margin_fails_when_side_below_guard(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    xst = outdir / "sorties" / "npt_r1.xst"
    lines = xst.read_text(encoding="ascii").splitlines()
    data_line = next(k for k, line in enumerate(lines) if line and not line.startswith("#"))
    words = lines[data_line].split()
    words[1] = words[5] = words[9] = "27.5"
    lines[data_line] = " ".join(words)
    xst.write_text("\n".join(lines) + "\n", encoding="ascii")
    result = _by_id(analyse_equilibration(outdir, 1, LINUX))[BOX_MARGIN]
    assert result.status is Status.FAIL  # type: ignore[attr-defined]
    assert "2 × pairlistdist" in result.message  # type: ignore[attr-defined]


# ------------------------------------------------------------------ CLI


def test_cli_check_run_and_analyse(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    outdir = _with_runs(tmp_path)
    _settle(outdir)  # la NPT du relevé est trop courte pour la règle de stabilité
    assert cli_main(["check-run", str(outdir), "--phase", "nvt_r1", "--platform", LINUX]) == 0
    written = yaml.safe_load((outdir / "nvt_r1.controle.yaml").read_text(encoding="utf-8"))
    assert written["status"] == "pass"
    assert (
        cli_main(["analyse-equilibration", str(outdir), "--replica", "1", "--platform", LINUX]) == 0
    )
    (outdir / "nvt_r1.rc").write_text("1\n", encoding="ascii")
    assert cli_main(["check-run", str(outdir), "--phase", "nvt_r1", "--platform", LINUX]) == 1
    assert "fail" in capsys.readouterr().out


# ------------------------------------------------------------------ étape du pipeline


def _solvation_output(files: EngineFiles) -> SolvationOutput:
    return SolvationOutput(files, None, ())


def test_protocol_stage_level_0(tmp_path: Path) -> None:
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, protocol=make_test_spec())
    context = StageContext(config, tmp_path)
    output = run_stage(
        ProtocolStage(None),
        _solvation_output(_system_files()),
        context,
        protocol_stage_checks(ValidationLevel.FILE_CONFORMITY),
    )
    assert [r.check_id for r in output.results] == list(PROTOCOL_CONTROLS)
    assert all(r.status is Status.PASS for r in output.results)


def test_protocol_stage_level_1_without_namd_option(tmp_path: Path) -> None:
    config = PrepConfig(
        goal=SimulationGoal.FREE_PEPTIDE,
        protocol=make_test_spec(),
        validation_level=ValidationLevel.NUMERIC_COHERENCE,
    )
    output = ProtocolStage(None).run(
        _solvation_output(_system_files()), StageContext(config, tmp_path)
    )
    results = _by_id(output.results)
    for cid in (SINGLE_POINT_CONTROL, MINIMIZATION_CONTROL):
        assert results[cid].status is Status.FAIL  # type: ignore[attr-defined]
        assert "option psfgen et NAMD désactivée" in results[cid].message  # type: ignore[attr-defined]


def test_protocol_stage_without_solvated_system(tmp_path: Path) -> None:
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, protocol=make_test_spec())
    files = EngineFiles(Engine.NAMD, {})
    output = ProtocolStage(None).run(_solvation_output(files), StageContext(config, tmp_path))
    assert all("non exécuté" in r.message for r in output.results)


def test_protocol_stage_refuses_complex(tmp_path: Path) -> None:
    config = PrepConfig(goal=SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX, protocol=make_test_spec())
    with pytest.raises(UnsupportedFeatureError, match="étape 12"):
        ProtocolStage(None).run(_solvation_output(_system_files()), StageContext(config, tmp_path))


def test_tiling_record_kept_for_a_direct_cut(tmp_path: Path) -> None:
    """Revue M9.1 : la boîte de CHARMM-GUI est un pavage exact du motif (M8.0) ; un système
    découpé directement porte le même ordre, la période est inscrite et jugée."""
    from types import SimpleNamespace

    spec = SolvationSpec(
        box_shape="cube",
        margin_angstrom=12.0,
        salt_concentration_molar=0.15,
        neutralize=True,
        cation="sodium",
        anion="chloride",
        ion_count_method="cell_minus_solute_volume",
        water_box="charmm_gui_9743015367",
        water_box_tiling=False,
        ion_solute_min_angstrom=5.0,
        ion_ion_min_angstrom=5.0,
        seed=1,
    )
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, protocol=make_test_spec(), solvation=spec)
    output = SolvationOutput(_system_files(), SimpleNamespace(tiled=False), ())  # type: ignore[arg-type]
    record = protocol_checks._tiling_record(output, StageContext(config, tmp_path))
    assert record is not None and record.period_angstrom == pytest.approx(18.856)


def test_tiling_record_written_in_manifest(tmp_path: Path) -> None:
    outdir = _write(tmp_path, tiling=TilingRecord(18.856, "water_boxes.yaml"))
    assert read_manifest(outdir).data["tiling"] == {
        "period_angstrom": 18.856,
        "source": "water_boxes.yaml",
    }


# --------------------------------------- revue de la campagne de défauts (22 décembre 2026)
# Arbitrage de Firas du 22 décembre 2026 : les 24 défauts non tués de la campagne M9.1 reçoivent
# chacun un test, sans aucune équivalence. L'identifiant du défaut est cité dans le nom ou le
# corps du test.


def test_a02_zero_values_are_refused() -> None:
    """A02 : une valeur nulle est refusée comme une valeur négative, entiers compris."""
    with pytest.raises(ConfigurationError, match="entier strictement positif"):
        plan_protocol(make_test_spec(output_energies_steps=SourcedValue(0, TEST)))
    with pytest.raises(ConfigurationError, match="entier strictement positif"):
        plan_protocol(make_test_spec(setup_seed=SourcedValue(0, TEST)))
    with pytest.raises(ConfigurationError, match="strictement positive"):
        plan_protocol(make_test_spec(temperature_kelvin=SourcedValue(0.0, TEST)))


def test_a11_empty_throughput_reference_is_refused_by_a_named_error() -> None:
    """A11 : référence de débit vide ; l'exception nommée est vérifiée par son type."""
    with pytest.raises(Exception) as caught:
        plan_protocol(make_test_spec(throughput_reference=SourcedValue("   ", TEST)))
    assert isinstance(caught.value, ConfigurationError), type(caught.value)
    assert "throughput_reference" in str(caught.value)


def test_b03_test_production_carries_the_piston(tmp_path: Path) -> None:
    """B03 : la production (spec de test) porte les réglages de pression, comme la NPT."""
    outdir = _write(tmp_path)
    pairs = read_namd_config(outdir / "production_r1.namd")
    assert ("langevinPiston", "on") in pairs
    assert ("useGroupPressure", "yes") in pairs


def test_b07_corrupted_copy_is_refused(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B07 : une copie altérée du système changerait les entrées en silence (section 17).

    Le `.pdb` est choisi : le `.prm` protéique a en plus son SHA-256 figé, dont le contrôle
    lèverait `ReferenceDataError` même sans celui des copies."""

    original = shutil.copyfile

    def corrupt(source: object, target: object) -> None:
        original(source, target)  # type: ignore[arg-type]
        if Path(str(target)).name.endswith(".pdb"):
            with Path(str(target)).open("a", encoding="ascii") as handle:
                handle.write("REMARK copie alteree\n")

    monkeypatch.setattr(namd_protocol.shutil, "copyfile", corrupt)
    with pytest.raises(ConfigurationError, match="SHA-256 différent"):
        write_protocol(_system_files(), make_test_spec(), tmp_path / "p", Journal(), tiling=None)


def test_b08_each_phase_of_the_shell_script_stops_on_failure(tmp_path: Path) -> None:
    """B08 : chaque lancement de `lancer.sh` s'arrête au premier échec."""
    text = (_write(tmp_path) / "lancer.sh").read_text(encoding="utf-8")
    runs = [
        line
        for line in text.splitlines()
        if "check-run" in line and not line.lstrip().startswith("#")
    ]
    assert runs
    for line in runs:
        assert "|| exit 1" in line, line


def test_b10_minimization_declares_temperature_zero(tmp_path: Path) -> None:
    """B10 : la minimisation porte `temperature 0` (écart au guide p. 87 écrit en M7.2a)."""
    pairs = read_namd_config(_write(tmp_path) / "minimisation.namd")
    assert ("temperature", "0") in pairs


def test_b12_renamed_keyword_in_the_table_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """B12 : un mot-clé exigé renommé dans le YAML est refusé au chargement, fichier et clé
    nommés ; l'exception nommée est vérifiée par son type."""
    raw = yaml.safe_load(namd_protocol.DATA_FILE.read_text(encoding="utf-8"))
    for entry in raw["common"]:
        if entry["keyword"] == "FFTWUseWisdom":
            entry["keyword"] = "FFTWUseWisdomX"
    path = tmp_path / "namd_protocol.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    monkeypatch.setattr(namd_protocol, "DATA_FILE", path)
    load_protocol_table.cache_clear()
    try:
        with pytest.raises(Exception) as caught:
            load_protocol_table()
    finally:
        load_protocol_table.cache_clear()
    assert isinstance(caught.value, ReferenceDataError), type(caught.value)
    assert "namd_protocol.yaml" in str(caught.value) and "FFTWUseWisdom" in str(caught.value)


def test_c05_script_without_stop_on_failure_fails(tmp_path: Path) -> None:
    """C05 : `lancer.sh` sans arrêt au premier échec = FAIL."""
    outdir = _write(tmp_path)
    path = outdir / "lancer.sh"
    path.write_text(path.read_text(encoding="utf-8").replace("|| exit 1", ""), encoding="utf-8")
    message = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        PROTOCOL_FILES
    ].message  # type: ignore[attr-defined]
    assert "lancer.sh : contenu différent de celui écrit par PepForge" in message
    assert "|| exit 1" in message


def _edit(outdir: Path, phase: str, keyword: str, value: str) -> None:
    path = outdir / phase
    lines = path.read_text(encoding="utf-8").splitlines()
    for k, line in enumerate(lines):
        if line.split()[:1] == [keyword]:
            lines[k] = f"{keyword} {value}"
            break
    else:  # pragma: no cover - le mot-clé est écrit par construction
        raise AssertionError(keyword)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


@pytest.mark.parametrize(
    ("defect", "phase", "keyword", "value", "control", "needle"),
    [
        ("C06", "nvt_r1.namd", "rigidBonds", "water", TIMESTEP_CONSTRAINTS, "all attendu"),
        ("C07", "npt_r1.namd", "timestep", "4.0", TIMESTEP_CONSTRAINTS, "≤ 2 fs"),
        ("C08", "nvt_r1.namd", "PME", "no", LONG_RANGE, "PME"),
        ("C09", "npt_r1.namd", "switchdist", "13.0", LONG_RANGE, "switchdist"),
        ("C11", "nvt_r2.namd", "seed", "999", REPLICAS, "attendu"),
    ],
)
def test_each_control_fails_on_its_own_keyword(
    tmp_path: Path, defect: str, phase: str, keyword: str, value: str, control: str, needle: str
) -> None:
    """C06 à C11 : chaque contrôle juge son propre réglage, pas seulement `protocol.files`."""
    outdir = _write(tmp_path)
    _edit(outdir, phase, keyword, value)
    results = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))
    assert results[control].status is Status.FAIL, defect  # type: ignore[attr-defined]
    assert needle in results[control].message, results[control].message  # type: ignore[attr-defined]


def test_c10_repeated_seeds_between_phases_fail(tmp_path: Path) -> None:
    """C10 : deux phases à la même graine = FAIL, même si chacune est une graine déclarée."""
    outdir = _write(tmp_path)
    nvt = dict(read_namd_config(outdir / "nvt_r1.namd"))["seed"]
    _edit(outdir, "npt_r1.namd", "seed", nvt)
    message = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        REPLICAS
    ].message  # type: ignore[attr-defined]
    assert "graines répétées" in message


def _replace_in_log(outdir: Path, phase: str, old: str, new: str) -> None:
    path = outdir / f"{phase}.log"
    text = path.read_text(encoding="utf-8")
    assert old in text, old
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


def test_q32_nonzero_pairlist_count_is_reported_next_to_pairlistdist(tmp_path: Path) -> None:
    """Q-M9-32 : un compte non nul est écrit à côté de pairlistdist et de l'écart des 16 Å."""
    outdir = _with_runs(tmp_path)
    log = outdir / "nvt_r1.log"
    text = log.read_text(encoding="utf-8")
    marker = next(line for line in text.splitlines() if line.startswith("ENERGY:"))
    log.write_text(
        text.replace(
            marker,
            "Info: Pairlistdist is too small for 3 computes during timestep 7.\n"
            "Info: 12 pairlist warnings in past 10 steps.\n" + marker,
            1,
        ),
        encoding="utf-8",
    )
    outcome = check_run(outdir, "nvt_r1", LINUX)
    assert outcome.status is Status.PASS, outcome.message
    detail = outcome.details["pairlist"]
    assert "1 lignes, 12 avertissements, 1 lignes" in detail
    assert "pairlistdist 14.0 Å" in detail and "16 Å" in detail and "Q-M9-8" in detail


def test_revue_pairlist_counted_in_every_phase(tmp_path: Path) -> None:
    """Revue M9.1 : le compte des lignes de liste de paires est rapporté dans les trois sortes
    de phases, jamais seulement dans les dynamiques (section 17 : aucune ligne perdue)."""
    outdir = _with_runs(tmp_path)
    for phase in ("point_unique", "minimisation", "nvt_r1"):
        outcome = check_run(outdir, phase, LINUX)
        assert "sans verdict" in outcome.details["pairlist"], phase


def test_revue_single_point_without_a_written_seed_fails(tmp_path: Path) -> None:
    """Revue M9.1 : un point unique sans graine écrite est un échec (aucune valeur tirée de
    l'horloge), même si la configuration et le manifeste sont cohérents."""
    outdir = _with_runs(tmp_path)
    psf = read_psf(M8_1 / "systeme.psf")
    run = protocol_checks.read_phase_run(outdir, "point_unique", psf, LINUX)
    outcome = protocol_checks.judge_solvated_single_point(run, psf, "4", None)
    assert outcome.status is Status.FAIL
    assert "seed imprimé" in outcome.message


def test_d01_total_charge_of_the_single_point_is_compared(tmp_path: Path) -> None:
    """D01 : `TOTAL CHARGE` du point unique PME comparée à la charge du .psf."""
    outdir = _with_runs(tmp_path)
    text = (outdir / "point_unique.log").read_text(encoding="utf-8")
    line = next(line for line in text.splitlines() if "TOTAL CHARGE" in line)
    _replace_in_log(outdir, "point_unique", line, "Info: TOTAL CHARGE = 1.5 e")
    outcome = check_run(outdir, "point_unique", LINUX)
    assert outcome.status is Status.FAIL and "TOTAL CHARGE" in outcome.message


def test_d03_printed_pme_order_is_compared(tmp_path: Path) -> None:
    """D03 : l'ordre d'interpolation PME imprimé est comparé à la configuration."""
    outdir = _with_runs(tmp_path)
    text = (outdir / "point_unique.log").read_text(encoding="utf-8")
    line = next(line for line in text.splitlines() if "PME INTERPOLATION ORDER" in line)
    _replace_in_log(outdir, "point_unique", line, line.rsplit(" ", 1)[0] + " 8")
    outcome = check_run(outdir, "point_unique", LINUX)
    assert outcome.status is Status.FAIL and "INTERPOLATION ORDER" in outcome.message


def test_d12_linux_banner_is_compared(tmp_path: Path) -> None:
    """D12 : la bannière de version relevée est comparée ligne à ligne."""
    outdir = _with_runs(tmp_path)
    text = (outdir / "nvt_r1.log").read_text(encoding="utf-8")
    line = next(line for line in text.splitlines() if line.strip().startswith("Info: NAMD"))
    # Seule la plateforme est changée : l'exception TIP3 ne regarde que « NAMD 3.0.3 », donc
    # c'est bien la bannière complète relevée en M7.0 qui est comparée ici.
    _replace_in_log(outdir, "nvt_r1", line, line.replace("Linux-x86_64", "Linux-x86_65", 1))
    outcome = check_run(outdir, "nvt_r1", LINUX)
    assert outcome.status is Status.FAIL
    assert "absente du journal" in outcome.message, outcome.message


def test_d19_return_code_is_written_as_it_is(tmp_path: Path) -> None:
    """D19 : `launch_phase` écrit le code réel du lancement, jamais 0."""

    class _FailingToolchain:
        def run(self, *args: object, **kw: object) -> RunVerdict:
            (outdir / "point_unique.log").write_text("FATAL ERROR: simulé\n", encoding="utf-8")
            return RunVerdict("namd3", RunStatus.FAIL, "tool_crash", 1, None, None, "simulé")

    outdir = _write(tmp_path)
    psf = read_psf(M8_1 / "systeme.psf")
    verdict, _run = launch_phase(_FailingToolchain(), outdir, "point_unique", psf, LINUX)  # type: ignore[arg-type]
    assert verdict.returncode == 1
    assert (outdir / "point_unique.rc").read_text(encoding="ascii").strip() == "1"


def _write_dcd(
    path: Path,
    frames: list[list[tuple[float, float, float]]],
    side: float,
    natom: int | None = None,
) -> None:
    """DCD synthétique de NAMD (little-endian, cellule par image), écrit pour les tests."""

    def record(payload: bytes) -> bytes:
        return struct.pack("<i", len(payload)) + payload + struct.pack("<i", len(payload))

    natom = natom if natom is not None else (len(frames[0]) if frames else 0)
    control = [len(frames)] + [0] * 19
    control[10] = 1
    header = b"CORD" + struct.pack("<20i", *control)
    data = (
        record(header) + record(struct.pack("<i", 1) + b" " * 80) + record(struct.pack("<i", natom))
    )
    for points in frames:
        data += record(struct.pack("<6d", side, 90.0, side, 90.0, 90.0, side))
        for axis in range(3):
            data += record(b"".join(struct.pack("<f", p[axis]) for p in points))
    path.write_bytes(data)


def _lattice_frame(psf_path: Path, side: float, period: float) -> list[tuple[float, float, float]]:
    """Chaque oxygène de l'eau exactement sur un réseau de période `period` : l'ordre du pavage
    n'est pas effacé (f = 1)."""
    psf = read_psf(psf_path)
    cells = max(1, round(side / period))
    points = [(0.0, 0.0, 0.0) for _ in psf.atoms]
    oxygens = [k for k, a in enumerate(psf.atoms) if a.residue_name == "TIP3" and a.name == "OH2"]
    assert oxygens
    for rank, index in enumerate(oxygens):
        site = rank % (cells**3)
        i, rest = divmod(site, cells**2)
        j, k = divmod(rest, cells)
        points[index] = (i * period, j * period, k * period)
    return points


def _declare_tiling(outdir: Path, period: float) -> None:
    manifest = outdir / MANIFEST
    data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    data["tiling"] = {"period_angstrom": period, "source": "test"}
    manifest.write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")


def test_e03_tiling_not_erased_fails(tmp_path: Path) -> None:
    """E03 : un réseau non effacé en fin de NVT = FAIL (DCD synthétique)."""
    outdir = _with_runs(tmp_path)
    side = float(dict(read_namd_config(outdir / "nvt_r1.namd"))["cellBasisVector1"].split()[0])
    period = side / 4.0
    _declare_tiling(outdir, period)
    _write_dcd(
        outdir / "sorties" / "nvt_r1.dcd",
        [_lattice_frame(M8_1 / "systeme.psf", side, period)],
        side,
    )
    outcome = _by_id(analyse_equilibration(outdir, 1, LINUX))[TILING]
    assert outcome.status is Status.FAIL  # type: ignore[attr-defined]
    assert "en fin de NVT" in outcome.message  # type: ignore[attr-defined]


def test_e05_solute_closer_than_the_cutoff_to_its_image_fails(tmp_path: Path) -> None:
    """E05 : soluté à moins de la coupure de son image = FAIL."""
    outdir = _with_runs(tmp_path)
    side = float(dict(read_namd_config(outdir / "nvt_r1.namd"))["cellBasisVector1"].split()[0])
    psf = read_psf(M8_1 / "systeme.psf")
    points = [(0.0, 0.0, 0.0) for _ in psf.atoms]
    for index, atom in enumerate(psf.atoms):
        if atom.segment != "WAT" and atom.residue_name not in ("TIP3", "SOD", "CLA"):
            points[index] = (side - 1.0 if index % 2 else 1.0, 1.0, 1.0)
    _write_dcd(outdir / "sorties" / "npt_r1.dcd", [points], side)
    outcome = _by_id(analyse_equilibration(outdir, 1, LINUX))[BOX_MARGIN]
    assert outcome.status is Status.FAIL  # type: ignore[attr-defined]


def test_e06_image_distance_looks_along_every_axis() -> None:
    """E06 : l'image la plus proche est cherchée aussi selon z."""
    frame = _frame([(0.0, 0.0, 0.0), (0.0, 0.0, 3.0)], 30.0)
    assert image_distance(frame, [0, 1], 30.0) == pytest.approx(27.0)


def test_e09_dcd_without_a_frame_is_never_judged(tmp_path: Path) -> None:
    """E09 : un DCD sans image ne vaut jamais une réussite."""
    outdir = _with_runs(tmp_path)
    side = float(dict(read_namd_config(outdir / "nvt_r1.namd"))["cellBasisVector1"].split()[0])
    _declare_tiling(outdir, 18.856)
    atoms = len(read_psf(M8_1 / "systeme.psf").atoms)
    for phase in ("nvt_r1", "npt_r1"):
        _write_dcd(outdir / "sorties" / f"{phase}.dcd", [], side, natom=atoms)
    results = _by_id(analyse_equilibration(outdir, 1, LINUX))
    assert results[TILING].status is Status.FAIL  # type: ignore[attr-defined]
    assert "aucune image" in results[TILING].message  # type: ignore[attr-defined]
    assert results[BOX_MARGIN].status is Status.FAIL  # type: ignore[attr-defined]
    assert "aucune trame" in results[BOX_MARGIN].message  # type: ignore[attr-defined]


def test_e10_frame_count_of_the_header_is_compared(tmp_path: Path) -> None:
    """E10 : le nombre d'images annoncé par l'en-tête est comparé aux images lues."""
    path = tmp_path / "faux.dcd"
    _write_dcd(path, [[(0.0, 0.0, 0.0)], [(1.0, 1.0, 1.0)]], 30.0)
    data = bytearray(path.read_bytes())
    struct.pack_into("<i", data, 8, 5)
    path.write_bytes(bytes(data))
    with pytest.raises(StructureFormatError, match="annoncées par l'en-tête"):
        read_dcd(path)


def test_f02_analyse_equilibration_returns_one_on_a_failure(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """F02 : la commande rend 1 quand un contrôle échoue."""
    outdir = _with_runs(tmp_path)
    (outdir / "npt_r1.rc").write_text("1\n", encoding="ascii")
    code = cli_main(["analyse-equilibration", str(outdir), "--replica", "1", "--platform", LINUX])
    assert code == 1
    assert "fail" in capsys.readouterr().out


# ------------------------------------------------------------------ external : NAMD réel


@pytest.mark.external
def test_external_protocol_stage_runs_point_and_minimization(tmp_path: Path) -> None:
    """Point unique PME et minimisation lancés par NAMD figé (+p1) sur le système de M8.1 :
    mêmes journaux que le relevé versionné (ENERGY du point unique octet pour octet)."""
    from pepforge.engines.namd_tools import NamdToolchain

    namd3 = os.environ.get("PEPFORGE_NAMD3")
    if not namd3:
        pytest.fail("PEPFORGE_NAMD3 non déclaré (test external)")
    config = PrepConfig(
        goal=SimulationGoal.FREE_PEPTIDE,
        protocol=make_test_spec(),
        validation_level=ValidationLevel.STRUCTURAL_COHERENCE,
    )
    toolchain = NamdToolchain(LINUX, namd3=Path(namd3))
    context = StageContext(config, tmp_path)
    output = ProtocolStage(toolchain).run(_solvation_output(_system_files()), context)
    results = _by_id(output.results)
    assert all(r.status is Status.PASS for r in output.results), [r.message for r in output.results]  # type: ignore[attr-defined]
    # Q-M10.0-4 (a) : le journal garde le verdict brut de chaque lancement (la ligne TIP3 le
    # rend FAIL unexpected_warning) et renvoie au contrôle, qui applique l'exception versionnée.
    runs = [e for e in context.journal.entries if e.action == "namd_protocol_run"]
    assert [e.parameters["control"] for e in runs] == [SINGLE_POINT_CONTROL, MINIMIZATION_CONTROL]
    for entry in runs:
        assert entry.parameters["verdict_status"] == "FAIL"
        assert "unexpected_warning" in entry.parameters["verdict"]
        assert entry.parameters["control"] in entry.parameters["verdict_note"]
        assert "exception_eau" in results[entry.parameters["control"]].details  # type: ignore[attr-defined]
    # Niveau 2 (Q-M9.3-9 (a)) : géométrie jugée sur le .coor de la minimisation qui vient de
    # tourner, après le point unique et la minimisation.
    assert [r.check_id for r in output.results][-3:] == [
        SINGLE_POINT_CONTROL,
        MINIMIZATION_CONTROL,
        GEOMETRY_CONTROL,
    ]
    assert "CYS1:CA +→+" in results[GEOMETRY_CONTROL].details["centres"]  # type: ignore[attr-defined]
    produced = (tmp_path / "protocole" / "point_unique.log").read_text(encoding="utf-8")
    releve = (M9_1 / "point_unique.log").read_text(encoding="utf-8")

    def energy(text: str) -> list[str]:
        return [line for line in text.splitlines() if line.startswith("ENERGY:")]

    assert energy(produced) == energy(releve)
    # La minimisation de 10 000 pas n'est pas reproductible d'un lancement à l'autre (fait 8 du
    # document M9.1) : seule la règle de Firas est jugée ici, jamais l'égalité à une référence.
    assert results[MINIMIZATION_CONTROL].status is Status.PASS


@pytest.mark.external
def test_external_shell_script_runs_each_phase_and_stops_on_the_failed_analysis_q2(
    tmp_path: Path,
) -> None:
    """Q-M9.3-2 (a) : `lancer.sh` exécuté réellement (NAMD figé, CORES=1, commande `pepforge`
    installée) sur le système de M8.1 avec le ProtocolSpec de TEST. Point unique, minimisation,
    NVT et NPT de la réplique 1 passent `check-run` ; l'analyse de la réplique 1 échoue sur la
    stabilité (NPT de 0,4 ps d'un système minuscule, règle de Firas appliquée telle quelle,
    comme dans `test_analyse_equilibration_on_releve`) et le script s'arrête : la production de
    la réplique 1 n'est jamais lancée."""
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    if not namd3:
        pytest.fail("PEPFORGE_NAMD3 non déclaré (test external)")
    pepforge = shutil.which("pepforge")
    if pepforge is None:
        pytest.fail("commande pepforge absente du PATH (test external)")
    outdir = _write(tmp_path)
    environment = {**os.environ, "NAMD3": namd3, "CORES": "1", "PEPFORGE": pepforge}
    done = subprocess.run(
        ["bash", str(outdir / "lancer.sh")],
        cwd=outdir,
        env=environment,
        capture_output=True,
        text=True,
        timeout=3600,
        check=False,
    )
    assert done.returncode == 1, done.stdout + done.stderr
    for phase in ("point_unique", "minimisation", "nvt_r1", "npt_r1"):
        assert (outdir / f"{phase}.rc").read_text(encoding="ascii") == "0\n", phase
        check = yaml.safe_load((outdir / f"{phase}.controle.yaml").read_text(encoding="utf-8"))
        assert check["status"] == "pass", (phase, check)
    assert not (outdir / "production_r1.log").exists()
    assert not (outdir / "nvt_r2.log").exists()
    report = yaml.safe_load((outdir / "equilibration_r1.controle.yaml").read_text("utf-8"))
    statuses = {r["check_id"]: r["status"] for r in report["results"]}
    assert statuses == {RUN_LOGS: "pass", STABILITY: "fail", TILING: "pass", BOX_MARGIN: "pass"}


# Double de test de la commande `pepforge` : `check-run` est passé tel quel à la vraie
# commande ; `analyse-equilibration` est remplacé par une ligne écrite dans `appels.txt`
# (réplique, présence du journal de la NPT et de celui de la production) et un code 0.
ANALYSIS_DOUBLE = """#!/usr/bin/env bash
if [ "$1" = "analyse-equilibration" ]; then
  npt=non; production=non
  [ -f "npt_r$4.log" ] && npt=oui
  [ -f "production_r$4.log" ] && production=oui
  echo "$1 $2 $3 $4 $5 $6 npt=$npt production=$production" >> appels.txt
  exit 0
fi
exec "$PEPFORGE_REEL" "$@"
"""


@pytest.mark.external
def test_external_shell_script_runs_end_to_end_when_the_analysis_passes_q2(
    tmp_path: Path,
) -> None:
    """Q-M9.3-2 (a), chemin où l'équilibration réussit : l'analyse réelle échoue sur ce système
    de test (test précédent), elle est donc remplacée ici par un **double** déclaré
    (`ANALYSIS_DOUBLE`) qui rend 0. Les huit phases sont lancées par NAMD et relues par le vrai
    `pepforge check-run`, productions comprises ; l'analyse est appelée une fois par réplique,
    après sa NPT et avant sa production, et le script finit avec le code 0."""
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    if not namd3:
        pytest.fail("PEPFORGE_NAMD3 non déclaré (test external)")
    pepforge = shutil.which("pepforge")
    if pepforge is None:
        pytest.fail("commande pepforge absente du PATH (test external)")
    outdir = _write(tmp_path)
    double = tmp_path / "pepforge_double.sh"
    double.write_text(ANALYSIS_DOUBLE, encoding="ascii", newline="\n")
    double.chmod(0o755)
    environment = {
        **os.environ,
        "NAMD3": namd3,
        "CORES": "1",
        "PEPFORGE": str(double),
        "PEPFORGE_REEL": pepforge,
    }
    done = subprocess.run(
        ["bash", str(outdir / "lancer.sh")],
        cwd=outdir,
        env=environment,
        capture_output=True,
        text=True,
        timeout=3600,
        check=False,
    )
    assert done.returncode == 0, done.stdout + done.stderr
    phases = (
        "point_unique",
        "minimisation",
        "nvt_r1",
        "npt_r1",
        "production_r1",
        "nvt_r2",
        "npt_r2",
        "production_r2",
    )
    for phase in phases:
        assert (outdir / f"{phase}.rc").read_text(encoding="ascii") == "0\n", phase
        check = yaml.safe_load((outdir / f"{phase}.controle.yaml").read_text(encoding="utf-8"))
        assert check["status"] == "pass", (phase, check)
    platform = "--platform Linux-x86_64-multicore"
    assert (outdir / "appels.txt").read_text(encoding="ascii") == (
        f"analyse-equilibration . --replica 1 {platform} npt=oui production=non\n"
        f"analyse-equilibration . --replica 2 {platform} npt=oui production=non\n"
    )
    assert not list(outdir.glob("equilibration_r*.controle.yaml"))


def test_minimization_seed_written_read_back_and_distinct_q31() -> None:
    """Q-M9-31 : la graine des phases d'installation est un champ déclaré, écrite dans le point
    unique et la minimisation, relue dans le journal, distincte des graines dynamiques (aucune
    valeur tirée de l'horloge ; l'essai du 22 décembre montre qu'elle n'assure pas la
    reproductibilité du dernier chiffre)."""
    steps = 3000
    converged = [100.0 - 99.0 * (1 - math.exp(-k / 50)) for k in range(steps + 1)]
    outcome = judge_minimization(_run("m", _minimization_log(converged)), steps, "8")
    assert outcome.status is Status.FAIL and "seed imprimé 7, configuration 8" in outcome.message
    clash = make_test_spec(setup_seed=SourcedValue(11, TEST))
    with pytest.raises(ConfigurationError, match="setup_seed"):
        plan_protocol(clash)
    phases = build_phases(plan_protocol(make_test_spec()), M8_1 / "cellule.namd")
    minimization = next(p for p in phases if p.name == "minimisation")
    assert ("seed", "7") in minimization.expected()


# ------------------------------------------------------------------ M9.3.1


@pytest.mark.parametrize("index", range(27))
def test_image_distance_equals_the_reference_on_the_27_edge_cases_q12(index: int) -> None:
    """Q-M9.3-12 (b) : calcul exact plus rapide, égal **à l'égalité exacte des flottants** à la
    fonction de référence (`main` `763626e`, carré `d * d`) sur les 27 cas limites de M9.3.0 :
    trames réelles du relevé M9.1, soluté plus étendu que la moitié du côté, image la plus
    proche selon une diagonale (deux ou trois axes), soluté contre une face, cas dégénérés et
    globules de la taille d'étude."""
    name, points, side = edge_cases()[index]
    fast, reference = compare(image_distance, points, side)
    assert fast == reference, (name, fast, reference)


def test_edge_cases_cover_firas_categories_q12() -> None:
    names = [name for name, _, _ in edge_cases()]
    assert len(names) == 27
    for category in ("réel", "étendu", "diagonale 2 axes", "diagonale 3 axes", "face"):
        assert any(n.startswith(category) for n in names), category
    for name, points, side in edge_cases():
        if name.startswith("étendu"):
            spread = max(p[0] for p in points) - min(p[0] for p in points)
            assert spread > side / 2, name


def test_image_distance_equals_the_reference_on_every_releve_frame() -> None:
    psf = read_psf(M8_1 / "systeme.psf")
    solute = [k for k, a in enumerate(psf.atoms) if a.segment == psf.atoms[0].segment]
    for phase in ("nvt_r1", "npt_r1"):
        _count, frames = read_dcd(M9_1 / f"{phase}.dcd")
        assert frames
        for frame in frames:
            assert frame.cell is not None
            side = frame.cell[0]
            assert image_distance(frame, solute, side) == reference_image_distance(
                frame, solute, side
            )


def test_image_distance_of_an_empty_solute_is_infinite() -> None:
    frame = frame_of([(0.0, 0.0, 0.0)], 30.0)
    assert image_distance(frame, [], 30.0) == math.inf == reference_image_distance(frame, [], 30.0)


@pytest.mark.parametrize("value", [math.nan, math.inf])
def test_non_finite_dcd_coordinate_is_refused_and_never_judged(
    tmp_path: Path, value: float
) -> None:
    """Refus nommé à la lecture du `.dcd`, accepté par Firas (22 décembre 2026, 13 h UTC) :
    avant M9.3.1, un NaN rendait chaque comparaison fausse et box_margin passait en silence."""
    path = tmp_path / "faux.dcd"
    _write_dcd(path, [[(0.0, 0.0, 0.0), (1.0, 1.0, 1.0)], [(0.0, 0.0, 0.0), (1.0, value, 1.0)]], 30)
    with pytest.raises(StructureFormatError, match=r"image 2, y, atome 2 : coordonnée non finie"):
        read_dcd(path)
    outdir = _with_runs(tmp_path / "runs")
    side = float(dict(read_namd_config(outdir / "nvt_r1.namd"))["cellBasisVector1"].split()[0])
    atoms = len(read_psf(M8_1 / "systeme.psf").atoms)
    frame = [(0.0, 0.0, 0.0)] * atoms
    frame[0] = (value, 0.0, 0.0)
    _write_dcd(outdir / "sorties" / "npt_r1.dcd", [frame], side)
    results = _by_id(analyse_equilibration(outdir, 1, LINUX))
    for cid in (TILING, BOX_MARGIN):
        assert results[cid].status is Status.FAIL  # type: ignore[attr-defined]
        assert "trajectoire illisible" in results[cid].message  # type: ignore[attr-defined]
        assert "non finie" in results[cid].message  # type: ignore[attr-defined]


def test_non_finite_dcd_cell_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "faux.dcd"
    _write_dcd(path, [[(0.0, 0.0, 0.0)]], math.nan)
    with pytest.raises(StructureFormatError, match="image 1 : cellule non finie"):
        read_dcd(path)


def test_timestep_bound_is_read_with_its_page_q1(tmp_path: Path) -> None:
    """Q-M9.3-1 (a) : la borne de 2 fs vient de `namd_protocol.yaml`, avec sa page, jamais du
    code ; le message d'échec cite la borne et sa source."""
    table = load_protocol_table()
    assert table.max_rigid_timestep_fs == 2
    assert "guide p. 88" in table.max_rigid_timestep_source
    assert not hasattr(protocol_checks, "MAX_RIGID_TIMESTEP_FS")
    outdir = _write(tmp_path)
    path = outdir / "nvt_r1.namd"
    text = path.read_text(encoding="utf-8")
    path.write_text(
        re.sub(r"^timestep( +)2\.0$", r"timestep\g<1>2.5", text, flags=re.M),
        encoding="utf-8",
        newline="\n",
    )
    outcome = _by_id(judge_protocol(outdir, make_test_spec(), M8_1 / "cellule.namd"))[
        TIMESTEP_CONSTRAINTS
    ]
    assert outcome.status is Status.FAIL  # type: ignore[attr-defined]
    message = outcome.message  # type: ignore[attr-defined]
    assert "nvt_r1 : timestep ['2.5'] (≤ 2 fs avec rigidBonds all ; guide p. 88" in message


def test_timestep_bound_without_value_or_source_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = yaml.safe_load(namd_protocol.DATA_FILE.read_text(encoding="utf-8"))
    cases = (
        ({"max_rigid_timestep_fs": 0, "max_rigid_timestep_source": "x"}, "non positive"),
        ({"max_rigid_timestep_fs": 2, "max_rigid_timestep_source": " "}, "sans source"),
        ({"max_rigid_timestep_source": "x"}, "max_rigid_timestep_fs"),
    )
    try:
        for k, (bounds, match) in enumerate(cases):
            raw["check_bounds"] = bounds
            path = tmp_path / f"table{k}.yaml"
            path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
            monkeypatch.setattr(namd_protocol, "DATA_FILE", path)
            load_protocol_table.cache_clear()
            with pytest.raises(ReferenceDataError, match=match):
                load_protocol_table()
    finally:
        load_protocol_table.cache_clear()


def test_scripts_analyse_each_replica_after_its_npt_q2(tmp_path: Path) -> None:
    """Q-M9.3-2 (a) : `analyse-equilibration` juste après la NPT de chaque réplique, arrêt sur
    échec : la production d'une réplique ne part jamais d'une équilibration en échec."""
    outdir = _write(tmp_path)
    shell = (outdir / "lancer.sh").read_text(encoding="utf-8").splitlines()
    ps1 = (outdir / "lancer.ps1").read_bytes().decode("ascii").split("\r\n")
    for lines, launch, analyse in ((shell, "lancer", "analyser"), (ps1, "Lancer", "Analyser")):
        calls = [line for line in lines if line.startswith((f"{launch} ", f"{analyse} "))]
        for k in (1, 2):
            npt = calls.index(f"{launch} npt_r{k}")
            assert calls[npt + 1] == f"{analyse} {k}"
            production = [i for i, c in enumerate(calls) if c == f"{launch} production_r{k}"]
            assert all(i > npt + 1 for i in production)
        assert sum(c.startswith(f"{analyse} ") for c in calls) == 2
    # Chaque fonction d'analyse, entière : appel puis arrêt sur un code non nul.
    for lines, block in (
        (
            shell,
            [
                "analyser() {",
                '  "$PEPFORGE" analyse-equilibration . --replica "$1" '
                f"--platform {LINUX} || exit 1",
                "}",
            ],
        ),
        (
            ps1,
            [
                "function Analyser([int]$replique) {",
                "    & $Pepforge analyse-equilibration . --replica $replique --platform "
                "Win64-multicore",
                "    if ($LASTEXITCODE -ne 0) { exit 1 }",
                "}",
            ],
        ),
    ):
        start = lines.index(block[0])
        assert lines[start : start + len(block)] == block


def test_blocking_levels_pairwise_averages_without_verdict_q8() -> None:
    levels = blocking_levels([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0])
    assert [(level, n) for level, n, _, _ in levels] == [(0, 8), (1, 4), (2, 2)]
    assert levels[0][2] == pytest.approx(math.sqrt(6.0) / math.sqrt(8.0))
    assert levels[0][3] == pytest.approx(levels[0][2] / math.sqrt(14.0))
    assert levels[1][2] == pytest.approx(math.sqrt(20.0 / 3.0) / 2.0)
    assert levels[2][2] == pytest.approx(2.0)
    odd = blocking_levels([1.0, 2.0, 3.0, 4.0, 5.0])
    assert [(level, n) for level, n, _, _ in odd] == [(0, 5), (1, 2)]
    assert blocking_levels([1.0]) == []


def test_blocking_levels_average_pairs_on_a_non_linear_series_q8() -> None:
    """Défaut C07 (campagne de M9.3.1) : sur une série linéaire, garder le premier élément de
    chaque paire donne le même écart-type que la moyenne des paires ; sur cette série, calculée
    à la main, les paires (1, 3), (2, 6), (4, 4), (9, 3) donnent (2, 4, 4, 6), puis (3, 5),
    alors que les premiers éléments (1, 2, 4, 9) donneraient une autre erreur-type.

    Niveau 0 : moyenne 4, somme des carrés des écarts 44, variance 44/7, erreur-type
    √(44/7 / 8) = √(11/14). Niveau 1 : somme 8, variance 8/3, erreur-type √(8/3 / 4) = √(2/3).
    Niveau 2 : somme 2, variance 2, erreur-type √(2/2) = 1. Incertitude : erreur-type
    / √(2 (n − 1)), soit / √14, / √6 et / √2."""
    levels = blocking_levels([1.0, 3.0, 2.0, 6.0, 4.0, 4.0, 9.0, 3.0])
    assert [(level, n) for level, n, _, _ in levels] == [(0, 8), (1, 4), (2, 2)]
    assert levels[0][2] == pytest.approx(math.sqrt(11.0 / 14.0))
    assert levels[0][3] == pytest.approx(math.sqrt(11.0 / 14.0) / math.sqrt(14.0))
    assert levels[1][2] == pytest.approx(math.sqrt(2.0 / 3.0))
    assert levels[1][3] == pytest.approx(math.sqrt(2.0 / 3.0) / math.sqrt(6.0))
    assert levels[2][2] == pytest.approx(1.0)
    assert levels[2][3] == pytest.approx(1.0 / math.sqrt(2.0))


def test_stability_reports_the_blocking_table_without_verdict_q8(tmp_path: Path) -> None:
    outdir = _with_runs(tmp_path)
    details = _by_id(analyse_equilibration(outdir, 1, LINUX))[STABILITY].details  # type: ignore[attr-defined]
    assert "Q-M9.3-8" in details["méthode_des_blocs"]
    assert "aucune référence citée avant le dépôt" in details["méthode_des_blocs"]
    for column in ("TEMP", "VOLUME", "POTENTIAL"):
        # Assertion de présence (défaut C10 de la campagne de M9.3.1) : une table absente est
        # une assertion en échec, jamais une KeyError.
        assert f"blocs_{column}" in details, sorted(details)
        assert details[f"blocs_{column}"].startswith("niveau 0 : ")
        assert details[f"blocs_{column}"].endswith("(sans verdict)")


def test_blocking_report_with_zero_spread_says_undefined() -> None:
    report = protocol_checks._blocking_report([3.0, 3.0, 3.0, 3.0])
    assert "g indéfini (erreur-type nulle au niveau 0)" in report


def test_protocol_stage_at_level_2_without_option_reports_geometry_not_executed(
    tmp_path: Path,
) -> None:
    """Q-M9.3-9 (a) : au niveau 2 sans l'option psfgen et NAMD, la géométrie est rendue
    « non exécuté » nommant l'option, jamais réussie ; au niveau 1 elle n'est pas produite."""
    for level, produced in (
        (ValidationLevel.NUMERIC_COHERENCE, False),
        (ValidationLevel.STRUCTURAL_COHERENCE, True),
    ):
        config = PrepConfig(
            goal=SimulationGoal.FREE_PEPTIDE, protocol=make_test_spec(), validation_level=level
        )
        output = ProtocolStage(None).run(
            _solvation_output(_system_files()), StageContext(config, tmp_path / level.name)
        )
        results = _by_id(output.results)
        assert (GEOMETRY_CONTROL in results) is produced
        checks = [c.check_id for c in protocol_stage_checks(level)]
        assert (GEOMETRY_CONTROL in checks) is produced
        if produced:
            geometry = results[GEOMETRY_CONTROL]
            assert geometry.status is Status.FAIL  # type: ignore[attr-defined]
            assert geometry.message.endswith(  # type: ignore[attr-defined]
                "non exécuté : option psfgen et NAMD désactivée, NAMD non lancé"
            )


def test_geometry_is_judged_only_after_a_minimization_that_ran_and_passed(tmp_path: Path) -> None:
    """Défauts C03 et C04 (campagne de M9.3.1) : `ProtocolStage._geometry` juge le `.coor` de la
    minimisation seulement si NAMD l'a lancée et réussie, et si le manifeste nomme son
    outputName ; sinon « non exécuté » nommant la cause, même quand les fichiers sont là.
    Fichiers : système de M8.1 et relevé `minimisation_m9_3.coor` (même ordre d'atomes)."""
    psf = read_psf(M8_1 / "systeme.psf")
    shutil.copyfile(M8_1 / "systeme.pdb", tmp_path / namd_protocol.PDB_NAME)
    shutil.copyfile(M9_1 / "minimisation_m9_3.coor", tmp_path / "min_test.coor")

    def manifest(*keywords: tuple[str, str]) -> Manifest:
        phase = {"name": namd_protocol.MINIMIZATION, "keywords": [list(k) for k in keywords]}
        return Manifest(tmp_path, {"phases": [phase]})

    named = manifest(("minimize", "10000"), ("outputName", "min_test"))
    passed = PhaseRun("minimisation", RunVerdict("namd3", RunStatus.PASS, returncode=0), "")
    failed = PhaseRun("minimisation", RunVerdict("namd3", RunStatus.FAIL, returncode=1), "")
    judged = ProtocolStage._geometry(tmp_path, named, psf, passed)
    assert judged.check_id == GEOMETRY_CONTROL
    assert judged.status is Status.PASS, judged.message
    for chosen, run, cause in (
        (named, None, "minimisation non lancée par NAMD"),
        (named, failed, "minimisation en échec (namd3 : FAIL ; code 1)"),
        (manifest(("minimize", "10000")), passed, "outputName absent de la minimisation"),
    ):
        refused = ProtocolStage._geometry(tmp_path, chosen, psf, run)
        assert refused.check_id == GEOMETRY_CONTROL
        assert refused.status is Status.FAIL
        assert refused.message.endswith(f" : non exécuté : {cause}"), refused.message


def test_audit_at_level_2_names_the_namd_option_for_geometry() -> None:
    results = _by_id(
        tuple(
            audit(
                ValidationLevel.STRUCTURAL_COHERENCE,
                [],
                InputRoute.SEQUENCE,
                SimulationGoal.FREE_PEPTIDE,
            )
        )
    )
    geometry = results[GEOMETRY_CONTROL]
    assert geometry.status is Status.FAIL  # type: ignore[attr-defined]
    assert geometry.message.endswith(  # type: ignore[attr-defined]
        "demandé mais non exécuté par cette préparation (demande l'option psfgen et NAMD)"
    )


# ------------------------------------------------------------------ M9.3.3 : valeurs et lacunes

SETUP_EXPECTED = {
    ("point_unique", "temperature"): (
        "0",
        "décision de Firas du 15 décembre 2026 (option a), gardée pour le point unique et la "
        "minimisation (Q-M9-16) ; écart au guide p. 87 rapporté",
    ),
    ("point_unique", "run"): ("0", "point unique (cadrage 3.1, limitation 13 de l'étape 8)"),
    ("minimisation", "temperature"): (
        "0",
        "décision de Firas du 15 décembre 2026 (option a), gardée pour le point unique et la "
        "minimisation (Q-M9-16) ; écart au guide p. 87 rapporté",
    ),
}
"""Valeurs et sources écrites jusqu'à M9.3.1 comme texte dans `engines/namd_protocol.py`,
recopiées ici pour juger la table (critère 1 de l'étape 9, consigne de Firas du 23 décembre
2026)."""


def _table_copy(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, raw: object, name: str) -> None:
    """Copie de `namd_protocol.yaml` modifiée, lue à la place de la table versionnée."""
    path = tmp_path / name
    path.write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8")
    monkeypatch.setattr(namd_protocol, "DATA_FILE", path)
    load_protocol_table.cache_clear()


def _raw_table() -> dict[str, object]:
    raw = yaml.safe_load(namd_protocol.DATA_FILE.read_text(encoding="utf-8"))
    assert isinstance(raw, dict)
    return raw


def _source_before(path: Path, keyword: str) -> list[str]:
    """Commentaire de source écrit juste avant chaque ligne du mot-clé dans une configuration."""
    lines = path.read_text(encoding="utf-8").splitlines()
    return [
        lines[k - 1].removeprefix(f"# {keyword} : ")
        for k, line in enumerate(lines)
        if line.split()[:1] == [keyword] and lines[k - 1].startswith(f"# {keyword} : ")
    ]


def test_setup_values_are_read_from_the_table_with_their_source(tmp_path: Path) -> None:
    """Critère 1 de l'étape 9 (M9.3.3) : `temperature 0` (point unique, minimisation) et
    `run 0` (point unique) viennent de `setup_phases`, chacun avec sa source, et sont écrits à la
    position qu'ils avaient (temperature juste avant la graine ; run en dernier)."""
    table = load_protocol_table()
    read = {
        (phase, keyword): (setting.value, setting.source)
        for phase, settings in table.setup.items()
        for keyword, setting in settings.items()
    }
    assert read == SETUP_EXPECTED
    assert not hasattr(namd_protocol, "ZERO_TEMPERATURE_SOURCE")
    outdir = _write(tmp_path)
    for (phase, keyword), (value, source) in SETUP_EXPECTED.items():
        path = outdir / f"{phase}.namd"
        assert [v for k, v in read_namd_config(path) if k == keyword] == [value], (phase, keyword)
        assert _source_before(path, keyword) == [source], (phase, keyword)
    for phase in ("point_unique", "minimisation"):
        keywords = [k for k, _ in read_namd_config(outdir / f"{phase}.namd")]
        assert keywords[keywords.index("temperature") + 1] == "seed", phase
    assert [k for k, _ in read_namd_config(outdir / "point_unique.namd")][-1] == "run"


def test_setup_values_written_follow_the_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Les trois valeurs sont relues par le code : une table où elles changent change les
    configurations écrites, phase par phase (valeurs et sources témoins, jamais retenues)."""
    raw = _raw_table()
    marks = {
        ("point_unique", "temperature"): ("11", "témoin P-T"),
        ("point_unique", "run"): ("12", "témoin P-R"),
        ("minimisation", "temperature"): ("13", "témoin M-T"),
    }
    setup = raw["setup_phases"]
    assert isinstance(setup, dict)
    for (phase, keyword), (value, source) in marks.items():
        (entry,) = [e for e in setup[phase] if e["keyword"] == keyword]
        entry["value"], entry["source"] = value, source
    _table_copy(tmp_path, monkeypatch, raw, "namd_protocol.yaml")
    try:
        outdir = _write(tmp_path)
    finally:
        load_protocol_table.cache_clear()
    for (phase, keyword), (value, source) in marks.items():
        path = outdir / f"{phase}.namd"
        assert [v for k, v in read_namd_config(path) if k == keyword] == [value], (phase, keyword)
        assert _source_before(path, keyword) == [source], (phase, keyword)


def _drop(raw: dict[str, object], phase: str, keyword: str) -> None:
    setup = raw["setup_phases"]
    assert isinstance(setup, dict)
    kept = [e for e in setup[phase] if e["keyword"] != keyword]
    assert len(kept) == len(setup[phase]) - 1, (phase, keyword)
    setup[phase] = kept


def _entry(raw: dict[str, object], phase: str, keyword: str) -> dict[str, object]:
    setup = raw["setup_phases"]
    assert isinstance(setup, dict)
    (entry,) = [e for e in setup[phase] if e["keyword"] == keyword]
    assert isinstance(entry, dict)
    return entry


def _setup_case(name: str, raw: dict[str, object]) -> str:
    """Applique le cas `name` à la copie `raw` ; rend le texte attendu dans le refus."""
    setup = raw["setup_phases"]
    assert isinstance(setup, dict)
    if name == "section absente":
        del raw["setup_phases"]
        return "setup_phases : section absente ou mal formée"
    if name == "phase absente":
        del setup["minimisation"]
        return "setup_phases.minimisation absente ou mal formée"
    if name == "phase inconnue":
        setup["nvt"] = list(setup["minimisation"])
        return "setup_phases : phase inconnue nvt"
    if name.startswith("absent "):
        phase, keyword = name.removeprefix("absent ").split(".")
        _drop(raw, phase, keyword)
        return f"setup_phases.{phase} : {keyword} absent"
    if name == "valeur absente":
        del _entry(raw, "point_unique", "run")["value"]
        return "setup_phases.point_unique.run sans valeur ou sans source"
    if name == "valeur vide":
        _entry(raw, "minimisation", "temperature")["value"] = " "
        return "setup_phases.minimisation.temperature sans valeur ou sans source"
    if name == "source absente":
        del _entry(raw, "point_unique", "temperature")["source"]
        return "setup_phases.point_unique.temperature sans valeur ou sans source"
    if name == "source vide":
        _entry(raw, "point_unique", "run")["source"] = " "
        return "setup_phases.point_unique.run sans valeur ou sans source"
    if name == "en double":
        setup["point_unique"].append(dict(_entry(raw, "point_unique", "run")))
        return "setup_phases.point_unique.run en double"
    if name == "mot-clé que le code n'écrit pas":
        _entry(raw, "minimisation", "temperature")["keyword"] = "Temperature"
        return "setup_phases.minimisation : mot-clé Temperature que le code n'écrit pas"
    if name == "déjà écrit par les réglages communs":
        excluded = raw["single_point_settings_excluded"]
        assert isinstance(excluded, list) and "temperature" in excluded
        excluded.remove("temperature")
        return "setup_phases.point_unique.temperature : mot-clé en double"
    raise AssertionError(name)


SETUP_CASES = (
    "section absente",
    "phase absente",
    "phase inconnue",
    "absent point_unique.temperature",
    "absent point_unique.run",
    "absent minimisation.temperature",
    "valeur absente",
    "valeur vide",
    "source absente",
    "source vide",
    "en double",
    "mot-clé que le code n'écrit pas",
    "déjà écrit par les réglages communs",
)


@pytest.mark.parametrize("case", SETUP_CASES)
def test_setup_entry_missing_or_malformed_is_refused_at_load(
    case: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Consigne de Firas du 23 décembre 2026 : les valeurs des phases d'installation sont
    refusées au chargement si elles manquent ; refus nommé (fichier, phase, mot-clé), vérifié
    par son type."""
    raw = _raw_table()
    expected = _setup_case(case, raw)
    _table_copy(tmp_path, monkeypatch, raw, "namd_protocol.yaml")
    try:
        with pytest.raises(Exception) as caught:
            load_protocol_table()
    finally:
        load_protocol_table.cache_clear()
    assert isinstance(caught.value, ReferenceDataError), type(caught.value)
    assert f"namd_protocol.yaml : {expected}" in str(caught.value), str(caught.value)


def _fftw_estimate_problems(outdir: Path) -> list[str]:
    """Configurations écrites où `FFTWEstimate` n'est pas relu une seule fois à `yes` (guide
    p. 59 ; essai du 22 décembre 2026, Q-M9-33 : sans lui, le point unique n'est pas
    reproductible octet pour octet)."""
    out = []
    for path in sorted(outdir.glob("*.namd")):
        values = [v for k, v in read_namd_config(path) if k.lower() == "fftwestimate"]
        if values != ["yes"]:
            out.append(f"{path.stem} : {values}")
    return out


CONFIGS_OF_THE_TEST_SPEC = (
    "minimisation",
    "npt_r1",
    "npt_r2",
    "nvt_r1",
    "nvt_r2",
    "point_unique",
    "production_r1",
    "production_r2",
)


def test_fftw_estimate_is_reread_in_every_written_config(tmp_path: Path) -> None:
    """Lacune 1 du bilan de l'étape 9 (défaut M2 de M9.3.2) : `FFTWEstimate yes` relu dans
    chacune des huit configurations écrites, valeur attendue tenue par le test."""
    outdir = _write(tmp_path)
    assert tuple(sorted(p.stem for p in outdir.glob("*.namd"))) == CONFIGS_OF_THE_TEST_SPEC
    assert _fftw_estimate_problems(outdir) == []


@pytest.mark.parametrize("case", ["retiré de la table entière", "mis à no"])
def test_fftw_estimate_removed_or_set_to_no_is_reported_in_every_config(
    case: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Face FAIL de la lacune 1 : table où `FFTWEstimate` est retiré de `common` et de
    `required_keywords`, ou mis à `no` ; la relecture signale chacune des huit configurations."""
    raw = _raw_table()
    common, required = raw["common"], raw["required_keywords"]
    assert isinstance(common, list) and isinstance(required, list)
    (entry,) = [e for e in common if e["keyword"] == "FFTWEstimate"]
    if case == "mis à no":
        entry["value"] = "no"
        expected = "['no']"
    else:
        common.remove(entry)
        required.remove("FFTWEstimate")
        expected = "[]"
    _table_copy(tmp_path, monkeypatch, raw, "namd_protocol.yaml")
    try:
        outdir = _write(tmp_path)
    finally:
        load_protocol_table.cache_clear()
    assert _fftw_estimate_problems(outdir) == [
        f"{name} : {expected}" for name in CONFIGS_OF_THE_TEST_SPEC
    ]


PATCH_GRID_RELEVE = "Info: PATCH GRID IS 1 (PERIODIC) BY 1 (PERIODIC) BY 1 (PERIODIC)"
PATCH_GRID_2 = "Info: PATCH GRID IS 2 (PERIODIC) BY 2 (PERIODIC) BY 2 (PERIODIC)"


def _synthetic_xst(path: Path, sides: list[float]) -> None:
    """.xst synthétique au format de NAMD 3.0.3 (en-tête du relevé M9.1), cellule cubique."""
    lines = [
        "# NAMD extended system trajectory file",
        "#$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w",
    ]
    lines += [f"{10 * k} {s} 0 0 0 {s} 0 0 0 {s} 0 0 0 0 0 0 0 0 0" for k, s in enumerate(sides)]
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def test_box_margin_patch_grid_guard_fails_on_a_synthetic_xst(tmp_path: Path) -> None:
    """Lacune 2 du bilan de l'étape 9 (défaut M1 de M9.3.2) : garde de la grille de patchs
    (interprétation du guide p. 197, Q-M9-22) jugée seule. Journal NPT du relevé M9.1, grille
    portée à 2 × 2 × 2 (PATCH DIMENSION 16.995 et 1-AWAY relus tels quels) : seuil 33,99 Å,
    au-dessus de la garde 2 × pairlistdist (28 Å). Face PASS à 34,5 Å partout ; une ligne de la
    NPT à 33,5 Å ne passe que sous la garde des patchs, que le message nomme."""
    outdir = _with_runs(tmp_path)
    log = outdir / "npt_r1.log"
    lines = log.read_text(encoding="utf-8").splitlines()
    assert lines.count(PATCH_GRID_RELEVE) == 1
    lines[lines.index(PATCH_GRID_RELEVE)] = PATCH_GRID_2
    log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    nvt, npt = (outdir / "sorties" / f"{phase}.xst" for phase in ("nvt_r1", "npt_r1"))
    _synthetic_xst(nvt, [34.5] * 3)
    _synthetic_xst(npt, [34.5] * 5)
    passed = _by_id(analyse_equilibration(outdir, 1, LINUX))[BOX_MARGIN]
    assert passed.status is Status.PASS, passed.message  # type: ignore[attr-defined]
    _synthetic_xst(npt, [34.5, 34.5, 33.5, 34.5, 34.5])
    failed = _by_id(analyse_equilibration(outdir, 1, LINUX))[BOX_MARGIN]
    assert failed.status is Status.FAIL  # type: ignore[attr-defined]
    message = failed.message  # type: ignore[attr-defined]
    assert (
        "1 ligne(s) du .xst : côté / patchs (2, 2, 2) ≤ PATCH DIMENSION 16.995 / (1, 1, 1) "
        "(interprétation du guide p. 197, Q-M9-22)"
    ) in message, message
    assert "2 × pairlistdist" not in message, message
