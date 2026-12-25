"""Contrôles du protocole NAMD (étape 9, M9.1 et M9.2).

Arbitrages de Firas du 21 décembre 2026 (cadrage, section 9 ; présentation M9.0, section 12).

Niveau 0, sur les fichiers écrits par `write_protocol` (« attendu contre produit ») :
`protocol.files`, `protocol.timestep_constraints`, `protocol.long_range_electrostatics`,
`protocol.replicas`. L'attendu est recalculé depuis le `ProtocolSpec` et la table versionnée,
jamais relu dans le manifeste qu'on contrôle.

Niveau 1, lancés par PepForge avec l'option psfgen et NAMD : `energy.single_point_pme` (point
unique PME du système solvaté) et `energy.minimization` (règle de construction de Firas).

Niveau 2, jugé par `ProtocolStage` juste après la minimisation, avec la même option (arbitrage
Q-M9.3-9 (a) de Firas, 22 décembre 2026) : `geometry.after_minimization`
(`pipeline/geometry_checks.py`).

Niveau 2, sur les sorties d'une équilibration lancée hors de PepForge (`check-run`,
`analyse-equilibration`) : `dynamics.run_logs`, `equilibration.stability`,
`equilibration.tiling_erased`, `equilibration.box_margin`.

Politique des journaux (arbitrage Q-M9-21 (c)) : les résumés « Info: N pairlist warnings »
sont comptés et rapportés par phase, sans verdict ; restent des `FAIL` toute ligne signalée
hors exception TIP3 (dont un FATAL de grille de patchs, catégorie `cell_too_small`) et tout
code non nul. Violation de marge : motif non provoqué (limitation, Q-M9-27 (b)).
"""

from __future__ import annotations

import bisect
import hashlib
import math
import statistics
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path

import yaml

from pepforge.checks.base import Check, CheckResult, Status
from pepforge.checks.inventory import CHARGE_TOLERANCE
from pepforge.checks.levels import CONTROLS
from pepforge.config import ProtocolSpec, SimulationGoal, ValidationLevel
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd_log import RunLog, read_run_log
from pepforge.engines.namd_protocol import (
    DYNAMICS_KINDS,
    LINUX_SCRIPT,
    MINIMIZATION,
    NPT,
    NVT,
    PDB_NAME,
    PRODUCTION,
    PSF_NAME,
    SINGLE_POINT,
    WATER_PRM_NAME,
    WINDOWS_SCRIPT,
    EquilibrationRules,
    Manifest,
    ProtocolFiles,
    TilingRecord,
    build_phases,
    expected_scripts,
    load_protocol_table,
    plan_protocol,
    read_manifest,
    read_namd_config,
    write_protocol,
)
from pepforge.engines.namd_single_point import PRM_NAME, NamdLog, non_finite_columns, read_namd_log
from pepforge.engines.namd_solvation import read_cell
from pepforge.engines.namd_tools import NamdToolchain, RunStatus, RunVerdict, load_tools_table
from pepforge.engines.namd_trajectory import DcdFrame, XstLine, read_dcd, read_xst
from pepforge.engines.namd_water_exception import classify_namd_with_water
from pepforge.engines.psf import PsfFile, read_psf
from pepforge.exceptions import ConfigurationError, StructureFormatError, UnsupportedFeatureError
from pepforge.pipeline.geometry_checks import GEOMETRY_CONTROL, judge_minimization_geometry
from pepforge.pipeline.solvation_checks import SolvationOutput, read_settings
from pepforge.pipeline.stage import StageContext, raw_verdict_mention
from pepforge.residues.solvation_rules import load_solvation_rules

PROTOCOL_FILES = "protocol.files"
TIMESTEP_CONSTRAINTS = "protocol.timestep_constraints"
LONG_RANGE = "protocol.long_range_electrostatics"
REPLICAS = "protocol.replicas"
PROTOCOL_CONTROLS = (PROTOCOL_FILES, TIMESTEP_CONSTRAINTS, LONG_RANGE, REPLICAS)
SINGLE_POINT_CONTROL = "energy.single_point_pme"
MINIMIZATION_CONTROL = "energy.minimization"
RUN_LOGS = "dynamics.run_logs"
STABILITY = "equilibration.stability"
TILING = "equilibration.tiling_erased"
BOX_MARGIN = "equilibration.box_margin"
EQUILIBRATION_CONTROLS = (RUN_LOGS, STABILITY, TILING, BOX_MARGIN)


def _control(control_id: str) -> tuple[str, str, str | None]:
    control = next(c for c in CONTROLS if c.control_id == control_id)
    return (
        f"niveau {int(control.level)} — {control.label}",
        control.expected_face,
        control.checklist_item,
    )


def result(
    control_id: str, problems: Sequence[str], ok_message: str, **details: str
) -> CheckResult:
    """`PASS` sans problème, sinon `FAIL` nommant chacun ; face attendue dans les détails."""
    prefix, face, item = _control(control_id)
    if problems:
        message = f"{prefix} : " + " ; ".join(problems)
        status = Status.FAIL
    else:
        message = f"{prefix} : {ok_message}"
        status = Status.PASS
    return CheckResult(
        control_id,
        status,
        message,
        checklist_item=item,
        details={"face_attendue": face, **details},
    )


def not_executed(control_ids: Sequence[str], cause: str) -> tuple[CheckResult, ...]:
    """`FAIL` « non exécuté », jamais `NOT_VERIFIED`."""
    return tuple(result(cid, [f"non exécuté : {cause}"], "") for cid in control_ids)


# ------------------------------------------------------------------ niveau 0


def _keywords_of(path: Path) -> list[tuple[str, str]] | None:
    try:
        return read_namd_config(path)
    except (OSError, UnicodeDecodeError):
        return None


def _values(pairs: list[tuple[str, str]], keyword: str) -> list[str]:
    return [v for k, v in pairs if k.lower() == keyword.lower()]


def _script_order(path: Path, word: str) -> list[str] | None:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None
    return [line.split()[1] for line in text.splitlines() if line.startswith(f"{word} ")]


def _script_problems(path: Path, word: str, order: list[str], expected: bytes) -> list[str]:
    """Script de pilotage comparé au contenu attendu, octet pour octet.

    L'ordre des phases est relu séparément pour nommer l'écart quand c'est lui qui change ;
    toute autre modification (contrôle `check-run` retiré, garde du SHA-256 de `namd3` retirée)
    est vue par la comparaison du contenu."""
    try:
        produced = path.read_bytes()
    except OSError:
        return [f"{path.name} absent ou illisible"]
    found = _script_order(path, word)
    problems = []
    if found is None:
        problems.append(f"{path.name} absent ou illisible")
    elif found != order:
        problems.append(f"{path.name} : phases lancées {found}, attendu {order}")
    if produced != expected:
        lines = produced.splitlines()
        wanted = expected.splitlines()
        first = next(
            (
                i
                for i in range(max(len(lines), len(wanted)))
                if lines[i : i + 1] != wanted[i : i + 1]
            ),
            0,
        )
        problems.append(
            f"{path.name} : contenu différent de celui écrit par PepForge "
            f"(première différence ligne {first + 1} : "
            f"{lines[first : first + 1]!r} au lieu de {wanted[first : first + 1]!r})"
        )
    return problems


def judge_protocol(directory: Path, spec: ProtocolSpec, cell: Path) -> tuple[CheckResult, ...]:
    """Les quatre contrôles `protocol.*` sur le protocole écrit dans `directory`.

    L'attendu est recalculé depuis `spec` et la cellule de l'étape 8 (`cell`)."""
    plan = plan_protocol(spec)
    phases = build_phases(plan, cell)
    expected = {p.name: p for p in phases if p.kind != PRODUCTION or plan.is_test}
    try:
        manifest = read_manifest(directory)
    except ConfigurationError as error:
        return not_executed(PROTOCOL_CONTROLS, str(error))
    files_problems: list[str] = []
    read: dict[str, list[tuple[str, str]]] = {}
    for name, phase in expected.items():
        pairs = _keywords_of(directory / f"{name}.namd")
        if pairs is None:
            files_problems.append(f"{name}.namd absent ou illisible")
            continue
        read[name] = pairs
        wanted = phase.expected()
        if pairs != wanted:
            missing = [kv for kv in wanted if kv not in pairs]
            extra = [kv for kv in pairs if kv not in wanted]
            detail = (
                f"manquants {missing[:3]}, en trop {extra[:3]}" if missing or extra else "ordre"
            )
            files_problems.append(f"{name}.namd différent de l'attendu ({detail})")
    written = sorted(p.name for p in directory.glob("*.namd"))
    unexpected = sorted(set(written) - {f"{n}.namd" for n in expected})
    if unexpected:
        files_problems.append(f"configurations non attendues : {unexpected}")
    manifest_names = [p["name"] for p in manifest.phases]
    order = list(expected)
    if manifest_names != order:
        files_problems.append(f"manifeste : phases {manifest_names}, attendu {order}")
    for entry in manifest.phases:
        listed = expected.get(entry["name"])
        if listed is not None and [tuple(x) for x in entry["keywords"]] != listed.expected():
            files_problems.append(f"manifeste : mots-clés de {entry['name']} différents")
    digests = manifest.data.get("files", {})
    for name in (PSF_NAME, PDB_NAME, PRM_NAME, WATER_PRM_NAME):
        path = directory / name
        if not path.is_file():
            files_problems.append(f"{name} absent")
        elif digests.get(name) != _sha256(path):
            files_problems.append(f"{name} : SHA-256 différent du manifeste")
    wanted_scripts = expected_scripts(list(expected.values()))
    files_problems += _script_problems(
        directory / LINUX_SCRIPT, "lancer", order, wanted_scripts[LINUX_SCRIPT]
    )
    files_problems += _script_problems(
        directory / WINDOWS_SCRIPT, "Lancer", order, wanted_scripts[WINDOWS_SCRIPT]
    )
    if not plan.is_test and any(p.kind == PRODUCTION for p in phases):
        note = "production d'étude non écrite (nbxmod 5, Q-M9-16)"
    else:
        note = "production écrite (ProtocolSpec de test)" if plan.is_test else ""
    results = [
        result(
            PROTOCOL_FILES,
            files_problems,
            f"{len(expected)} configurations relues conformes, copies et scripts conformes",
            note=note,
        )
    ]
    results.append(_timestep(read, expected))
    results.append(_long_range(read, expected, cell))
    results.append(_replicas(read, plan.replicas, plan.seeds, expected))
    return tuple(results)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _timestep(
    read: dict[str, list[tuple[str, str]]], expected: Mapping[str, object]
) -> CheckResult:
    problems: list[str] = []
    table = load_protocol_table()
    bound = table.max_rigid_timestep_fs
    dynamics = [name for name in read if name.split("_r")[0] in DYNAMICS_KINDS]
    if not dynamics:
        problems.append("aucune configuration de dynamique relue")
    for name in dynamics:
        pairs = read[name]
        if _values(pairs, "rigidBonds") != ["all"]:
            problems.append(f"{name} : rigidBonds {_values(pairs, 'rigidBonds')} (all attendu)")
        steps = _values(pairs, "timestep")
        try:
            too_long = len(steps) != 1 or Decimal(steps[0]) > bound
        except ArithmeticError:
            too_long = True
        if too_long:
            problems.append(
                f"{name} : timestep {steps} (≤ {bound} fs avec rigidBonds all ; "
                f"{table.max_rigid_timestep_source})"
            )
        if _values(pairs, "langevinPiston") == ["on"] and _values(pairs, "useGroupPressure") != [
            "yes"
        ]:
            problems.append(f"{name} : piston sans useGroupPressure yes (guide p. 95)")
    return result(
        TIMESTEP_CONSTRAINTS,
        problems,
        f"{len(dynamics)} dynamiques : rigidBonds all, pas ≤ {bound} fs",
        borne_du_pas=f"{bound} fs ({table.max_rigid_timestep_source})",
    )


def _long_range(
    read: dict[str, list[tuple[str, str]]], expected: Mapping[str, object], cell: Path
) -> CheckResult:
    problems: list[str] = []
    side = read_cell(cell).vectors[0][0]
    for name, pairs in read.items():
        if _values(pairs, "PME") != ["yes"]:
            problems.append(f"{name} : PME {_values(pairs, 'PME')}")
        for key in ("PMEGridSpacing", "PMEInterpOrder"):
            if len(_values(pairs, key)) != 1:
                problems.append(f"{name} : {key} absent ou répété")
        try:
            switch = Decimal(_values(pairs, "switchdist")[0])
            cutoff = Decimal(_values(pairs, "cutoff")[0])
            pairlist = Decimal(_values(pairs, "pairlistdist")[0])
        except (IndexError, ArithmeticError):
            problems.append(f"{name} : switchdist, cutoff ou pairlistdist absent")
            continue
        if not switch < cutoff <= pairlist:
            problems.append(
                f"{name} : switchdist {switch}, cutoff {cutoff}, pairlistdist {pairlist}"
            )
        has_cell = len(_values(pairs, "cellBasisVector1")) == 1
        if not has_cell and len(_values(pairs, "extendedSystem")) != 1:
            problems.append(f"{name} : aucune cellule périodique")
        if has_cell and not Decimal(str(side)) > 2 * pairlist:
            problems.append(f"{name} : côté {side} ≤ 2 × pairlistdist {pairlist} (Q-M8.0-3)")
    return result(LONG_RANGE, problems, f"{len(read)} configurations : PME et coupures déclarés")


def _replicas(
    read: dict[str, list[tuple[str, str]]],
    replicas: int,
    seeds: Sequence[object],
    expected: Mapping[str, object],
) -> CheckResult:
    problems: list[str] = []
    if replicas < 2:
        problems.append(f"{replicas} réplique(s) : au moins deux (Q-M9-14)")
    found: dict[str, str] = {}
    for name, pairs in read.items():
        kind = name.split("_r")[0]
        if kind not in DYNAMICS_KINDS:
            continue
        values = _values(pairs, "seed")
        if len(values) != 1:
            problems.append(f"{name} : graine absente ou répétée")
            continue
        found[name] = values[0]
    for k, entry in enumerate(seeds, start=1):
        for kind in DYNAMICS_KINDS:
            name = f"{kind}_r{k}"
            if name not in expected:
                continue
            want = str(getattr(entry, kind))
            if found.get(name) != want:
                problems.append(f"{name} : graine {found.get(name)}, attendu {want}")
    if len(set(found.values())) != len(found):
        problems.append("graines répétées entre phases ou répliques")
    return result(
        REPLICAS, problems, f"{replicas} répliques, {len(found)} graines relues, toutes distinctes"
    )


# ------------------------------------------------------------------ journaux (niveaux 1 et 2)


@dataclass(frozen=True)
class PhaseRun:
    """Journal d'une phase relu, tel que `check-run` le juge."""

    phase: str
    verdict: RunVerdict
    log_text: str
    water_exception: tuple[str, ...] = ()
    """Lignes de la sortie acceptées par l'exception TIP3 versionnée (étape 8), rapportées
    dans chaque résultat de contrôle : une exception versionnée est motivée et reportée
    (section 17)."""
    water_exception_notes: tuple[str, ...] = ()


def read_phase_run(directory: Path, phase: str, psf: PsfFile, platform: str) -> PhaseRun:
    """Relit `<phase>.log` et `<phase>.rc` ; classe la sortie (exception TIP3 comprise) et
    vérifie la bannière de la plateforme déclarée."""
    log = directory / f"{phase}.log"
    rc_path = directory / f"{phase}.rc"
    try:
        text = log.read_bytes().decode("utf-8")
    except FileNotFoundError:
        verdict = RunVerdict(
            "namd3", RunStatus.FAIL, "output_missing", None, None, None, f"{log.name} absent"
        )
        return PhaseRun(phase, verdict, "")
    except UnicodeDecodeError:
        verdict = RunVerdict(
            "namd3", RunStatus.FAIL, "log_encoding", None, None, log, "journal non UTF-8"
        )
        return PhaseRun(phase, verdict, "")
    try:
        returncode = int(rc_path.read_text(encoding="ascii").strip())
    except (OSError, ValueError):
        verdict = RunVerdict(
            "namd3",
            RunStatus.FAIL,
            "output_missing",
            None,
            None,
            log,
            f"{rc_path.name} absent ou illisible",
        )
        return PhaseRun(phase, verdict, text)
    verdict, outcome = classify_namd_with_water(returncode, text, psf, log)
    if verdict.status is RunStatus.PASS:
        platforms = load_tools_table().tools["namd3"]["platforms"]
        if platform not in platforms:
            raise ConfigurationError(
                f"plateforme {platform!r} inconnue (figées : {sorted(platforms)})"
            )
        banner = platforms[platform]["banner_read"]
        if banner is None:
            verdict = RunVerdict(
                "namd3",
                RunStatus.FAIL,
                "unexpected_output",
                returncode,
                None,
                log,
                f"{platform} : bannière jamais relevée (Q-M7.0-1), version lancée non prouvée",
            )
        elif banner not in [line.strip() for line in text.splitlines()]:
            verdict = RunVerdict(
                "namd3",
                RunStatus.FAIL,
                "unexpected_output",
                returncode,
                None,
                log,
                f"bannière « {banner} » absente du journal",
            )
    return PhaseRun(phase, verdict, text, outcome.accepted, outcome.notes)


def _waters(psf: PsfFile) -> int:
    return len({(a.segment, a.residue_number) for a in psf.atoms if a.residue_name == "TIP3"})


def _pairlist_report(log: RunLog, pairlistdist: str | None) -> str:
    """Compte des lignes de liste de paires, rapporté sans verdict (Q-M9-21 (c)) ; non nul, il
    est écrit à côté de pairlistdist et de l'écart documenté (Q-M9-32)."""
    table = load_protocol_table()
    counted = (
        f"{log.pairlist_lines} lignes, {log.pairlist_warnings} avertissements, "
        f"{log.pairlistdist_small_lines} lignes « Pairlistdist is too small » "
        "(rapportés sans verdict, Q-M9-21 (c))"
    )
    if log.pairlist_lines == 0 and log.pairlistdist_small_lines == 0:
        return counted
    return f"{counted} ; pairlistdist {pairlistdist} Å ; {table.pairlist_nonzero_source}"


def _water_exception_details(run: PhaseRun) -> dict[str, str]:
    """Exception TIP3 versionnée appliquée à ce journal, rapportée sans verdict."""
    if not run.water_exception:
        return {}
    return {
        "exception_eau": f"{len(run.water_exception)} lignes acceptées par l'exception "
        f"versionnée : {' | '.join(run.water_exception)}",
        "exception_eau_motif": " | ".join(run.water_exception_notes),
    }


def judge_solvated_single_point(
    run: PhaseRun, psf: PsfFile, order: str, seed: str | None, pairlistdist: str | None = None
) -> CheckResult:
    """`energy.single_point_pme` sur le point unique PME du système solvaté.

    `seed` : graine écrite dans la configuration, relue dans le journal ; absente, c'est un
    échec (Q-M9-28 et Q-M9-31 : aucune valeur tirée de l'horloge)."""
    if run.verdict.status is not RunStatus.PASS:
        return result(SINGLE_POINT_CONTROL, [f"NAMD en échec : {run.verdict.describe()}"], "")
    try:
        log: NamdLog = read_namd_log(run.log_text)
    except StructureFormatError as error:
        return result(SINGLE_POINT_CONTROL, [f"journal illisible : {error}"], "")
    waters = _waters(psf)
    wanted = {
        "ATOMS": len(psf.atoms),
        "BONDS": len(psf.terms["NBOND"]) - waters,
        "ANGLES": len(psf.terms["NTHETA"]),
        "DIHEDRALS": len(psf.terms["NPHI"]),
        "IMPROPERS": len(psf.terms["NIMPHI"]),
        "CROSSTERMS": len(psf.terms.get("NCRTERM", ())),
    }
    problems = [
        f"{key} {log.counts.get(key)} ≠ {value} attendu"
        for key, value in wanted.items()
        if log.counts.get(key) != value
    ]
    charge = Decimal(log.total_charge)
    if abs(charge - psf.net_charge) > CHARGE_TOLERANCE:
        problems.append(f"TOTAL CHARGE {log.total_charge} ≠ {psf.net_charge} du .psf")
    problems += [f"colonne non finie {c}" for c in non_finite_columns(log)]
    read = read_run_log(run.log_text).read_values
    printed = read.get("pme_order")
    if printed != order:
        problems.append(f"PME INTERPOLATION ORDER imprimé {printed}, configuration {order}")
    printed_seed = read.get("seed")
    if seed is None or printed_seed is None or not _same_number(printed_seed, seed):
        problems.append(f"seed imprimé {printed_seed}, configuration {seed}")
    return result(
        SINGLE_POINT_CONTROL,
        problems,
        "six comptes égaux au .psf relu (BONDS moins les eaux), charge, colonnes finies",
        energy=log.energy_line,
        etitle=log.etitle_line,
        waters=str(waters),
        pairlist=_pairlist_report(read_run_log(run.log_text), pairlistdist),
        **_water_exception_details(run),
    )


def judge_minimization(
    run: PhaseRun, steps: int, seed: str | None, pairlistdist: str | None = None
) -> CheckResult:
    """`energy.minimization` : règle de construction de Firas (Q-M9-26) ; graine écrite relue
    dans le journal (Q-M9-28)."""
    rule = load_protocol_table().minimization_rule
    if run.verdict.status is not RunStatus.PASS:
        return result(MINIMIZATION_CONTROL, [f"NAMD en échec : {run.verdict.describe()}"], "")
    try:
        log = read_run_log(run.log_text)
    except StructureFormatError as error:
        return result(MINIMIZATION_CONTROL, [f"journal illisible : {error}"], "")
    problems: list[str] = []
    if log.bad_rows:
        problems.append(f"{len(log.bad_rows)} ligne(s) ENERGY: non finie(s) ou illisible(s)")
    printed = log.read_values.get("seed")
    if seed is None or printed is None or not _same_number(printed, seed):
        problems.append(f"seed imprimé {printed}, configuration {seed}")
    # Valeurs imprimées lues en décimal : la règle compare des différences, jamais des flottants
    # arrondis (0,99 = 1 % de 99 exactement reste un échec).
    by_step = {row.step: Decimal(row.values["POTENTIAL"]) for row in log.energies}
    absent = [s for s in range(steps + 1) if s not in by_step]
    if absent:
        problems.append(f"énergie absente aux pas {absent[:5]} (une par pas attendue)")
    start, end, back = 0, steps, steps - rule.last_steps
    details: dict[str, str] = {"règle": rule.source}
    if {start, end, back} <= set(by_step) and back >= 0:
        initial, final, earlier = by_step[start], by_step[end], by_step[back]
        total = initial - final
        last = earlier - final
        details.update(
            potentiel_initial=f"{initial:.4f}",
            potentiel_final=f"{final:.4f}",
            baisse_totale=f"{total:.4f}",
            baisse_derniers_pas=f"{last:.4f}",
        )
        if not final < initial:
            problems.append(f"potentiel final {final} non inférieur à l'initial {initial}")
        elif not last < rule.max_fraction * total:
            problems.append(
                f"baisse sur les {rule.last_steps} derniers pas {last:.4f} ≥ "
                f"{rule.max_fraction} × baisse totale {total:.4f}"
            )
    elif back < 0:
        problems.append(f"{steps} pas : moins que les {rule.last_steps} derniers pas de la règle")
    details["pairlist"] = _pairlist_report(log, pairlistdist)
    details.update(_water_exception_details(run))
    if log.reducing_gradient:
        details["reducing_gradient"] = (
            f"{len(log.reducing_gradient)} recherches ; première {log.reducing_gradient[0][0]}, "
            f"dernière {log.reducing_gradient[-1][0]} (rapporté sans verdict)"
        )
    return result(
        MINIMIZATION_CONTROL,
        problems,
        f"{steps} pas, énergies finies, règle de Firas tenue",
        **details,
    )


def judge_dynamics_log(
    run: PhaseRun, expected: list[tuple[str, str]], directory: Path
) -> CheckResult:
    """Un journal de NVT, NPT ou production (`dynamics.run_logs`)."""
    if run.verdict.status is not RunStatus.PASS:
        return result(
            RUN_LOGS,
            [f"{run.phase} : NAMD en échec : {run.verdict.describe()}"],
            "",
            phase=run.phase,
        )
    try:
        log = read_run_log(run.log_text)
    except StructureFormatError as error:
        return result(RUN_LOGS, [f"{run.phase} : journal illisible : {error}"], "", phase=run.phase)
    problems = (
        [f"{run.phase} : {len(log.bad_rows)} ligne(s) ENERGY: non finie(s)"] if log.bad_rows else []
    )
    problems += _read_back(run.phase, log, expected)
    output = dict(expected).get("outputName")
    for suffix in (".coor", ".vel", ".xsc"):
        if output is None or not (directory / f"{output}{suffix}").is_file():
            problems.append(f"{run.phase} : sortie {output}{suffix} absente")
    return result(
        RUN_LOGS,
        problems,
        f"{run.phase} : journal sans échec, valeurs relues conformes",
        phase=run.phase,
        pairlist=_pairlist_report(log, dict(expected).get("pairlistdist")),
        **_water_exception_details(run),
        margin=log.read_values.get("margin", "non imprimée"),
        patch_grid=str(log.patch_grid),
    )


def _same_number(printed: str, written: str) -> bool:
    try:
        return Decimal(printed) == Decimal(written)
    except InvalidOperation:
        return False


def _read_back(phase: str, log: RunLog, expected: list[tuple[str, str]]) -> list[str]:
    """Valeurs écrites relues dans le journal (Q-M9-28)."""
    wanted = dict(expected)
    problems: list[str] = []
    checks = [
        ("seed", wanted.get("seed")),
        ("langevin_temperature", wanted.get("langevinTemp")),
        ("langevin_damping", wanted.get("langevinDamping")),
        ("timestep", wanted.get("timestep")),
        ("pme_order", wanted.get("PMEInterpOrder")),
        ("pme_grid_spacing", wanted.get("PMEGridSpacing")),
        ("pairlist_distance", wanted.get("pairlistdist")),
    ]
    if "langevinPiston" in wanted:
        checks += [
            ("target_pressure", wanted.get("langevinPistonTarget")),
            ("piston_period", wanted.get("langevinPistonPeriod")),
            ("piston_decay", wanted.get("langevinPistonDecay")),
            ("piston_temperature", wanted.get("langevinPistonTemp")),
        ]
    for key, value in checks:
        printed = log.read_values.get(key)
        if value is None or printed is None or not _same_number(printed, value):
            problems.append(f"{phase} : {key} imprimé {printed}, configuration {value}")
    if wanted.get("rigidBonds") == "all" and log.read_values.get("rigid_bonds") != "ALL":
        problems.append(f"{phase} : RIGID BONDS imprimé {log.read_values.get('rigid_bonds')}")
    return problems


def check_run(directory: Path, phase: str, platform: str) -> CheckResult:
    """Contrôle d'une phase lancée par un script de pilotage (`pepforge check-run`)."""
    manifest = read_manifest(directory)
    entry = manifest.phase(phase)
    psf_path = directory / PSF_NAME
    if not psf_path.is_file():
        raise ConfigurationError(f"{psf_path} : {PSF_NAME} absent du dossier du protocole")
    psf = read_psf(psf_path)
    run = read_phase_run(directory, phase, psf, platform)
    expected = [(k, v) for k, v in entry["keywords"]]
    pairs = _keywords_of(directory / entry["config"])
    if pairs != expected:
        return result(
            RUN_LOGS if entry["kind"] in DYNAMICS_KINDS else PROTOCOL_FILES,
            [f"{entry['config']} modifié depuis l'écriture (manifeste)"],
            "",
            phase=phase,
        )
    if entry["kind"] == SINGLE_POINT:
        return judge_solvated_single_point(
            run,
            psf,
            dict(expected)["PMEInterpOrder"],
            dict(expected).get("seed"),
            dict(expected).get("pairlistdist"),
        )
    if entry["kind"] == MINIMIZATION:
        return judge_minimization(
            run,
            int(dict(expected)["minimize"]),
            dict(expected).get("seed"),
            dict(expected).get("pairlistdist"),
        )
    return judge_dynamics_log(run, expected, directory)


def write_check(directory: Path, phase: str, outcome: CheckResult) -> Path:
    path = directory / f"{phase}.controle.yaml"
    data = {
        "phase": phase,
        "check_id": outcome.check_id,
        "status": str(outcome.status),
        "message": outcome.message,
        "details": dict(outcome.details),
    }
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


# ------------------------------------------------------------------ analyse de l'équilibration


def _solute_indices(psf: PsfFile) -> list[int]:
    segment = psf.atoms[0].segment
    return [k for k, atom in enumerate(psf.atoms) if atom.segment == segment]


def _oxygen_indices(psf: PsfFile) -> list[int]:
    return [k for k, a in enumerate(psf.atoms) if a.residue_name == "TIP3" and a.name == "OH2"]


def _wrap(d: float, side: float) -> float:
    return d - side * round(d / side)


def tiling_fraction(
    frame: DcdFrame, oxygens: list[int], side: float, period: float, tol: float
) -> float:
    """f(tol) : part des oxygènes qui ont un autre oxygène à moins de `tol` de O + p·e_k
    (±x, ±y, ±z, image minimale), p = période déclarée × L(t)/L0 (passée par l'appelant)."""
    cells = max(1, int(side // max(tol, 1.0)))
    size = side / cells
    grid: dict[tuple[int, int, int], list[int]] = {}
    pos = [(frame.x[i], frame.y[i], frame.z[i]) for i in oxygens]
    for k, (x, y, z) in enumerate(pos):
        key = (
            int((x % side) // size) % cells,
            int((y % side) // size) % cells,
            int((z % side) // size) % cells,
        )
        grid.setdefault(key, []).append(k)
    hits = 0
    for k, origin in enumerate(pos):
        found = False
        for axis in range(3):
            for sign in (1.0, -1.0):
                target = list(origin)
                target[axis] += sign * period
                cx = int((target[0] % side) // size) % cells
                cy = int((target[1] % side) // size) % cells
                cz = int((target[2] % side) // size) % cells
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            for j in grid.get(
                                ((cx + dx) % cells, (cy + dy) % cells, (cz + dz) % cells), ()
                            ):
                                if j == k:
                                    continue
                                ox, oy, oz = pos[j]
                                d2 = (
                                    _wrap(target[0] - ox, side) ** 2
                                    + _wrap(target[1] - oy, side) ** 2
                                    + _wrap(target[2] - oz, side) ** 2
                                )
                                if d2 < tol * tol:
                                    found = True
                                    break
                            if found:
                                break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        hits += found
    return hits / len(pos) if pos else 0.0


IMAGE_SHIFTS = tuple(
    (i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)
)
"""Les 26 images voisines d'une cellule cubique (décalages en côtés)."""


def image_distance(frame: DcdFrame, solute: list[int], side: float) -> float:
    """Plus petite distance entre un atome du soluté et un atome d'une des 26 images voisines.

    Calcul **exact** plus rapide que la comparaison de toutes les paires (arbitrage Q-M9.3-12 (b)
    de Firas, 22 décembre 2026 ; carré écrit `d * d`, décision du même jour) : il rend la même
    valeur, à l'égalité exacte des flottants, que la fonction de référence gardée dans les tests
    (26 images × toutes les paires, même expression `dx * dx + dy * dy + dz * dz` avec
    `dx = ax - bx - ox`).

    - Aucune image n'est sautée : leur ordre (images les plus proches d'abord, borne
      « côté − étendue ») ne sert qu'à trouver tôt un petit minimum.
    - Pour chaque image, axe de balayage `a` = premier axe décalé ; les atomes q sont triés sur
      q_a. Pour un atome p, la composante t = p_a − q_a − o_a, calculée par la même expression
      que dans la référence, est monotone en q_a (l'arrondi IEEE 754 de la soustraction est
      monotone) : non croissante vers le haut, non décroissante vers le bas.
    - Un sens de balayage ne s'arrête que si t a le signe qui garantit que |t| ne décroît plus
      **et** que t * t atteint le meilleur carré courant. Toute paire non visitée a alors un
      carré de distance ≥ t' * t' ≥ t * t ≥ meilleur (multiplication et addition de termes
      positifs correctement arrondies, donc monotones) : elle ne peut pas abaisser le minimum.
      Aucune marge, aucune hypothèse sur une fonction de bibliothèque.

    Les coordonnées non finies sont refusées à la lecture du `.dcd` (`read_dcd`)."""
    pos = [(frame.x[i], frame.y[i], frame.z[i]) for i in solute]
    if not pos:
        return math.inf
    extent = [max(p[a] for p in pos) - min(p[a] for p in pos) for a in range(3)]

    def rank(shift: tuple[int, int, int]) -> float:
        gaps = [max(0.0, side - extent[a]) for a in range(3) if shift[a] != 0]
        return sum(g * g for g in gaps)

    best = math.inf
    for shift in sorted(IMAGE_SHIFTS, key=rank):
        ox, oy, oz = shift[0] * side, shift[1] * side, shift[2] * side
        axis = next(a for a in range(3) if shift[a] != 0)
        oa = (ox, oy, oz)[axis]
        ordered = sorted(pos, key=lambda q: q[axis])
        keys = [q[axis] for q in ordered]
        for ax, ay, az in pos:
            pa = (ax, ay, az)[axis]
            start = bisect.bisect_left(keys, pa - oa)
            for k in range(start, len(ordered)):
                bx, by, bz = ordered[k]
                t = pa - ordered[k][axis] - oa
                if t <= 0 and t * t >= best:
                    break
                dx = ax - bx - ox
                dy = ay - by - oy
                dz = az - bz - oz
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < best:
                    best = d2
            for k in range(start - 1, -1, -1):
                bx, by, bz = ordered[k]
                t = pa - ordered[k][axis] - oa
                if t >= 0 and t * t >= best:
                    break
                dx = ax - bx - ox
                dy = ay - by - oy
                dz = az - bz - oz
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < best:
                    best = d2
    return math.sqrt(best)


def _phase_keywords(manifest: Manifest, name: str) -> dict[str, str]:
    return {k: v for k, v in manifest.phase(name)["keywords"]}


def analyse_equilibration(directory: Path, replica: int, platform: str) -> tuple[CheckResult, ...]:
    """Les quatre contrôles de niveau 2 sur la NVT et la NPT d'une réplique (sorties lancées
    hors de PepForge par le script de pilotage)."""
    k = replica
    manifest = read_manifest(directory)
    psf = read_psf(directory / PSF_NAME)
    rules = load_protocol_table().equilibration
    names = (f"{NVT}_r{k}", f"{NPT}_r{k}")
    logs = []
    for name in names:
        entry = manifest.phase(name)
        run = read_phase_run(directory, name, psf, platform)
        logs.append(judge_dynamics_log(run, [(a, b) for a, b in entry["keywords"]], directory))
    failed = [r.message for r in logs if r.status is not Status.PASS]
    run_logs = result(
        RUN_LOGS,
        failed,
        "NVT et NPT sans échec, valeurs relues conformes",
        **{f"{r.details['phase']}_pairlist": r.details.get("pairlist", "") for r in logs},
    )
    if failed:
        cause = "journaux en échec (dynamics.run_logs), sorties non jugées"
        return (run_logs, *not_executed((STABILITY, TILING, BOX_MARGIN), cause))
    nvt_kw, npt_kw = _phase_keywords(manifest, names[0]), _phase_keywords(manifest, names[1])
    npt_log = read_run_log((directory / f"{names[1]}.log").read_text(encoding="utf-8"))
    stability = _stability(
        npt_log,
        psf,
        rules.stability_blocks,
        rules.stability_columns,
        rules.stability_max_standard_errors,
        rules.stability_source,
    )
    try:
        nvt_atoms, nvt_frames = read_dcd(directory / f"{nvt_kw['outputName']}.dcd")
        npt_atoms, npt_frames = read_dcd(directory / f"{npt_kw['outputName']}.dcd")
        xst = read_xst(directory / f"{nvt_kw['outputName']}.xst") + read_xst(
            directory / f"{npt_kw['outputName']}.xst"
        )
    except (OSError, StructureFormatError) as error:
        cause = f"trajectoire illisible : {error}"
        return (run_logs, stability, *not_executed((TILING, BOX_MARGIN), cause))
    wrong = [
        f"{name}.dcd : {count} atomes, {len(psf.atoms)} dans le .psf"
        for name, count in ((nvt_kw["outputName"], nvt_atoms), (npt_kw["outputName"], npt_atoms))
        if count != len(psf.atoms)
    ]
    if wrong:
        cause = "trajectoire d'un autre système : " + " ; ".join(wrong)
        return (run_logs, stability, *not_executed((TILING, BOX_MARGIN), cause))
    side0 = float(nvt_kw["cellBasisVector1"].split()[0])
    tiling = _tiling(
        manifest.data.get("tiling"),
        nvt_frames,
        psf,
        side0,
        rules.tiling_tolerance,
        rules.tiling_max_fraction,
        rules.tiling_source,
    )
    npt_grid = read_run_log((directory / f"{names[1]}.log").read_text(encoding="utf-8"))
    margin = _margin(nvt_frames + npt_frames, xst, psf, nvt_kw, npt_grid, rules)
    return (run_logs, stability, tiling, margin)


def blocking_levels(values: Sequence[float]) -> list[tuple[int, int, float, float]]:
    """Méthode des blocs, rapportée sans verdict (Q-M9.3-8 (a)) : à chaque niveau, (niveau,
    nombre de blocs n, erreur-type de la moyenne stdev / sqrt(n), son incertitude
    erreur-type / sqrt(2 (n − 1))), puis moyennes de paires successives (un bloc impair final
    est écarté), tant qu'il reste au moins deux blocs."""
    out: list[tuple[int, int, float, float]] = []
    series = list(values)
    level = 0
    while len(series) >= 2:
        n = len(series)
        se = statistics.stdev(series) / math.sqrt(n)
        out.append((level, n, se, se / math.sqrt(2 * (n - 1))))
        series = [(series[2 * i] + series[2 * i + 1]) / 2 for i in range(n // 2)]
        level += 1
    return out


def _blocking_report(values: Sequence[float]) -> str:
    levels = blocking_levels(values)
    se0 = levels[0][2] if levels else 0.0
    parts = []
    for level, n, se, dse in levels:
        ratio = se / se0 if se0 > 0 else math.nan
        g = f"{ratio * ratio:.2f}" if se0 > 0 else "indéfini (erreur-type nulle au niveau 0)"
        parts.append(f"niveau {level} : {n} blocs, erreur-type {se:.4f} ± {dse:.4f}, g {g}")
    return " ; ".join(parts) + " (sans verdict)"


def _stability(
    log: RunLog, psf: PsfFile, blocks: int, columns: tuple[str, ...], factor: float, source: str
) -> CheckResult:
    rows = [row for row in log.energies if row.step > 0]
    size = len(rows) // blocks
    if size < 2:
        return result(STABILITY, [f"{len(rows)} valeurs ENERGY de NPT : moins de 2 par bloc"], "")
    dropped = len(rows) - size * blocks
    used = rows[dropped:]
    problems: list[str] = []
    details: dict[str, str] = {
        "règle": source,
        "valeurs": f"{len(used)} en {blocks} blocs de {size} ({dropped} premières écartées)",
        "méthode_des_blocs": load_protocol_table().equilibration.blocking_source,
    }
    for column in columns:
        if column not in log.etitle:
            problems.append(f"colonne {column} absente")
            continue
        chunks = [
            [r.number(column) for r in used[b * size : (b + 1) * size]] for b in range(blocks)
        ]
        m4, m5 = statistics.fmean(chunks[-2]), statistics.fmean(chunks[-1])
        se4 = statistics.stdev(chunks[-2]) / math.sqrt(size)
        se5 = statistics.stdev(chunks[-1]) / math.sqrt(size)
        combined = math.sqrt(se4**2 + se5**2)
        details[column] = (
            f"bloc 4 {m4:.4f}, bloc 5 {m5:.4f}, écart {m5 - m4:+.4f}, "
            f"erreur-type combinée {combined:.4f}"
        )
        details[f"blocs_{column}"] = _blocking_report([r.number(column) for r in used])
        if not abs(m5 - m4) < factor * combined:
            problems.append(f"{column} : |{m5 - m4:.4f}| ≥ {factor} × {combined:.4f}")
    half = used[len(used) // 2 :]
    if "PRESSURE" in log.etitle and len(half) >= 2:
        pressures = [r.number("PRESSURE") for r in half]
        details["pression"] = (
            f"moyenne {statistics.fmean(pressures):.2f} bar, erreur-type "
            f"{statistics.stdev(pressures) / math.sqrt(len(pressures)):.2f} "
            "(seconde moitié, sans verdict)"
        )
    if "VOLUME" in log.etitle and used:
        rules = load_solvation_rules()
        mass = float(sum((a.mass for a in psf.atoms), Decimal(0)))
        volume = used[-1].number("VOLUME")
        density = mass / rules.avogadro / (volume * rules.litres_per_cubic_angstrom * 1e3)
        details["densité_finale"] = f"{density:.4f} g/cm³ (rapportée, sans verdict)"
    return result(
        STABILITY, problems, "TEMP, VOLUME et POTENTIAL stables selon la règle", **details
    )


def _tiling(
    declared: object,
    frames: tuple[DcdFrame, ...],
    psf: PsfFile,
    side0: float,
    tol: float,
    limit: float,
    source: str,
) -> CheckResult:
    if declared is None:
        return result(
            TILING,
            [],
            "aucun motif périodique déclaré pour la boîte d'eau : aucun ordre de pavage à effacer",
            règle=source,
        )
    if not frames:
        return result(TILING, ["aucune image dans le DCD de la NVT"], "")
    last = frames[-1]
    side = last.cell[0] if last.cell is not None else side0
    if not isinstance(declared, dict) or "period_angstrom" not in declared:
        return result(TILING, ["manifeste : pavage mal déclaré"], "")
    period0 = float(declared["period_angstrom"])
    period = period0 * side / side0
    fraction = tiling_fraction(last, _oxygen_indices(psf), side, period, tol)
    problems = [] if fraction < limit else [f"f({tol} Å) = {fraction:.4f} ≥ {limit} en fin de NVT"]
    return result(
        TILING,
        problems,
        f"f({tol} Å) = {fraction:.4f} < {limit} en fin de NVT",
        règle=source,
        période=f"{period:.4f} Å = {period0} × {side:.4f} / {side0} ({declared.get('source')})",
    )


def _margin(
    frames: tuple[DcdFrame, ...],
    xst: tuple[XstLine, ...],
    psf: PsfFile,
    keywords: dict[str, str],
    npt_log: RunLog,
    rules: EquilibrationRules,
) -> CheckResult:
    cutoff = float(keywords["cutoff"])
    pairlist = float(keywords["pairlistdist"])
    solute = _solute_indices(psf)
    problems: list[str] = []
    distances = []
    for k, frame in enumerate(frames):
        if frame.cell is None:
            problems.append(f"trame {k + 1} sans cellule")
            continue
        distances.append(image_distance(frame, solute, frame.cell[0]))
    if not frames:
        problems.append("aucune trame dans les .dcd de la NVT et de la NPT")
    if not xst:
        problems.append("aucune ligne dans les .xst de la NVT et de la NPT")
    below_cutoff = [d for d in distances if not d > cutoff]
    if below_cutoff:
        problems.append(
            f"{len(below_cutoff)} trame(s) à ≤ cutoff {cutoff} Å (min {min(below_cutoff):.3f})"
        )
    sides = []
    for line in xst:
        try:
            sides.append(line.cubic_side())
        except StructureFormatError as error:
            problems.append(str(error))
    small = [s for s in sides if not s > 2 * pairlist]
    if small:
        problems.append(
            f"{len(small)} ligne(s) du .xst avec côté ≤ 2 × pairlistdist (min {min(small):.4f})"
        )
    dimension = npt_log.read_values.get("patch_dimension")
    grid, away = npt_log.patch_grid, npt_log.patch_away
    if dimension is None or grid is None or away is None:
        problems.append("PATCH DIMENSION, grille ou découpage k-AWAY absent du journal NPT")
    else:
        tight = [
            s
            for s in sides
            if not all(s / n > float(dimension) / k for n, k in zip(grid, away, strict=True))
        ]
        if tight:
            problems.append(
                f"{len(tight)} ligne(s) du .xst : côté / patchs {grid} ≤ PATCH DIMENSION "
                f"{dimension} / {away} (interprétation du guide p. 197, Q-M9-22)"
            )
    return result(
        BOX_MARGIN,
        problems,
        f"{len(distances)} trames, distance peptide–images > {cutoff} Å ; garde tenue sur "
        f"{len(sides)} lignes du .xst",
        distance_min=f"{min(distances):.3f}" if distances else "aucune",
        images_sous_8=(
            f"{sum(1 for d in distances if d < rules.image_report)} ({rules.image_report_source})"
        ),
        garde_patchs=rules.patch_guard_source,
        règle=rules.image_rule_source,
    )


# ------------------------------------------------------------------ étape du pipeline

PROTOCOL_DIR = "protocole"
NO_SYSTEM_CAUSE = "aucun système solvaté produit (étape 8 non exécutée)"
NAMD_OPTION_CAUSE = "option psfgen et NAMD désactivée, NAMD non lancé"
LAUNCHED_KINDS = (SINGLE_POINT, MINIMIZATION)
LAUNCH_CONTROLS = (SINGLE_POINT_CONTROL, MINIMIZATION_CONTROL)
GEOMETRY_CONTROLS = (GEOMETRY_CONTROL,)
"""Niveau 2, jugé sur la sortie de la minimisation lancée par PepForge (Q-M9.3-9 (a))."""


@dataclass(frozen=True)
class ProtocolOutput:
    files: ProtocolFiles | None
    results: tuple[CheckResult, ...]

    @property
    def stage_results(self) -> tuple[CheckResult, ...]:
        """Résultats que `run_stage` doit tous voir jugés (`JudgedOutput`)."""
        return self.results


def _tiling_record(output: SolvationOutput, context: StageContext) -> TilingRecord | None:
    """Période du motif de la boîte déclarée, que le système soit pavé ou découpé directement :
    la boîte de CHARMM-GUI est elle-même un pavage exact du motif de 216 eaux (relevé M8.0,
    section 11 ; découpage direct et pavage identiques octet pour octet en M8.1), l'ordre à
    effacer est donc le même (revue M9.1). `None` seulement si la boîte ne déclare aucun motif."""
    if output.system is None:
        return None
    if context.config.solvation is None:
        if output.system.tiled:
            raise ConfigurationError("système pavé sans SolvationSpec dans la configuration")
        return None
    settings = read_settings(context.config.solvation, load_solvation_rules())
    declared = settings.box.tiling
    if declared is None:
        if output.system.tiled:
            raise ConfigurationError("système pavé sans pavage déclaré dans water_boxes.yaml")
        return None
    return TilingRecord(declared.period_angstrom, declared.period_source)


def launch_phase(
    toolchain: NamdToolchain, directory: Path, phase: str, psf: PsfFile, platform: str
) -> tuple[RunVerdict, PhaseRun | None]:
    """Lance `namd3 +p1 <phase>.namd` une fois (+p1 : reproductible, Q-M9-30), écrit le
    `.rc`, puis relit la phase comme `check-run`. `None` si rien n'a tourné."""
    verdict = toolchain.run("namd3", ["+p1", f"{phase}.namd"], directory, f"{phase}.log")
    if verdict.status is RunStatus.SKIPPED or verdict.returncode is None:
        return verdict, None
    (directory / f"{phase}.rc").write_text(f"{verdict.returncode}\n", encoding="ascii")
    return verdict, read_phase_run(directory, phase, psf, platform)


class ProtocolStage:
    """Écriture du protocole (`write_protocol`), quatre contrôles `protocol.*` au niveau 0 ; au
    niveau 1, avec l'option psfgen et NAMD, point unique PME et minimisation lancés et jugés ;
    au niveau 2, `geometry.after_minimization` jugé sur la sortie de cette minimisation
    (Q-M9.3-9 (a)).

    Les phases dynamiques ne sont jamais lancées par PepForge (arbitrage Q-M9-1 (A)) : leurs
    contrôles de niveau 2 viennent de `check-run` et `analyse-equilibration`."""

    name = "protocole NAMD"

    def __init__(self, toolchain: NamdToolchain | None) -> None:
        self.toolchain = toolchain

    def run(self, data: SolvationOutput, context: StageContext) -> ProtocolOutput:
        config = context.config
        if config.goal is None:
            raise ConfigurationError("objectif absent de la configuration (`goal`)")
        if config.goal is not SimulationGoal.FREE_PEPTIDE:
            raise UnsupportedFeatureError(
                f"protocole : objectif {config.goal.value} (complexe : étape 12)"
            )
        launch = config.validation_level >= ValidationLevel.NUMERIC_COHERENCE
        geometry = config.validation_level >= ValidationLevel.STRUCTURAL_COHERENCE
        launch_ids = (*LAUNCH_CONTROLS, *(GEOMETRY_CONTROLS if geometry else ())) if launch else ()
        files: EngineFiles = data.files
        if files.files.get("topology") is None or files.files.get("cell") is None:
            context.journal.record("protocol_checks", f"non exécuté : {NO_SYSTEM_CAUSE}")
            return ProtocolOutput(
                None, not_executed((*PROTOCOL_CONTROLS, *launch_ids), NO_SYSTEM_CAUSE)
            )
        outdir = context.workdir / PROTOCOL_DIR
        written = write_protocol(
            files, config.protocol, outdir, context.journal, tiling=_tiling_record(data, context)
        )
        results = judge_protocol(outdir, config.protocol, files.files["cell"])
        if launch:
            results = (*results, *self._launch(outdir, results, context, geometry))
        context.journal.record(
            "protocol_checks",
            f"{len(results)} contrôles du protocole (étape 9)",
            failed=[r.check_id for r in results if r.status is not Status.PASS],
        )
        return ProtocolOutput(written, results)

    def _launch(
        self,
        outdir: Path,
        protocol: tuple[CheckResult, ...],
        context: StageContext,
        geometry: bool,
    ) -> tuple[CheckResult, ...]:
        controls = (*LAUNCH_CONTROLS, *(GEOMETRY_CONTROLS if geometry else ()))
        if self.toolchain is None or self.toolchain.namd3 is None:
            return not_executed(controls, NAMD_OPTION_CAUSE)
        failed = [r.check_id for r in protocol if r.status is not Status.PASS]
        if PROTOCOL_FILES in failed:
            return not_executed(
                controls, "configurations non conformes (protocol.files), NAMD non lancé"
            )
        manifest = read_manifest(outdir)
        psf = read_psf(outdir / PSF_NAME)
        judged: list[CheckResult] = []
        minimization_run: PhaseRun | None = None
        for name, control in (
            (SINGLE_POINT, SINGLE_POINT_CONTROL),
            (MINIMIZATION, MINIMIZATION_CONTROL),
        ):
            verdict, run = launch_phase(self.toolchain, outdir, name, psf, self.toolchain.platform)
            context.journal.record(
                "namd_protocol_run",
                f"{name} lancé par NAMD (+p1)",
                verdict=verdict.describe(),
                **raw_verdict_mention(control, verdict.status.value),
            )
            if run is None:
                skipped = verdict.status is RunStatus.SKIPPED
                judged.append(
                    not_executed((control,), verdict.describe())[0]
                    if skipped
                    else result(control, [verdict.describe()], "")
                )
                continue
            entry = dict((k, v) for k, v in manifest.phase(name)["keywords"])
            if name == SINGLE_POINT:
                judged.append(
                    judge_solvated_single_point(
                        run,
                        psf,
                        entry["PMEInterpOrder"],
                        entry.get("seed"),
                        entry.get("pairlistdist"),
                    )
                )
            else:
                minimization_run = run
                judged.append(
                    judge_minimization(
                        run,
                        int(entry["minimize"]),
                        entry.get("seed"),
                        entry.get("pairlistdist"),
                    )
                )
        if geometry:
            judged.append(self._geometry(outdir, manifest, psf, minimization_run))
        return tuple(judged)

    @staticmethod
    def _geometry(
        outdir: Path, manifest: Manifest, psf: PsfFile, run: PhaseRun | None
    ) -> CheckResult:
        """`geometry.after_minimization` sur le `.coor` de la minimisation qui vient de tourner ;
        si NAMD n'a pas tourné ou a échoué, « non exécuté » nommant la cause."""
        if run is None:
            return not_executed(GEOMETRY_CONTROLS, "minimisation non lancée par NAMD")[0]
        if run.verdict.status is not RunStatus.PASS:
            cause = f"minimisation en échec ({run.verdict.describe()})"
            return not_executed(GEOMETRY_CONTROLS, cause)[0]
        output = _phase_keywords(manifest, MINIMIZATION).get("outputName")
        if output is None:
            return not_executed(GEOMETRY_CONTROLS, "outputName absent de la minimisation")[0]
        return judge_minimization_geometry(psf, outdir / PDB_NAME, outdir / f"{output}.coor")


def _pick(control_id: str) -> Callable[[ProtocolOutput], CheckResult]:
    def pick(output: ProtocolOutput) -> CheckResult:
        found = [r for r in output.results if r.check_id == control_id]
        if len(found) == 1:
            return found[0]
        return CheckResult(
            control_id, Status.FAIL, f"{len(found)} résultats produits (un seul attendu)"
        )

    return pick


PROTOCOL_CHECKS: tuple[Check[ProtocolOutput], ...] = tuple(
    Check(cid, f"{cid} sur le protocole relu", _pick(cid)) for cid in PROTOCOL_CONTROLS
)
"""Contrôles de `run_stage` pour `ProtocolStage` au niveau 0."""


def protocol_stage_checks(level: ValidationLevel) -> tuple[Check[ProtocolOutput], ...]:
    """Contrôles du niveau demandé : point unique PME et minimisation à partir du niveau 1,
    géométrie après la minimisation à partir du niveau 2 (Q-M9.3-9 (a))."""
    checks = PROTOCOL_CHECKS
    if level >= ValidationLevel.NUMERIC_COHERENCE:
        checks = (
            *checks,
            *(Check(cid, f"{cid} par NAMD", _pick(cid)) for cid in LAUNCH_CONTROLS),
        )
    if level >= ValidationLevel.STRUCTURAL_COHERENCE:
        checks = (
            *checks,
            *(Check(cid, f"{cid} sur la minimisation", _pick(cid)) for cid in GEOMETRY_CONTROLS),
        )
    return checks
