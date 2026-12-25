"""Validation du module 4 (contrôles qualité) contre sa table attendue (M4.4).

Table attendue transcrite avant ce script dans `validation/data/module04_checks_expected.yaml`
(sources : B0, M4.0 mesuré et règle, cartes de Firas du 3 décembre 2026, A5, M4.2b, M4.3,
M4.4). Chaque résultat est **obtenu réellement** par le code de PepForge :

1. catalogue : les dix contrôles d'étape entrés au catalogue (niveau 0, disponibles, toutes
   voies et tous objectifs, face attendue), et les douze contrôles `inventory.*` et `script.*`,
   disponibles depuis M7.2b (`FAIL` « non exécuté » sans `.psf` relu) ;
2. `structure.altlocs_resolved` sur les 39 cas de B0 (`run_structure_input`), avec
   l'exception levée après l'étape ; pour un cas sans résultat, l'audit du niveau 0 doit
   rendre `FAIL` « demandé mais non exécuté » ;
3. atomes lourds manquants, chiralité et groupes terminaux sur les fichiers de M4.0, par les
   fonctions du module 4 sur les résidus du rapport d'extraction du modèle 1 ; jonctions sans
   référence de 1G1Z selon le niveau, avec et sans décision ;
4. bout en bout sur `capped_l_peptide` : structure, contrôles d'étape, face attendue des
   contrôles de fin de script et verdict du niveau 0.

Fichiers : versionnés (empreinte du contenu décompressé vérifiée avant usage), et 1AS5 de la
suite de tests de Biopython 1.88 par le réseau (Q-M44-3). Si 1AS5 ne peut pas être obtenu,
chaque contrôle qui en dépend est **sauté et nommé**, jamais compté réussi.

Résultats dans `validation/results/module04_checks.yaml`. Code de sortie : 0 si tous les
contrôles sont exécutés et réussis ; 1 si un contrôle échoue (l'écart est à présenter, jamais
à corriger en modifiant une attente) ; 3 si aucun n'échoue mais qu'au moins un est sauté.
"""

from __future__ import annotations

import hashlib
import platform
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import etape_b_selection as b
import yaml
from assertion_guard import require_assertions
from provenance import git_output, modified_paths

from pepforge.checks import PEPTIDE_CHECKS, PROTONATION_CHECKS, CheckResult, Status, run_checks
from pepforge.checks.levels import ALL_GOALS, ALL_ROUTES, CONTROLS, audit, level_verdict
from pepforge.config import (
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.exceptions import ConfigurationError, PepForgeError
from pepforge.io import read_structure
from pepforge.io.altloc_selection import select_altlocs
from pepforge.io.peptide_extraction import analyze_chain
from pepforge.io.retrieval import download_file, load_local_file
from pepforge.io.structure_formats import GEMMI_VERSION
from pepforge.pipeline import ProtonationStage, StageContext, StructureInputStage, run_stage
from pepforge.pipeline.script_expectations import (
    ATOM_COUNT,
    COMPUTED_DETAIL,
    MISSING_PARAMETERS,
    NET_CHARGE,
    TERMINI,
    ScriptChain,
    script_expectations,
)
from pepforge.pipeline.structure_checks import (
    ALTLOCS_RESOLVED,
    C_SIDE,
    CHIRALITY,
    N_SIDE,
    assess_junctions,
    chirality,
    judge_cap,
    missing_heavy_atoms,
    observed_residues,
    run_structure_input,
)
from pepforge.report.journal import Journal
from pepforge.residues.ccd import load_ccd_components
from pepforge.residues.structure_components import load_covalent_criteria

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_TABLE = ROOT / "validation" / "data" / "module04_checks_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "module04_checks.yaml"

STAGE_NAME = StructureInputStage().name
FREE = SimulationGoal.FREE_PEPTIDE
LEVEL_0 = ValidationLevel(0)
NOT_EXECUTED_REASON = "demandé mais non exécuté par cette préparation"


class Ledger:
    """Contrôles exécutés et contrôles sautés (jamais comptés réussis)."""

    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []
        self.skipped: list[dict[str, str]] = []

    def check(self, name: str, ok: bool, detail: Any) -> None:
        self.checks.append({"check": name, "ok": bool(ok), "detail": detail})

    def skip(self, name: str, reason: str) -> None:
        self.skipped.append({"check": name, "reason": reason})

    @contextmanager
    def section(self, name: str) -> Iterator[None]:
        """Une exception inattendue (résultat absent, structure inattendue) est un échec
        nommé de la section, jamais une trace qui empêcherait d'écrire les résultats."""
        try:
            yield
        except Exception as exc:  # tout écart doit être rapporté, jamais une trace
            self.check(
                f"{name} : exécution sans exception inattendue",
                False,
                f"{type(exc).__name__} : {exc}",
            )


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _text_sha256(path: Path) -> str:
    """Empreinte d'un fichier texte du dépôt, fins de ligne normalisées en LF (un checkout
    Windows peut écrire CRLF : ARCHITECTURE, section 19.5)."""
    return _sha256(path.read_bytes().replace(b"\r\n", b"\n"))


def _git(*args: str) -> str | None:
    return git_output(ROOT, *args)


def _split(text: str) -> list[str]:
    return [item for item in text.split("; ") if item]


# --- Fichiers -------------------------------------------------------------------------------


def obtain(
    files: dict[str, Any], workdir: Path, ledger: Ledger
) -> tuple[dict[str, Path], dict[str, str]]:
    """Chemin de chaque fichier (téléchargé s'il vient d'une URL) après vérification de
    l'empreinte du contenu décompressé ; un fichier du réseau indisponible est sauté, nommé."""
    paths: dict[str, Path] = {}
    unavailable: dict[str, str] = {}
    for name, entry in files.items():
        if "url" in entry:
            print(f"… {name} ({entry['url']})", file=sys.stderr)
            try:
                content = download_file(entry["url"]).content
            except (PepForgeError, OSError) as exc:
                unavailable[name] = f"réseau indisponible : {exc}"
                ledger.skip(f"{name} : téléchargement", unavailable[name])
                continue
            target = workdir / name
            target.write_bytes(content)
            paths[name] = target
        else:
            content = load_local_file(ROOT / entry["path"]).content
            paths[name] = ROOT / entry["path"]
        digest = _sha256(content)
        ledger.check(f"{name} : empreinte du contenu", digest == entry["sha256"], digest)
    return paths, unavailable


# --- 1. Catalogue -----------------------------------------------------------------------------


def validate_catalogue(expected: dict[str, Any], ledger: Ledger) -> None:
    by_id = {control.control_id: control for control in CONTROLS}
    stage_ids = expected["stage_controls"]
    ledger.check(
        "catalogue : 10 contrôles d'étape attendus",
        len(stage_ids) == 10 and len(set(stage_ids)) == 10,
        len(stage_ids),
    )
    for control_id in stage_ids:
        control = by_id.get(control_id)
        ledger.check(
            f"catalogue : {control_id} au niveau 0, disponible, toutes voies et objectifs",
            control is not None
            and control.level == LEVEL_0
            and control.available
            and control.pending_step is None
            and control.routes == ALL_ROUTES
            and control.goals == ALL_GOALS
            and bool(control.expected_face.strip())
            and bool(control.checklist_item),
            None
            if control is None
            else {
                "niveau": int(control.level),
                "disponible": control.available,
                "voies": sorted(r.value for r in control.routes),
                "objectifs": sorted(g.value for g in control.goals),
            },
        )
    for control_id in expected["topology_controls_m72b"]:
        control = by_id.get(control_id)
        ledger.check(
            f"catalogue : {control_id} disponible depuis M7.2b",
            control is not None
            and control.available
            and control.pending_step is None
            and bool(control.expected_face.strip()),
            None
            if control is None
            else {"disponible": control.available, "étape": control.pending_step},
        )
    prefixes = ("peptide.", "protonation.")
    produced_ids = {check.check_id for check in PEPTIDE_CHECKS} | {
        check.check_id for check in PROTONATION_CHECKS
    }
    ledger.check(
        "catalogue : chaque contrôle d'étape produit est au catalogue, et réciproquement",
        produced_ids == {c for c in by_id if c.startswith(prefixes)} == set(stage_ids),
        sorted(produced_ids ^ set(stage_ids)),
    )
    ledger.check(
        "catalogue : chaque contrôle a une face attendue",
        all(control.expected_face.strip() for control in CONTROLS),
        [c.control_id for c in CONTROLS if not c.expected_face.strip()],
    )


# --- 2. structure.altlocs_resolved sur les 39 cas de B0 ---------------------------------------


def _altlocs_result(context: StageContext) -> CheckResult | None:
    found = [r for r in context.check_results.get(STAGE_NAME, []) if r.check_id == ALTLOCS_RESOLVED]
    if len(found) > 1:
        raise AssertionError(f"{len(found)} résultats de {ALTLOCS_RESOLVED}")
    return found[0] if found else None


def _run(config: PrepConfig, data: Any, workdir: Path) -> tuple[StageContext, str]:
    context = StageContext(config=config, workdir=workdir, journal=Journal())
    try:
        run_structure_input(data, context)
    except PepForgeError as exc:
        return context, type(exc).__name__
    return context, "none"


def run_altlocs_case(
    case: dict[str, Any], files: dict[str, Any], paths: dict[str, Path], workdir: Path
) -> list[tuple[CheckResult | None, str, StageContext | None, PrepConfig | None]]:
    """Résultat de `structure.altlocs_resolved`, exception levée, contexte et configuration ;
    plusieurs entrées pour C-3 (un bloc invalide par variante)."""
    if "invalid_blocks" in case:
        out: list[tuple[CheckResult | None, str, StageContext | None, PrepConfig | None]] = []
        for variant in case["invalid_blocks"]:
            block = b.selection_block(case, files)
            block.update(variant.get("extra_key", {}))
            if "altlocs" in variant:
                block["altlocs"] = variant["altlocs"]
            try:
                StructureSelection.from_dict(block)
            except ConfigurationError:
                out.append((None, "ConfigurationError", None, None))
            else:
                out.append((None, "none", None, None))
        return out
    path = paths[case["file"]]
    if case.get("modification"):
        path = b.modified_copy(path, case["modification"], workdir, case["id"])
    if case.get("no_selection"):
        config = PrepConfig(input_structure=str(path))
    else:
        try:
            config = PrepConfig(
                input_structure=str(path),
                structure_selection=StructureSelection.from_dict(b.selection_block(case, files)),
            )
        except ConfigurationError:
            return [(None, "ConfigurationError", None, None)]
    context, raised = _run(config, load_local_file(path), workdir)
    return [(_altlocs_result(context), raised, context, config)]


def _judge_altlocs(
    cid: str,
    expected: dict[str, Any],
    result: CheckResult | None,
    raised: str,
    route_path: Path,
    produced: list[CheckResult],
    ledger: Ledger,
) -> None:
    status = expected["status"]
    shown = None if result is None else f"{result.status.value} : {result.message[:160]}"
    if status == "none":
        ledger.check(f"{cid} : aucun résultat de {ALTLOCS_RESOLVED}", result is None, shown)
        route = PrepConfig(input_structure=str(route_path)).input_route()
        assert route is not None
        # Audit des résultats réellement produits par le cas (aucun pour un refus de
        # configuration, qui n'a pas de contexte d'étape).
        audited = [
            r for r in audit(LEVEL_0, produced, route, FREE) if r.check_id == ALTLOCS_RESOLVED
        ]
        ledger.check(
            f"{cid} : un seul résultat d'audit pour {ALTLOCS_RESOLVED}",
            len(audited) == 1,
            len(audited),
        )
        if len(audited) != 1:
            return
        (audited_result,) = audited
        ledger.check(
            f"{cid} : audit du niveau 0 « demandé mais non exécuté »",
            audited_result.status is Status.FAIL and NOT_EXECUTED_REASON in audited_result.message,
            audited_result.message[:200],
        )
    elif status == "pass":
        ledger.check(
            f"{cid} : {ALTLOCS_RESOLVED} PASS",
            result is not None and result.status is Status.PASS,
            shown,
        )
    else:
        prefix = "altloc ouvert" if status == "open" else "non exécuté"
        categories = ", ".join(expected["categories"])
        ledger.check(
            f"{cid} : {ALTLOCS_RESOLVED} FAIL « {prefix} » ({categories})",
            result is not None
            and result.status is Status.FAIL
            and result.message.startswith(prefix)
            and result.details.get("catégories_du_refus") == categories,
            None
            if result is None
            else {"message": shown, "catégories": result.details.get("catégories_du_refus")},
        )
    ledger.check(f"{cid} : exception {expected['raised']}", raised == expected["raised"], raised)


def validate_altlocs(
    expected_cases: list[dict[str, Any]],
    b0: dict[str, Any],
    paths: dict[str, Path],
    unavailable: dict[str, str],
    workdir: Path,
    ledger: Ledger,
) -> list[dict[str, Any]]:
    files, cases = b0["files"], {c["id"]: c for c in b0["cases"]}
    ledger.check(
        "altlocs : 39 cas, les mêmes que B0",
        len(expected_cases) == 39 and [c["id"] for c in expected_cases] == list(cases),
        len(expected_cases),
    )
    observed: list[dict[str, Any]] = []
    for expected in expected_cases:
        cid = expected["id"]
        case = cases[cid]
        print(f"… {cid}", file=sys.stderr)
        needed = [case["file"]] if "file" in case else []
        needed += [cases[r]["file"] for r in expected.get("round_trip", [])]
        missing = [name for name in needed if name in unavailable]
        if missing:
            ledger.skip(f"{cid} : {ALTLOCS_RESOLVED}", unavailable[missing[0]])
            observed.append({"id": cid, "sauté": unavailable[missing[0]]})
            continue
        if "round_trip" in expected:
            observed.append(
                validate_round_trip(cid, expected, cases, files, paths, workdir, ledger)
            )
            continue
        runs = run_altlocs_case(case, files, paths, workdir)
        for index, (result, raised, context, _config) in enumerate(runs):
            label = cid if len(runs) == 1 else f"{cid} (bloc {index + 1})"
            produced = (
                []
                if context is None
                else [r for results in context.check_results.values() for r in results]
            )
            _judge_altlocs(label, expected, result, raised, paths[case["file"]], produced, ledger)
            if "chirality" in expected and context is not None:
                (chiral,) = [
                    r for r in context.check_results.get(STAGE_NAME, []) if r.check_id == CHIRALITY
                ]
                ledger.check(
                    f"{label} : {CHIRALITY} {expected['chirality'].upper()}",
                    chiral.status.value == expected["chirality"],
                    chiral.message[:160],
                )
            observed.append(
                {
                    "id": label,
                    "statut": None if result is None else result.status.value,
                    "message": None if result is None else result.message[:200],
                    "exception": raised,
                }
            )
    return observed


def validate_round_trip(
    cid: str,
    expected: dict[str, Any],
    cases: dict[str, dict[str, Any]],
    files: dict[str, Any],
    paths: dict[str, Path],
    workdir: Path,
    ledger: Ledger,
) -> dict[str, Any]:
    """C-4 : le bloc relu en YAML donne le même jugement de la sélection qu'en direct."""
    trips = []
    for reference in expected["round_trip"]:
        case = cases[reference]
        path = paths[case["file"]]
        config = PrepConfig(
            input_structure=str(path),
            structure_selection=StructureSelection.from_dict(b.selection_block(case, files)),
        )
        written = workdir / f"{cid}-{reference}.yaml"
        config.to_yaml(written)
        again = PrepConfig.from_yaml(written)
        first, raised_first = _run(config, None, workdir)
        second, raised_second = _run(again, None, workdir)
        direct, relu = _altlocs_result(first), _altlocs_result(second)
        ok = (
            again == config
            and direct is not None
            and relu is not None
            and direct.status is Status.PASS
            and direct == relu
            and raised_first == raised_second
        )
        ledger.check(f"{cid} : {reference} relu en YAML, même {ALTLOCS_RESOLVED} (PASS)", ok, None)
        trips.append({"cas": reference, "statut": None if relu is None else relu.status.value})
    return {"id": cid, "relecture": trips}


# --- 3. Atomes lourds, chiralité, groupes terminaux, jonctions --------------------------------


def _chain_residues(path: Path, chain: str, altloc: str | None) -> tuple[Any, Any]:
    structure = read_structure(str(path), model=1, journal=Journal())
    if altloc is not None:
        structure = select_altlocs(
            structure, (chain,), {chain: altloc}, journal=Journal()
        ).structure
    report = analyze_chain(structure, chain)
    return structure, report


def validate_structures(
    entries: list[dict[str, Any]],
    paths: dict[str, Path],
    unavailable: dict[str, str],
    ledger: Ledger,
) -> list[dict[str, Any]]:
    observed: list[dict[str, Any]] = []
    for entry in entries:
        where = f"{entry['file']} {entry['chain']}" + (
            f" {{{entry['chain']}: {entry['altloc']}}}" if entry["altloc"] else ""
        )
        if entry["file"] in unavailable:
            for what in ("atomes lourds", "chiralité"):
                ledger.skip(f"{where} : {what}", unavailable[entry["file"]])
            observed.append({"fichier": where, "sauté": unavailable[entry["file"]]})
            continue
        structure, report = _chain_residues(paths[entry["file"]], entry["chain"], entry["altloc"])
        residues = observed_residues(structure.atoms, report.residues)
        missing, chiral = missing_heavy_atoms(residues), chirality(residues)
        incomplete = {
            item.split(": ")[0]: item.split(": ")[1].split(", ")
            for item in _split(missing.details["atomes_manquants"])
        }
        ok = missing.status.value == entry["missing"]
        if entry["missing"] == "fail":
            ok = ok and len(incomplete) == entry["incomplete"]
            ok = ok and all(incomplete.get(k) == v for k, v in entry["incomplete_includes"].items())
        ledger.check(
            f"{where} : atomes lourds manquants {entry['missing'].upper()}",
            ok,
            {"statut": missing.status.value, "incomplets": len(incomplete)},
        )
        inverted = [item.split(" (")[0] for item in _split(chiral.details["centres_inversés"])]
        conforming = int(chiral.details["centres_conformes"])
        ok = (
            chiral.status.value == entry["chirality"]
            and conforming == entry["conforming"]
            and inverted == entry.get("inverted", [])
            and not chiral.details["centres_non_jugés"]
        )
        ledger.check(
            f"{where} : chiralité {entry['chirality'].upper()}, {entry['conforming']} conforme(s)",
            ok,
            {"statut": chiral.status.value, "conformes": conforming, "inversés": inverted},
        )
        observed.append(
            {
                "fichier": where,
                "atomes_lourds": missing.status.value,
                "résidus_incomplets": len(incomplete),
                "chiralité": chiral.status.value,
                "centres_conformes": conforming,
                "centres_inversés": inverted,
            }
        )
    return observed


def validate_caps(
    entries: list[dict[str, Any]],
    paths: dict[str, Path],
    unavailable: dict[str, str],
    ledger: Ledger,
) -> None:
    table, criteria = load_ccd_components(), load_covalent_criteria()
    for entry in entries:
        name = f"{entry['file']} {entry['residue']} : groupe terminal {entry['component']}"
        if entry["file"] in unavailable:
            ledger.skip(name, unavailable[entry["file"]])
            continue
        structure, report = _chain_residues(paths[entry["file"]], entry["chain"], None)
        labels = list(report.residues)
        index = labels.index(entry["residue"])
        pair = (
            (labels[index - 1], labels[index])
            if entry["side"] == C_SIDE
            else (labels[index], labels[index + 1])
        )
        junction = next(j for j in report.junctions if (j.before, j.after) == pair)
        (residue,) = observed_residues(structure.atoms, [entry["residue"]])
        component = table.get(entry["component"])
        assert component is not None
        side = C_SIDE if entry["side"] == C_SIDE else N_SIDE
        judged = judge_cap(side, component, residue, junction, criteria, declaration_from_name=True)
        ledger.check(
            f"{name} {entry['status'].upper()}",
            judged.status.value == entry["status"],
            judged.message,
        )


def validate_1g1z_junctions(
    expected: dict[str, Any], paths: dict[str, Path], ledger: Ledger
) -> None:
    _structure, report = _chain_residues(paths["1G1Z.cif"], "A", None)
    labels = expected["not_assessable"]
    stage = assess_junctions(report.junctions, {})
    ledger.check(
        "1G1Z A : jonctions sans référence non vérifiées à l'étape",
        stage.status.value == expected["stage_status"]
        and _split(stage.details["non_jugées"]) == labels,
        stage.details.get("non_jugées"),
    )
    route = PrepConfig(input_structure=str(paths["1G1Z.cif"])).input_route()
    assert route is not None
    decided = assess_junctions(
        report.junctions, {label: "décision de validation" for label in labels}
    )
    cases = {
        "level_0": (ValidationLevel(0), stage),
        "level_1": (ValidationLevel(1), stage),
        "level_2_without_decision": (ValidationLevel(2), stage),
        "level_2_with_decision": (ValidationLevel(2), decided),
    }
    for key, (level, result) in cases.items():
        (audited,) = [
            r for r in audit(level, [result], route, FREE) if r.check_id == result.check_id
        ]
        ledger.check(
            f"1G1Z A : audit {key} → {expected['audit'][key]}",
            audited.status.value == expected["audit"][key],
            audited.message[:160],
        )


# --- 4. Bout en bout sur capped_l_peptide --------------------------------------------------


def validate_end_to_end(
    expected: dict[str, Any], files: dict[str, Any], paths: dict[str, Path], ledger: Ledger
) -> list[dict[str, Any]]:
    observed = []
    topology = expected["topology_controls_m72b"]
    for name in expected["files"]:
        config = PrepConfig(
            input_structure=str(paths[name]),
            structure_selection=StructureSelection(
                chains=("A",), sha256=files[name]["sha256"], revision="undeclared", model=1
            ),
            ph=expected["ph"],
            goal=SimulationGoal(expected["goal"]),
        )
        with TemporaryDirectory() as tmp:
            context = StageContext(config=config, workdir=Path(tmp), journal=Journal())
            output = run_structure_input(None, context)
            ((peptide,),) = [r.peptides for r in output.results.values()]
            peptide_results = run_checks(PEPTIDE_CHECKS, peptide)
            protonation = run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS)
        script = script_expectations([ScriptChain("A", peptide, protonation)], config)
        produced = [
            *(r for results in context.check_results.values() for r in results),
            *peptide_results,
            *script,
        ]
        route, goal = config.input_route(), config.goal
        assert route is not None and goal is not None
        verdict = level_verdict(LEVEL_0, produced, route, goal)
        statuses = {r.check_id: r.status.value for r in verdict.results}
        for control_id, status in expected["statuses"].items():
            ledger.check(
                f"{name} : {control_id} {status}",
                statuses.get(control_id) == status,
                statuses.get(control_id),
            )
        for control_id in topology:
            message = next((r.message for r in verdict.results if r.check_id == control_id), "")
            want = expected["not_executed_messages"][control_id.split(".")[0]]
            ledger.check(
                f"{name} : {control_id} FAIL « {want} »",
                statuses.get(control_id) == "fail" and want in message,
                message[:160],
            )
        ledger.check(
            f"{name} : niveau 0 non atteint, audit bloqué, rien hors catalogue",
            verdict.reached == expected["verdict"]["reached"]
            and verdict.blocked == expected["verdict"]["blocked"]
            and len(verdict.outside_catalogue) == expected["verdict"]["outside_catalogue"],
            verdict.message,
        )
        ledger.check(
            f"{name} : chaque contrôle du niveau 0 jugé une fois",
            sorted(statuses) == sorted(c.control_id for c in CONTROLS if c.level == LEVEL_0)
            and len(statuses) == len(verdict.results),
            len(verdict.results),
        )
        faces = {r.check_id: r.details for r in script}
        heavy = sum(
            1
            for atom in output.structure.atoms
            if atom.chain_id == "A" and atom.element.upper() not in ("H", "D")
        )
        want = expected["script_faces"]
        ledger.check(
            f"{name} : face attendue de {ATOM_COUNT} = {want['atom_count']} = atomes lourds lus",
            faces[ATOM_COUNT].get("chaîne A : atomes lourds") == want["atom_count"] == str(heavy),
            {"attendu": faces[ATOM_COUNT].get("chaîne A : atomes lourds"), "lus": heavy},
        )
        ledger.check(
            f"{name} : face attendue de {NET_CHARGE} = {want['net_charge']}",
            faces[NET_CHARGE].get("charge_totale") == want["net_charge"]
            and faces[NET_CHARGE].get("pH") == str(expected["ph"]),
            {"charge": faces[NET_CHARGE].get("charge_totale"), "pH": faces[NET_CHARGE].get("pH")},
        )
        ends = (
            faces[TERMINI].get("chaîne A : extrémité N", ""),
            faces[TERMINI].get("chaîne A : extrémité C", ""),
        )
        ledger.check(
            f"{name} : face attendue de {TERMINI} = {want['n_terminus_component']} et "
            f"{want['c_terminus_component']} par atomes lourds",
            ends[0].endswith(f"source CCD {want['n_terminus_component']}")
            and ends[1].endswith(f"source CCD {want['c_terminus_component']}"),
            list(ends),
        )
        ledger.check(
            f"{name} : face attendue de {MISSING_PARAMETERS}",
            faces[MISSING_PARAMETERS].get(COMPUTED_DETAIL) == want["missing_parameters"],
            faces[MISSING_PARAMETERS].get(COMPUTED_DETAIL),
        )
        observed.append({"fichier": name, "statuts": statuses, "verdict": verdict.message})
    return observed


# --- Programme --------------------------------------------------------------------------------


def main() -> int:
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
    b0_path = ROOT / table["b0_table"]["path"]
    b0 = yaml.safe_load(b0_path.read_text(encoding="utf-8"))
    ledger = Ledger()
    ledger.check(
        "table B0 inchangée (empreinte, fins de ligne LF)",
        _text_sha256(b0_path) == table["b0_table"]["sha256"],
        _text_sha256(b0_path),
    )
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "gemmi": GEMMI_VERSION,
            "pyyaml": yaml.__version__,
            "commit": _git("rev-parse", "HEAD"),
            # Arbre de travail modifié : le commit seul ne suffit pas à reproduire.
            "working_tree_modified": modified_paths(_git("status", "--porcelain") or ""),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _text_sha256(EXPECTED_TABLE),
        },
    }
    with ledger.section("catalogue"):
        validate_catalogue(table["catalogue"], ledger)
    with TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        files = {**b0["files"], **table["structure_files"]}
        paths, unavailable = obtain(files, workdir, ledger)
        with ledger.section("39 cas de B"):
            report["altlocs"] = validate_altlocs(
                table["altlocs"], b0, paths, unavailable, workdir, ledger
            )
        with ledger.section("atomes lourds et chiralité"):
            report["structures"] = validate_structures(
                table["structures"], paths, unavailable, ledger
            )
        with ledger.section("groupes terminaux"):
            validate_caps(table["terminal_caps"], paths, unavailable, ledger)
        with ledger.section("jonctions de 1G1Z"):
            validate_1g1z_junctions(table["junctions_1g1z"], paths, ledger)
        with ledger.section("bout en bout"):
            report["end_to_end"] = validate_end_to_end(
                {**table["end_to_end"], **table["catalogue"]},
                table["structure_files"],
                paths,
                ledger,
            )
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "skipped": ledger.skipped,
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    if failed:
        return 1
    return 3 if ledger.skipped else 0


if __name__ == "__main__":
    sys.exit(main())
