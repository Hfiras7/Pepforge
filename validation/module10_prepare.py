"""Validation de M10.1 : préparation complète en voie séquence, rapport et relance (étape 10).

Pour chacun des deux cas de M10.0 — cas 9 `H-CG-OH` (extrémités libres, aucun terme CMAP) et
cas 10 `Ac-RGDS-NH2` (ACE et NH2, trois termes CMAP) — la validation :

1. lance `run_preparation` au niveau 1, outils figés et boîte déclarée, et compare à la table
   attendue (`validation/data/module10_prepare_expected.yaml`) : les cinq contrôles
   `structure.*` que M10.1 fait juger, le verdict de chaque niveau, les comptes de l'audit, le
   nombre de fichiers, la charge relue, le côté de la boîte, les eaux et les paires de sel, et
   les bornes de la minimisation ;
2. **relance la préparation depuis le seul `rapport.yaml` du premier passage** (règle 8 du
   projet) et compare les deux dossiers octet pour octet (Q-M10-4 (a)) :
   - chaque fichier doit être identique, sauf les journaux des outils, dont chaque ligne
     différente doit être une forme de la table versionnée des éléments exclus
     (`src/pepforge/report/data/excluded_elements.yaml`), et le rapport, comparé après
     normalisation des seuls éléments que cette table nomme (horodatages du journal, chemin du
     dossier de travail, empreintes et tailles des fichiers qui varient) ;
   - les lignes `ENERGY:` des deux points uniques (dans le vide et PME) doivent être identiques ;
   - les sorties de la minimisation (journal, `.coor`, `.vel`, `.xsc`) sont comparées et leurs
     écarts rapportés **sans verdict** (limitation 9 de l'étape 9) : elles ne sont ni dans la
     table attendue ni dans le compte des fichiers à identité exigée ;
3. compare le verdict de chaque lancement de NAMD (Q-M10.0-4 (a)) : verdict brut du journal,
   verdict retenu par le contrôle, exception versionnée appliquée ou non ;
4. lit tout ce qu'elle compare dans le `rapport.yaml` **relu sur le disque**, jamais dans les
   sections gardées en mémoire, et compare les comptes de l'audit aux niveaux 0 et 1 à la
   **projection de M10.0** (`validation/data/module10_levels_projection.yaml`, écrite avant le
   code, jamais régénérée) : consigne de Firas du 23 décembre 2026 (point 4), les niveaux
   atteints ne s'affirment que d'après l'audit relu, et tout écart à la projection se présente
   avant la PR, en mode relevé (`--write`) comme en mode comparaison.

Sans `--psfgen`, `--namd3` ou `--water-box`, les deux cas sont « sautés » avec leur raison
(code 3), jamais comptés réussis.

Résultats dans `validation/results/module10_prepare.yaml`. Code de sortie : 0 si tout réussit ;
3 si sauté ; 1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en modifiant
une attente ni `src/`).
"""

from __future__ import annotations

import argparse
import difflib
import hashlib
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

import yaml
from assertion_guard import require_assertions
from module07_psfgen import Ledger
from module08_solvation import EXPECTED_TABLE as M8_TABLE
from module08_solvation import _spec
from provenance import git_output, modified_paths

from pepforge.config import BuildSpec, Engine, PrepConfig, SimulationGoal, ValidationLevel
from pepforge.pipeline.preparation import PreparationTools, run_preparation
from pepforge.report.preparation import (
    REPORT_FILES,
    load_excluded_elements,
    read_config_section,
    write_report,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from protocol_test_spec import make_test_spec

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parents[1]
CASES_TABLE = ROOT / "validation" / "data" / "module07_psfgen_expected.yaml"
EXPECTED = ROOT / "validation" / "data" / "module10_prepare_expected.yaml"
PROJECTION = ROOT / "validation" / "data" / "module10_levels_projection.yaml"
"""Projection de M10.0 des comptes de l'audit, écrite avant le code : jamais régénérée."""
RESULTS = ROOT / "validation" / "results" / "module10_prepare.yaml"

NUMBER = re.compile(r"[0-9]+([.,][0-9]+)?(e-?[0-9]+)?")
WORKDIR = re.compile(r"/\S*/(passage_1|passage_2)\S*")
SINGLE_POINT_LOGS = ("namd/namd.log", "protocole/point_unique.log")
"""Journaux des deux points uniques : leurs lignes `ENERGY:` doivent être identiques."""
MINIMIZATION_OUTPUTS = (
    "protocole/minimisation.log",
    "protocole/sorties/minimisation.coor",
    "protocole/sorties/minimisation.vel",
    "protocole/sorties/minimisation.xsc",
)
"""Sorties de la minimisation : comparées, rapportées sans verdict (limitation 9 de l'étape 9)."""
TOOL_LOGS = (*SINGLE_POINT_LOGS, "protocole/minimisation.log")
"""Journaux des outils, seuls fichiers dont une ligne peut appartenir à la table des exclus."""

NOTES = {
    "ph": "pH physiologique de l'étude (validation M10.1)",
    "build.conformation": "conformation des cas de référence des étapes X1 à 9",
    "build.rotamers": "forme règle de l'étape 5R",
    "solvation.margin_angstrom": "marge des cas de référence de l'étape 8",
    "solvation.salt_concentration_molar": "0,15 M, force ionique physiologique",
    "solvation.ion_solute_min_angstrom": "convention 5 Å (règle provisoire, à sourcer)",
    "solvation.ion_ion_min_angstrom": "convention 5 Å (règle provisoire, à sourcer)",
    "solvation.seed": "graine déclarée, pour que le placement soit reproductible",
}
"""Les huit notes obligatoires relevées en M10.0 (Q-M10-7 (a), Q-M10.0-6 (a))."""


def _config(case: dict[str, Any], level: int) -> PrepConfig:
    m8 = yaml.safe_load(M8_TABLE.read_text(encoding="utf-8"))
    return PrepConfig(
        sequence=case["sequence"],
        sequence_notation="one_letter",
        engine=Engine.NAMD,
        forcefield="charmm36m",
        water_model="charmm_modified_tip3p",
        goal=SimulationGoal.FREE_PEPTIDE,
        ph=case["ph"],
        protonation={str(k): v for k, v in case["imposed"].items()},
        build=BuildSpec(
            conformation=case["conformation"],
            rotamers="rule",
            proline_puckers={str(k): v for k, v in case["puckers"].items()},
        ),
        solvation=_spec(m8, True),
        protocol=make_test_spec(),
        validation_level=ValidationLevel(level),
        notes=dict(NOTES),
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _result(sections: dict[str, Any], control: str) -> dict[str, Any] | None:
    for results in sections["4_contrôles_par_étape"].values():
        for entry in results:
            if entry["check_id"] == control:
                return dict(entry)
    return None


def _reread(directory: Path) -> dict[str, Any]:
    """Le rapport tel qu'il est écrit sur le disque : la seule source de ce qui est comparé."""
    sections = yaml.safe_load((directory / "rapport.yaml").read_text(encoding="utf-8"))
    assert isinstance(sections, dict), f"{directory / 'rapport.yaml'} : pas un dictionnaire"
    return sections


def _observed(sections: dict[str, Any]) -> dict[str, Any]:
    """Ce que la table attendue compare, lu dans les sections du `rapport.yaml` relu."""
    verdicts = sections["5_audit_et_niveaux"]["verdicts_par_niveau"]
    placed = sections["7_solvatation"]["placé"]
    charge = _result(sections, "inventory.net_charge")
    built = sections["4_contrôles_par_étape"]["build.construct"]
    return {
        "structure_controls": {entry["check_id"]: entry["status"] for entry in built},
        "structure_scopes": {
            entry["check_id"]: entry["portée"] for entry in built if "portée" in entry
        },
        "levels": {
            str(level): {
                "reached": verdict["atteint"],
                "applicable": verdict["applicables"],
                "counts": verdict["comptes"],
            }
            for level, verdict in verdicts.items()
        },
        "files": len(sections["10_fichiers_produits"]),
        "net_charge": (charge or {}).get("details", {}).get("produit"),
        "box_side": placed["côté_angstrom"],
        "waters": placed["comptes"].get("final_waters"),
        "salt_pairs": placed["paires_de_sel"],
        "launches": [
            {
                "control": launch["contrôle"],
                "raw": launch["verdict_brut_statut"],
                "kept": launch["verdict_retenu"],
                "exception": launch["exception_appliquée"] != "aucune",
            }
            for launch in sections["6_outils_et_matériel"]["lancements"]
        ],
        "stages": list(sections["4_contrôles_par_étape"]),
    }


def _minimization(sections: dict[str, Any]) -> dict[str, Any]:
    """Valeurs de la minimisation, rapportées sans verdict : jamais figées dans la table."""
    found = _result(sections, "energy.minimization") or {}
    return {
        "status": found.get("status"),
        **{
            key: found.get("details", {}).get(key)
            for key in ("potentiel_initial", "potentiel_final", "reducing_gradient")
        },
    }


def _shape(line: str) -> str:
    return NUMBER.sub("N", WORKDIR.sub("<dossier de travail>", line))


def _known_shapes() -> set[str]:
    table = load_excluded_elements()
    return {shape for family in table["families"] for shape in family["shapes"]}


def _variable_files() -> set[str]:
    """Fichiers dont l'empreinte et la taille peuvent changer : journaux et sorties de minimisation."""
    return {*TOOL_LOGS, *MINIMIZATION_OUTPUTS}


MINIMIZATION_CONTROL = "energy.minimization"
WITHOUT_VERDICT = "<minimisation, comparée sans verdict>"


def _without_minimization_values(result: dict[str, Any]) -> dict[str, Any]:
    """Un résultat de `energy.minimization` dont seul le statut reste comparé.

    Ses détails et son message recopient les valeurs de la minimisation, qui n'est pas
    reproductible d'un lancement à l'autre (limitation 9 de l'étape 9) : comparés sans verdict,
    comme ses sorties. Le statut reste comparé, par le verdict des niveaux de la table.
    """
    return {**result, "message": WITHOUT_VERDICT, "details": WITHOUT_VERDICT}


def _normalised(value: Any, workdir: str) -> Any:
    """Le rapport sans les seuls éléments que la table des exclus nomme pour lui.

    Horodatages du journal, chemin du dossier de travail, empreintes et tailles des fichiers qui
    varient d'un passage à l'autre, valeurs de la minimisation que le rapport recopie : rien
    d'autre n'est retiré, et tout autre écart reste un écart.
    """
    if isinstance(value, dict):
        out = {}
        for key, item in value.items():
            if key == "timestamp":
                out[key] = "<horodatage>"
            elif key == MINIMIZATION_CONTROL and isinstance(item, dict):
                # Section 8 : résultat rangé sous l'identifiant de son contrôle.
                out[key] = _without_minimization_values(_normalised(item, workdir))
            else:
                out[key] = _normalised(item, workdir)
        if out.get("check_id") == MINIMIZATION_CONTROL:
            # Sections 4 et 5 : résultat rangé dans une liste, avec son identifiant.
            out = _without_minimization_values(out)
        if out.get("fichier") in _variable_files():
            out["sha256"] = out["octets"] = "<variable>"
        return out
    if isinstance(value, list):
        return [_normalised(item, workdir) for item in value]
    if isinstance(value, str):
        return value.replace(workdir, "<dossier de travail>")
    return value


def _report_differences(first: Path, second: Path) -> list[str]:
    """Sections du rapport qui diffèrent encore après normalisation (aucune attendue)."""
    a = yaml.safe_load((first / "rapport.yaml").read_text(encoding="utf-8"))
    b = yaml.safe_load((second / "rapport.yaml").read_text(encoding="utf-8"))
    na, nb = _normalised(a, str(first)), _normalised(b, str(second))
    return [key for key in sorted(set(na) | set(nb)) if na.get(key) != nb.get(key)]


def _rendered_markdown(sections: dict[str, Any]) -> list[str]:
    """Le `rapport.md` que PepForge écrit pour ces sections (même rendu : `write_report`)."""
    with tempfile.TemporaryDirectory() as tmp:
        return (
            write_report(sections, Path(tmp))["markdown"].read_text(encoding="utf-8").splitlines()
        )


def _markdown_follows_yaml(folder: Path) -> bool:
    """`rapport.md` est le rendu exact de `rapport.yaml` relu : même contenu, rien d'autre."""
    written = (folder / "rapport.md").read_text(encoding="utf-8").splitlines()
    return written == _rendered_markdown(_reread(folder))


def _markdown_differences(first: Path, second: Path) -> list[str]:
    """Lignes du Markdown des deux rapports, rendus depuis leur YAML normalisé, qui diffèrent
    (aucune attendue).

    Revue de code de M10.1 : le Markdown n'est pas normalisé ligne à ligne, parce qu'une entrée
    de l'inventaire s'y écrit sur trois lignes (fichier, octets, sha256) dont deux ne nomment pas
    le fichier, et que les valeurs de la minimisation y sont réparties sur plusieurs sections.
    Il est rendu depuis le YAML normalisé par le même code que PepForge (`write_report`), et
    `_markdown_follows_yaml` établit, pour chaque passage, que le fichier écrit est ce rendu.
    """
    la = _rendered_markdown(_normalised(_reread(first), str(first)))
    lb = _rendered_markdown(_normalised(_reread(second), str(second)))
    return [
        line
        for line in difflib.unified_diff(la, lb, n=0, lineterm="")
        if line[:1] in "+-" and line[:3] not in ("---", "+++")
    ]


def _energy_lines(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8", errors="replace")
    return [line for line in text.splitlines() if line.startswith("ENERGY:")]


def _compare(first: Path, second: Path) -> dict[str, Any]:
    """Compare deux passages fichier par fichier ; rien n'est toléré hors de la table."""
    names_a = {str(p.relative_to(first)) for p in first.rglob("*") if p.is_file()}
    names_b = {str(p.relative_to(second)) for p in second.rglob("*") if p.is_file()}
    common = sorted(names_a & names_b)
    judged = [n for n in common if n not in MINIMIZATION_OUTPUTS]
    identical = [n for n in judged if _sha256(first / n) == _sha256(second / n)]
    different = [n for n in judged if n not in identical]
    known = _known_shapes()
    shapes: dict[str, int] = {}
    unknown: list[str] = []
    unexplained: list[str] = []
    for name in different:
        if name in REPORT_FILES:
            continue
        if name not in TOOL_LOGS:
            # Seuls les journaux des outils portent des lignes de la table : tout autre fichier
            # différent est un écart, jamais classé.
            unexplained.append(name)
            continue
        lines_a = (first / name).read_text(errors="replace").splitlines()
        lines_b = (second / name).read_text(errors="replace").splitlines()
        for line in difflib.unified_diff(lines_a, lines_b, n=0):
            if line[:1] in "+-" and line[:3] not in ("---", "+++"):
                shape = _shape(line[1:])
                shapes[shape] = shapes.get(shape, 0) + 1
                if shape not in known and shape not in unknown:
                    unknown.append(shape)
    energies = {
        name: {
            "lines": len(_energy_lines(first / name)),
            "identical": _energy_lines(first / name) == _energy_lines(second / name),
        }
        for name in SINGLE_POINT_LOGS
        if name in common
    }
    minimization = {
        name: {
            "identical": _sha256(first / name) == _sha256(second / name),
            "sha256": [_sha256(first / name), _sha256(second / name)],
        }
        for name in MINIMIZATION_OUTPUTS
        if name in common
    }
    if "protocole/minimisation.log" in common:
        a = _energy_lines(first / "protocole/minimisation.log")
        b = _energy_lines(second / "protocole/minimisation.log")
        minimization["lignes ENERGY"] = {
            "lines": [len(a), len(b)],
            "identical": a == b,
            "first_difference": next((x for x, y in zip(a, b, strict=False) if x != y), None),
        }
    return {
        "files_common": len(common),
        "files_only_first": sorted(names_a - names_b),
        "files_only_second": sorted(names_b - names_a),
        "identical": len(identical),
        "different": different,
        "unexplained": unexplained,
        "shapes": shapes,
        "unknown_shapes": unknown,
        "report_sections_different": _report_differences(first, second),
        "markdown_lines_different": _markdown_differences(first, second),
        "markdown_follows_yaml": [_markdown_follows_yaml(first), _markdown_follows_yaml(second)],
        "energy_lines": energies,
        "minimization_without_verdict": minimization,
    }


def run_case(case: dict[str, Any], tools: PreparationTools, outdir: Path) -> dict[str, Any]:
    """Deux passages : le premier depuis la configuration, le second depuis son rapport."""
    entry: dict[str, Any] = {"case": case["id"], "sequence": case["sequence"]}
    first = outdir / "passage_1"
    result = run_preparation(_config(case, 1), first, tools)
    entry["first_pass_succeeded"] = result.succeeded
    entry["failure"] = result.failure
    if not result.succeeded:
        return entry
    written_first = _reread(first)
    entry["observed"] = _observed(written_first)
    entry["minimization_without_verdict"] = _minimization(written_first)

    # Relance depuis le seul YAML du rapport (règle 8) : la configuration en est relue telle
    # quelle, sans retoucher un seul champ.
    report = first / "rapport.yaml"
    relaunched = PrepConfig.from_dict(read_config_section(report))
    entry["config_read_back_equals_written"] = relaunched == _config(case, 1)
    second = outdir / "passage_2"
    again = run_preparation(relaunched, second, tools)
    entry["second_pass_succeeded"] = again.succeeded
    entry["second_failure"] = again.failure
    if not again.succeeded:
        return entry
    written_second = _reread(second)
    entry["observed_second"] = _observed(written_second)
    entry["minimization_without_verdict_second"] = _minimization(written_second)
    entry["comparison"] = _compare(first, second)
    return entry


FIELDS = (
    ("structure_controls", "cinq contrôles structure.*"),
    ("structure_scopes", "portée écrite des verdicts (terminal_caps, chirality)"),
    ("levels", "verdicts de niveaux"),
    ("files", "fichiers produits"),
    ("net_charge", "charge relue dans le .psf"),
    ("box_side", "côté de la boîte"),
    ("waters", "eaux placées"),
    ("salt_pairs", "paires de sel"),
    ("launches", "verdict de chaque lancement (Q-M10.0-4)"),
    ("stages", "étapes du rapport"),
)
"""Champs comparés à la table attendue ; la minimisation n'y est pas (rapportée sans verdict)."""


PROJECTED_KEYS = ("pass", "warn", "fail", "not_verified")
"""Comptes que la projection de M10.0 fixe ; les non applicables n'y figurent pas."""


def judge_projection(ledger: Ledger, entry: dict[str, Any], projection: dict[str, Any]) -> None:
    """Comptes de l'audit relu dans `rapport.yaml`, aux niveaux 0 et 1, contre la projection
    de M10.0 : un écart fait échouer la validation, en relevé comme en comparaison, et se
    présente à Firas avant la PR (consigne du 23 décembre 2026, point 4)."""
    name = f"cas {entry['case']} ({entry['sequence']})"
    projected = projection["cases"].get(str(entry["case"]))
    if projected is None:
        ledger.check(f"{name} : présent dans la projection de M10.0", False, str(PROJECTION))
        return
    for passage, key in (("premier passage", "observed"), ("relance", "observed_second")):
        observed = entry.get(key)
        if observed is None:
            ledger.check(f"{name} : {passage}, audit relu dans rapport.yaml", False, None)
            continue
        for level, wanted in projected.items():
            found = observed["levels"].get(level)
            shown = None
            if found is not None:
                shown = {
                    "atteint": found["reached"],
                    "applicables": found["applicable"],
                    **{k: found["counts"].get(k) for k in PROJECTED_KEYS},
                }
            ledger.check(
                f"{name} : {passage}, niveau {level} relu dans rapport.yaml égal à la "
                "projection de M10.0",
                shown == wanted,
                {"relu": shown, "projeté": wanted},
            )


def judge(ledger: Ledger, entry: dict[str, Any], expected: dict[str, Any]) -> None:
    """Compare un cas à sa table attendue ; chaque écart est nommé, aucun n'est toléré."""
    name = f"cas {entry['case']} ({entry['sequence']})"
    ledger.check(
        f"{name} : premier passage terminé",
        entry.get("first_pass_succeeded") is True,
        entry.get("failure"),
    )
    observed = entry.get("observed")
    if observed is None:
        return
    for key, label in FIELDS:
        ledger.check(f"{name} : {label}", observed[key] == expected[key], observed[key])
    ledger.check(
        f"{name} : configuration relue du rapport identique",
        entry.get("config_read_back_equals_written") is True,
        entry.get("config_read_back_equals_written"),
    )
    ledger.check(
        f"{name} : relance terminée",
        entry.get("second_pass_succeeded") is True,
        entry.get("second_failure"),
    )
    second = entry.get("observed_second")
    if second is not None:
        ledger.check(
            f"{name} : relance, mêmes valeurs qu'au premier passage", second == observed, second
        )
    comparison = entry.get("comparison")
    if comparison is None:
        return
    ledger.check(
        f"{name} : mêmes fichiers aux deux passages",
        not comparison["files_only_first"] and not comparison["files_only_second"],
        (comparison["files_only_first"], comparison["files_only_second"]),
    )
    relaunch = expected["relaunch"]
    ledger.check(
        f"{name} : fichiers identiques octet pour octet (hors sorties de la minimisation)",
        comparison["identical"] == relaunch["identical"],
        comparison["identical"],
    )
    ledger.check(
        f"{name} : fichiers différents",
        comparison["different"] == relaunch["different"],
        comparison["different"],
    )
    ledger.check(
        f"{name} : aucun fichier différent hors des journaux des outils et du rapport",
        comparison["unexplained"] == [],
        comparison["unexplained"],
    )
    ledger.check(
        f"{name} : aucune forme de ligne hors de la table versionnée",
        comparison["unknown_shapes"] == [],
        comparison["unknown_shapes"],
    )
    ledger.check(
        f"{name} : rapport.yaml identique hors éléments de la table",
        comparison["report_sections_different"] == [],
        comparison["report_sections_different"],
    )
    ledger.check(
        f"{name} : rapport.md de chaque passage = rendu de son rapport.yaml",
        comparison["markdown_follows_yaml"] == [True, True],
        comparison["markdown_follows_yaml"],
    )
    ledger.check(
        f"{name} : rapport.md identique hors éléments de la table",
        comparison["markdown_lines_different"] == [],
        comparison["markdown_lines_different"][:10],
    )
    for log, found in comparison["energy_lines"].items():
        ledger.check(f"{name} : lignes ENERGY identiques ({log})", found["identical"], found)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen")
    parser.add_argument("--namd3")
    parser.add_argument("--water-box")
    parser.add_argument("--platform")
    parser.add_argument(
        "--outdir", default=None, help="dossier des passages, neuf ou vide (défaut : temporaire)"
    )
    parser.add_argument(
        "--write", action="store_true", help="écrire la table attendue depuis le relevé"
    )
    args = parser.parse_args()

    table = yaml.safe_load(CASES_TABLE.read_text(encoding="utf-8"))["cases"]
    cases = [case for case in table if case["id"] in (9, 10)]
    report: dict[str, Any] = {
        "module": "M10.1",
        "git_head": git_output(ROOT, "rev-parse", "HEAD"),
        "modified_paths": modified_paths(git_output(ROOT, "status", "--porcelain") or ""),
        "cases": [],
    }
    if not args.psfgen or not args.namd3 or not args.water_box or not args.platform:
        report["skipped"] = (
            "sauté : --psfgen, --namd3, --water-box et --platform sont requis (outils figés et "
            "boîte déclarée hors dépôt) ; aucun cas n'est compté réussi"
        )
        RESULTS.write_text(
            yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000),
            encoding="utf-8",
        )
        print(report["skipped"])
        return 3

    tools = PreparationTools(
        psfgen=Path(args.psfgen),
        namd3=Path(args.namd3),
        platform=args.platform,
        water_box=Path(args.water_box),
    )
    if args.outdir:
        base = Path(args.outdir)
        if base.exists() and any(base.iterdir()):
            print(f"--outdir {base} n'est pas vide : la validation écrit dans un dossier neuf")
            return 2
    else:
        base = Path(tempfile.mkdtemp(prefix="module10_prepare-"))
    report["outdir"] = str(base)
    ledger = Ledger()
    expected_table = (
        yaml.safe_load(EXPECTED.read_text(encoding="utf-8")) if EXPECTED.exists() else None
    )
    projection = yaml.safe_load(PROJECTION.read_text(encoding="utf-8"))
    written: dict[str, Any] = {"version": 1, "cases": {}}
    for case in cases:
        entry = run_case(case, tools, base / f"cas{case['id']:02d}")
        report["cases"].append(entry)
        judge_projection(ledger, entry, projection)
        observed = entry.get("observed")
        comparison = entry.get("comparison")
        if observed is not None and comparison is not None:
            written["cases"][str(case["id"])] = {
                **{key: observed[key] for key, _ in FIELDS},
                "relaunch": {
                    "identical": comparison["identical"],
                    "different": comparison["different"],
                },
            }
        if not args.write:
            if expected_table is None:
                ledger.check(f"cas {case['id']} : table attendue présente", False, str(EXPECTED))
                continue
            expected = expected_table["cases"].get(str(case["id"]))
            if expected is None:
                ledger.check(
                    f"cas {case['id']} : présent dans la table attendue",
                    False,
                    sorted(expected_table["cases"]),
                )
            else:
                judge(ledger, entry, expected)

    if args.write:
        missing = [case["id"] for case in cases if str(case["id"]) not in written["cases"]]
        astray = [c["check"] for c in ledger.checks if not c["ok"]]
        if astray:
            # Un écart à la projection se présente : il n'entre jamais dans la table attendue.
            print("table attendue NON écrite : écart à la projection de M10.0")
            missing = missing or [case["id"] for case in cases]
        if missing:
            # La table vient de deux passages réussis par cas, jamais d'un relevé incomplet.
            print(f"table attendue NON écrite : cas sans deux passages réussis {missing}")
            RESULTS.write_text(
                yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000),
                encoding="utf-8",
            )
            return 1
        EXPECTED.write_text(
            "# Table attendue de M10.1 (étape 10), relevée sur deux passages réels par cas :\n"
            "# le premier depuis la configuration, le second depuis le seul `rapport.yaml` du\n"
            "# premier. Régénérée par `python validation/module10_prepare.py --write …`, jamais\n"
            "# à la main ; un écart se présente, il ne se recopie pas ici.\n"
            + yaml.safe_dump(written, allow_unicode=True, sort_keys=False, width=1000),
            encoding="utf-8",
        )
        print(f"table attendue écrite : {EXPECTED}")

    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
    }
    report["ledger"] = ledger.checks
    RESULTS.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000), encoding="utf-8"
    )
    print(f"{report['summary']['passed']}/{report['summary']['checks']} contrôles réussis")
    for name in failed:
        print(f"  ÉCART : {name}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
