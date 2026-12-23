"""Validation de M10.1 : préparation complète en voie séquence, rapport et relance (étape 10).

Pour chacun des deux cas de M10.0 — cas 9 `H-CG-OH` (extrémités libres, aucun terme CMAP) et
cas 10 `Ac-RGDS-NH2` (ACE et NH2, trois termes CMAP) — la validation :

1. lance `run_preparation` au niveau 1, outils figés et boîte déclarée, et compare à la table
   attendue (`validation/data/module10_prepare_expected.yaml`) : les cinq contrôles
   `structure.*` que M10.1 fait juger, le verdict de chaque niveau, les comptes de l'audit, le
   nombre de fichiers, la charge relue, le côté de la boîte, les eaux et les paires de sel, et
   les bornes de la minimisation ;
2. **relance la préparation depuis le seul `rapport.yaml` du premier passage** (règle 8 du
   projet) et compare les deux dossiers octet pour octet : chaque fichier écrit par PepForge
   doit être identique, et les seules différences admises sont les formes de la table versionnée
   des éléments exclus (`src/pepforge/report/data/excluded_elements.yaml`) ; les lignes `ENERGY:`
   du point unique et de la minimisation sont comparées une à une, et les écarts des sorties de
   la minimisation sont rapportés **sans verdict** (limitation 9 de l'étape 9).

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
from pathlib import Path
from typing import Any

import yaml
from module07_psfgen import Ledger
from module08_solvation import EXPECTED_TABLE as M8_TABLE
from module08_solvation import _spec
from provenance import git_output, modified_paths

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from protocol_test_spec import make_test_spec  # noqa: E402

from pepforge.config import (  # noqa: E402
    BuildSpec,
    Engine,
    PrepConfig,
    SimulationGoal,
    ValidationLevel,
)
from pepforge.pipeline.preparation import PreparationTools, run_preparation  # noqa: E402
from pepforge.report.preparation import (  # noqa: E402
    REPORT_FILES,
    load_excluded_elements,
    read_config_section,
)

ROOT = Path(__file__).resolve().parents[1]
CASES_TABLE = ROOT / "validation" / "data" / "module07_psfgen_expected.yaml"
EXPECTED = ROOT / "validation" / "data" / "module10_prepare_expected.yaml"
RESULTS = ROOT / "validation" / "results" / "module10_prepare.yaml"

NUMBER = re.compile(r"[0-9]+([.,][0-9]+)?(e-?[0-9]+)?")
WORKDIR = re.compile(r"/\S*/(passage_1|passage_2)\S*")
LOGS = ("namd/namd.log", "protocole/point_unique.log", "protocole/minimisation.log")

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
                return entry
    return None


def _observed(sections: dict[str, Any]) -> dict[str, Any]:
    """Ce que la table attendue compare, lu dans les sections du rapport."""
    verdicts = sections["5_audit_et_niveaux"]["verdicts_par_niveau"]
    placed = sections["7_solvatation"]["placé"]
    charge = _result(sections, "inventory.net_charge")
    minimization = _result(sections, "energy.minimization")
    return {
        "structure_controls": {
            entry["check_id"]: entry["status"]
            for entry in sections["4_contrôles_par_étape"]["build.construct"]
        },
        "levels": {
            str(level): {"reached": verdict["atteint"], "counts": verdict["comptes"]}
            for level, verdict in verdicts.items()
        },
        "files": len(sections["10_fichiers_produits"]),
        "net_charge": (charge or {}).get("details", {}).get("charge_relue"),
        "box_side": placed["côté_angstrom"],
        "waters": placed["comptes"].get("waters"),
        "salt_pairs": placed["paires_de_sel"],
        "minimization": {
            key: (minimization or {}).get("details", {}).get(key)
            for key in ("potentiel_initial", "potentiel_final")
        },
        "stages": list(sections["4_contrôles_par_étape"]),
    }


def _shape(line: str) -> str:
    return NUMBER.sub("N", WORKDIR.sub("<dossier de travail>", line))


def _known_shapes() -> set[str]:
    table = load_excluded_elements()
    return {shape for family in table["families"] for shape in family["shapes"]}


def _compare(first: Path, second: Path) -> dict[str, Any]:
    """Compare deux passages fichier par fichier ; rien n'est toléré hors de la table."""
    names_a = {str(p.relative_to(first)) for p in first.rglob("*") if p.is_file()}
    names_b = {str(p.relative_to(second)) for p in second.rglob("*") if p.is_file()}
    common = sorted(names_a & names_b)
    identical = [n for n in common if _sha256(first / n) == _sha256(second / n)]
    different = [n for n in common if n not in identical]
    known = _known_shapes()
    shapes: dict[str, int] = {}
    unknown: list[str] = []
    for name in different:
        if name in REPORT_FILES:
            continue
        lines_a = (first / name).read_text(errors="replace").splitlines()
        lines_b = (second / name).read_text(errors="replace").splitlines()
        for line in difflib.unified_diff(lines_a, lines_b, n=0):
            if line[:1] in "+-" and line[:3] not in ("---", "+++"):
                shape = _shape(line[1:])
                shapes[shape] = shapes.get(shape, 0) + 1
                if shape not in known and shape not in unknown:
                    unknown.append(shape)
    energies = {}
    for name in LOGS:
        if name in common:
            lines_a = [
                line
                for line in (first / name).read_text(errors="replace").splitlines()
                if line.startswith("ENERGY:")
            ]
            lines_b = [
                line
                for line in (second / name).read_text(errors="replace").splitlines()
                if line.startswith("ENERGY:")
            ]
            energies[name] = {
                "lines": len(lines_a),
                "identical": lines_a == lines_b,
                "first_difference": next(
                    (a for a, b in zip(lines_a, lines_b, strict=False) if a != b), None
                ),
            }
    return {
        "files_common": len(common),
        "files_only_first": sorted(names_a - names_b),
        "files_only_second": sorted(names_b - names_a),
        "identical": len(identical),
        "different": different,
        "shapes": shapes,
        "unknown_shapes": unknown,
        "energy_lines": energies,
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
    entry["observed"] = _observed(result.sections)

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
    entry["observed_second"] = _observed(again.sections)
    entry["comparison"] = _compare(first, second)
    return entry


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
    ledger.check(
        f"{name} : cinq contrôles structure.*",
        observed["structure_controls"] == expected["structure_controls"],
        observed["structure_controls"],
    )
    ledger.check(
        f"{name} : verdicts de niveaux",
        observed["levels"] == expected["levels"],
        observed["levels"],
    )
    ledger.check(
        f"{name} : fichiers produits", observed["files"] == expected["files"], observed["files"]
    )
    ledger.check(
        f"{name} : charge relue",
        observed["net_charge"] == expected["net_charge"],
        observed["net_charge"],
    )
    ledger.check(
        f"{name} : côté de la boîte",
        observed["box_side"] == expected["box_side"],
        observed["box_side"],
    )
    ledger.check(
        f"{name} : eaux et paires de sel",
        (observed["waters"], observed["salt_pairs"])
        == (expected["waters"], expected["salt_pairs"]),
        (observed["waters"], observed["salt_pairs"]),
    )
    ledger.check(
        f"{name} : minimisation",
        observed["minimization"] == expected["minimization"],
        observed["minimization"],
    )
    ledger.check(
        f"{name} : étapes du rapport", observed["stages"] == expected["stages"], observed["stages"]
    )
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
    comparison = entry.get("comparison")
    if comparison is None:
        return
    ledger.check(
        f"{name} : mêmes fichiers aux deux passages",
        not comparison["files_only_first"] and not comparison["files_only_second"],
        (comparison["files_only_first"], comparison["files_only_second"]),
    )
    ledger.check(
        f"{name} : fichiers identiques octet pour octet",
        comparison["identical"] == expected["relaunch"]["identical"],
        comparison["identical"],
    )
    ledger.check(
        f"{name} : fichiers différents",
        comparison["different"] == expected["relaunch"]["different"],
        comparison["different"],
    )
    ledger.check(
        f"{name} : aucune forme hors de la table versionnée",
        comparison["unknown_shapes"] == [],
        comparison["unknown_shapes"],
    )
    for log, found in comparison["energy_lines"].items():
        ledger.check(
            f"{name} : lignes ENERGY identiques ({log})",
            found["identical"],
            found["first_difference"],
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen")
    parser.add_argument("--namd3")
    parser.add_argument("--water-box")
    parser.add_argument("--platform")
    parser.add_argument("--outdir", default=None, help="dossier des passages (défaut : temporaire)")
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
    base = Path(args.outdir) if args.outdir else Path("/tmp/module10_prepare")
    ledger = Ledger()
    expected_table = (
        yaml.safe_load(EXPECTED.read_text(encoding="utf-8")) if EXPECTED.exists() else None
    )
    written: dict[str, Any] = {"version": 1, "cases": {}}
    for case in cases:
        entry = run_case(case, tools, base / f"cas{case['id']:02d}")
        report["cases"].append(entry)
        observed = entry.get("observed")
        comparison = entry.get("comparison")
        if observed is not None and comparison is not None:
            written["cases"][str(case["id"])] = {
                **observed,
                "relaunch": {
                    "identical": comparison["identical"],
                    "different": comparison["different"],
                },
            }
        if expected_table is not None and not args.write:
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
