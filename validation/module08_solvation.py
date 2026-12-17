"""Validation de M8.1 (solvatation du peptide libre) contre sa table attendue.

Table attendue transcrite sans recalcul dans `validation/data/module08_solvation_expected.yaml`
par `etape-08/m8.1/scripts/transcrire_table_M8_1.py` (hors dépôt) depuis deux calculs
indépendants de PepForge (numpy, sans import de `pepforge`) : la table complétée de M8.0
(acceptée par Firas le 16 décembre 2026 : étendue, côté, V_soluté, nombre d'ions) et les comptes
d'eau en lecture V2 dans l'ordre canonique (seul écart à l'ordre du fichier de M8.0, présenté).

Pour chacun des 12 peptides, le résultat est **obtenu réellement** : module 2, constructeur,
adaptateur de l'étape 6 (`module07_psfgen.build_case`), `NamdWriter` avec psfgen figé, puis
`SolvationStage` sur la boîte déclarée, en découpage direct puis en pavage déclaré :

1. côté, étendue, V_soluté, n exact, paires, Na+, Cl-, eaux candidates, retirées, retenues, sites
   d'ion et eaux finales égaux à la table ;
2. les sept contrôles `solvation.*` de PepForge `PASS` ;
3. relecture **par ce script** du `.psf` solvaté (lecture indépendante) : atomes = soluté +
   3 × eaux finales + ions, charge nulle à 0,001 près, Na+ et Cl- comptés ;
4. test V (Q-M8.0-15, précision 3) : `.psf` et `.pdb` du pavage identiques octet pour octet à
   ceux du découpage direct.

Sans `--psfgen` ou sans `--water-box`, tout est rapporté « sauté » avec sa raison (code 3),
jamais compté réussi. Une boîte d'empreinte différente est refusée (`WaterBoxError`).

Résultats dans `validation/results/module08_solvation.yaml`. Code de sortie : 0 si tout réussit ;
3 si sauté ; 1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en modifiant une
attente ni `src/`).
"""

from __future__ import annotations

import argparse
import hashlib
import platform
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from typing import Any

import yaml
from module07_psfgen import Ledger, build_case
from provenance import git_output, modified_paths

from pepforge.checks.base import Status
from pepforge.config import PrepConfig, SimulationGoal, SolvationSpec
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.pipeline.solvation_checks import SolvationStage
from pepforge.pipeline.stage import StageContext

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_TABLE = ROOT / "validation" / "data" / "module08_solvation_expected.yaml"
PSFGEN_TABLE = ROOT / "validation" / "data" / "module07_psfgen_expected.yaml"
RESULTS = ROOT / "validation" / "results" / "module08_solvation.yaml"
TOLERANCE = Decimal("0.001")
COUNTS = (
    "candidates",
    "removed_overlap_solute",
    "removed_overlap_water_or_image",
    "kept_waters",
    "ion_sites_admissible",
    "final_waters",
)


def _text_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def read_psf_independent(path: Path) -> dict[str, Any]:
    """Section `!NATOM` relue sans PepForge : nombre d'atomes, charge, résidus comptés."""
    lines = path.read_text(encoding="ascii").splitlines()
    start = next(i for i, line in enumerate(lines) if "!NATOM" in line)
    count = int(lines[start].split()[0])
    charge = Decimal(0)
    mass = Decimal(0)
    residues: dict[str, int] = {}
    for line in lines[start + 1 : start + 1 + count]:
        words = line.split()
        charge += Decimal(words[6])
        mass += Decimal(words[7])
        residues[words[3]] = residues.get(words[3], 0) + 1
    return {
        "atoms": count,
        "charge": charge,
        "mass": mass,
        "residues": residues,
        "header": lines[0].split(),
    }


def _spec(table: dict[str, Any], tiling: bool) -> SolvationSpec:
    return SolvationSpec(
        box_shape="cube",
        margin_angstrom=float(table["margin"]),
        salt_concentration_molar=float(table["salt_molar"]),
        neutralize=True,
        cation="sodium",
        anion="chloride",
        ion_count_method="cell_minus_solute_volume",
        water_box=str(table["box"]),
        water_box_tiling=tiling,
        ion_solute_min_angstrom=float(table["ion_solute_min"]),
        ion_ion_min_angstrom=float(table["ion_ion_min"]),
        seed=int(table["seed"]),
    )


def validate_case(
    case: dict[str, Any],
    table: dict[str, Any],
    psfgen_case: dict[str, Any],
    workdir: Path,
    toolchain: NamdToolchain,
    box: Path,
    ledger: Ledger,
) -> dict[str, Any]:
    where = f"cas {case['id']} {case['peptide']}"
    structure, params = build_case(psfgen_case)
    solute = NamdWriter(toolchain).write_topology(structure, params, workdir / "soluté")
    result: dict[str, Any] = {"id": case["id"], "peptide": case["peptide"]}
    produced: dict[str, Path] = {}
    for mode, tiling in (("direct", False), ("pavage", True)):
        config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, solvation=_spec(table, tiling))
        context = StageContext(config, workdir / mode)
        output = SolvationStage(NamdWriter(toolchain), box).run(solute, context)
        system = output.system
        ledger.check(f"{where} ({mode}) : système placé", system is not None, mode)
        if system is None:
            continue
        got = {
            "side": round(system.side, 4),
            "extent": round(system.extent, 4),
            "solute_volume": round(system.solute_volume, 2),
            "salt_pairs_exact": round(system.salt_pairs_exact, 4),
            "salt_pairs": system.salt_pairs,
            "sodium": system.counts["cations"],
            "chloride": system.counts["anions"],
            **{key: system.counts[key] for key in COUNTS},
        }
        want = {key: case[key] for key in got}
        ledger.check(
            f"{where} ({mode}) : côté, volume, ions et comptes d'eau = table",
            got == want,
            {k: [got[k], want[k]] for k in got if got[k] != want[k]} or "identiques",
        )
        failed = [r.check_id for r in output.results if r.status is not Status.PASS]
        ledger.check(f"{where} ({mode}) : sept contrôles solvation.* PASS", not failed, failed)
        psf = output.files.files.get("topology")
        if psf is None:
            ledger.check(f"{where} ({mode}) : .psf solvaté produit", False, output.files.notes)
            continue
        back = read_psf_independent(psf)
        atoms = case["atoms"] + 3 * case["final_waters"] + case["sodium"] + case["chloride"]
        ledger.check(
            f"{where} ({mode}) : relecture indépendante (atomes, charge, ions, pas de EXT)",
            back["atoms"] == atoms
            and abs(back["charge"]) <= TOLERANCE
            and back["residues"].get("SOD", 0) == case["sodium"]
            and back["residues"].get("CLA", 0) == case["chloride"]
            and back["residues"].get("TIP3", 0) == 3 * case["final_waters"]
            and "EXT" not in back["header"],
            {"atoms": [back["atoms"], atoms], "charge": str(back["charge"])},
        )
        produced[mode] = psf.parent
        # Densité finale rapportée, jamais jugée (Q-M8.0-13) : masses du .psf relu ici,
        # N_A de `solvation.yaml` (à sourcer), 1 Å³ = 10⁻²⁴ cm³.
        density = float(back["mass"]) / 6.02214076e23 / (system.side**3 * 1e-24)
        result[mode] = {**got, "final_density_g_cm3": round(density, 4)}
    if len(produced) == 2:
        same = all(
            (produced["direct"] / name).read_bytes() == (produced["pavage"] / name).read_bytes()
            for name in ("systeme.psf", "systeme.pdb", "cellule.namd")
        )
        ledger.check(f"{where} : test V, pavage = découpage direct octet pour octet", same, same)
        result["test_v"] = same
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen", type=Path, help="psfgen figé")
    parser.add_argument("--platform", help="plateforme déclarée, exigée avec --psfgen")
    parser.add_argument("--water-box", type=Path, help="boîte d'eau déclarée (hors Git)")
    args = parser.parse_args()
    if args.psfgen is not None and args.platform is None:
        parser.error("--platform est exigé avec --psfgen (plateforme déclarée, jamais devinée)")
    ledger = Ledger()
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
    psfgen_cases = {
        c["id"]: c for c in yaml.safe_load(PSFGEN_TABLE.read_text(encoding="utf-8"))["cases"]
    }
    toolchain = None
    if args.psfgen is None:
        ledger.skipped.append("psfgen non lancé : option désactivée (--psfgen non fourni)")
    else:
        toolchain = NamdToolchain(platform=args.platform, psfgen=args.psfgen)
        refused = toolchain.check("psfgen")
        if refused is not None:
            ledger.skipped.append(refused.describe())
            toolchain = None
    if args.water_box is None:
        ledger.skipped.append("boîte d'eau non désignée (--water-box non fourni, hors Git)")
    results: list[dict[str, Any]] = []
    if toolchain is not None and args.water_box is not None:
        for case in table["cases"]:
            with tempfile.TemporaryDirectory() as raw, ledger.section(f"cas {case['id']}"):
                results.append(
                    validate_case(
                        case,
                        table,
                        psfgen_cases[case["id"]],
                        Path(raw),
                        toolchain,
                        args.water_box,
                        ledger,
                    )
                )
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _text_sha256(EXPECTED_TABLE),
            "platform": args.platform if toolchain is not None else None,
            "water_box_sha256": (
                hashlib.sha256(args.water_box.read_bytes()).hexdigest()
                if args.water_box is not None and args.water_box.is_file()
                else None
            ),
        },
        "passed": sum(1 for c in ledger.checks if c["ok"]),
        "failed": [c for c in ledger.checks if not c["ok"]],
        "skipped": ledger.skipped,
        "cases": results,
    }
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    print(f"passed: {report['passed']}")
    print(f"failed: {len(report['failed'])}")
    for failure in report["failed"]:
        print(f"  - {failure['check']} : {failure['detail']}")
    print(f"skipped: {ledger.skipped}")
    if report["failed"]:
        return 1
    return 3 if ledger.skipped else 0


if __name__ == "__main__":
    sys.exit(main())
