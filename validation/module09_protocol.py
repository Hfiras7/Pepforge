"""Validation de M9.1 et M9.2 (protocole NAMD du peptide libre) contre la table attendue M9.1.

Table : `validation/data/module09_protocol_expected_m91.yaml` (décision de Firas du 22 décembre
2026) : la table de M9.0 (acceptée le 21 décembre 2026) dont seules les colonnes ENERGY du point
unique sont relevées avec le protocole actuel (`FFTWEstimate yes`, graine écrite), identiques sur
quatre validations complètes. La table de M9.0, relevée sans `FFTWEstimate`, reste versionnée
comme archive (`module09_protocol_expected.yaml`) et n'est plus comparée ; ses 11 valeurs
différentes sont écrites dans l'en-tête de la table M9.1. Comparaison octet pour octet, sans
tolérance. ProtocolSpec de TEST
(`tests/protocol_test_spec.py`, consigne de Firas : « les tests utilisent un ProtocolSpec de test
déclaré comme tel ») ; aucune valeur d'étude.

Pour chacun des 12 peptides, le système est **obtenu réellement** comme à l'étape 8 (module 2,
constructeur, adaptateur, psfgen figé, `SolvationStage` en pavage déclaré sur la boîte déclarée),
puis :

1. côté et comptes du `.psf` solvaté égaux à la table ;
2. `ProtocolStage` au niveau 0 : les quatre contrôles `protocol.*` `PASS` ; pavage inscrit au
   manifeste ;
3. avec `--namd3`, au niveau 1 : point unique PME (+p1) jugé `PASS` et colonnes BOND, ANGLE, DIHED,
   IMPRP, ELECT, VDW, POTENTIAL égales octet pour octet à la table, pour l'ordre 4 puis l'ordre 6
   (deux protocoles écrits, Q-M9-25 : ordre à déterminer) ;
4. avec `--namd3`, minimisation de 10 000 pas (ordre 4, graine de test) jugée par la règle de
   Firas (Q-M9-26) : un cas qui échoue est **présenté sans changer la règle** ;
5. avec `--namd3`, `ProtocolStage` au niveau 2 (M9.3.1, Q-M9.3-9 (a)) : `geometry.after_minimization`
   jugé sur le `.coor` de cette minimisation ; côté entrée (fichiers, résidus, groupes terminaux,
   volumes et dièdres d'entrée, classes, verdict) égal à la table M9.3.0
   (`validation/data/module09_geometry_expected.yaml`, acceptée par Firas le 22 décembre 2026) ;
   côté sortie (volumes, dièdres, déplacement maximal, RMSD) égal, aux décimales affichées, à
   l'oracle versionné (`validation/geometry_oracle.py`, sans import de PepForge) **relancé sur le
   `.coor` du même passage** (Q-M9.3.0-1 (a)) : la minimisation n'est pas reproductible d'un
   lancement à l'autre (limitation 10 du document M9.1), aucune valeur de sortie n'est figée.

Sans `--psfgen`, `--water-box` ou `--namd3`, la partie concernée est « sautée » avec sa raison
(code 3), jamais comptée réussie. Cas lancés en parallèle (`--jobs`, NAMD à +p1 chacun).

Résultats dans `validation/results/module09_protocol.yaml`. Code de sortie : 0 si tout réussit ;
3 si sauté ; 1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en modifiant une
attente, la règle ni `src/`).
"""

from __future__ import annotations

import argparse
import platform
import re
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Any

import yaml
from geometry_oracle import judge as oracle_judge
from geometry_oracle import load_ccd
from module07_psfgen import Ledger, build_case
from module08_solvation import EXPECTED_TABLE as M8_TABLE
from module08_solvation import PSFGEN_TABLE, _spec, _text_sha256
from provenance import git_output, modified_paths

from pepforge.checks.base import Status
from pepforge.config import PrepConfig, SimulationGoal, SourcedValue, ValidationLevel
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_log import read_run_log
from pepforge.engines.namd_protocol import SINGLE_POINT, read_manifest, write_protocol
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.engines.psf import read_psf
from pepforge.pipeline.geometry_checks import GEOMETRY_CONTROL
from pepforge.pipeline.protocol_checks import (
    MINIMIZATION_CONTROL,
    PROTOCOL_CONTROLS,
    SINGLE_POINT_CONTROL,
    ProtocolStage,
    judge_solvated_single_point,
    launch_phase,
)
from pepforge.pipeline.solvation_checks import SolvationStage
from pepforge.pipeline.stage import StageContext
from pepforge.report import Journal

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
from protocol_test_spec import TEST, make_test_spec  # noqa: E402

EXPECTED = ROOT / "validation" / "data" / "module09_protocol_expected_m91.yaml"
# Table de M9.0 (relevée sans FFTWEstimate), gardée comme archive et jamais comparée : la
# validation compare à la table M9.1 depuis la décision de Firas du 22 décembre 2026.
ARCHIVE_M90 = ROOT / "validation" / "data" / "module09_protocol_expected.yaml"
RESULTS = ROOT / "validation" / "results" / "module09_protocol.yaml"
GEOMETRY_EXPECTED = ROOT / "validation" / "data" / "module09_geometry_expected.yaml"
CCD_DIR = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd"
CASE_KEYS = ("case", "peptide", "conformation", "ph")
"""Clés de la table de géométrie qui décrivent le cas, sans mesure."""

CENTRE = re.compile(r"^(?P<label>\S+) (?P<s0>[+0-])→(?P<s1>[+0-]) \((?P<v0>\S+) → (?P<v1>\S+)\)$")
BOND = re.compile(
    r"^(?P<label>.+?) \((?P<atoms>[^)]+)\) (?P<c0>\w+)→(?P<c1>\w+) "
    r"\((?P<w0>\S+)° → (?P<w1>\S+)°\)$"
)
COLUMNS = ("BOND", "ANGLE", "DIHED", "IMPRP", "ELECT", "VDW", "POTENTIAL")
PSF_TERMS = {
    "bonds": "NBOND",
    "angles": "NTHETA",
    "dihedrals": "NPHI",
    "impropers": "NIMPHI",
    "cmap": "NCRTERM",
}


def _energy(text: str) -> dict[str, str]:
    log = read_run_log(text)
    row = next(r for r in log.energies if r.step == 0)
    return {column: row.values[column] for column in COLUMNS}


def _sign(value: float) -> str:
    return "+" if value > 0 else ("-" if value < 0 else "0")


def _input_side(oracle: dict[str, Any]) -> dict[str, Any]:
    """Côté entrée des mesures de l'oracle, sous la forme de la table versionnée (même
    transformation que le script qui l'a tirée de la table M9.3.0, hors dépôt)."""
    removed = ("coor_boutisme", "deplacement_max", "rmsd_lourds_angstrom")
    row = {k: v for k, v in oracle.items() if k not in removed}
    row["fichiers"] = {k: v for k, v in oracle["fichiers"].items() if k != "minimisation.coor"}
    row["centres"] = [
        {
            **{
                k: v
                for k, v in c.items()
                if k not in ("volume_sortie", "signe_ccd_entree_sortie", "inchange")
            },
            "signe_ccd_entree": c["signe_ccd_entree_sortie"][:2],
        }
        for c in oracle["centres"]
    ]
    row["liaisons"] = [
        {k: v for k, v in b.items() if k not in ("diedre_sortie", "classe_sortie", "inchangee")}
        for b in oracle["liaisons"]
    ]
    return row


def _output_side_pepforge(details: dict[str, str]) -> dict[str, Any]:
    """Valeurs affichées par `geometry.after_minimization`, relues dans ses détails."""
    centres = []
    if not details.get("centres", "").startswith("aucun"):
        for item in details["centres"].split(" ; "):
            m = CENTRE.match(item)
            centres.append(m.groupdict() if m else {"illisible": item})
    bonds = []
    for item in details.get("liaisons_amide", "").split(" ; "):
        m = BOND.match(item)
        if m is None:
            bonds.append({"illisible": item})
            continue
        row = m.groupdict()
        row.pop("label")
        bonds.append(row)
    return {
        "centres": sorted(centres, key=str),
        "liaisons": sorted(bonds, key=str),
        "déplacement_max": details.get("déplacement_max"),
        "rmsd_lourds": details.get("rmsd_lourds"),
    }


def _output_side_oracle(oracle: dict[str, Any]) -> dict[str, Any]:
    """Les mêmes valeurs calculées par l'oracle, mises au format affiché par PepForge."""
    centres = [
        {
            "label": c["centre"],
            "s0": _sign(c["volume_entree"]),
            "s1": _sign(c["volume_sortie"]),
            "v0": f"{c['volume_entree']:.3f}",
            "v1": f"{c['volume_sortie']:.3f}",
        }
        for c in oracle["centres"]
    ]
    bonds = [
        {
            "atoms": "–".join(b["atomes"]),
            "c0": b["classe_entree"],
            "c1": b["classe_sortie"],
            "w0": f"{b['diedre_entree']:.2f}",
            "w1": f"{b['diedre_sortie']:.2f}",
        }
        for b in oracle["liaisons"]
    ]
    dmax = oracle["deplacement_max"]
    return {
        "centres": sorted(centres, key=str),
        "liaisons": sorted(bonds, key=str),
        "déplacement_max": f"{dmax['angstrom']:.4f} Å ({dmax['atome']}), rapporté sans verdict",
        "rmsd_lourds": (
            f"{oracle['rmsd_lourds_angstrom']:.4f} Å sur {oracle['atomes_lourds_peptide']} "
            "atomes lourds du peptide, sans superposition, rapporté sans verdict"
        ),
    }


def _geometry(ledger: Ledger, where: str, case: int, protocol: Path, result: Any) -> dict[str, Any]:
    """Étape 5 de la validation : table M9.3.0 côté entrée, oracle du passage côté sortie."""
    ledger.check(
        f"{where} : {GEOMETRY_CONTROL} PASS (table M9.3.0)",
        result.status is Status.PASS,
        result.message,
    )
    table = yaml.safe_load(GEOMETRY_EXPECTED.read_text(encoding="utf-8"))
    expected = next(c for c in table["cases"] if c["case"] == case)
    try:
        oracle = oracle_judge(protocol, load_ccd(CCD_DIR))
    except SystemExit as error:
        ledger.check(f"{where} : oracle relancé sur le .coor du passage", False, str(error))
        return {}
    got = _input_side(oracle)
    want = {k: v for k, v in expected.items() if k not in CASE_KEYS}
    ledger.check(
        f"{where} : géométrie côté entrée = table M9.3.0",
        got == want,
        {
            k: [got.get(k), want.get(k)]
            for k in sorted(set(got) | set(want))
            if got.get(k) != want.get(k)
        }
        or "identique",
    )
    mine, theirs = _output_side_pepforge(result.details), _output_side_oracle(oracle)
    ledger.check(
        f"{where} : géométrie de PepForge = oracle relancé sur le .coor du passage",
        mine == theirs,
        {k: [mine[k], theirs[k]] for k in mine if mine[k] != theirs[k]} or "identique",
    )
    return {
        "status": str(result.status),
        "verdict_oracle": oracle["verdict_attendu"],
        "minimisation_coor_sha256": oracle["fichiers"]["minimisation.coor"],
        **{k: v for k, v in result.details.items() if k not in ("face_attendue", "règle")},
    }


def validate_case(
    case: dict[str, Any], args: argparse.Namespace, workdir: Path
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    ledger = Ledger()
    where = f"cas {case['case']}"
    m8_table = yaml.safe_load(M8_TABLE.read_text(encoding="utf-8"))
    psfgen_case = next(
        c
        for c in yaml.safe_load(PSFGEN_TABLE.read_text(encoding="utf-8"))["cases"]
        if c["id"] == case["case"]
    )
    toolchain = NamdToolchain(platform=args.platform, psfgen=args.psfgen, namd3=args.namd3)
    report: dict[str, Any] = {"case": case["case"]}
    with ledger.section(where):
        structure, params = build_case(psfgen_case)
        solute = NamdWriter(toolchain).write_topology(structure, params, workdir / "soluté")
        config = PrepConfig(
            goal=SimulationGoal.FREE_PEPTIDE,
            solvation=_spec(m8_table, True),
            protocol=make_test_spec(),
            validation_level=ValidationLevel.FILE_CONFORMITY,
        )
        context = StageContext(config, workdir / "pavage")
        solvated = SolvationStage(NamdWriter(toolchain), args.water_box).run(solute, context)
        system = solvated.system
        ledger.check(f"{where} : système solvaté", system is not None, "placé")
        if system is None:
            return ledger.checks, report
        psf = read_psf(solvated.files.files["topology"])
        counts = {
            "atoms": len(psf.atoms),
            **{k: len(psf.terms.get(v, ())) for k, v in PSF_TERMS.items()},
        }
        ledger.check(
            f"{where} : côté et comptes du .psf = table M9.1",
            round(system.side, 4) == case["side_A"] and counts == case["psf"],
            {"side": round(system.side, 4), "psf": counts},
        )
        protocol = ProtocolStage(None).run(solvated, context)
        failed = [r.check_id for r in protocol.results if r.status is not Status.PASS]
        ledger.check(
            f"{where} : quatre contrôles protocol.* PASS",
            [r.check_id for r in protocol.results] == list(PROTOCOL_CONTROLS) and not failed,
            failed or "PASS",
        )
        manifest = read_manifest(context.workdir / "protocole")
        ledger.check(
            f"{where} : pavage inscrit au manifeste",
            manifest.data.get("tiling") is not None,
            manifest.data.get("tiling"),
        )
        if args.namd3 is None:
            return ledger.checks, report
        for order in (4, 6):
            spec = make_test_spec(pme_interp_order=SourcedValue(order, TEST))
            outdir = workdir / f"pu_ordre{order}"
            write_protocol(solvated.files, spec, outdir, Journal(), tiling=None)
            verdict, run = launch_phase(toolchain, outdir, SINGLE_POINT, psf, args.platform)
            seed = dict(read_manifest(outdir).phase(SINGLE_POINT)["keywords"]).get("seed")
            judged = (
                judge_solvated_single_point(run, psf, str(order), seed) if run is not None else None
            )
            ledger.check(
                f"{where} : {SINGLE_POINT_CONTROL} ordre {order} PASS",
                judged is not None and judged.status is Status.PASS,
                judged.message if judged is not None else verdict.describe(),
            )
            if run is None:
                continue
            got = _energy(run.log_text)
            want = {c: case[f"pme_order_{order}"][c] for c in COLUMNS}
            ledger.check(
                f"{where} : ENERGY ordre {order} = table M9.1 octet pour octet",
                got == want,
                {c: [got[c], want[c]] for c in COLUMNS if got[c] != want[c]} or "identiques",
            )
            report[f"pme_order_{order}"] = got
        # Niveau 2 depuis M9.3.1 (Q-M9.3-9 (a)) : point unique et minimisation comme au niveau 1,
        # puis géométrie après la minimisation, jugée par l'étape elle-même.
        level2 = replace(config, validation_level=ValidationLevel.STRUCTURAL_COHERENCE)
        context2 = StageContext(level2, workdir / "niveau2")
        output = ProtocolStage(toolchain).run(solvated, context2)
        results = {r.check_id: r for r in output.results}
        minimization = results[MINIMIZATION_CONTROL]
        ledger.check(
            f"{where} : {MINIMIZATION_CONTROL} règle de Firas (Q-M9-26)",
            minimization.status is Status.PASS,
            minimization.message,
        )
        report["minimization"] = {
            "status": str(minimization.status),
            **{k: v for k, v in minimization.details.items() if k != "face_attendue"},
        }
        ledger.check(
            f"{where} : {SINGLE_POINT_CONTROL} dans l'étape (ordre 4) PASS",
            results[SINGLE_POINT_CONTROL].status is Status.PASS,
            results[SINGLE_POINT_CONTROL].message,
        )
        report["geometry"] = _geometry(
            ledger, where, case["case"], context2.workdir / "protocole", results[GEOMETRY_CONTROL]
        )
    return ledger.checks, report


def _run(case: dict[str, Any], args: argparse.Namespace) -> tuple[list[dict[str, Any]], Any]:
    with tempfile.TemporaryDirectory() as raw:
        return validate_case(case, args, Path(raw))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen", type=Path, help="psfgen figé")
    parser.add_argument("--namd3", type=Path, help="NAMD figé (point unique et minimisation)")
    parser.add_argument("--platform", help="plateforme déclarée, exigée avec un outil")
    parser.add_argument("--water-box", type=Path, help="boîte d'eau déclarée (hors Git)")
    parser.add_argument("--jobs", type=int, default=1, help="cas lancés en parallèle")
    parser.add_argument("--cases", help="sous-ensemble, ex. 1,10 (défaut : les 12)")
    args = parser.parse_args()
    if (args.psfgen or args.namd3) and args.platform is None:
        parser.error("--platform est exigé avec un outil (plateforme déclarée, jamais devinée)")
    ledger = Ledger()
    table = yaml.safe_load(EXPECTED.read_text(encoding="utf-8"))
    cases = table["cases"]
    if args.cases:
        wanted = {int(x) for x in args.cases.split(",")}
        cases = [c for c in cases if c["case"] in wanted]
        ledger.skipped.append(f"sous-ensemble demandé : cas {sorted(wanted)}")
    ready = True
    if args.psfgen is None:
        ledger.skipped.append("psfgen non lancé : option désactivée (--psfgen non fourni)")
        ready = False
    else:
        refused = NamdToolchain(platform=args.platform, psfgen=args.psfgen).check("psfgen")
        if refused is not None:
            ledger.skipped.append(refused.describe())
            ready = False
    if args.water_box is None:
        ledger.skipped.append("boîte d'eau non désignée (--water-box non fourni, hors Git)")
        ready = False
    if args.namd3 is None:
        ledger.skipped.append("NAMD non lancé : point unique et minimisation sautés (--namd3)")
    else:
        refused = NamdToolchain(platform=args.platform, namd3=args.namd3).check("namd3")
        if refused is not None:
            ledger.skipped.append(refused.describe())
            args.namd3 = None
    reports: list[Any] = []
    if ready:
        with ProcessPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            for checks, report in pool.map(_run, cases, [args] * len(cases)):
                ledger.checks.extend(checks)
                reports.append(report)
    report_all: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
            "expected_table": EXPECTED.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _text_sha256(EXPECTED),
            "geometry_table": GEOMETRY_EXPECTED.relative_to(ROOT).as_posix(),
            "geometry_table_sha256": _text_sha256(GEOMETRY_EXPECTED),
            "geometry_oracle_sha256": _text_sha256(ROOT / "validation" / "geometry_oracle.py"),
            "platform": args.platform,
            "protocol_spec": "ProtocolSpec de TEST (tests/protocol_test_spec.py)",
        },
        "passed": sum(1 for c in ledger.checks if c["ok"]),
        "failed": [c for c in ledger.checks if not c["ok"]],
        "skipped": ledger.skipped,
        "cases": reports,
    }
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(
        yaml.safe_dump(report_all, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    print(f"passed: {report_all['passed']}")
    print(f"failed: {len(report_all['failed'])}")
    for failure in report_all["failed"]:
        print(f"  - {failure['check']} : {failure['detail']}")
    print(f"skipped: {ledger.skipped}")
    if report_all["failed"]:
        return 1
    return 3 if ledger.skipped else 0


if __name__ == "__main__":
    sys.exit(main())
