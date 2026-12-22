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
   Firas (Q-M9-26) : un cas qui échoue est **présenté sans changer la règle**.

Sans `--psfgen`, `--water-box` ou `--namd3`, la partie concernée est « sautée » avec sa raison
(code 3), jamais comptée réussie. Cas lancés en parallèle (`--jobs`, NAMD à +p1 chacun).

Résultats dans `validation/results/module09_protocol.yaml`. Code de sortie : 0 si tout réussit ;
3 si sauté ; 1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en modifiant une
attente, la règle ni `src/`).
"""

from __future__ import annotations

import argparse
import platform
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Any

import yaml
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
        level1 = replace(config, validation_level=ValidationLevel.NUMERIC_COHERENCE)
        context1 = StageContext(level1, workdir / "niveau1")
        output = ProtocolStage(toolchain).run(solvated, context1)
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
