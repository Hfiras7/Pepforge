"""Validation de M7.2a (énergie en point unique de NAMD) contre sa table attendue.

Table attendue écrite avant le code dans la présentation de M7.2a.0 et acceptée par Firas le
15 décembre 2026 (point 4 de l'accord), transcrite sans recalcul dans
`validation/data/module07_namd_expected.yaml` : pour les 12 peptides de M7.0 et M7.1, les six
comptes du bloc STRUCTURE SUMMARY (depuis la table de M7.1, dérivée du seul `.rtf`) et la
charge relue sur le `.psf` de M7.0.

Pour chaque cas, le résultat est **obtenu réellement** : module 2, constructeur du module 5,
adaptateur de l'étape 6 (`module07_psfgen.build_case`), puis `NamdWriter` :

1. option désactivée (défaut) : configuration `point_unique.namd` écrite, réglages égaux à
   ceux de `engines/data/namd_single_point.yaml` dans l'ordre, jamais `1-4scaling`, copie du
   `.prm` au SHA-256 figé ;
2. **seulement avec `--psfgen` et `--namd3`** (arbitrage de Firas, Q-M7.0-7) : psfgen puis
   NAMD figés lancés par `NamdToolchain` ; le journal de NAMD est relu **par ce script**
   (lecture indépendante de `engines.namd_single_point`, bloc STRUCTURE SUMMARY seul) contre
   la table : six comptes égaux, `TOTAL CHARGE` à 0,001 près de la charge de la table, colonnes
   `ENERGY:` finies ; puis le verdict de `energy.single_point` de PepForge doit être `PASS`.

Sans l'option, la partie 2 est rapportée « sautée » avec sa raison, jamais comptée réussie.

Résultats dans `validation/results/module07_namd.yaml`. Code de sortie : 0 si tout réussit,
NAMD compris ; 3 si tout réussit mais le passage NAMD est sauté ; 1 si un contrôle échoue
(l'écart est à présenter, jamais à corriger en modifiant une attente ni `src/`).
"""

from __future__ import annotations

import argparse
import hashlib
import math
import platform
import re
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from typing import Any

import yaml
from module07_psfgen import Ledger, build_case
from provenance import git_output, modified_paths

from pepforge.checks.base import Status
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_single_point import CONFIG_NAME, PRM_NAME, load_single_point_table
from pepforge.engines.namd_tools import NamdToolchain, RunStatus
from pepforge.engines.psf import read_psf
from pepforge.exceptions import ExternalRunFailedError
from pepforge.forcefields.charmm_rtf import expected_topology, read_rtf
from pepforge.pipeline.single_point_checks import judge_single_point

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_TABLE = ROOT / "validation" / "data" / "module07_namd_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "module07_namd.yaml"
TOPPAR = ROOT / "src" / "pepforge" / "forcefields" / "data" / "charmm36m"
RTF = TOPPAR / "top_all36_prot.rtf"
PRM = TOPPAR / "par_all36m_prot.prm"
SKIPPED_REASON = "NAMD non lancé : option désactivée (--psfgen et --namd3 non fournis)"
TOLERANCE = Decimal("0.001")


def _text_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def read_log_independent(text: str) -> dict[str, Any]:
    """Comptes du bloc STRUCTURE SUMMARY seul, TOTAL CHARGE et ligne ENERGY: du pas 0."""
    block = text[text.index("Info: STRUCTURE SUMMARY:") :]
    block = block[: block.index("Info: *****************************")]
    counts = {
        m.group(2): int(m.group(1))
        for m in re.finditer(r"^Info: (\d+) ([A-Z ]+[A-Z])$", block, re.MULTILINE)
    }
    charge = re.search(r"^Info: TOTAL CHARGE = (\S+) e$", block, re.MULTILINE)
    lines = text.splitlines()
    title = next(line for line in lines if line.startswith("ETITLE:")).split()[1:]
    energy = [line for line in lines if line.startswith("ENERGY:")]
    return {
        "counts": counts,
        "total_charge": charge.group(1) if charge else None,
        "etitle": title,
        "energy": [line.split()[1:] for line in energy],
    }


def validate_case(
    case: dict[str, Any],
    counts: list[str],
    workdir: Path,
    toolchain: NamdToolchain | None,
    ledger: Ledger,
) -> dict[str, Any]:
    where = f"cas {case['id']} {case['sequence']} ({case['conformation']})"
    structure, params = build_case(
        {**case, "ph": _ph(case), "imposed": _imposed(case), "puckers": _puckers(case)}
    )
    off = workdir / f"cas{case['id']:02d}_option_desactivee"
    NamdWriter().write_topology(structure, params, off)
    written = [
        line.split()
        for line in (off / CONFIG_NAME).read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    settings = [[s.keyword, s.value] for s in load_single_point_table().settings]
    keywords = [w[0] for w in written]
    ledger.check(
        f"{where} : réglages écrits dans l'ordre de la table, jamais 1-4scaling",
        [w for w in written if w[0] in {s[0] for s in settings}] == settings
        and "1-4scaling" not in [k.lower() for k in keywords]
        and ["run", "0"] in written,
        keywords,
    )
    ledger.check(
        f"{where} : copie du .prm au SHA-256 du .prm versionné",
        (off / PRM_NAME).read_bytes() == PRM.read_bytes(),
        hashlib.sha256((off / PRM_NAME).read_bytes()).hexdigest(),
    )
    result: dict[str, Any] = {"id": case["id"], "sequence": case["sequence"]}
    if toolchain is None:
        result["namd"] = "sauté : " + " ; ".join(ledger.skipped)
        return result
    on = workdir / f"cas{case['id']:02d}_namd"
    writer = NamdWriter(toolchain)
    try:
        writer.write_topology(structure, params, on)
    except ExternalRunFailedError as error:
        ledger.check(f"{where} : psfgen et relecture conformes", False, str(error))
        result["namd"] = f"psfgen FAIL {error.category}"
        return result
    run = writer.single_point(on)
    ledger.check(
        f"{where} : NAMD PASS", run.verdict.status is RunStatus.PASS, run.verdict.describe()
    )
    if run.verdict.log is None or run.verdict.status is not RunStatus.PASS:
        result["namd"] = run.verdict.describe()
        return result
    log = read_log_independent(run.verdict.log.read_text(encoding="utf-8"))
    got = {k: log["counts"].get(k) for k in counts}
    want = {k: case[k] for k in counts}
    ledger.check(f"{where} : six comptes du bloc STRUCTURE SUMMARY = table", got == want, got)
    charge = log["total_charge"]
    ledger.check(
        f"{where} : TOTAL CHARGE à {TOLERANCE} près de la charge de la table",
        charge is not None
        and abs(Decimal(charge) - Decimal(case["charge_relue_psf"])) <= TOLERANCE,
        charge,
    )
    finite = (
        len(log["energy"]) == 1
        and log["energy"][0][0] == "0"
        and len(log["energy"][0]) == len(log["etitle"])
        and all(math.isfinite(float(v)) for v in log["energy"][0])
    )
    ledger.check(f"{where} : une ligne ENERGY: au pas 0, colonnes finies", finite, log["energy"])
    expected = expected_topology(params, read_rtf(RTF))
    verdict = judge_single_point(run, expected, read_psf(on / "peptide.psf").net_charge)
    ledger.check(
        f"{where} : energy.single_point de PepForge PASS",
        verdict.status is Status.PASS,
        verdict.message,
    )
    result["namd"] = run.verdict.describe().replace(str(on), "<travail>")
    result["ENERGY"] = dict(zip(log["etitle"], log["energy"][0], strict=True))
    result["TOTAL_CHARGE"] = charge
    result["sorties"] = dict(run.outputs or {})
    return result


def _psfgen_case(case_id: int) -> dict[str, Any]:
    table = yaml.safe_load(
        (ROOT / "validation" / "data" / "module07_psfgen_expected.yaml").read_text(encoding="utf-8")
    )
    return next(c for c in table["cases"] if c["id"] == case_id)


def _ph(case: dict[str, Any]) -> float:
    return float(_psfgen_case(case["id"])["ph"])


def _imposed(case: dict[str, Any]) -> dict[str, str]:
    return dict(_psfgen_case(case["id"])["imposed"])


def _puckers(case: dict[str, Any]) -> dict[str, str]:
    return dict(_psfgen_case(case["id"])["puckers"])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen", type=Path, help="psfgen figé ; exigé avec --namd3")
    parser.add_argument("--namd3", type=Path, help="NAMD figé ; sans lui, passage sauté")
    parser.add_argument("--platform", help="plateforme déclarée, exigée avec les outils")
    args = parser.parse_args()
    if (args.psfgen is None) != (args.namd3 is None):
        parser.error("--psfgen et --namd3 vont ensemble (NAMD lit le .psf de psfgen)")
    if args.namd3 is not None and args.platform is None:
        parser.error("--platform est exigé avec les outils (plateforme déclarée, jamais devinée)")
    ledger = Ledger()
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
    toolchain = None
    if args.namd3 is not None:
        toolchain = NamdToolchain(platform=args.platform, psfgen=args.psfgen, namd3=args.namd3)
        for tool in ("psfgen", "namd3"):
            refused = toolchain.check(tool)
            if refused is not None:
                # outil absent ou SHA-256 différent : SKIPPED nommé, jamais compté réussi
                ledger.skipped.append(refused.describe())
                toolchain = None
                break
    else:
        ledger.skipped.append(SKIPPED_REASON)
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
            "namd_option": "activée" if toolchain is not None else "désactivée",
            "platform": args.platform if toolchain is not None else None,
        },
        "cases": [],
    }
    with ledger.section("source de la table"):
        m71 = ROOT / table["source"]["table_M7_1"]
        ledger.check(
            "table de M7.1 versionnée = celle dont la table attendue est tirée (SHA-256)",
            hashlib.sha256(m71.read_bytes()).hexdigest() == table["source"]["table_M7_1_sha256"],
            table["source"]["table_M7_1_sha256"],
        )
    with tempfile.TemporaryDirectory(prefix="m72a-") as tmp:
        for case in table["cases"]:
            with ledger.section(f"cas {case['id']}"):
                report["cases"].append(
                    validate_case(case, table["counts"], Path(tmp), toolchain, ledger)
                )
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "skipped": ledger.skipped,
        "cases": len(report["cases"]),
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
