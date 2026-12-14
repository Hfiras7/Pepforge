"""Validation de M7.2b (contrôles `inventory.*` et `script.*`) contre sa table attendue.

Table attendue écrite avant le code, acceptée par Firas le 10 décembre 2026 (M7.2b.0) et
transcrite dans `validation/data/module07_inventory_expected.yaml` par un script hors dépôt qui
n'importe rien de PepForge (`/mnt/project-files/etape-07/m7.2/m7.2b.1/transcrire_table.py`).

Sans outil externe (Q-M7.2b.0-8) : les `.psf` jugés sont les relevés **réels** de M7.0,
versionnés dans `tests/data/engines/m7_0/peptides/` (SHA-256 contrôlés ici). Pour chaque cas,
module 2, adaptateur de l'étape 6 et topologie attendue du `.rtf` donnent la face attendue de
PepForge ; `pipeline.topology_checks.judge_topology` rend les douze verdicts, comparés à la
table, jamais à une valeur tirée du code :

1. les douze contrôles passent ;
2. faces produites relues (inventaire, atomes et atomes lourds, charge par résidu) = table ;
3. face attendue de la charge par résidu (module 2, positions des extrémités lues sur les
   lignes `REMARKS patch`) = table ;
4. relevés sans verdict (couverture exact / joker seulement / absent par section, types de
   termes à joker seulement, types à 1-4 explicites, NBFIX applicables) = table ;
5. exemple FAIL de M7.2b.0 (`cas02.psf` contre le cas 12) : les cinq contrôles attendus ;
6. sans `.psf` (option désactivée) : douze `FAIL` au texte de Firas (Q-M7.2b.0-2).

Résultats dans `validation/results/module07_inventory.yaml`. Code de sortie : 0 si tous les
contrôles réussissent, 1 sinon (l'écart est à présenter, jamais à corriger en modifiant une
attente ni `src/`).
"""

from __future__ import annotations

import ast
import hashlib
import platform
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from decimal import Decimal
from pathlib import Path
from typing import Any

import yaml
from provenance import git_output, modified_paths

from pepforge.checks.base import Status
from pepforge.config import PrepConfig, SimulationGoal
from pepforge.engines.psf import read_psf
from pepforge.engines.psf_inventory import readback
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.charmm36m import element_from_mass, load_charmm36m, residue_codes
from pepforge.forcefields.charmm_prm import Match, read_prm
from pepforge.forcefields.charmm_rtf import expected_topology, read_rtf
from pepforge.io import parse_sequence
from pepforge.pipeline.script_expectations import NOT_EXECUTED_OPTION_DISABLED
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import ProtonationStage
from pepforge.pipeline.topology_checks import TOPOLOGY_CONTROLS, judge_topology, not_executed

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_TABLE = ROOT / "validation" / "data" / "module07_inventory_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "module07_inventory.yaml"
DATA = ROOT / "src" / "pepforge" / "forcefields" / "data" / "charmm36m"
RTF = DATA / "top_all36_prot.rtf"
PRM = DATA / "par_all36m_prot.prm"
PEPTIDES = ROOT / "tests" / "data" / "engines" / "m7_0" / "peptides"
SUMS = PEPTIDES.parent / "SHA256SUMS"
SECTIONS = ("liaisons", "angles", "dièdres", "impropres", "CMAP")


class Ledger:
    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []

    def check(self, name: str, ok: bool, detail: Any) -> None:
        self.checks.append({"check": name, "ok": bool(ok), "detail": detail})

    @contextmanager
    def section(self, name: str) -> Iterator[None]:
        """Une exception inattendue est un échec nommé, jamais une trace sans résultats."""
        try:
            yield
        except Exception as exc:  # tout écart doit être rapporté, jamais une trace
            self.check(
                f"{name} : exécution sans exception inattendue",
                False,
                f"{type(exc).__name__} : {exc}",
            )


def _text_sha256(path: Path) -> str:
    """Empreinte d'un fichier texte, fins de ligne normalisées en LF (ARCHITECTURE 19.5)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _faces(case: dict[str, Any]) -> tuple[Any, Any, PrepConfig]:
    config = PrepConfig(
        ph=case["ph"], protonation=dict(case["imposed"]), goal=SimulationGoal.FREE_PEPTIDE
    )
    peptide = parse_sequence(case["sequence"], notation="one_letter")
    protonated = ProtonationStage().run(peptide, StageContext(config=config, workdir=Path(".")))
    params = Charmm36mAdapter().parametrize(protonated)
    return protonated, expected_topology(params, read_rtf(RTF)), config


def validate_case(case: dict[str, Any], prm: Any, ledger: Ledger) -> dict[str, Any]:
    where = f"cas {case['id']} {case['sequence']}"
    protonated, expected, config = _faces(case)
    psf = read_psf(PEPTIDES / case["psf"])
    judgement = judge_topology(protonated, expected, psf, config, prm)
    results = {r.check_id: r for r in judgement.results}
    failed = sorted(c for c, r in results.items() if r.status is not Status.PASS)
    ledger.check(
        f"{where} : douze contrôles, tous PASS",
        tuple(results) == TOPOLOGY_CONTROLS and not failed,
        failed or "12 PASS",
    )
    back = readback(psf, prm, element_from_mass)
    codes = residue_codes(load_charmm36m())
    inv, scr, par = case["inventory"], case["script"], case["parameters"]
    produced_inventory = {
        "residue_sequence": [codes[name] for _, name in back.residues],
        "n_terminus": ast.literal_eval(results["inventory.n_terminus"].details["produit"]),
        "c_terminus": ast.literal_eval(results["inventory.c_terminus"].details["produit"]),
        "atom_counts": [back.atom_counts[p] for p in sorted(back.atom_counts)],
        "backbone_bonds": back.backbone_bonds,
        "disulfides": [list(d) for d in back.disulfides],
        "net_charge": back.net_charge,
        "cmap_terms": back.cmap_terms,
    }
    for key, want in inv.items():
        got = produced_inventory[key]
        ok = Decimal(str(got)) == Decimal(str(want)) if key == "net_charge" else got == want
        ledger.check(f"{where} : inventaire relu {key} = table", ok, None if ok else str(got))
    charges = [f"{back.residue_charges[p]:+.2f}" for p in sorted(back.residue_charges)]
    ledger.check(
        f"{where} : atomes et atomes lourds relus = table",
        (back.atom_count, back.heavy_atom_count) == (scr["atom_count"], scr["heavy_atom_count"]),
        [back.atom_count, back.heavy_atom_count],
    )
    ledger.check(
        f"{where} : charge par résidu relue = table", charges == scr["residue_charges"], charges
    )
    attendu = results["script.net_charge"].details["attendu_par_résidu"]
    per_residue = [f"{int(x):+d}" for x in attendu.split("par résidu ", 1)[1].split(", ")]
    table_per_residue = [f"{int(Decimal(q)):+d}" for q in scr["residue_charges"]]
    ledger.check(
        f"{where} : charge par résidu attendue (module 2, extrémités lues) = table",
        per_residue == table_per_residue,
        attendu,
    )
    coverage = {
        label: [counts[Match.EXACT], counts[Match.WILDCARD_ONLY], counts[Match.ABSENT]]
        for label, counts in back.coverage.counts.items()
    }
    ledger.check(
        f"{where} : couverture exact / joker seulement / absent = table",
        coverage == par["coverage"],
        coverage,
    )
    produced_wildcards = sorted(_oriented(t) for t in back.coverage.wildcard_only)
    table_wildcards = sorted(_oriented(t) for t in par["wildcard_only"])
    ledger.check(
        f"{where} : types de termes à joker seulement = table (sens normalisé)",
        produced_wildcards == table_wildcards,
        None if produced_wildcards == table_wildcards else produced_wildcards,
    )
    ledger.check(
        f"{where} : types à 1-4 explicites = table",
        list(back.coverage.types_with_14) == par["types_with_14"],
        list(back.coverage.types_with_14),
    )
    nbfix = [n.split(" (", 1)[0] for n in back.coverage.nbfix]
    ledger.check(f"{where} : NBFIX applicables = table", nbfix == par["nbfix"], nbfix)
    off = not_executed(protonated, config, NOT_EXECUTED_OPTION_DISABLED)
    ledger.check(
        f"{where} : sans .psf, douze FAIL « non exécuté » au texte de Firas",
        len(off) == 12
        and all(r.status is Status.FAIL for r in off)
        and all(r.message.endswith(NOT_EXECUTED_OPTION_DISABLED) for r in off),
        [r.status.value for r in off],
    )
    return {
        "id": case["id"],
        "sequence": case["sequence"],
        "psf": case["psf"],
        "verdicts": {c: r.status.value for c, r in results.items()},
        "notes": list(judgement.notes),
    }


def _oriented(text: str) -> str:
    """Liaison, angle ou dièdre dans le plus petit des deux sens de lecture, des deux côtés
    de la comparaison (la table suit l'ordre de ses atomes, le `.psf` le sien) ; impropres et
    CMAP gardent leur ordre."""
    label, *types = text.split()
    if label in ("liaisons", "angles", "dièdres"):
        types = min(types, types[::-1])
    return " ".join([label, *types])


def validate_fail_example(table: dict[str, Any], prm: Any, ledger: Ledger) -> dict[str, Any]:
    example = table["fail_example"]
    case = next(c for c in table["cases"] if c["id"] == example["against"])
    protonated, expected, config = _faces(case)
    judgement = judge_topology(
        protonated, expected, read_psf(PEPTIDES / example["psf"]), config, prm
    )
    failed = sorted(r.check_id for r in judgement.results if r.status is not Status.PASS)
    ledger.check(
        f"exemple FAIL : {example['psf']} contre le cas {example['against']}, cinq contrôles",
        failed == sorted(example["failed"]),
        failed,
    )
    return {"psf": example["psf"], "against": example["against"], "failed": failed}


def main() -> int:
    ledger = Ledger()
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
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
            "outil_externe": "aucun (relevés réels de M7.0)",
        },
        "cases": [],
    }
    with ledger.section("sources"):
        ledger.check(
            "SHA-256 du .rtf versionné = celui de la table",
            hashlib.sha256(RTF.read_bytes()).hexdigest() == table["source"]["rtf_sha256"],
            table["source"]["rtf_sha256"],
        )
        toppar = {
            name.strip(): digest
            for digest, name in (
                line.split(None, 1)
                for line in (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines()
            )
        }
        ledger.check(
            "SHA-256 du .prm versionné = SHA256SUMS du toppar figé",
            _text_sha256(PRM) == toppar.get(PRM.name),
            _text_sha256(PRM),
        )
        sums = {
            name.strip(): digest
            for digest, name in (
                line.split(None, 1) for line in SUMS.read_text(encoding="ascii").splitlines()
            )
        }
        for case in table["cases"]:
            name = f"peptides/{case['psf']}"
            digest = hashlib.sha256((PEPTIDES / case["psf"]).read_bytes()).hexdigest()
            ledger.check(f"{name} : SHA-256 = SHA256SUMS", sums.get(name) == digest, digest)
    prm = None
    with ledger.section("lecture du .prm"):
        prm = read_prm(PRM)
    if prm is None:
        ledger.check("cas et exemple FAIL : non exécutés (.prm illisible)", False, str(PRM))
    else:
        for case in table["cases"]:
            with ledger.section(f"cas {case['id']}"):
                report["cases"].append(validate_case(case, prm, ledger))
        with ledger.section("exemple FAIL"):
            report["fail_example"] = validate_fail_example(table, prm, ledger)
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "cases": len(report["cases"]),
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
