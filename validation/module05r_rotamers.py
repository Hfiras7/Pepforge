"""Validation de l'étape 5R (M5R.1) : rotamères Top8000, forme `rule`, sur les 28 cas.

Chaque cas de référence de l'étape 5 (table de M5.2.0, Ac-GPG-NH2 en hélice UP et DOWN) est
construit avec `RotamerPolicy.rule()` puis comparé à la table attendue
`validation/data/module05r_rotamers_expected.yaml`, transcrite de la table de M5R.0 (calcul
indépendant du constructeur, hors dépôt, acceptée par Firas le 8 décembre 2026) :

- cas construits : rotamère retenu par résidu, ses χ (mesurés sur la structure produite), les
  rotamères écartés avant lui (garde ou chevauchement, paire et valeurs au centième) ; puis
  écriture en PDB et en mmCIF, relecture par l'étape d'entrée et `HydrogenStage`, et verdict
  de `structure.clashes_intrachain` sur le fichier relu (PASS, ou FAIL pour GPG) ;
- refus `no_rotamer_without_overlap` : résidu nommé, rotamères déjà posés avant lui, et chaque
  rotamère essayé avec sa première paire de garde ou de chevauchement.

Usage : python validation/module05r_rotamers.py
Résultats dans `validation/results/module05r_rotamers.yaml`. Code de sortie : 0 si tous les
contrôles passent, 1 sinon. Aucun réseau.
"""

from __future__ import annotations

import platform
import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import yaml
from assertion_guard import require_assertions
from module05_builder import PROLINE_CASES, TABLE, Ledger, _end_to_end, _slug
from provenance import git_output, modified_paths

from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.build.rotamers import NO_ROTAMER_REFUSAL, dihedral
from pepforge.config import PrepConfig
from pepforge.exceptions import BuildRefusedError, PepForgeError
from pepforge.io.sequence import parse_sequence
from pepforge.io.structure import write_structure
from pepforge.pipeline import ProtonationStage, StageContext
from pepforge.report.journal import Journal
from pepforge.residues.rotamers import load_rotamer_library

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parent.parent
OUTPUT = ROOT / "validation" / "results" / "module05r_rotamers.yaml"
EXPECTED = ROOT / "validation" / "data" / "module05r_rotamers_expected.yaml"
CONFORMATIONS = ("extended", "alpha_helix")
CHI_TOLERANCE = 1e-6
"""χ mesuré contre χ publié (degrés) : rotation exacte, seule l'arithmétique flottante joue."""

GUARD = re.compile(r"^(\S+) : garde (\S+–\S+) à (\d+\.\d+) Å \(borne (\d+\.\d+) Å\)$")
OVERLAP = re.compile(r"^(\S+) : chevauchement (\S+–\S+) : (\d+\.\d+) Å \(d (\d+\.\d+) Å, [^)]*\)$")


def _normalize(text: str) -> dict[str, Any]:
    """Rotamère écarté, tel que le constructeur l'écrit, au format de la table attendue."""
    found = GUARD.match(text)
    if found:
        return {
            "rotamer": found[1],
            "kind": "garde",
            "pair": found[2],
            "distance": float(found[3]),
            "bound": float(found[4]),
        }
    found = OVERLAP.match(text)
    if found:
        return {
            "rotamer": found[1],
            "kind": "chevauchement",
            "pair": found[2],
            "overlap": float(found[3]),
            "distance": float(found[4]),
        }
    return {"illisible": text}


def _cases() -> list[tuple[str, str, float, dict[str, str], str, dict[str, str] | None]]:
    cases: list[tuple[str, str, float, dict[str, str], str, dict[str, str] | None]] = []
    for sequence, ph, protonation, _heavy, _hydrogens in TABLE:
        for conformation in CONFORMATIONS:
            name = _slug(sequence, ph, protonation, conformation)
            cases.append((name, sequence, ph, protonation, conformation, None))
    for sequence, _heavy, _hydrogens in PROLINE_CASES:
        for pucker in ("UP", "DOWN"):
            name = _slug(sequence, 7.4, {}, "alpha_helix") + f"_{pucker}"
            cases.append((name, sequence, 7.4, {}, "alpha_helix", {"PRO2": pucker}))
    return cases


def _construct(
    sequence: str,
    conformation: str,
    ph: float,
    protonation: dict[str, str],
    puckers: dict[str, str] | None,
    journal: Journal,
) -> Any:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(
        config=PrepConfig(ph=ph, protonation=dict(protonation)), workdir=Path(".")
    )
    protonated = ProtonationStage().run(peptide, context)
    return PeptideBuilder(
        conformation, protonated, proline_puckers=puckers, rotamers=RotamerPolicy.rule()
    ).construct(peptide, journal)


def main() -> int:
    ledger = Ledger()
    expected_doc = yaml.safe_load(EXPECTED.read_text(encoding="utf-8"))
    expected = {c["case"]: c for c in expected_doc["cases"]}
    library = load_rotamer_library()
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
            "library": library.describe(),
            "expected_source_sha256": expected_doc["source_sha256"],
        },
        "cases": [],
    }
    cases = _cases()
    ledger.check(
        "table attendue : 28 cas, mêmes noms",
        sorted(expected) == sorted(c[0] for c in cases) and len(cases) == 28,
        len(cases),
    )
    with TemporaryDirectory() as tmp:
        for name, sequence, ph, protonation, conformation, puckers in cases:
            want = expected[name]
            journal = Journal()
            try:
                built = _construct(sequence, conformation, ph, protonation, puckers, journal)
            except PepForgeError as error:
                if not isinstance(error, BuildRefusedError):
                    ledger.check(f"{name} : erreur inattendue", False, type(error).__name__)
                    report["cases"].append({"case": name, "result": type(error).__name__})
                    continue
                message = str(error)
                tried = [_normalize(t) for t in message.split("essayés : ", 1)[-1].split(" ; ")]
                chosen = next(
                    (e.parameters for e in journal.entries if e.action == "build_refused"), {}
                )
                ledger.check(
                    f"{name} : refus attendu",
                    want.get("refusal") == error.refusal == NO_ROTAMER_REFUSAL,
                    error.refusal,
                )
                ledger.check(
                    f"{name} : résidu refusé",
                    f"de {want.get('refused_residue')} ne passe" in message,
                    want.get("refused_residue"),
                )
                ledger.check(f"{name} : rotamères essayés", tried == want.get("tried"), tried)
                report["cases"].append(
                    {
                        "case": name,
                        "result": f"refus {error.refusal}",
                        "message": message,
                        "journal_refusal": chosen.get("refusal", ""),
                    }
                )
                continue
            ledger.check(f"{name} : construit", "refusal" not in want, "construit")
            if "refusal" in want:
                report["cases"].append({"case": name, "result": "construit"})
                continue
            entry = next(e for e in journal.entries if e.action == "build_peptide")
            got = [
                {
                    "residue": c["residue"],
                    "rotamer": c["rotamer"],
                    "chi": c["chi"],
                    "rejected_before": [_normalize(t) for t in c["rejected_before"]],
                }
                for c in entry.parameters["rotamers"]
            ]
            ledger.check(f"{name} : rotamères retenus et écartés", got == want["rotamers"], got)
            atoms = {(a.residue_number, a.name): a for a in built.structure.atoms}
            worst = 0.0
            for choice in got:
                code, number = choice["residue"][:3], int(choice["residue"][3:])
                residue = library.get(code)
                assert residue is not None
                for quad, value in zip(residue.chi_atoms, choice["chi"], strict=True):
                    points = [atoms[(number, n)] for n in quad]
                    measured = dihedral(*((p.x, p.y, p.z) for p in points))
                    worst = max(worst, abs((measured - value + 180.0) % 360.0 - 180.0))
            ledger.check(f"{name} : χ mesurés = χ publiés", worst <= CHI_TOLERANCE, worst)
            outcome: dict[str, Any] = {"case": name, "rotamers": got, "max_chi_error": worst}
            for fmt, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
                path = Path(tmp) / f"{name}.{suffix}"
                write_structure(built.structure, path, fmt, journal=Journal())
                statuses, _reread, clash = _end_to_end(built.structure, path, ph, protonation)
                status = statuses.get("structure.clashes_intrachain", "")
                ledger.check(
                    f"{name} ({suffix}) : clashes_intrachain",
                    status == want["result"].lower()
                    and clash.get("count") == str(len(want["overlaps"])),
                    (status, clash.get("count")),
                )
                outcome[f"statuses_{suffix}"] = statuses
                outcome[f"clashes_{suffix}"] = clash
            outcome["result"] = outcome["statuses_pdb"].get("structure.clashes_intrachain")
            report["cases"].append(outcome)
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "built": sum(1 for c in report["cases"] if "rotamers" in c),
        "refused": [c["case"] for c in report["cases"] if "rotamers" not in c],
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
