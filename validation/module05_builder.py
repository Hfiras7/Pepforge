"""Validation du constructeur 3D (module 5, M5.2.1 ; Pro, M5.2.2 ; chevauchements, M5.3).

Chaque peptide de la table de M5.2.0 est construit dans les deux conformations, écrit en PDB
et en mmCIF, relu par l'étape d'entrée puis `HydrogenStage` (inventaire attendu contre
fichier produit). Les refus nommés attendus sont provoqués et comparés à leur identifiant.
Depuis M5.3, `structure.clashes_intrachain` est jugé sur chaque fichier relu : son verdict,
son compte et sa pire paire sont comparés à la table attendue
`validation/data/module05_overlaps_expected.yaml` (calcul indépendant hors dépôt) ; chaque
refus de la garde provisoire rapporte les chevauchements trouvés sans la garde, comparés à la
même table. Les distances les plus courtes entre atomes lourds de résidus différents restent
rapportées.

Usage : python validation/module05_builder.py [--inspection RÉPERTOIRE]
Résultats dans `validation/results/module05_builder.yaml` ; avec `--inspection`, les fichiers
PDB et mmCIF construits et un script PyMOL `inspection.pml` y sont écrits. Code de sortie :
0 si tous les contrôles passent, 1 sinon. Aucun réseau.
"""

from __future__ import annotations

import argparse
import math
import platform
import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import yaml
from provenance import git_output, modified_paths

from pepforge.build import PeptideBuilder
from pepforge.build.overlaps import steric_overlaps
from pepforge.build.rotamers import RotamerPolicy
from pepforge.config import PrepConfig, SimulationGoal, StructureSelection, ValidationLevel
from pepforge.core import Link, LinkKind
from pepforge.core.structure import Structure
from pepforge.exceptions import BuildRefusedError, QualityCheckError
from pepforge.io.retrieval import load_local_file
from pepforge.io.sequence import parse_sequence
from pepforge.io.structure import declared_revision, write_structure
from pepforge.pipeline import (
    HYDROGEN_CHECKS,
    STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS,
    HydrogenInput,
    HydrogenStage,
    ProtonationStage,
    StageContext,
    run_stage,
)
from pepforge.pipeline.structure_checks import run_structure_input
from pepforge.report.journal import Journal

ROOT = Path(__file__).resolve().parent.parent
OUTPUT = ROOT / "validation" / "results" / "module05_builder.yaml"
OVERLAPS_EXPECTED = ROOT / "validation" / "data" / "module05_overlaps_expected.yaml"
CONFORMATIONS = ("extended", "alpha_helix")

# Table de M5.2.0 (§3.1) : séquence, pH, état imposé, atomes lourds, hydrogènes.
TABLE: list[tuple[str, float, dict[str, str], int, int]] = [
    ("H-GGG-OH", 7.4, {}, 13, 11),
    ("Ac-GGG-NH2", 7.4, {}, 16, 14),
    ("Ac-GGG-NHMe", 7.4, {}, 17, 16),
    ("Ac-KDEY-NH2", 7.4, {}, 42, 37),
    ("Ac-EEEE-NH2", 7.4, {}, 40, 29),
    ("H-GDG-OH", 2.0, {}, 17, 14),
    ("Ac-GHG-NH2", 5.0, {}, 22, 19),
    ("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}, 22, 18),
    ("H-CG-OH", 7.4, {}, 11, 10),
    ("H-CGC-OH", 7.4, {}, 17, 15),
    ("Ac-RGDS-NH2", 7.4, {}, 33, 30),
    ("H-RGDS-OH", 7.4, {}, 30, 27),
    ("Ac-ACTIG-NH2", 7.4, {}, 34, 36),
]
# Refus attendus : (séquence, conformation) → identifiant ; le reste doit être construit.
REFUSED = {
    # (séquence, conformation) → (identifiant, paire, distance en Å) : table de M5.2.1.
    ("Ac-KDEY-NH2", "extended"): ("covalent_contact_possible", "A:LYS1:O–A:ASP2:OD1", 1.19),
    ("H-GDG-OH", "extended"): ("covalent_contact_possible", "A:GLY1:O–A:ASP2:OD1", 1.19),
    ("H-CGC-OH", "extended"): ("covalent_contact_possible", "A:GLY2:O–A:CYS3:SG", 1.99),
    ("Ac-RGDS-NH2", "extended"): ("covalent_contact_possible", "A:GLY2:O–A:ASP3:OD1", 1.19),
    ("H-RGDS-OH", "extended"): ("covalent_contact_possible", "A:GLY2:O–A:ASP3:OD1", 1.19),
    ("Ac-ACTIG-NH2", "extended"): ("covalent_contact_possible", "A:ALA1:O–A:CYS2:SG", 1.99),
}
# Étape 5R (Q-M5R-5, Q-M5R.0-7) : garde de contact étendue aux H, inter-résidus ; seul cas de
# la table qui change, nommé : (séquence, conformation) → (identifiant, paires O(i−1)–HG3).
HYDROGEN_GUARD_REFUSED = {
    ("Ac-EEEE-NH2", "extended"): (
        "covalent_contact_possible",
        [
            "A:ACE0:O–A:GLU1:HG3",
            "A:GLU1:O–A:GLU2:HG3",
            "A:GLU2:O–A:GLU3:HG3",
            "A:GLU3:O–A:GLU4:HG3",
        ],
    ),
}
OTHER_REFUSALS = [
    ("H-CGC-OH", "alpha_helix", (1, 3), "disulfide_not_built"),
]
# Pro (M5.2.2) : Ac-GPG-NH2, pH 7,4, charge 0, 19 atomes lourds et 18 H ; pucker déclaré.
# Hélice : construit en UP et en DOWN ; forme étendue : refus nommé (aucune fermeture).
PROLINE_CASES = [("Ac-GPG-NH2", 19, 18)]
PUCKERS = ("UP", "DOWN")
PROLINE_REFUSED = {"extended": "proline_ring_no_closure"}
EXPECTED_STATUSES = {
    "structure.altlocs_resolved": "pass",
    "structure.junction_assessment": "pass",
    "structure.missing_heavy_atoms": "pass",
    "structure.terminal_caps": "pass",
    "structure.chirality": "pass",
    "structure.clashes_intrachain": "pass",
    "structure.hydrogens": "pass",
}
"""Statuts attendus ; celui de `structure.clashes_intrachain` est lu dans la table attendue
des chevauchements (`_expected_statuses`)."""


def _overlaps_expected() -> dict[str, dict[str, Any]]:
    data = yaml.safe_load(OVERLAPS_EXPECTED.read_text(encoding="utf-8"))
    return {case["case"]: case for case in data["cases"]}


def _expected_statuses(case: dict[str, Any]) -> dict[str, str]:
    return {**EXPECTED_STATUSES, "structure.clashes_intrachain": case["status"]}


def _clash_entry(context_results: Any) -> dict[str, str]:
    """Compte et pire paire de `structure.clashes_intrachain`, lus dans le résultat."""
    for results in context_results.values():
        for result in results:
            if result.check_id == "structure.clashes_intrachain":
                return {
                    "count": result.details.get("chevauchements", ""),
                    "worst": result.details.get("pire_paire", ""),
                    "pairs": result.details.get("paires", ""),
                }
    return {}


class Ledger:
    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []

    def check(self, name: str, ok: bool, observed: object = None) -> None:
        self.checks.append({"check": name, "ok": bool(ok), "observed": observed})


def _slug(sequence: str, ph: float, protonation: dict[str, str], conformation: str) -> str:
    states = "_".join(protonation.values())
    return f"{sequence}_pH{ph}{'_' + states if states else ''}_{conformation}"


JUNCTION_PAIRS = {("C", "N"), ("O", "N"), ("CA", "N"), ("CH3", "N"), ("C", "CA")}
"""Paires liées par une ou deux liaisons à travers la jonction, recopiées en clair ; C–C
seulement vers le méthyle de NME (entre deux résidus, C(k)–C(k+1) est une paire 1-4)."""

CONTACT_PATTERN = re.compile(r"(A:\S+–A:\S+) à (\d+\.\d+) Å ≤ (\d+\.\d+) Å")


def _shortest_contacts(structure: Structure, count: int = 3) -> list[dict[str, Any]]:
    """Paires d'atomes lourds de résidus différents les plus proches (rapportées, non jugées).

    Calcul indépendant du constructeur ; paires de `JUNCTION_PAIRS` entre résidus
    consécutifs exceptées.
    """
    heavy = [a for a in structure.atoms if a.element != "H"]
    pairs = []
    for i, first in enumerate(heavy):
        for second in heavy[i + 1 :]:
            if first.residue_number == second.residue_number:
                continue
            low, high = sorted((first, second), key=lambda a: a.residue_number)
            if high.residue_number - low.residue_number == 1 and (
                (low.name, high.name) in JUNCTION_PAIRS
                or ((low.name, high.name) == ("C", "C") and high.residue_name == "NME")
            ):
                continue
            d = math.dist((first.x, first.y, first.z), (second.x, second.y, second.z))
            pairs.append(
                (
                    d,
                    f"{low.residue_name}{low.residue_number}:{low.name}–"
                    f"{high.residue_name}{high.residue_number}:{high.name}",
                )
            )
    return [{"pair": p, "distance": round(d, 3)} for d, p in sorted(pairs)[:count]]


REREAD_TOLERANCE = 2 * 0.005 + 2 * math.sqrt(3) * 0.0005
"""Écart toléré (Å) sur le chevauchement de la pire paire relue dans un fichier : la valeur
de la table et celle du message du contrôle sont toutes deux arrondies à 0,01 Å (0,005 Å
chacune), plus l'erreur de deux positions écrites à trois décimales (√3 × 0,0005 Å
chacune). Le compte et le verdict, eux, sont exigés exactement ; les paires et leurs valeurs
à 0,01 Å sont comparées sur la structure en mémoire (`_check_memory`)."""

WORST_PATTERN = re.compile(r" : (-?\d+\.\d+) Å \(d ")


def _check_clash(
    ledger: Ledger, name: str, clash: dict[str, str], expected: dict[str, Any]
) -> None:
    """Compte exact et pire chevauchement relus dans le fichier, contre la table attendue."""
    found = WORST_PATTERN.search(clash.get("worst", ""))
    ledger.check(
        f"{name} : chevauchements relus (compte exact, pire valeur à {REREAD_TOLERANCE:.4f} Å)",
        clash.get("count") == str(expected["count"])
        and found is not None
        and abs(float(found.group(1)) - expected["worst"]["overlap"]) <= REREAD_TOLERANCE,
        clash,
    )


def _check_memory(ledger: Ledger, name: str, built: Any, expected: dict[str, Any]) -> None:
    """Paires, valeurs à 0,01 Å et pire paire sur la structure construite en mémoire."""
    report = steric_overlaps(built.structure.atoms, built.sites, built.protonation)
    got = sorted(
        (sorted((p.first, p.second)), round(p.overlap, 2), round(p.distance, 2))
        for p in report.serious
    )
    want = sorted((sorted(e["pair"]), e["overlap"], e["distance"]) for e in expected["serious"])
    worst = report.worst
    ledger.check(
        f"{name} : chevauchements en mémoire (paires et valeurs à 0,01 Å, pire paire)",
        got == want
        and not report.problems
        and worst is not None
        and sorted((worst.first, worst.second)) == sorted(expected["worst"]["pair"])
        and round(worst.overlap, 2) == expected["worst"]["overlap"],
        len(got),
    )


def _end_to_end(
    structure: Structure, path: Path, ph: float, protonation: dict[str, str]
) -> tuple[dict[str, str], tuple[int, int], dict[str, str]]:
    retrieved = load_local_file(str(path))
    config = PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(
            chains=("A",),
            sha256=retrieved.content_sha256,
            revision=declared_revision(retrieved),
            model=1,
        ),
        ph=ph,
        goal=SimulationGoal.FREE_PEPTIDE,
        validation_level=ValidationLevel.FILE_CONFORMITY,
        protonation=dict(protonation),
    )
    context = StageContext(config=config, workdir=path.parent)
    structure_input = run_structure_input(
        None, context, checks=STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS
    )
    (peptide,) = structure_input.peptides
    protonated = ProtonationStage().run(peptide, context)
    data = HydrogenInput(structure_input, protonated)
    try:
        output = run_stage(HydrogenStage(), data, context, HYDROGEN_CHECKS)
    except QualityCheckError:
        # Seul un chevauchement (M5.3, FAIL attendu de la table) est accepté : les résultats
        # sont enregistrés avant l'arrêt ; la structure hydrogénée est refaite dans un
        # contexte à part, pour les comptes, sans toucher au journal de la préparation.
        failed = {
            r.check_id
            for rs in context.check_results.values()
            for r in rs
            if r.status.value == "fail"
        }
        if failed != {"structure.clashes_intrachain"}:
            raise
        output = HydrogenStage().run(data, StageContext(config=context.config, workdir=path.parent))
    statuses = {r.check_id: r.status.value for rs in context.check_results.values() for r in rs}
    elements = [a.element for a in output.structure.atoms]
    return (
        statuses,
        (len(elements) - elements.count("H"), elements.count("H")),
        _clash_entry(context.check_results),
    )


def _build(
    sequence: str,
    conformation: str,
    ph: float,
    protonation: dict[str, str],
    bridge: Any = None,
    puckers: dict[str, str] | None = None,
) -> Any:
    peptide = parse_sequence(sequence, notation="one_letter")
    if bridge:
        peptide = peptide.with_link(Link(LinkKind.DISULFIDE, *bridge))
    context = StageContext(
        config=PrepConfig(ph=ph, protonation=dict(protonation)), workdir=Path(".")
    )
    protonated = ProtonationStage().run(peptide, context)
    return PeptideBuilder(
        conformation, protonated, proline_puckers=puckers, rotamers=RotamerPolicy.ccd_ideal()
    ).construct(peptide, Journal())


def _dihedral(
    a: tuple[float, float, float],
    b: tuple[float, float, float],
    c: tuple[float, float, float],
    d: tuple[float, float, float],
) -> float:
    """Dièdre IUPAC (degrés), calcul indépendant du constructeur."""
    b0 = [a[i] - b[i] for i in range(3)]
    b1 = [c[i] - b[i] for i in range(3)]
    b2 = [d[i] - c[i] for i in range(3)]
    norm = math.sqrt(sum(x * x for x in b1))
    u = [x / norm for x in b1]
    v = [b0[i] - sum(b0[j] * u[j] for j in range(3)) * u[i] for i in range(3)]
    w = [b2[i] - sum(b2[j] * u[j] for j in range(3)) * u[i] for i in range(3)]
    cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return math.degrees(
        math.atan2(sum(cross[i] * w[i] for i in range(3)), sum(v[i] * w[i] for i in range(3)))
    )


def _pml(built: list[str]) -> str:
    lines = [
        "# Inspection du constructeur M5.2.1 et M5.2.2 (PyMOL) : un objet par peptide,",
        "# conformation et pucker de Pro (UP, DOWN).",
        "# Chaînes latérales du CCD idéal, sans rotamère ; aucun chevauchement n'est jugé ici.",
        "set valence, 1",
        "set label_size, 18",
    ]
    for name in built:
        lines.append(f"load {name}.pdb, {name.replace('-', '_').replace('.', '_')}")
    lines += [
        "hide everything",
        "show sticks",
        "util.cbag all",
        "set stick_radius, 0.15",
        "orient",
        "# Mesures conseillées : get_dihedral, distance entre O(i−1) et la chaîne latérale.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inspection", type=Path, default=None)
    args = parser.parse_args()
    ledger = Ledger()
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
        },
        "peptides": [],
        "refusals": [],
    }
    built_names: list[str] = []
    overlaps = _overlaps_expected()
    with TemporaryDirectory() as tmp:
        target = args.inspection or Path(tmp)
        target.mkdir(parents=True, exist_ok=True)
        for sequence, ph, protonation, heavy, hydrogens in TABLE:
            for conformation in CONFORMATIONS:
                name = _slug(sequence, ph, protonation, conformation)
                expected = REFUSED.get((sequence, conformation))
                by_hydrogens = HYDROGEN_GUARD_REFUSED.get((sequence, conformation))
                expected_refusal = (
                    expected[0] if expected else by_hydrogens[0] if by_hydrogens else None
                )
                try:
                    built = _build(sequence, conformation, ph, protonation)
                except BuildRefusedError as error:
                    ledger.check(
                        f"{name} : refus attendu", expected_refusal == error.refusal, error.refusal
                    )
                    pairs = [
                        {"pair": m[0], "distance": float(m[1]), "bound": float(m[2])}
                        for m in CONTACT_PATTERN.findall(str(error))
                    ]
                    if expected:
                        ledger.check(
                            f"{name} : paire et distance du refus",
                            [(q["pair"], q["distance"]) for q in pairs]
                            == [(expected[1], expected[2])],
                            pairs,
                        )
                        table = overlaps[name]
                        ledger.check(
                            f"{name} : chevauchements sans garde rapportés (Q-M5.3-6)",
                            table["refused_today"] == error.refusal
                            and len(error.overlaps) == table["count"] > 0
                            and error.overlaps[0].startswith(
                                f"{table['serious'][0]['pair'][0]}–"
                                f"{table['serious'][0]['pair'][1]} : "
                                f"{table['serious'][0]['overlap']:.2f} Å"
                            ),
                            len(error.overlaps),
                        )
                    if by_hydrogens:
                        table = overlaps[name]
                        ledger.check(
                            f"{name} : paires de la garde étendue aux H (Q-M5R-5)",
                            sorted(q["pair"] for q in pairs) == sorted(by_hydrogens[1])
                            and "garde étendue aux H" in str(error),
                            pairs,
                        )
                        ledger.check(
                            f"{name} : chevauchements du peptide hydrogéné = table M5.3",
                            error.overlaps_computed and len(error.overlaps) == table["count"] > 0,
                            len(error.overlaps),
                        )
                    report["refusals"].append(
                        {
                            "case": name,
                            "conformation": conformation,
                            "refusal": error.refusal,
                            "pairs": pairs,
                            "overlaps_without_guard": list(error.overlaps),
                            "message": str(error),
                        }
                    )
                    continue
                ledger.check(f"{name} : construit", expected_refusal is None, "construit")
                elements = [a.element for a in built.structure.atoms]
                counts = (len(elements) - elements.count("H"), elements.count("H"))
                ledger.check(f"{name} : comptes (lourds, H)", counts == (heavy, hydrogens), counts)
                _check_memory(ledger, name, built, overlaps[name])
                entry: dict[str, Any] = {
                    "case": name,
                    "heavy_atoms": counts[0],
                    "hydrogens": counts[1],
                    "deviations": list(built.deviations),
                    "shortest_inter_residue_contacts": _shortest_contacts(built.structure),
                }
                for fmt, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
                    path = target / f"{name}.{suffix}"
                    write_structure(built.structure, path, fmt, journal=Journal())
                    statuses, reread, clash = _end_to_end(built.structure, path, ph, protonation)
                    ledger.check(
                        f"{name} ({suffix}) : contrôles",
                        statuses == _expected_statuses(overlaps[name]),
                        statuses,
                    )
                    _check_clash(ledger, f"{name} ({suffix})", clash, overlaps[name])
                    ledger.check(f"{name} ({suffix}) : comptes relus", reread == counts, reread)
                    entry[f"statuses_{suffix}"] = statuses
                    entry[f"clashes_{suffix}"] = clash
                built_names.append(name)
                report["peptides"].append(entry)
        for sequence, heavy, hydrogens in PROLINE_CASES:
            for conformation in CONFORMATIONS:
                for pucker in PUCKERS:
                    name = _slug(sequence, 7.4, {}, conformation) + f"_{pucker}"
                    expected_refusal = PROLINE_REFUSED.get(conformation)
                    try:
                        built = _build(sequence, conformation, 7.4, {}, None, {"PRO2": pucker})
                    except BuildRefusedError as error:
                        ledger.check(
                            f"{name} : refus attendu",
                            expected_refusal == error.refusal,
                            error.refusal,
                        )
                        report["refusals"].append(
                            {
                                "case": name,
                                "conformation": conformation,
                                "refusal": error.refusal,
                                "message": str(error),
                            }
                        )
                        continue
                    ledger.check(f"{name} : construit", expected_refusal is None, "construit")
                    elements = [a.element for a in built.structure.atoms]
                    counts = (len(elements) - elements.count("H"), elements.count("H"))
                    ledger.check(
                        f"{name} : comptes (lourds, H)", counts == (heavy, hydrogens), counts
                    )
                    _check_memory(ledger, name, built, overlaps[name])
                    xyz = {
                        (a.residue_number, a.name): (a.x, a.y, a.z) for a in built.structure.atoms
                    }
                    chi2 = _dihedral(xyz[(2, "CA")], xyz[(2, "CB")], xyz[(2, "CG")], xyz[(2, "CD")])
                    ledger.check(
                        f"{name} : signe de χ2 = pucker", (chi2 > 0) == (pucker == "UP"), chi2
                    )
                    ledger.check(
                        f"{name} : charge nette 0",
                        built.protonation.net_charge == 0,
                        built.protonation.net_charge,
                    )
                    entry = {
                        "case": name,
                        "heavy_atoms": counts[0],
                        "hydrogens": counts[1],
                        "ring": {
                            "chi1": round(
                                _dihedral(
                                    xyz[(2, "N")], xyz[(2, "CA")], xyz[(2, "CB")], xyz[(2, "CG")]
                                ),
                                4,
                            ),
                            "chi2": round(chi2, 4),
                        },
                        "deviations": list(built.deviations),
                        "limitations": list(built.limitations),
                        "shortest_inter_residue_contacts": _shortest_contacts(built.structure),
                    }
                    for fmt, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
                        path = target / f"{name}.{suffix}"
                        write_structure(built.structure, path, fmt, journal=Journal())
                        statuses, reread, clash = _end_to_end(built.structure, path, 7.4, {})
                        ledger.check(
                            f"{name} ({suffix}) : contrôles",
                            statuses == _expected_statuses(overlaps[name]),
                            statuses,
                        )
                        _check_clash(ledger, f"{name} ({suffix})", clash, overlaps[name])
                        entry[f"clashes_{suffix}"] = clash
                        ledger.check(f"{name} ({suffix}) : comptes relus", reread == counts, reread)
                        entry[f"statuses_{suffix}"] = statuses
                    built_names.append(name)
                    report["peptides"].append(entry)
        for sequence, conformation, bridge, refusal in OTHER_REFUSALS:
            name = _slug(sequence, 7.4, {}, conformation) + ("_pont" if bridge else "")
            try:
                _build(sequence, conformation, 7.4, {}, bridge)
            except BuildRefusedError as error:
                ledger.check(f"{name} : refus attendu", error.refusal == refusal, error.refusal)
                report["refusals"].append(
                    {
                        "case": name,
                        "conformation": conformation,
                        "refusal": error.refusal,
                        "message": str(error),
                    }
                )
            else:
                ledger.check(f"{name} : refus attendu", False, "construit")
        if args.inspection:
            (target / "inspection.pml").write_text(_pml(built_names), encoding="utf-8")
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "built": len(built_names),
        "refused": len(report["refusals"]),
        "refused_by_conformation": {
            c: [r["case"] for r in report["refusals"] if r["conformation"] == c]
            for c in CONFORMATIONS
        },
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
