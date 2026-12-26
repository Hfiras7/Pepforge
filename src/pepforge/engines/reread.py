"""Relecture des fichiers écrits par psfgen, contre la topologie attendue (étape 7, M7.1).

Ces contrôles ne dépendent pas de NAMD et restent **toujours actifs** (arbitrage M7.0 de
Firas, 9 décembre 2026) : ils s'appliquent à tout `.psf` et `.pdb` relus, que psfgen ait
été lancé par PepForge ou à la main. Chacun attrape une défaillance que l'outil laisse
passer sans message (M7.0, section 3) :

- `reread.occupancy` (E3, E19) : toute occupation autre que `1.00` dans le `.pdb` écrit
  (`-1.00` atome non posé, `0.00` coordonnée devinée) ;
- `reread.atoms_per_residue` (E5) : atomes de chaque résidu contre la topologie attendue ;
- `reread.angles_dihedrals_from_bonds` (E10) : angles et dièdres du `.psf` contre ceux qu'on
  déduit de ses propres liaisons (segment peptidique seul) ;
- `reread.pdb_order` (E16) : noms et ordre du `.pdb` contre ceux du `.psf` ;
- `reread.pdb_residue_names` (étape 11A) : noms de résidus du `.pdb` contre ceux du `.psf`,
  atome par atome, ce qui attrape la troncature silencieuse de `writepdb` à quatre caractères
  (M11.0, section 8), d'où qu'elle vienne ; la présence et l'ordre des atomes restent le
  travail de `reread.pdb_order`, pour que le même écart ne soit pas rapporté deux fois ;
- `reread.default_patch` (Q-M7.0-3) : aucune ligne `REMARKS defaultpatch` ;
- `reread.duplicate_terms` : aucun terme écrit deux fois dans le `.psf` ;
- `reread.amide_cis` (Q-M7-6) : HD21 d'Asn, HE21 de Gln et HT1 de `CT2` cis à leur
  oxygène sur le `.pdb` écrit (`engines/data/amide_cis.yaml`).

S'y ajoutent les comparaisons terme à terme avec la topologie attendue : résidus, types,
charges et charge nette, liaisons, angles, dièdres, impropres et termes CMAP.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import dataclass
from decimal import Decimal
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.engines.psf import PdbAtom, PsfFile
from pepforge.engines.residue_names import residue_name_rule, truncated
from pepforge.forcefields.charmm_rtf import (
    AtomKey,
    ExpectedTopology,
    angles_and_dihedrals_from_bonds,
    normalize_angle,
    normalize_dihedral,
)

OCCUPANCY_SET = "1.00"
"""Occupation écrite dans le `.pdb` d'entrée pour chaque atome, et attendue en sortie."""

OCCUPANCY_MEANING = {"-1.00": "atome sans coordonnée", "0.00": "coordonnée devinée"}
"""Sens des occupations écrites par psfgen 2.0, relevé en M7.0 (E3, E19)."""

AMIDE_CIS_FILE = Path(__file__).parent / "data" / "amide_cis.yaml"

LISTED = 6
"""Nombre d'exemples cités dans un message d'écart (le compte total est toujours donné)."""


@dataclass(frozen=True)
class Finding:
    """Résultat d'un contrôle de relecture."""

    check: str
    passed: bool
    message: str


def _show(items: Iterable[object]) -> str:
    listed = sorted(items, key=repr)
    shown = ", ".join(repr(x) for x in listed[:LISTED])
    more = f" (+{len(listed) - LISTED})" if len(listed) > LISTED else ""
    return f"{shown}{more}"


def _compare_sets(check: str, label: str, expected: set[object], produced: set[object]) -> Finding:
    missing = expected - produced
    extra = produced - expected
    if not missing and not extra:
        return Finding(check, True, f"{label} : {len(produced)}, identiques à l'attendu")
    parts = [f"{label} : {len(expected)} attendus, {len(produced)} relus"]
    if missing:
        parts.append(f"absents du .psf ({len(missing)}) : {_show(missing)}")
    if extra:
        parts.append(f"en trop dans le .psf ({len(extra)}) : {_show(extra)}")
    return Finding(check, False, " ; ".join(parts))


@cache
def _amide_cis() -> dict[str, Any]:
    data: dict[str, Any] = yaml.safe_load(AMIDE_CIS_FILE.read_text(encoding="utf-8"))
    return data


def _dihedral(points: list[tuple[float, float, float]]) -> float:
    def sub(u: tuple[float, ...], v: tuple[float, ...]) -> tuple[float, ...]:
        return tuple(a - b for a, b in zip(u, v, strict=True))

    def cross(u: tuple[float, ...], v: tuple[float, ...]) -> tuple[float, ...]:
        return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

    def dot(u: tuple[float, ...], v: tuple[float, ...]) -> float:
        return sum(a * b for a, b in zip(u, v, strict=True))

    b0, b1, b2 = sub(points[1], points[0]), sub(points[2], points[1]), sub(points[3], points[2])
    n1, n2 = cross(b0, b1), cross(b1, b2)
    norm = math.sqrt(dot(b1, b1))
    m1 = cross(n1, tuple(x / norm for x in b1))
    return math.degrees(math.atan2(dot(m1, n2), dot(n1, n2)))


def _amide_findings(expected: ExpectedTopology, pdb: tuple[PdbAtom, ...]) -> Finding:
    data = _amide_cis()
    limit = float(data["cis_limit_degrees"])
    coords = {(a.residue_number, a.name): (a.x, a.y, a.z) for a in pdb}
    checked: list[str] = []
    problems: list[str] = []
    for position, blocks in enumerate(expected.blocks_per_position, start=1):
        for entry in data["entries"]:
            if entry["block"] not in blocks:
                continue
            names = list(entry["atoms"])
            missing = [n for n in names if (position, n) not in coords]
            label = f"{position}:{entry['block']} {'-'.join(names)}"
            if missing:
                problems.append(f"{label} : atomes absents du .pdb {missing}")
                continue
            angle = _dihedral([coords[(position, n)] for n in names])
            checked.append(f"{label} {angle:.1f}°")
            if not abs(angle) < limit:
                problems.append(
                    f"{label} : dièdre {angle:.1f}°, {names[3]} non cis à {names[0]} "
                    f"(.rtf l. {entry['rtf_line']})"
                )
    if problems:
        return Finding("reread.amide_cis", False, "; ".join(problems))
    return Finding(
        "reread.amide_cis",
        True,
        "; ".join(checked) if checked else "aucun H d'amide nommé à contrôler",
    )


def reread(
    expected: ExpectedTopology,
    psf: PsfFile,
    pdb: tuple[PdbAtom, ...],
    psf_path: Path,
    pdb_path: Path,
) -> list[Finding]:
    """Tous les contrôles de relecture ; ne s'arrête pas au premier écart."""
    findings: list[Finding] = []

    unset = [a for a in pdb if a.occupancy != OCCUPANCY_SET]
    if unset:
        described = [
            f"{a.residue_number}:{a.name} ({a.occupancy}, "
            f"{OCCUPANCY_MEANING.get(a.occupancy, 'occupation inattendue')})"
            for a in unset
        ]
        findings.append(
            Finding(
                "reread.occupancy",
                False,
                f"{pdb_path.name} : {len(unset)} atome(s) d'occupation autre que "
                f"{OCCUPANCY_SET} : {', '.join(described[:LISTED])}",
            )
        )
    else:
        findings.append(
            Finding("reread.occupancy", True, f"{len(pdb)} atomes, occupation {OCCUPANCY_SET}")
        )

    psf_keys = [(a.residue_number, a.name) for a in psf.atoms]
    pdb_keys = [(a.residue_number, a.name) for a in pdb]
    if pdb_keys == psf_keys:
        findings.append(Finding("reread.pdb_order", True, f"{len(pdb_keys)} atomes, même ordre"))
    else:
        first = next(
            (
                i
                for i, (x, y) in enumerate(zip(pdb_keys, psf_keys, strict=False), start=1)
                if x != y
            ),
            min(len(pdb_keys), len(psf_keys)) + 1,
        )
        findings.append(
            Finding(
                "reread.pdb_order",
                False,
                f"{pdb_path.name} ({len(pdb_keys)} atomes) et {psf_path.name} "
                f"({len(psf_keys)} atomes) divergent à l'atome {first}",
            )
        )

    # Seizième contrôle (étape 11A) : détection de la troncature silencieuse des noms de
    # résidus par `writepdb` (M11.0, section 8). Le `.psf` garde le nom entier, le `.pdb` le
    # tronque sans un mot : la comparaison des deux fichiers l'attrape, d'où qu'elle vienne.
    # Comparaison **atome par atome** (même clé que `reread.pdb_order`, nom d'atome compris) :
    # un nom de résidu changé sur une partie seulement des atomes d'un résidu est un écart
    # comme un autre, et une comparaison par numéro de résidu ne verrait que le dernier atome.
    psf_names = {(a.residue_number, a.name): a.residue_name for a in psf.atoms}
    pdb_names = {(a.residue_number, a.name): a.residue_name for a in pdb}
    differing = sorted(
        (key, pdb_names[key], psf_names[key])
        for key in set(pdb_names) & set(psf_names)
        if pdb_names[key] != psf_names[key]
    )
    # La présence et l'ordre des atomes sont le travail de `reread.pdb_order` : ce contrôle-ci
    # ne juge que les atomes présents des deux côtés, pour ne pas rapporter deux fois le même
    # écart. Un atome absent d'un fichier fait échouer `reread.pdb_order`, jamais celui-ci.
    if differing:
        described = [
            f"résidu {number}, atome {atom} : {written} dans {pdb_path.name}, {expected} dans "
            f"{psf_path.name}"
            + (
                f" (exactement la troncature à {residue_name_rule().max_length} caractères "
                "mesurée sur psfgen)"
                if written == truncated(expected) and written != expected
                else ""
            )
            for (number, atom), written, expected in differing[:LISTED]
        ]
        findings.append(
            Finding(
                "reread.pdb_residue_names",
                False,
                f"{len(differing)} écart(s) de nom de résidu entre {pdb_path.name} et "
                f"{psf_path.name} : {'; '.join(described)}",
            )
        )
    else:
        residues = {number for number, _ in psf_names.keys() & pdb_names.keys()}
        findings.append(
            Finding(
                "reread.pdb_residue_names",
                True,
                f"{len(residues)} résidus, {len(psf_names)} atomes, mêmes noms dans "
                f"{pdb_path.name} et {psf_path.name}",
            )
        )

    # Doublons jugés sur les termes normalisés : une liaison écrite (1, 2) puis (2, 1), ou un
    # angle ou un dièdre écrit dans les deux sens, est un seul terme compté deux fois.
    normalizers: dict[str, Any] = {
        "NBOND": frozenset,
        "NTHETA": normalize_angle,
        "NPHI": normalize_dihedral,
    }
    duplicated = {}
    for section, terms in psf.terms.items():
        normalize = normalizers.get(section, tuple)
        distinct = {normalize(term) for term in terms}
        if len(distinct) != len(terms):
            duplicated[section] = len(terms) - len(distinct)
    findings.append(
        Finding(
            "reread.duplicate_terms",
            not duplicated,
            f"termes en double : {duplicated}" if duplicated else "aucun terme en double",
        )
    )
    findings.append(_amide_findings(expected, pdb))

    defaults = [r for r in psf.remarks if r.split()[1:2] == ["defaultpatch"]]
    findings.append(
        Finding(
            "reread.default_patch",
            not defaults,
            "aucun patch par défaut"
            if not defaults
            else f"patch(es) par défaut appliqué(s) : {'; '.join(defaults)}",
        )
    )

    produced_per: dict[int, set[str]] = {}
    for position, name in psf_keys:
        produced_per.setdefault(position, set()).add(name)
    expected_per = expected.atoms_per_residue()
    problems = []
    for position in sorted(set(expected_per) | set(produced_per)):
        want = set(expected_per.get(position, ()))
        got = produced_per.get(position, set())
        if want != got:
            problems.append(
                f"résidu {position} : manquants {sorted(want - got)}, en trop {sorted(got - want)}"
            )
    if len(set(psf_keys)) != len(psf_keys):
        problems.append("atomes en double dans le .psf")
    findings.append(
        Finding(
            "reread.atoms_per_residue",
            not problems,
            "; ".join(problems) if problems else f"{len(psf_keys)} atomes, répartition conforme",
        )
    )

    names = {i + 1: (a.residue_number, a.residue_name) for i, a in enumerate(psf.atoms)}
    produced_residues = {number: name for number, name in names.values()}
    expected_residues = dict(enumerate(expected.residue_names, start=1))
    findings.append(
        Finding(
            "reread.residue_names",
            produced_residues == expected_residues,
            f"résidus relus {produced_residues}, attendus {expected_residues}",
        )
    )

    type_problems = []
    for atom in psf.atoms:
        want_value = expected.atoms.get((atom.residue_number, atom.name))
        if want_value is None:
            continue
        atom_type, charge = want_value
        if atom.atom_type != atom_type or atom.charge != charge:
            type_problems.append(
                f"{atom.residue_number}:{atom.name} {atom.atom_type} {atom.charge} "
                f"(attendu {atom_type} {charge})"
            )
    findings.append(
        Finding(
            "reread.types_and_charges",
            not type_problems,
            "; ".join(type_problems[:LISTED])
            if type_problems
            else "types et charges conformes au .rtf",
        )
    )

    net: Decimal = psf.net_charge
    findings.append(
        Finding(
            "reread.net_charge",
            net == expected.net_charge,
            f"charge nette relue {net}, attendue {expected.net_charge} (.rtf)",
        )
    )

    bonds = {frozenset(term) for term in psf.keyed("NBOND")}
    findings.append(_compare_sets("reread.bonds", "liaisons", set(expected.bonds), set(bonds)))

    psf_angles = {normalize_angle(t) for t in psf.keyed("NTHETA")}  # type: ignore[arg-type]
    psf_dihedrals = {normalize_dihedral(t) for t in psf.keyed("NPHI")}  # type: ignore[arg-type]
    derived_angles, derived_dihedrals = angles_and_dihedrals_from_bonds(bonds)
    intrinsic = []
    if psf_angles != set(derived_angles) or len(psf.terms["NTHETA"]) != len(psf_angles):
        intrinsic.append(
            f"angles : {len(psf.terms['NTHETA'])} dans le .psf, {len(derived_angles)} déduits "
            "de ses liaisons"
        )
    if psf_dihedrals != set(derived_dihedrals) or len(psf.terms["NPHI"]) != len(psf_dihedrals):
        intrinsic.append(
            f"dièdres : {len(psf.terms['NPHI'])} dans le .psf, {len(derived_dihedrals)} déduits "
            "de ses liaisons (regenerate angles dihedrals omis ?)"
        )
    findings.append(
        Finding(
            "reread.angles_dihedrals_from_bonds",
            not intrinsic,
            "; ".join(intrinsic)
            if intrinsic
            else f"{len(psf_angles)} angles et {len(psf_dihedrals)} dièdres = déduits des liaisons",
        )
    )
    findings.append(
        _compare_sets("reread.angles", "angles", set(expected.angles), psf_angles)  # type: ignore[arg-type]
    )
    findings.append(
        _compare_sets("reread.dihedrals", "dièdres", set(expected.dihedrals), psf_dihedrals)  # type: ignore[arg-type]
    )
    impropers: set[tuple[AtomKey, ...]] = set(psf.keyed("NIMPHI"))
    findings.append(
        _compare_sets("reread.impropers", "impropres", set(expected.impropers), impropers)  # type: ignore[arg-type]
    )
    cmaps: set[tuple[AtomKey, ...]] = set(psf.keyed("NCRTERM"))
    findings.append(
        _compare_sets("reread.cmap", "termes CMAP", set(expected.cmaps), cmaps)  # type: ignore[arg-type]
    )
    return findings
