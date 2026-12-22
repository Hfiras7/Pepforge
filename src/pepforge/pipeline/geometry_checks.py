"""`geometry.after_minimization` : géométrie de départ conservée après la minimisation (étape 9).

Définition de Firas (document M9.1, section 8, acceptée le 22 décembre 2026 avec ses quatre
remarques) ; arbitrages du cadrage M9.3 (Q-M9.3-9 (a) : niveau 2, option psfgen et NAMD, jugé
par `ProtocolStage` juste après la minimisation ; Q-M9.3-10 (a) : groupes terminaux jugés ;
Q-M9.3-11 (a) : aucune superposition) et de M9.3.0 (Q-M9.3.0-3 (a) : atomes lourds seulement).

Comparaison du `.pdb` d'entrée du dossier du protocole (même ordre d'atomes que le `.psf`,
vérifié ici) et du `.coor` de la minimisation (format « namdbin », guide p. 26), sur le segment
du peptide :

1. **chiralité inchangée** de chaque centre R/S du CCD versionné (Cα ; Cβ de Thr et d'Ile) :
   signe du volume orienté V = (a − c) · ((b − c) × (d − c)), c le centre et a, b, d ses trois
   voisins lourds dans l'ordre du CIF (`structure_checks.signed_volume`, méthode de M4.0), noms
   CCD traduits en noms CHARMM par la table dérivée du toppar ; signe changé = `FAIL`. La lettre
   R/S n'est jamais comparée : elle vient des priorités CIP, pas de la géométrie (la Cys est R
   avec le même signe que les autres Cα) ;
2. **classe des liaisons amide inchangée** : entre résidus, ω = CA(i)–C(i)–N(i+1)–CA(i+1) ;
   acétyle, CAY–CY–N–CA ; N-méthylamide, CA–C–NT–CAT ; amide C-terminal (`CT2`, pas de
   quatrième atome lourd), O–C–NT–HT1 (HT1 cis à O). Atomes de `engines/data/amide_bonds.yaml`
   (relevés dans le `.rtf` versionné), patches relus sur les lignes « REMARKS patch » du `.psf` ;
   classe cis si |dièdre| < frontière relue dans `amide_cis.yaml`, trans sinon ; classe
   changée = `FAIL` ;
3. **déplacement maximal** (avec son atome) **et RMSD** des atomes lourds du peptide, sans
   superposition ni recentrage (`wrapAll off`, `wrapWater off`), **rapportés sans verdict**.

Statuts : `FAIL` pour un signe ou une classe changés, et pour tout ce qui empêche de mesurer un
élément attendu (fichier illisible, ordre d'atomes différent du `.psf`, résidu hors du CCD ou de
la table CHARMM36m, atome attendu absent, liaison C–N entre résidus consécutifs absente, patch
absent de `amide_bonds.yaml`) : « non calculable », jamais réussi. `NOT_VERIFIED` seulement si
une grandeur est indéfinie sur une géométrie lue (volume nul, dièdre d'atomes alignés), comme
`structure.chirality` ; sinon `PASS`.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import CONTROLS
from pepforge.engines.amide_bonds import (
    AmideBondTable,
    AmideDihedral,
    amide_class,
    dihedral_degrees,
    load_amide_bonds,
)
from pepforge.engines.namd_trajectory import read_namdbin
from pepforge.engines.psf import PsfFile, read_psfgen_pdb
from pepforge.engines.psf_inventory import applied_patches
from pepforge.engines.psfgen import SEGMENT
from pepforge.exceptions import StructureFormatError
from pepforge.forcefields.charmm36m import (
    Charmm36mTable,
    element_from_mass,
    load_charmm36m,
    residue_codes,
)
from pepforge.pipeline.structure_checks import signed_volume
from pepforge.residues.ccd import CcdTable, load_ccd_components

GEOMETRY_CONTROL = "geometry.after_minimization"

Point = tuple[float, float, float]

DEFINITION = (
    "définition de Firas (document M9.1, section 8, 22 décembre 2026) ; arbitrages Q-M9.3-9 "
    "à 11 et Q-M9.3.0-3 : chiralité (signe du volume orienté, centres R/S du CCD versionné) et "
    "classe des liaisons amide inchangées ; déplacement maximal et RMSD des atomes lourds du "
    "peptide sans superposition, rapportés sans verdict"
)


@dataclass(frozen=True)
class CentreMeasure:
    """Centre R/S d'un résidu : volumes orientés sur l'entrée et sur la sortie."""

    label: str
    config: str
    """Lettre du CCD, rapportée seulement (jamais comparée)."""

    before: float
    after: float


@dataclass(frozen=True)
class AmideMeasure:
    """Liaison amide : dièdre (degrés) sur l'entrée et sur la sortie, `None` si indéfini."""

    label: str
    nature: str
    atoms: tuple[str, ...]
    before: float | None
    after: float | None
    class_before: str | None
    class_after: str | None


@dataclass(frozen=True)
class GeometryMeasures:
    """Mesures de `geometry.after_minimization`, avant jugement."""

    centres: tuple[CentreMeasure, ...]
    amides: tuple[AmideMeasure, ...]
    heavy_atoms: int
    max_displacement: float
    max_displacement_atom: str
    rmsd: float
    problems: tuple[str, ...] = field(default=())
    """Éléments attendus qu'on n'a pas pu mesurer : « non calculable », donc `FAIL`."""


@dataclass(frozen=True)
class _Residue:
    number: int
    name: str
    atoms: Mapping[str, int]
    """Nom CHARMM → indice dans le `.psf` (à partir de 0)."""

    @property
    def label(self) -> str:
        return f"{self.name}{self.number}"


def _residues(psf: PsfFile) -> tuple[list[_Residue], list[str]]:
    """Résidus du segment du peptide, dans l'ordre du `.psf`."""
    order: list[int] = []
    names: dict[int, str] = {}
    atoms: dict[int, dict[str, int]] = {}
    problems: list[str] = []
    for index, atom in enumerate(psf.atoms):
        if atom.segment != SEGMENT:
            continue
        number = atom.residue_number
        if number not in atoms:
            order.append(number)
            names[number] = atom.residue_name
            atoms[number] = {}
        elif names[number] != atom.residue_name:
            problems.append(f"résidu {number} nommé {names[number]} et {atom.residue_name}")
        if atom.name in atoms[number]:
            problems.append(f"{atom.residue_name}{number}:{atom.name} répété dans le .psf")
        atoms[number][atom.name] = index
    return [_Residue(n, names[n], atoms[n]) for n in order], problems


def _charmm_names(table: Charmm36mTable, resi: str) -> dict[str, str] | None:
    """Nom CCD → nom CHARMM pour le `RESI` `resi`, commun à toutes ses lignes de la table
    dérivée (états de protonation) ; `None` si le `RESI` n'y est pas."""
    rows = [row for row in table.residues if row.resi == resi]
    if not rows:
        return None
    merged: dict[str, set[str]] = {}
    for row in rows:
        for pepforge, charmm in row.names.items():
            merged.setdefault(pepforge, set()).add(charmm)
    return {k: next(iter(v)) for k, v in merged.items() if len(v) == 1}


def _label(psf: PsfFile, index: int) -> str:
    atom = psf.atoms[index]
    return f"{atom.residue_name}{atom.residue_number}:{atom.name}"


def _centres(
    psf: PsfFile,
    residues: Sequence[_Residue],
    before: Sequence[Point],
    after: Sequence[Point],
    ccd: CcdTable,
    table: Charmm36mTable,
) -> tuple[list[CentreMeasure], list[str]]:
    codes = residue_codes(table)
    measures: list[CentreMeasure] = []
    problems: list[str] = []
    for residue in residues:
        code = codes.get(residue.name)
        component = ccd.get(code) if code is not None else None
        mapping = _charmm_names(table, residue.name)
        if code is None or component is None or mapping is None:
            problems.append(
                f"{residue.label} : résidu hors du CCD versionné ou de la table CHARMM36m, "
                "chiralité non calculable"
            )
            continue
        for centre in component.stereo_centers:
            wanted = (centre.atom, *centre.neighbours)
            charmm = [mapping.get(name) for name in wanted]
            absent = [
                f"{name} ({charmm_name or 'sans nom CHARMM'})"
                for name, charmm_name in zip(wanted, charmm, strict=True)
                if charmm_name is None or charmm_name not in residue.atoms
            ]
            if absent:
                problems.append(
                    f"{residue.label}:{centre.atom} : atome(s) absent(s) du .psf "
                    f"{', '.join(absent)}, chiralité non calculable"
                )
                continue
            index = [residue.atoms[str(name)] for name in charmm]
            measures.append(
                CentreMeasure(
                    _label(psf, index[0]),
                    centre.config,
                    signed_volume(*(before[i] for i in index)),
                    signed_volume(*(after[i] for i in index)),
                )
            )
    return measures, problems


def _dihedral(
    psf: PsfFile,
    label: str,
    nature: str,
    index: Sequence[int],
    before: Sequence[Point],
    after: Sequence[Point],
    amides: AmideBondTable,
) -> AmideMeasure:
    w0 = dihedral_degrees([before[i] for i in index])
    w1 = dihedral_degrees([after[i] for i in index])
    return AmideMeasure(
        label,
        nature,
        tuple(_label(psf, i) for i in index),
        w0,
        w1,
        None if w0 is None else amide_class(w0, amides),
        None if w1 is None else amide_class(w1, amides),
    )


def _resolve(
    dihedral: AmideDihedral, residues: Sequence[_Residue], first: int
) -> tuple[list[int], list[str]]:
    index: list[int] = []
    absent: list[str] = []
    for offset, name in dihedral.atoms:
        residue = residues[first + offset]
        if name in residue.atoms:
            index.append(residue.atoms[name])
        else:
            absent.append(f"{residue.label}:{name}")
    return index, absent


def _amides(
    psf: PsfFile,
    residues: Sequence[_Residue],
    before: Sequence[Point],
    after: Sequence[Point],
    amides: AmideBondTable,
) -> tuple[list[AmideMeasure], list[str]]:
    measures: list[AmideMeasure] = []
    problems: list[str] = []
    bonds = {frozenset((i - 1, j - 1)) for i, j in psf.terms.get("NBOND", ())}
    (c_offset, c_name), (n_offset, n_name) = amides.bond
    for k in range(len(residues) - 1):
        pair = f"{residues[k].label}–{residues[k + 1].label}"
        c_atom = residues[k + c_offset].atoms.get(c_name)
        n_atom = residues[k + n_offset].atoms.get(n_name)
        if c_atom is None or n_atom is None or frozenset((c_atom, n_atom)) not in bonds:
            problems.append(f"{pair} : liaison {c_name}–{n_name} absente du .psf, ω non calculable")
            continue
        index, absent = _resolve(amides.between_residues, residues, k)
        if absent:
            problems.append(f"{pair} : {', '.join(absent)} absent(s), ω non calculable")
            continue
        measures.append(_dihedral(psf, pair, "entre résidus", index, before, after, amides))
    by_number = {r.number: k for k, r in enumerate(residues)}
    for patch, number in applied_patches(psf, SEGMENT):
        if patch not in amides.patches:
            problems.append(
                f"patch {patch} du résidu {number} absent de amide_bonds.yaml : non calculable"
            )
            continue
        dihedral = amides.patches[patch]
        if dihedral is None:
            continue
        position = by_number.get(number)
        if position is None:
            problems.append(f"patch {patch} : résidu {number} absent du segment {SEGMENT}")
            continue
        index, absent = _resolve(dihedral, residues, position)
        label = f"{patch} {residues[position].label}"
        if absent:
            problems.append(f"{label} : {', '.join(absent)} absent(s), dièdre non calculable")
            continue
        measures.append(_dihedral(psf, label, patch, index, before, after, amides))
    return measures, problems


def measure_minimization_geometry(
    psf: PsfFile,
    before: Sequence[Point],
    after: Sequence[Point],
    ccd: CcdTable | None = None,
    table: Charmm36mTable | None = None,
) -> GeometryMeasures:
    """Mesures de la définition sur le segment du peptide ; `before` et `after` dans l'ordre
    des atomes du `.psf`."""
    if len(before) != len(psf.atoms) or len(after) != len(psf.atoms):
        raise StructureFormatError(
            f"coordonnées : {len(before)} et {len(after)} atomes, {len(psf.atoms)} dans le .psf"
        )
    ccd = ccd or load_ccd_components()
    table = table or load_charmm36m()
    residues, problems = _residues(psf)
    if not residues:
        raise StructureFormatError(f".psf : aucun atome dans le segment du peptide {SEGMENT}")
    centres, centre_problems = _centres(psf, residues, before, after, ccd, table)
    amides, amide_problems = _amides(psf, residues, before, after, load_amide_bonds())
    heavy = [
        i
        for i, atom in enumerate(psf.atoms)
        if atom.segment == SEGMENT and element_from_mass(atom.mass) != "H"
    ]
    if not heavy:
        raise StructureFormatError(f".psf : aucun atome lourd dans le segment {SEGMENT}")
    shifts = [math.dist(before[i], after[i]) for i in heavy]
    worst = max(range(len(heavy)), key=lambda k: shifts[k])
    return GeometryMeasures(
        tuple(centres),
        tuple(amides),
        len(heavy),
        shifts[worst],
        _label(psf, heavy[worst]),
        math.sqrt(sum(d * d for d in shifts) / len(shifts)),
        (*problems, *centre_problems, *amide_problems),
    )


def _sign(volume: float) -> str:
    return "+" if volume > 0 else ("-" if volume < 0 else "0")


def _control_prefix() -> tuple[str, str, str | None]:
    control = next(c for c in CONTROLS if c.control_id == GEOMETRY_CONTROL)
    return (
        f"niveau {int(control.level)} — {control.label}",
        control.expected_face,
        control.checklist_item,
    )


def geometry_result(measures: GeometryMeasures | None, problems: Sequence[str] = ()) -> CheckResult:
    """Jugement de la définition sur des mesures ; sans mesures, `FAIL` « non calculable »."""
    prefix, face, item = _control_prefix()
    amides = load_amide_bonds()
    details: dict[str, str] = {
        "face_attendue": face,
        "règle": DEFINITION,
        "frontière_cis": f"|dièdre| < {amides.cis_limit_degrees:g}° ({amides.cis_source})",
    }
    failed = list(problems)
    unjudged: list[str] = []
    if measures is not None:
        failed += measures.problems
        centres = []
        for c in measures.centres:
            text = f"{c.label} {_sign(c.before)}→{_sign(c.after)} ({c.before:.3f} → {c.after:.3f})"
            centres.append(text)
            if c.before == 0 or c.after == 0:
                unjudged.append(f"{c.label} : volume nul, signe indéfini")
            elif (c.before > 0) != (c.after > 0):
                failed.append(f"{c.label} : chiralité inversée ({text})")
        bonds = []
        for a in measures.amides:
            if a.before is None or a.after is None:
                unjudged.append(f"{a.label} : dièdre indéfini (atomes alignés)")
                bonds.append(f"{a.label} indéfini")
                continue
            text = (
                f"{a.label} ({'–'.join(a.atoms)}) {a.class_before}→{a.class_after} "
                f"({a.before:.2f}° → {a.after:.2f}°)"
            )
            bonds.append(text)
            if a.class_before != a.class_after:
                failed.append(f"{a.label} : classe changée {a.class_before}→{a.class_after}")
        details.update(
            centres=" ; ".join(centres) or "aucun (glycine seule)",
            liaisons_amide=" ; ".join(bonds) or "aucune",
            déplacement_max=(
                f"{measures.max_displacement:.4f} Å ({measures.max_displacement_atom}), "
                "rapporté sans verdict"
            ),
            rmsd_lourds=(
                f"{measures.rmsd:.4f} Å sur {measures.heavy_atoms} atomes lourds du peptide, "
                "sans superposition, rapporté sans verdict"
            ),
        )
    if unjudged:
        details["non_jugés"] = " ; ".join(unjudged)
    if failed or measures is None:
        return CheckResult(
            GEOMETRY_CONTROL,
            Status.FAIL,
            f"{prefix} : " + " ; ".join(failed or ["non calculable : aucune mesure"]),
            checklist_item=item,
            details=details,
        )
    summary = (
        f"{len(measures.centres)} centre(s) de chiralité inchangée, {len(measures.amides)} "
        f"liaison(s) amide de classe inchangée ; déplacement maximal "
        f"{measures.max_displacement:.4f} Å, RMSD {measures.rmsd:.4f} Å (sans verdict)"
    )
    if unjudged:
        return CheckResult(
            GEOMETRY_CONTROL,
            Status.NOT_VERIFIED,
            f"{prefix} : {summary} ; non jugés : " + " ; ".join(unjudged),
            checklist_item=item,
            details=details,
        )
    return CheckResult(
        GEOMETRY_CONTROL, Status.PASS, f"{prefix} : {summary}", checklist_item=item, details=details
    )


def judge_minimization_geometry(psf: PsfFile, pdb: Path, coor: Path) -> CheckResult:
    """`geometry.after_minimization` sur le `.pdb` d'entrée et le `.coor` de la minimisation."""
    try:
        atoms = read_psfgen_pdb(pdb)
        after = read_namdbin(coor, len(psf.atoms))
    except (OSError, StructureFormatError) as error:
        return geometry_result(None, [f"non calculable : coordonnées illisibles ({error})"])
    if len(atoms) != len(psf.atoms):
        return geometry_result(
            None,
            [f"non calculable : {pdb.name} porte {len(atoms)} atomes, {len(psf.atoms)} au .psf"],
        )
    moved = [
        k + 1
        for k, (a, b) in enumerate(zip(atoms, psf.atoms, strict=True))
        if (a.segment, a.residue_number, a.residue_name, a.name)
        != (b.segment, b.residue_number, b.residue_name, b.name)
    ]
    if moved:
        return geometry_result(
            None,
            [
                f"non calculable : {pdb.name} dans un autre ordre que le .psf "
                f"({len(moved)} atome(s), premier n° {moved[0]})"
            ],
        )
    before = [(a.x, a.y, a.z) for a in atoms]
    try:
        measures = measure_minimization_geometry(psf, before, after)
    except StructureFormatError as error:
        return geometry_result(None, [f"non calculable : {error}"])
    return geometry_result(measures)
