"""Inventaire relu dans un `.psf` X-PLOR : face produite des contrôles `inventory.*` et
`script.*` (étape 7, M7.2b).

Arbitrage de Firas du 10 décembre 2026 (M7.2b.0) : les douze contrôles comparent une face
attendue (représentation interne, `.rtf`, CCD, module 2) à ce qui est **relu** dans le
`.psf` produit (méthode de la section 17). Ce module ne juge rien : il relit, et le
jugement vit dans `pepforge.pipeline.topology_checks`.

Ce qui est relu :

- résidus (numéros consécutifs depuis 1), patches des lignes `REMARKS patch NOM SEG:NUM`,
  atomes et charge par résidu, charge nette, nombre d'atomes et d'atomes lourds (élément par
  la masse, classement déclaré de `charmm36m.yaml`) ;
- liaisons C(i)–N(i+1) du squelette, ponts S–S entre résidus, termes CMAP ;
- groupe de chaque extrémité, décrit par ses **éléments et liaisons lourdes**, jamais par
  des noms (règle de M4.2b). Seules les ancres du squelette sont nommées (`N` et `CA` du
  premier résidu, `C` et `CA` du dernier : mêmes noms au CCD et dans le `.rtf`). Le groupe
  est fait des atomes lourds liés à l'ancre qui restent séparés de `CA` quand on coupe leur
  liaison à l'ancre : un cycle (Pro) n'en fait pas partie, le carbonyle C-terminal si ;
- pour chaque terme, les types de ses atomes cherchés dans le `.prm` (`charmm_prm`) :
  exact, joker seulement, absent ; types sans ligne `NONBONDED`, types à colonnes 1-4
  explicites, paires `NBFIX` applicables.

Un `.psf` à plus d'un segment est refusé (Q-M7.2b.0-7) : `UnsupportedFeatureError`
« un seul segment peptidique avant l'étape 12 (complexe) ».
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Mapping
from dataclasses import dataclass
from decimal import Decimal
from typing import TypeVar

from pepforge.engines.psf import PSF_FORMAT, PsfFile
from pepforge.exceptions import StructureFormatError, UnsupportedFeatureError
from pepforge.forcefields.charmm_prm import Match, PrmEntries

SINGLE_SEGMENT = "un seul segment peptidique avant l'étape 12 (complexe)"

HYDROGEN = "H"
BACKBONE_N, BACKBONE_CA, BACKBONE_C = "N", "CA", "C"
DISULFIDE_ELEMENT = "S"

PSF_TO_PRM: dict[str, tuple[str, str]] = {
    "NBOND": ("BONDS", "liaisons"),
    "NTHETA": ("ANGLES", "angles"),
    "NPHI": ("DIHEDRALS", "dièdres"),
    "NIMPHI": ("IMPROPER", "impropres"),
    "NCRTERM": ("CMAP", "CMAP"),
}
"""Section du `.psf` → (section du `.prm`, libellé)."""

SYMMETRIC = ("NBOND", "NTHETA", "NPHI")
"""Termes identiques lus dans les deux sens : rapportés dans le plus petit des deux ordres de
types (les impropres et les CMAP gardent l'ordre du `.psf`)."""

K = TypeVar("K", bound=Hashable)


@dataclass(frozen=True)
class TerminalGroup:
    """Atomes lourds d'une extrémité, décrits par leurs éléments et leurs liaisons."""

    elements: tuple[str, ...]
    """Éléments des atomes du groupe, triés."""

    bonds: tuple[str, ...]
    """Liaisons internes au groupe, écrites `élément–élément`, triées."""

    links: tuple[str, ...]
    """Liaisons du groupe à l'ancre du squelette, écrites `ancre–atome`, triées."""

    def describe(self) -> str:
        return (
            f"atomes {' '.join(self.elements) or 'aucun'} ; liaisons internes "
            f"{' '.join(self.bonds) or 'aucune'} ; liaisons à l'ancre "
            f"{' '.join(self.links) or 'aucune'}"
        )


def _pair(a: str, b: str) -> str:
    return "–".join(sorted((a, b)))


def terminal_group(
    elements: Mapping[K, str], bonds: set[frozenset[K]], anchor: K, backbone: K
) -> TerminalGroup:
    """Groupe terminal autour d'une ancre, sur le graphe des atomes **lourds**.

    `elements` ne doit porter que des atomes lourds. Pour chaque voisin lourd `X` de l'ancre
    (hors `backbone`), on coupe la liaison ancre–`X` : si la partie qui contient `X` ne
    contient ni l'ancre ni `backbone`, elle appartient au groupe. Même algorithme pour la face
    attendue (CCD) et la face produite (`.psf`), sur des graphes de sources différentes.
    """
    neighbours: dict[K, set[K]] = {atom: set() for atom in elements}
    for bond in bonds:
        a, b = tuple(bond)
        if a in neighbours and b in neighbours:
            neighbours[a].add(b)
            neighbours[b].add(a)
    group: set[K] = set()
    links: list[str] = []
    for start in sorted(neighbours[anchor] - {backbone}, key=repr):
        seen, todo = {start}, [start]
        while todo:
            atom = todo.pop()
            for nxt in neighbours[atom]:
                if nxt in seen or (atom == start and nxt == anchor):
                    continue
                seen.add(nxt)
                todo.append(nxt)
        if anchor in seen or backbone in seen:
            continue
        group |= seen
        links.append(_pair(elements[anchor], elements[start]))
    internal = [
        _pair(elements[a], elements[b])
        for a, b in (tuple(bond) for bond in bonds)
        if a in group and b in group
    ]
    return TerminalGroup(
        elements=tuple(sorted(elements[a] for a in group)),
        bonds=tuple(sorted(internal)),
        links=tuple(sorted(links)),
    )


@dataclass(frozen=True)
class ParameterCoverage:
    """Termes du `.psf` cherchés dans le `.prm` par leurs types (relevé : entrée trouvée ou
    non, jamais laquelle NAMD retient)."""

    counts: dict[str, dict[Match, int]]
    """Libellé de section → nombre de termes par issue."""

    absent: tuple[str, ...]
    """Termes sans aucune entrée, et types sans ligne `NONBONDED`."""

    wildcard_only: tuple[str, ...]
    """Types des termes qui ne trouvent qu'une entrée à joker (distincts, triés)."""

    types_with_14: tuple[str, ...]
    nbfix: tuple[str, ...]

    def describe(self) -> str:
        return " ; ".join(
            f"{label} {c[Match.EXACT]}/{c[Match.WILDCARD_ONLY]}/{c[Match.ABSENT]}"
            for label, c in self.counts.items()
        )


@dataclass(frozen=True)
class PsfReadback:
    """Ce que le `.psf` contient, relu, pour la face produite des douze contrôles."""

    segment: str
    residues: tuple[tuple[int, str], ...]
    """(numéro, nom de résidu CHARMM), dans l'ordre."""

    patches: tuple[tuple[str, int], ...]
    """(patch, numéro de résidu) des lignes `REMARKS patch`, dans l'ordre du fichier."""

    atom_counts: dict[int, int]
    residue_charges: dict[int, Decimal]
    net_charge: Decimal
    atom_count: int
    heavy_atom_count: int
    backbone_bonds: int
    disulfides: tuple[tuple[int, int], ...]
    cmap_terms: int
    n_end: TerminalGroup | None
    """`None` si une ancre (`N` ou `CA` du premier résidu) manque au `.psf`."""

    c_end: TerminalGroup | None
    coverage: ParameterCoverage


def _error(message: str) -> StructureFormatError:
    return StructureFormatError(f"{PSF_FORMAT} : {message}")


def applied_patches(psf: PsfFile, segment: str) -> tuple[tuple[str, int], ...]:
    """Patches appliqués, relus sur les lignes « REMARKS patch NOM SEG:NUM » du `.psf` (M7.2b) :
    (nom, numéro de résidu). Une ligne mal formée, ou un patch d'un autre segment que `segment`,
    lève `StructureFormatError` nommée."""
    return _patches(psf, segment)


def _patches(psf: PsfFile, segment: str) -> tuple[tuple[str, int], ...]:
    found: list[tuple[str, int]] = []
    for remark in psf.remarks:
        words = remark.split()
        if words[1:2] != ["patch"]:
            continue
        if len(words) != 4 or words[3].count(":") != 1:
            raise _error(f"ligne « {remark} » : forme « REMARKS patch NOM SEG:NUM » attendue")
        seg, number = words[3].split(":")
        if seg != segment or not number.isdecimal():
            raise _error(f"ligne « {remark} » : segment {seg!r} ou numéro {number!r} inattendu")
        found.append((words[2], int(number)))
    return tuple(found)


def _coverage(psf: PsfFile, prm: PrmEntries) -> ParameterCoverage:
    counts: dict[str, dict[Match, int]] = {}
    absent: list[str] = []
    wildcard: set[str] = set()
    for section, (prm_section, label) in PSF_TO_PRM.items():
        tally = dict.fromkeys(Match, 0)
        for term in psf.terms[section]:
            types = tuple(psf.atoms[i - 1].atom_type for i in term)
            match = prm.lookup(prm_section, types)
            if section in SYMMETRIC and types[::-1] < types:
                # même terme lu dans les deux sens : types et atomes retournés ensemble
                types, term = types[::-1], tuple(term)[::-1]
            tally[match] += 1
            text = f"{label} {' '.join(types)}"
            if match is Match.ABSENT:
                atoms = " ".join(f"{psf.key(i)[0]}:{psf.key(i)[1]}" for i in term)
                absent.append(f"{text} ({atoms})")
            elif match is Match.WILDCARD_ONLY:
                wildcard.add(text)
        counts[label] = tally
    present = sorted({atom.atom_type for atom in psf.atoms})
    absent += [f"non lié {t} (aucune ligne NONBONDED)" for t in present if t not in prm.nonbonded]
    nbfix = [
        f"{a}–{b} (.prm l. {line})" for (a, b), line in prm.nbfix if a in present and b in present
    ]
    return ParameterCoverage(
        counts=counts,
        absent=tuple(absent),
        wildcard_only=tuple(sorted(wildcard)),
        types_with_14=tuple(t for t in present if prm.nonbonded.get(t, (False, 0))[0]),
        nbfix=tuple(nbfix),
    )


def readback(psf: PsfFile, prm: PrmEntries, element_of: Callable[[Decimal], str]) -> PsfReadback:
    """Relit le `.psf` ; plus d'un segment : `UnsupportedFeatureError` (Q-M7.2b.0-7)."""
    if not psf.atoms:
        raise _error("aucun atome relu")
    segments = sorted({atom.segment for atom in psf.atoms})
    if len(segments) != 1:
        raise UnsupportedFeatureError(
            f"{SINGLE_SEGMENT} : {len(segments)} segments relus dans le .psf "
            f"({', '.join(segments)})"
        )
    segment = segments[0]
    residues: dict[int, str] = {}
    for atom in psf.atoms:
        if residues.setdefault(atom.residue_number, atom.residue_name) != atom.residue_name:
            raise _error(f"résidu {atom.residue_number} relu sous deux noms")
    numbers = list(residues)
    if numbers != list(range(1, len(numbers) + 1)):
        raise _error(f"numéros de résidus {numbers} : consécutifs depuis 1 attendus")
    elements = {i: element_of(atom.mass) for i, atom in enumerate(psf.atoms, start=1)}
    heavy = {i: e for i, e in elements.items() if e != HYDROGEN}
    bonds = {frozenset(term) for term in psf.terms["NBOND"]}
    index = {psf.key(i): i for i in range(1, len(psf.atoms) + 1)}

    def end(position: int, anchor: str) -> TerminalGroup | None:
        a, b = index.get((position, anchor)), index.get((position, BACKBONE_CA))
        if a is None or b is None or a not in heavy or b not in heavy:
            return None
        return terminal_group(heavy, bonds, a, b)

    backbone = 0
    disulfides: list[tuple[int, int]] = []
    for bond in bonds:
        a, b = sorted(bond)
        (ra, na), (rb, nb) = psf.key(a), psf.key(b)
        pair = {(ra, na), (rb, nb)}
        if any((r, BACKBONE_C) in pair and (r + 1, BACKBONE_N) in pair for r in (ra, rb)):
            backbone += 1
        if ra != rb and elements[a] == elements[b] == DISULFIDE_ELEMENT:
            disulfides.append((min(ra, rb), max(ra, rb)))
    charges: dict[int, Decimal] = {}
    counts: dict[int, int] = {}
    for atom in psf.atoms:
        charges[atom.residue_number] = charges.get(atom.residue_number, Decimal(0)) + atom.charge
        counts[atom.residue_number] = counts.get(atom.residue_number, 0) + 1
    return PsfReadback(
        segment=segment,
        residues=tuple(residues.items()),
        patches=_patches(psf, segment),
        atom_counts=counts,
        residue_charges=charges,
        net_charge=psf.net_charge,
        atom_count=len(psf.atoms),
        heavy_atom_count=len(heavy),
        backbone_bonds=backbone,
        disulfides=tuple(sorted(disulfides)),
        cmap_terms=len(psf.terms["NCRTERM"]),
        n_end=end(1, BACKBONE_N),
        c_end=end(len(numbers), BACKBONE_C),
        coverage=_coverage(psf, prm),
    )
