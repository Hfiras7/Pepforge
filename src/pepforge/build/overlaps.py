"""Chevauchements intrachaîne d'un peptide hydrogéné (module 5, M5.3).

Règles de `residues/data/steric_overlap.yaml`, arrêtées par Firas le 4 décembre 2026
(Q-M5.3-1 à 8) :

- chevauchement d'une paire = r1 + r2 − d (calcul par paires, pas une équation des
  articles ; ni mesure par points ni occlusion OneDotEach : limitation écrite) ;
- rayons de Williams et al. 2018, tableau II, colonne noyau ;
- paires séparées par trois liaisons ou moins exclues (Word et al. 1999a p. 1714) ;
- paire H polaire – accepteur : en chevauchement au-delà de 0,6 Å, 0,8 Å pour un pont salin
  (Word 1999a p. 1715) ; donneur, accepteur et charges suivent la protonation du module 2 ;
- autre paire : chevauchement sérieux à partir de 0,4 Å (Word 1999a p. 1718).

La topologie ne vient jamais des distances : liaisons du CCD versionné dans un résidu,
porteur de chaque hydrogène attendu (`expected_hydrogens`), liaison peptidique C(i−1)–N(i)
des sites (`ResidueSite.previous`) et ponts disulfure du peptide. Un contact court n'est donc
jamais pris pour une liaison. Un atome que la topologie ne connaît pas est un problème
rapporté, jamais ignoré.
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass, field

from pepforge.build.hydrogens import ResidueSite
from pepforge.core.protonation import C_TERMINUS_SITE, N_TERMINUS_SITE, ProtonationResult
from pepforge.core.structure import Atom
from pepforge.exceptions import ReferenceDataError, StructureError
from pepforge.residues.hydrogens import (
    CcdGeometry,
    HydrogenRules,
    expected_hydrogens,
    load_ccd_geometry,
    load_hydrogen_rules,
)
from pepforge.residues.steric import STERIC_OVERLAP, StericOverlapRules, load_steric_overlap

HYDROGEN = "H"
HISTIDINE = "HIS"


@dataclass(frozen=True)
class OverlapPair:
    """Paire jugée (séparée par plus de liaisons que la borne d'exclusion)."""

    first: str
    second: str
    distance: float
    overlap: float
    bonds: int | None
    """Séparation en liaisons, exacte pour la première séparation jugée
    (`excluded_bond_separation` + 1), `None` au-delà (ou sans chemin)."""

    reported_limit: int
    """Première séparation jugée : `bonds` au-delà est rapporté « > reported_limit »."""

    hydrogen_bond_limit: float | None
    """Limite de la paire H polaire – accepteur (0,6 ou 0,8 Å), `None` pour une autre paire."""

    serious: bool

    @property
    def label(self) -> str:
        return f"{self.first}–{self.second}"

    def describe(self) -> str:
        bonds = f"> {self.reported_limit}" if self.bonds is None else str(self.bonds)
        kind = (
            f", liaison H jugée au-delà de {self.hydrogen_bond_limit:.1f} Å"
            if self.hydrogen_bond_limit is not None
            else ""
        )
        return (
            f"{self.label} : {self.overlap:.2f} Å (d {self.distance:.2f} Å, {bonds} liaisons{kind})"
        )


@dataclass(frozen=True)
class OverlapReport:
    """Résultat du calcul : paires en chevauchement, pire paire, problèmes de topologie."""

    serious: tuple[OverlapPair, ...]
    worst: OverlapPair | None
    judged_pairs: int
    problems: tuple[str, ...]
    comparison: str
    rules: StericOverlapRules = field(repr=False)


def _label(atom: Atom) -> str:
    return f"{atom.residue_id.label()}:{atom.name}"


def _site_at(
    amino: Sequence[ResidueSite], position: int, what: str, problems: Sequence[str]
) -> ResidueSite:
    """Site d'acide aminé à la position `position` (1 = premier), ou erreur nommée (R4) :
    jamais une `IndexError` (protonation ou pont qui ne correspond pas aux sites). Les
    problèmes de topologie déjà relevés sont repris dans le message (R3)."""
    if not 1 <= position <= len(amino):
        raise StructureError(
            f"{what} : position {position} hors des {len(amino)} résidu(s) du peptide ; "
            "topologie des chevauchements non construite" + _already_found(problems)
        )
    return amino[position - 1]


def _already_found(problems: Sequence[str]) -> str:
    return " ; problèmes déjà relevés : " + " ; ".join(problems) if problems else ""


def _compare(value: float, bound: float, comparison: str) -> bool:
    return value >= bound if comparison == ">=" else value > bound


class _Topology:
    """Graphe des liaisons et classes des atomes d'un peptide hydrogéné."""

    def __init__(
        self,
        atoms: Sequence[Atom],
        sites: Sequence[ResidueSite],
        protonation: ProtonationResult,
        rules: StericOverlapRules,
        hydrogen_rules: HydrogenRules,
        ccd: CcdGeometry,
    ) -> None:
        self.atoms = atoms
        self.rules = rules
        self.problems: list[str] = []
        self.graph: dict[int, set[int]] = {i: set() for i in range(len(atoms))}
        self.radius_class: dict[int, str] = {}
        self.acceptor: set[int] = set()
        self.charge: dict[int, int] = {}
        index: dict[str, dict[str, int]] = {}
        for i, atom in enumerate(atoms):
            residue = index.setdefault(atom.residue_id.label(), {})
            if atom.name in residue:
                self.problems.append(f"{_label(atom)} : atome en double")
            residue[atom.name] = i
        known = {site.label for site in sites}
        for label in index:
            if label not in known:
                self.problems.append(f"{label} : résidu hors des sites du peptide")
        aromatic: set[int] = set()
        protonated_his: set[int] = set()
        for site in sites:
            residue = index.get(site.label, {})
            comp = ccd.get(site.role.comp_id)
            if comp is None:
                raise ReferenceDataError(
                    f"{site.role.comp_id} : composant absent du CCD versionné, topologie inconnue"
                )
            expected = expected_hydrogens(site.role, hydrogen_rules, ccd)
            parents = {h.name: h.parent for h in expected}
            for name, i in residue.items():
                if atoms[i].element.upper() == HYDROGEN:
                    if name not in parents:
                        self.problems.append(f"{site.label}:{name} : hydrogène non attendu")
                        continue
                    parent = residue.get(parents[name])
                    if parent is None:
                        self.problems.append(f"{site.label}:{name} : porteur absent")
                        continue
                    self._bond(i, parent)
                elif name not in comp.atoms or comp.atoms[name].element == HYDROGEN:
                    self.problems.append(f"{site.label}:{name} : atome hors du CCD versionné")
                elif comp.atoms[name].aromatic:
                    aromatic.add(i)
            for first, second in comp.bonds:
                if first in residue and second in residue:
                    if HYDROGEN in (comp.atoms[first].element, comp.atoms[second].element):
                        continue
                    self._bond(residue[first], residue[second])
            if site.previous is not None:
                carbon = index.get(site.previous, {}).get("C")
                nitrogen = residue.get("N")
                if carbon is None or nitrogen is None:
                    self.problems.append(
                        f"{site.previous}–{site.label} : liaison peptidique sans C ou sans N"
                    )
                else:
                    self._bond(carbon, nitrogen)
            if site.role.comp_id == HISTIDINE:
                for name in rules.his_ring_nitrogens:
                    i_n = residue.get(name)
                    if i_n is None:
                        continue
                    if any(h.parent == name for h in expected):
                        protonated_his.add(i_n)
        amino = [s for s in sites if not s.role.cap]
        for position1, position2 in protonation.peptide.disulfides:
            what = f"pont disulfure {position1}–{position2}"
            sg1 = index.get(_site_at(amino, position1, what, self.problems).label, {}).get("SG")
            sg2 = index.get(_site_at(amino, position2, what, self.problems).label, {}).get("SG")
            if sg1 is None or sg2 is None:
                self.problems.append(f"pont disulfure {position1}–{position2} : SG absent")
            else:
                self._bond(sg1, sg2)
        self._charges(protonation, amino, index)
        for i, atom in enumerate(atoms):
            element = atom.element.upper()
            if element == HYDROGEN:
                parents_of = [atoms[p] for p in self.graph[i]]
                if len(parents_of) != 1:
                    self.radius_class[i] = HYDROGEN
                    continue
                parent_index = next(iter(self.graph[i]))
                if parents_of[0].element.upper() in rules.polar_hydrogen_parents:
                    self.radius_class[i] = "H_polar"
                elif parent_index in aromatic:
                    self.radius_class[i] = "H_aromatic"
                else:
                    self.radius_class[i] = HYDROGEN
                continue
            if element == "C":
                if i in aromatic:
                    self.radius_class[i] = "C_aromatic"
                elif self._carbonyl(i):
                    self.radius_class[i] = rules.carbonyl_carbon
                else:
                    self.radius_class[i] = "C"
            else:
                self.radius_class[i] = element
            if element in rules.acceptor_elements or (
                atom.residue_name == HISTIDINE
                and atom.name in rules.his_ring_nitrogens
                and i not in protonated_his
            ):
                self.acceptor.add(i)

    def _bond(self, first: int, second: int) -> None:
        self.graph[first].add(second)
        self.graph[second].add(first)

    def _carbonyl(self, i: int) -> bool:
        """C lié à un O sans hydrogène dont il est le seul voisin (C=O, carboxylate)."""
        for n in self.graph[i]:
            if self.atoms[n].element.upper() == "O" and self.graph[n] == {i}:
                return True
        return False

    def _charges(
        self,
        protonation: ProtonationResult,
        amino: Sequence[ResidueSite],
        index: dict[str, dict[str, int]],
    ) -> None:
        for assignment in protonation.assignments:
            if assignment.charge == 0:
                continue
            names = self.rules.charged_group_atoms.get(assignment.group)
            if names is None:
                raise ReferenceDataError(
                    f"{STERIC_OVERLAP} : groupe chargé {assignment.group!r} sans atomes "
                    "(hydrogen_bond.charged_group_atoms)"
                )
            what = f"état {assignment.state!r} du site {assignment.site!r}"
            if assignment.site == N_TERMINUS_SITE:
                site = _site_at(amino, 1, what, self.problems)
            elif assignment.site == C_TERMINUS_SITE:
                site = _site_at(amino, len(amino), what, self.problems)
            else:
                if not (assignment.site.isascii() and assignment.site.isdecimal()):
                    raise StructureError(
                        f"{what} : site de protonation inconnu, aucun résidu du peptide ne le "
                        "porte ; topologie des chevauchements non construite"
                        + _already_found(self.problems)
                    )
                site = _site_at(amino, int(assignment.site), what, self.problems)
            residue = index.get(site.label, {})
            for name in names:
                if name in residue:
                    self.charge[residue[name]] = assignment.charge

    def separation(self, start: int, limit: int) -> dict[int, int]:
        seen = {start: 0}
        queue = deque([start])
        while queue:
            k = queue.popleft()
            if seen[k] >= limit:
                continue
            for n in self.graph[k]:
                if n not in seen:
                    seen[n] = seen[k] + 1
                    queue.append(n)
        return seen

    def hydrogen_bond_limit(self, first: int, second: int) -> float | None:
        for hydrogen, other in ((first, second), (second, first)):
            if self.radius_class.get(hydrogen) == "H_polar" and other in self.acceptor:
                parent = next(iter(self.graph[hydrogen]))
                salt = self.charge.get(parent, 0) > 0 and self.charge.get(other, 0) < 0
                return self.rules.salt_link_limit if salt else self.rules.hbond_limit
        return None


def steric_overlaps(
    atoms: Sequence[Atom],
    sites: Sequence[ResidueSite],
    protonation: ProtonationResult,
    *,
    comparison: str | None = None,
    rules: StericOverlapRules | None = None,
) -> OverlapReport:
    """Paires en chevauchement sérieux d'un peptide hydrogéné, et pire paire jugée.

    `comparison` remplace la lecture de la borne (« >= » ou « > ») : sert seulement à comparer
    les deux lectures des sources (Q-M5.3-1) ; par défaut, celle des données.
    """
    rules = rules or load_steric_overlap()
    comparison = comparison or rules.serious_comparison
    if comparison not in (">=", ">"):
        raise ReferenceDataError(f"comparaison {comparison!r} inconnue (>= ou >)")
    topology = _Topology(
        atoms, sites, protonation, rules, load_hydrogen_rules(), load_ccd_geometry()
    )
    if topology.problems:
        # R3, R5 : les problèmes de topologie sont rapportés avant toute lecture de rayon ;
        # aucune paire n'est jugée sur un graphe incomplet.
        return OverlapReport(
            serious=(),
            worst=None,
            judged_pairs=0,
            problems=tuple(topology.problems),
            comparison=comparison,
            rules=rules,
        )
    radii: dict[int, float] = {}
    for i, radius_class in topology.radius_class.items():
        radii[i] = rules.radius(radius_class)
    excluded = rules.excluded_bond_separation
    reported = excluded + 1
    serious: list[OverlapPair] = []
    worst: OverlapPair | None = None
    judged = 0
    for i, first in enumerate(atoms):
        near = topology.separation(i, reported)
        for j in range(i + 1, len(atoms)):
            bonds = near.get(j)
            if bonds is not None and bonds <= excluded:
                continue
            second = atoms[j]
            judged += 1
            distance = math.dist((first.x, first.y, first.z), (second.x, second.y, second.z))
            overlap = radii[i] + radii[j] - distance
            limit = topology.hydrogen_bond_limit(i, j)
            is_serious = (
                _compare(overlap, limit, rules.hbond_comparison)
                if limit is not None
                else _compare(overlap, rules.serious_overlap, comparison)
            )
            pair = OverlapPair(
                _label(first),
                _label(second),
                distance,
                overlap,
                bonds,
                reported,
                limit,
                is_serious,
            )
            if is_serious:
                serious.append(pair)
            if worst is None or overlap > worst.overlap:
                worst = pair
    serious.sort(key=lambda p: (-p.overlap, p.label))
    return OverlapReport(
        serious=tuple(serious),
        worst=worst,
        judged_pairs=judged,
        problems=tuple(topology.problems),
        comparison=comparison,
        rules=rules,
    )
