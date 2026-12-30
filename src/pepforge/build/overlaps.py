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
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from pepforge.build.aza import expected_aza_hydrogens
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
            if site.aza is not None:
                # Résidu aza-β³ (étape 11B) : la topologie vient du TEMPLATE versionné, jamais
                # du CCD, qui ne décrira jamais un tel résidu. Aucun atome aromatique n'y est
                # possible (la lecture du fragment refuse toute aromaticité perçue).
                # `elements()` et non les atomes bruts du template : les atomes partants en
                # sont exclus, comme dans `site.aza.bonds()` et dans
                # `pipeline/structure_checks.hydrogens`. Les lire ici au complet faisait que les
                # trois chemins ne s'accordaient pas sur ce qu'est « le template » : un atome
                # nommé comme un atome partant aurait échappé au relevé « atome hors du template
                # versionné » tout en restant sans liaison, donc isolé dans le graphe des
                # chevauchements (revue n° 35 de M11B.1 ; hors d'atteinte aujourd'hui).
                elements = {name: element for name, (element, _) in site.aza.elements().items()}
                aromatics: set[str] = set()
                bonds: tuple[tuple[str, str], ...] = site.aza.bonds()
                expected = expected_aza_hydrogens(site.aza)
                origin = "template versionné"
            else:
                comp = ccd.get(site.role.comp_id)
                if comp is None:
                    raise ReferenceDataError(
                        f"{site.role.comp_id} : composant absent du CCD versionné, "
                        "topologie inconnue"
                    )
                elements = {name: atom.element for name, atom in comp.atoms.items()}
                aromatics = {name for name, atom in comp.atoms.items() if atom.aromatic}
                bonds = tuple(comp.bonds)
                expected = expected_hydrogens(site.role, hydrogen_rules, ccd)
                origin = "CCD versionné"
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
                elif name not in elements or elements[name] == HYDROGEN:
                    self.problems.append(f"{site.label}:{name} : atome hors du {origin}")
                elif name in aromatics:
                    aromatic.add(i)
            for first, second in bonds:
                if first in residue and second in residue:
                    if HYDROGEN in (elements[first], elements[second]):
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


class OverlapJudge:
    """Topologie et règles d'un peptide hydrogéné, construites une fois, puis paires jugées à
    la demande sur des positions données (étape 5R : choix des rotamères sur un sous-ensemble
    de paires). Les positions changent, jamais les atomes : la topologie vient des noms (CCD,
    H attendus, sites), pas des distances, et reste valable quand une chaîne latérale tourne.
    """

    def __init__(
        self,
        atoms: Sequence[Atom],
        sites: Sequence[ResidueSite],
        protonation: ProtonationResult,
        *,
        comparison: str | None = None,
        rules: StericOverlapRules | None = None,
    ) -> None:
        self.rules = rules or load_steric_overlap()
        self.comparison = comparison or self.rules.serious_comparison
        if self.comparison not in (">=", ">"):
            raise ReferenceDataError(f"comparaison {self.comparison!r} inconnue (>= ou >)")
        self.atoms = atoms
        self.topology = _Topology(
            atoms, sites, protonation, self.rules, load_hydrogen_rules(), load_ccd_geometry()
        )
        self.problems = tuple(self.topology.problems)
        self.excluded = self.rules.excluded_bond_separation
        self.reported = self.excluded + 1
        self.radii: dict[int, float] = {}
        if not self.problems:
            for i, radius_class in self.topology.radius_class.items():
                self.radii[i] = self.rules.radius(radius_class)

    @property
    def graph(self) -> dict[int, set[int]]:
        return self.topology.graph

    def separation(self, start: int, limit: int) -> dict[int, int]:
        """Séparation en liaisons depuis `start`, jusqu'à `limit` (topologie des noms)."""
        return self.topology.separation(start, limit)

    def pair(
        self, i: int, j: int, positions: Sequence[tuple[float, float, float]], bonds: int | None
    ) -> OverlapPair:
        """Paire (i, j) jugée sur `positions` ; `bonds` = séparation (None au-delà)."""
        first, second = self.atoms[i], self.atoms[j]
        distance = math.dist(positions[i], positions[j])
        overlap = self.radii[i] + self.radii[j] - distance
        limit = self.topology.hydrogen_bond_limit(i, j)
        is_serious = (
            _compare(overlap, limit, self.rules.hbond_comparison)
            if limit is not None
            else _compare(overlap, self.rules.serious_overlap, self.comparison)
        )
        return OverlapPair(
            _label(first),
            _label(second),
            distance,
            overlap,
            bonds,
            self.reported,
            limit,
            is_serious,
        )

    def serious_among(
        self,
        pairs: Iterable[tuple[int, int]],
        positions: Sequence[tuple[float, float, float]],
    ) -> list[OverlapPair]:
        """Paires sérieuses parmi `pairs` (séparées par plus de liaisons que la borne
        d'exclusion), triées du plus grand chevauchement au plus petit."""
        if self.problems:
            raise StructureError(
                "topologie incomplète, aucune paire jugée : " + " ; ".join(self.problems)
            )
        found: list[OverlapPair] = []
        near: dict[int, dict[int, int]] = {}
        for i, j in pairs:
            if i not in near:
                near[i] = self.separation(i, self.reported)
            bonds = near[i].get(j)
            if bonds is not None and bonds <= self.excluded:
                continue
            pair = self.pair(i, j, positions, bonds)
            if pair.serious:
                found.append(pair)
        found.sort(key=lambda p: (-p.overlap, p.label))
        return found

    def report(self) -> OverlapReport:
        """Toutes les paires du peptide, sur les positions des atomes reçus."""
        if self.problems:
            # R3, R5 : les problèmes de topologie sont rapportés avant toute lecture de rayon ;
            # aucune paire n'est jugée sur un graphe incomplet.
            return OverlapReport(
                serious=(),
                worst=None,
                judged_pairs=0,
                problems=self.problems,
                comparison=self.comparison,
                rules=self.rules,
            )
        atoms = self.atoms
        positions = [(a.x, a.y, a.z) for a in atoms]
        serious: list[OverlapPair] = []
        worst: OverlapPair | None = None
        judged = 0
        for i in range(len(atoms)):
            near = self.separation(i, self.reported)
            for j in range(i + 1, len(atoms)):
                bonds = near.get(j)
                if bonds is not None and bonds <= self.excluded:
                    continue
                judged += 1
                pair = self.pair(i, j, positions, bonds)
                if pair.serious:
                    serious.append(pair)
                if worst is None or pair.overlap > worst.overlap:
                    worst = pair
        serious.sort(key=lambda p: (-p.overlap, p.label))
        return OverlapReport(
            serious=tuple(serious),
            worst=worst,
            judged_pairs=judged,
            problems=self.problems,
            comparison=self.comparison,
            rules=self.rules,
        )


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
    return OverlapJudge(atoms, sites, protonation, comparison=comparison, rules=rules).report()
