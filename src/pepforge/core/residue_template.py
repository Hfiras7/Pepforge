"""Template d'un résidu non standard : la chimie du fragment, jamais sa paramétrisation.

Un `ResidueTemplate` décrit un fragment destiné à remplacer un résidu dans un
peptide (étape 11B) : ses atomes, ses liaisons, les deux atomes d'ancrage par
lesquels il se greffe au squelette, les atomes qui partent au greffage, sa
charge nette et ses centres stéréogènes déclarés.

Trois règles tiennent le module, dans la continuité de `core.peptide`.

1. **Aucun paramètre de champ de force.** Pas de type d'atome, pas de charge
   partielle, pas de constante de force, pas de nom de `RESI` : seulement des
   éléments, des liaisons, des charges formelles entières et des noms d'atomes.
   La traduction vers une nomenclature de champ de force reste à
   `pepforge.forcefields` (étape 11C). `tests/test_residue_template.py` le
   vérifie.
2. **Rien n'est deviné.** Les ancrages, les atomes partants, la charge nette et
   les centres stéréogènes sont **déclarés** par l'appelant. Le module vérifie
   la cohérence interne de ces déclarations (existence des atomes, connexité,
   somme des charges formelles) et refuse par `PeptideModelError` ce qui ne
   tient pas ; il ne complète jamais une déclaration absente.
3. **Immuabilité**, comme `Peptide` : toutes les structures sont `frozen`.

La **longueur** du nom de résidu n'est pas jugée ici : c'est une propriété des
fichiers écrits (colonnes du `.pdb`, mesurée sur le psfgen figé en M11.0), donc
elle appartient à `pepforge.engines`, qui la lit dans ses fichiers de données et
refuse un nom trop long à l'écriture (`engines/psfgen.py`). `core` ne connaît
aucun moteur et ne porte aucune valeur numérique.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field
from enum import StrEnum

from pepforge.core.peptide import _ReadOnlyMetadata
from pepforge.exceptions import PeptideModelError

_ATOM_NAME = re.compile(r"[A-Z][A-Z0-9']{0,3}")
"""Nom d'atome : lettre majuscule puis au plus trois caractères.

Forme du PDB et du CCD (quatre colonnes), employée telle quelle par `core.structure`
et par les fichiers de topologie. L'apostrophe est admise (atomes de nucléotides du
CCD, par exemple `C5'`)."""

_RESIDUE_CODE = re.compile(r"[A-Z0-9_]+")
"""Même forme que dans `core.peptide` : la longueur n'est pas jugée ici (voir le
docstring du module)."""

_ELEMENT = re.compile(r"[A-Z][a-z]?")


class AnchorSite(StrEnum):
    """Côté du squelette par lequel le fragment se lie à ses voisins."""

    N = "n"
    """Côté N-terminal : l'atome d'ancrage porte la liaison vers le résidu précédent."""

    C = "c"
    """Côté C-terminal : l'atome d'ancrage porte la liaison vers le résidu suivant."""


class BondOrder(StrEnum):
    """Ordre d'une liaison du fragment, en forme de Kekulé.

    Il n'existe **aucun** ordre « aromatique » : l'aromaticité est une perception
    d'un programme de chimie, pas une donnée du fragment. Un fragment dont la
    lecture perçoit des liaisons aromatiques est écrit ici sous sa forme de
    Kekulé, et la perception est relevée par le lecteur (`io.fragment`).
    """

    SINGLE = "single"
    DOUBLE = "double"
    TRIPLE = "triple"


class StereoTag(StrEnum):
    """Sens de rotation déclaré pour un centre stéréogène.

    Le sens se lit en regardant le centre depuis son **premier** voisin déclaré,
    les trois autres étant parcourus dans l'ordre de la déclaration. C'est la
    convention des étiquettes `@`/`@@` de SMILES. Aucune lettre R ou S n'est
    employée : une lettre CIP est une perception, et PepForge juge la chiralité
    au signe du volume orienté (M4.2b, M9.3.1).
    """

    CLOCKWISE = "clockwise"
    COUNTERCLOCKWISE = "counterclockwise"


def _check_atom_name(value: object, what: str) -> str:
    if not isinstance(value, str) or _ATOM_NAME.fullmatch(value) is None:
        raise PeptideModelError(
            f"{what} : nom d'atome mal formé {value!r} (une majuscule puis au plus trois "
            "caractères, comme « CA » ou « HG1 »)"
        )
    return value


@dataclass(frozen=True)
class TemplateAtom:
    """Atome du fragment : élément, charge formelle, hydrogènes comptés.

    `formal_charge` est la charge **formelle entière** de l'atome, jamais une
    charge partielle de champ de force.
    """

    name: str
    element: str
    formal_charge: int = 0

    def __post_init__(self) -> None:
        _check_atom_name(self.name, "TemplateAtom")
        if not isinstance(self.element, str) or _ELEMENT.fullmatch(self.element) is None:
            raise PeptideModelError(
                f"TemplateAtom {self.name} : élément mal formé {self.element!r} "
                "(symbole chimique, comme « C » ou « Se »)"
            )
        if isinstance(self.formal_charge, bool) or not isinstance(self.formal_charge, int):
            raise PeptideModelError(
                f"TemplateAtom {self.name} : charge formelle {self.formal_charge!r} "
                "invalide (entier attendu)"
            )


@dataclass(frozen=True)
class TemplateBond:
    """Liaison entre deux atomes du fragment, dans sa forme de Kekulé."""

    first: str
    second: str
    order: BondOrder

    def __post_init__(self) -> None:
        _check_atom_name(self.first, "TemplateBond")
        _check_atom_name(self.second, "TemplateBond")
        if self.first == self.second:
            raise PeptideModelError(
                f"TemplateBond : liaison d'un atome sur lui-même ({self.first})"
            )
        if not isinstance(self.order, BondOrder):
            raise PeptideModelError(
                f"TemplateBond {self.first}–{self.second} : ordre {self.order!r} invalide"
            )

    @property
    def pair(self) -> frozenset[str]:
        """Les deux extrémités, sans ordre : deux liaisons de même paire sont un doublon."""
        return frozenset((self.first, self.second))


@dataclass(frozen=True)
class TemplateAnchor:
    """Point de greffage du fragment sur le squelette, déclaré, jamais deviné.

    `atom` porte la liaison de jonction vers le résidu voisin. `leaving` nomme
    les atomes du fragment **retirés au greffage** de ce côté : l'hydrogène d'une
    amine, le `OXT` et son hydrogène d'un acide libre. Les atomes partants d'un
    ancrage forment un ensemble accroché à `atom` (vérifié par `ResidueTemplate`),
    et ce sont des atomes du fragment comme les autres, pas une convention de nom.
    """

    site: AnchorSite
    atom: str
    leaving: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.site, AnchorSite):
            raise PeptideModelError(f"TemplateAnchor : site {self.site!r} invalide")
        _check_atom_name(self.atom, f"TemplateAnchor {self.site}")
        for name in self.leaving:
            _check_atom_name(name, f"TemplateAnchor {self.site} (atome partant)")
        if len(set(self.leaving)) != len(self.leaving):
            raise PeptideModelError(
                f"TemplateAnchor {self.site} : atome partant déclaré deux fois "
                f"({', '.join(sorted(self.leaving))})"
            )
        if self.atom in self.leaving:
            raise PeptideModelError(
                f"TemplateAnchor {self.site} : l'atome d'ancrage {self.atom} ne peut pas "
                "être un atome partant"
            )


@dataclass(frozen=True)
class StereoCenter:
    """Centre stéréogène déclaré : l'atome, l'ordre de ses voisins, le sens.

    Les voisins sont donnés dans l'ordre auquel se rapporte `tag` ; la
    déclaration est donc lisible sans connaître l'ordre interne d'une
    bibliothèque tierce.

    **Trois ou quatre voisins.** Quatre pour un carbone tétraédrique ; trois pour
    un centre **pyramidal** dont la quatrième position est un doublet non liant —
    l'azote substitué d'un résidu aza en est un (il porte trois substituants et un
    doublet, donc il est formellement stéréogène), le soufre d'un sulfoxyde aussi.
    Un échange de deux voisins inverse le sens dans les deux cas.
    """

    atom: str
    neighbors: tuple[str, ...]
    tag: StereoTag

    def __post_init__(self) -> None:
        _check_atom_name(self.atom, "StereoCenter")
        for name in self.neighbors:
            _check_atom_name(name, f"StereoCenter {self.atom} (voisin)")
        if len(self.neighbors) not in (3, 4):
            raise PeptideModelError(
                f"StereoCenter {self.atom} : {len(self.neighbors)} voisins déclarés "
                "(trois pour un centre pyramidal à doublet, quatre pour un centre "
                "tétraédrique, dans l'ordre auquel se rapporte le sens)"
            )
        if len(set(self.neighbors)) != len(self.neighbors):
            raise PeptideModelError(
                f"StereoCenter {self.atom} : voisin déclaré deux fois ({', '.join(self.neighbors)})"
            )
        if self.atom in self.neighbors:
            raise PeptideModelError(f"StereoCenter {self.atom} : l'atome est son propre voisin")
        if not isinstance(self.tag, StereoTag):
            raise PeptideModelError(f"StereoCenter {self.atom} : sens {self.tag!r} invalide")


@dataclass(frozen=True)
class ResidueTemplate:
    """Fragment chimique prêt à être greffé, avec ses ancrages déclarés.

    Les invariants vérifiés à la construction sont **structurels** : ils ne
    supposent aucune chimie au-delà de ce qui est écrit. Un fragment dont la
    valence est incohérente est refusé à la **lecture** (`io.fragment`, qui lève
    `FragmentChemistryError`, une `ChemistryError`), pas ici : `core` ne porte
    aucun modèle de valence.
    """

    code: str
    """Nom du résidu, en majuscules. Sa longueur est jugée à l'écriture (voir le module)."""

    label: str
    """Libellé lisible en français."""

    atoms: tuple[TemplateAtom, ...]
    bonds: tuple[TemplateBond, ...]
    anchors: tuple[TemplateAnchor, ...]
    net_charge: int
    """Charge nette **déclarée** du fragment tel qu'il est écrit, avant greffage."""

    stereo_centers: tuple[StereoCenter, ...] = ()
    provenance: Mapping[str, str] = field(default_factory=dict, compare=False)
    """D'où vient le fragment : format lu, chaîne d'entrée, version de la
    bibliothèque de lecture. Recopié dans le rapport, jamais interprété.

    En **lecture seule** après construction, comme `Peptide.metadata`, et exclu de
    l'égalité : deux templates identiques lus de deux façons restent égaux, et la
    provenance écrite dans le rapport ne peut pas être réécrite après coup.
    """

    def __post_init__(self) -> None:
        if not isinstance(self.code, str) or _RESIDUE_CODE.fullmatch(self.code) is None:
            raise PeptideModelError(
                f"ResidueTemplate : code {self.code!r} mal formé (majuscules, chiffres "
                "et soulignés)"
            )
        if not isinstance(self.label, str) or not self.label.strip():
            raise PeptideModelError(f"ResidueTemplate {self.code} : libellé vide")
        if not self.atoms:
            raise PeptideModelError(f"ResidueTemplate {self.code} : aucun atome")
        names = [atom.name for atom in self.atoms]
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : nom d'atome en double ({', '.join(duplicates)})"
            )
        known = set(names)
        self._check_bonds(known)
        self._check_anchors(known)
        self._check_stereo(known)
        if isinstance(self.net_charge, bool) or not isinstance(self.net_charge, int):
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : charge nette {self.net_charge!r} invalide "
                "(entier attendu)"
            )
        formal = sum(atom.formal_charge for atom in self.atoms)
        if formal != self.net_charge:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : charge nette déclarée {self.net_charge:+d} "
                f"différente de la somme des charges formelles {formal:+d}"
            )
        object.__setattr__(self, "provenance", _ReadOnlyMetadata(self.provenance))

    def _check_bonds(self, known: set[str]) -> None:
        seen: set[frozenset[str]] = set()
        for bond in self.bonds:
            for name in (bond.first, bond.second):
                if name not in known:
                    raise PeptideModelError(
                        f"ResidueTemplate {self.code} : liaison vers l'atome inconnu {name}"
                    )
            if bond.pair in seen:
                raise PeptideModelError(
                    f"ResidueTemplate {self.code} : liaison {bond.first}–{bond.second} "
                    "déclarée deux fois"
                )
            seen.add(bond.pair)
        isolated = sorted(known - {name for bond in self.bonds for name in bond.pair})
        if isolated and len(known) > 1:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : atome sans aucune liaison ({', '.join(isolated)})"
            )
        if not self._connected(known, set()):
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : le fragment n'est pas connexe "
                "(plusieurs molécules dans une même déclaration)"
            )

    def _check_anchors(self, known: set[str]) -> None:
        sites = [anchor.site for anchor in self.anchors]
        if sorted(sites) != [AnchorSite.C, AnchorSite.N]:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : les deux ancrages (côté N et côté C) doivent "
                f"être déclarés exactement une fois (déclaré : {[str(s) for s in sites]})"
            )
        anchor_atoms = {anchor.atom for anchor in self.anchors}
        if len(anchor_atoms) != 2:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : les deux ancrages désignent le même atome "
                f"({self.anchors[0].atom})"
            )
        leaving_all: list[str] = []
        for anchor in self.anchors:
            if anchor.atom not in known:
                raise PeptideModelError(
                    f"ResidueTemplate {self.code} : atome d'ancrage inconnu {anchor.atom} "
                    f"(côté {anchor.site})"
                )
            for name in anchor.leaving:
                if name not in known:
                    raise PeptideModelError(
                        f"ResidueTemplate {self.code} : atome partant inconnu {name} "
                        f"(côté {anchor.site})"
                    )
            leaving_all.extend(anchor.leaving)
            self._check_leaving_hangs_from_anchor(anchor)
        repeated = sorted({name for name in leaving_all if leaving_all.count(name) > 1})
        if repeated:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : atome partant déclaré des deux côtés "
                f"({', '.join(repeated)})"
            )
        if anchor_atoms & set(leaving_all):
            shared = ", ".join(sorted(anchor_atoms & set(leaving_all)))
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : atome d'ancrage déclaré partant ({shared})"
            )
        remaining = known - set(leaving_all)
        if not self._connected(remaining, set(leaving_all)):
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : le retrait des atomes partants coupe le "
                "fragment en plusieurs morceaux"
            )

    def _check_leaving_hangs_from_anchor(self, anchor: TemplateAnchor) -> None:
        """Chaque atome partant tient à l'ancrage par des atomes partants seulement.

        Sans cette règle, « partant » pourrait désigner un atome du cœur du
        fragment : le greffage le retirerait et le squelette serait coupé.
        """
        if not anchor.leaving:
            return
        inside = {anchor.atom, *anchor.leaving}
        reached = {anchor.atom}
        frontier = [anchor.atom]
        while frontier:
            current = frontier.pop()
            for bond in self.bonds:
                if current not in bond.pair:
                    continue
                other = bond.second if bond.first == current else bond.first
                if other in inside and other not in reached:
                    reached.add(other)
                    frontier.append(other)
        detached = sorted(set(anchor.leaving) - reached)
        if detached:
            raise PeptideModelError(
                f"ResidueTemplate {self.code} : atome partant {', '.join(detached)} non relié "
                f"à l'ancrage {anchor.atom} (côté {anchor.site}) par des atomes partants"
            )

    def _check_stereo(self, known: set[str]) -> None:
        seen: set[str] = set()
        for center in self.stereo_centers:
            if center.atom not in known:
                raise PeptideModelError(
                    f"ResidueTemplate {self.code} : centre stéréogène sur l'atome inconnu "
                    f"{center.atom}"
                )
            if center.atom in seen:
                raise PeptideModelError(
                    f"ResidueTemplate {self.code} : centre stéréogène {center.atom} déclaré "
                    "deux fois"
                )
            seen.add(center.atom)
            bonded = set(self.neighbors_of(center.atom))
            for name in center.neighbors:
                if name not in known:
                    raise PeptideModelError(
                        f"ResidueTemplate {self.code} : voisin inconnu {name} au centre "
                        f"stéréogène {center.atom}"
                    )
            if bonded != set(center.neighbors):
                raise PeptideModelError(
                    f"ResidueTemplate {self.code} : les voisins déclarés du centre "
                    f"{center.atom} ({', '.join(center.neighbors)}) ne sont pas ses liaisons "
                    f"({', '.join(sorted(bonded))})"
                )

    def _connected(self, nodes: set[str], removed: set[str]) -> bool:
        if not nodes:
            return True
        start = next(iter(sorted(nodes)))
        reached = {start}
        frontier = [start]
        while frontier:
            current = frontier.pop()
            for bond in self.bonds:
                if current not in bond.pair or bond.pair & removed:
                    continue
                other = bond.second if bond.first == current else bond.first
                if other in nodes and other not in reached:
                    reached.add(other)
                    frontier.append(other)
        return reached == nodes

    def atom(self, name: str) -> TemplateAtom:
        """L'atome nommé, ou `PeptideModelError` s'il n'existe pas."""
        for candidate in self.atoms:
            if candidate.name == name:
                return candidate
        raise PeptideModelError(f"ResidueTemplate {self.code} : atome inconnu {name!r}")

    def neighbors_of(self, name: str) -> tuple[str, ...]:
        """Les voisins liés de l'atome nommé, dans l'ordre des liaisons déclarées."""
        self.atom(name)
        return tuple(
            bond.second if bond.first == name else bond.first
            for bond in self.bonds
            if name in bond.pair
        )

    def anchor(self, site: AnchorSite) -> TemplateAnchor:
        """L'ancrage du côté demandé (toujours présent : vérifié à la construction)."""
        for candidate in self.anchors:
            if candidate.site is site:
                return candidate
        raise PeptideModelError(f"ResidueTemplate {self.code} : aucun ancrage côté {site}")

    @property
    def leaving_atoms(self) -> frozenset[str]:
        """Tous les atomes retirés au greffage, les deux côtés réunis."""
        return frozenset(name for anchor in self.anchors for name in anchor.leaving)

    def grafted_atoms(self) -> Iterator[TemplateAtom]:
        """Les atomes qui restent après greffage, dans l'ordre de déclaration."""
        leaving = self.leaving_atoms
        return (atom for atom in self.atoms if atom.name not in leaving)

    @property
    def grafted_charge(self) -> int:
        """Charge formelle des atomes restants après greffage.

        Calculée depuis les charges formelles déclarées ; elle ne tient pas compte
        des liaisons de jonction créées par le greffage, qui relèvent de 11B.
        """
        return sum(atom.formal_charge for atom in self.grafted_atoms())
