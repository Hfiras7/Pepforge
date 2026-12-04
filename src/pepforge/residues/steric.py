"""Données des chevauchements intrachaîne (module 5, M5.3) : `data/steric_overlap.yaml`.

Rayons de van der Waals (Williams et al. 2018, tableau II, colonne noyau), borne du
chevauchement sérieux, paires exclues et règle des liaisons H (Word et al. 1999a), chacun avec
sa source. Le chargement vérifie la présence de chaque valeur et de chaque source : une donnée
absente lève `ReferenceDataError`, jamais une valeur par défaut.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import read_data_file

STERIC_OVERLAP = "steric_overlap.yaml"

RADIUS_CLASSES = ("H", "H_aromatic", "H_polar", "C", "C_aromatic", "N", "O", "S")
"""Classes de rayon exigées : celles des atomes d'un peptide construit (vingt standards, ACE,
NH2, NME). Les autres éléments lus (P, Se) sont conservés tels quels."""

COMPARISONS = (">=", ">")


@dataclass(frozen=True)
class StericOverlapRules:
    """Règles de `steric_overlap.yaml`, telles que lues."""

    radii: Mapping[str, float]
    radii_source: str
    carbonyl_carbon: str
    aromatic_rule: str
    polar_hydrogen_parents: frozenset[str]
    polar_hydrogen_source: str
    radii_deviations: tuple[str, ...]
    overlap_rule: str
    serious_overlap: float
    serious_comparison: str
    serious_source: str
    serious_inconsistency: str
    excluded_bond_separation: int
    excluded_bond_separation_source: str
    hbond_limit: float
    salt_link_limit: float
    hbond_comparison: str
    hbond_source: str
    acceptor_elements: frozenset[str]
    his_ring_nitrogens: frozenset[str]
    acceptor_source: str
    aromatic_faces: str
    donor_source: str
    salt_link_rule: str
    charged_group_atoms: Mapping[str, frozenset[str]]

    def radius(self, radius_class: str) -> float:
        value = self.radii.get(radius_class)
        if value is None:
            raise ReferenceDataError(
                f"{STERIC_OVERLAP} : aucun rayon pour la classe {radius_class!r}"
            )
        return value


def _text(raw: Any, where: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ReferenceDataError(f"{STERIC_OVERLAP} : {where} absent ou vide")
    return raw.strip()


def _number(raw: Any, where: str) -> float:
    if isinstance(raw, bool) or not isinstance(raw, int | float):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : {where} absent ou non numérique")
    return float(raw)


def _names(raw: Any, where: str) -> frozenset[str]:
    if not isinstance(raw, list) or not raw or not all(isinstance(x, str) for x in raw):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : {where} doit être une liste de noms")
    return frozenset(raw)


def _comparison(raw: Any, where: str) -> str:
    if raw not in COMPARISONS:
        raise ReferenceDataError(
            f"{STERIC_OVERLAP} : {where} doit valoir {' ou '.join(COMPARISONS)}, lu {raw!r}"
        )
    return str(raw)


def parse_steric_overlap(data: Mapping[str, Any]) -> StericOverlapRules:
    """Vérifie et convertit le contenu de `steric_overlap.yaml`."""
    raw_radii = data.get("radii")
    if not isinstance(raw_radii, dict):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : radii absent")
    radii = {str(k): _number(v, f"radii.{k}") for k, v in raw_radii.items()}
    missing = [c for c in RADIUS_CLASSES if c not in radii]
    if missing:
        raise ReferenceDataError(f"{STERIC_OVERLAP} : rayon(s) absent(s) : {', '.join(missing)}")
    if any(v <= 0.0 for v in radii.values()):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : rayon nul ou négatif")
    carbonyl = _text(data.get("carbonyl_carbon"), "carbonyl_carbon")
    if carbonyl not in radii:
        raise ReferenceDataError(f"{STERIC_OVERLAP} : carbonyl_carbon {carbonyl!r} sans rayon")
    _text(data.get("carbonyl_carbon_source"), "carbonyl_carbon_source")
    serious = data.get("serious_overlap")
    if not isinstance(serious, dict):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : serious_overlap absent ou mal formé")
    hbond = data.get("hydrogen_bond")
    if not isinstance(hbond, dict):
        raise ReferenceDataError(f"{STERIC_OVERLAP} : hydrogen_bond absent ou mal formé")
    separation = data.get("excluded_bond_separation")
    if isinstance(separation, bool) or not isinstance(separation, int) or separation < 1:
        raise ReferenceDataError(
            f"{STERIC_OVERLAP} : excluded_bond_separation doit être un entier ≥ 1"
        )
    deviations = data.get("radii_deviations")
    if not isinstance(deviations, list) or not deviations:
        raise ReferenceDataError(f"{STERIC_OVERLAP} : radii_deviations absent")
    groups = hbond.get("charged_group_atoms")
    if not isinstance(groups, dict) or not groups:
        raise ReferenceDataError(f"{STERIC_OVERLAP} : hydrogen_bond.charged_group_atoms absent")
    limit = _number(hbond.get("limit"), "hydrogen_bond.limit")
    salt = _number(hbond.get("salt_link_limit"), "hydrogen_bond.salt_link_limit")
    value = _number(serious.get("value"), "serious_overlap.value")
    if value <= 0.0 or limit <= 0.0 or salt <= 0.0:
        raise ReferenceDataError(f"{STERIC_OVERLAP} : borne nulle ou négative")
    if salt < limit:
        raise ReferenceDataError(
            f"{STERIC_OVERLAP} : salt_link_limit ({salt}) inférieure à limit ({limit}) : "
            "Word 1999a p. 1715 donne la plus grande limite aux ponts salins"
        )
    return StericOverlapRules(
        radii=MappingProxyType(radii),
        radii_source=_text(data.get("radii_source"), "radii_source"),
        carbonyl_carbon=carbonyl,
        aromatic_rule=_text(data.get("aromatic_rule"), "aromatic_rule"),
        polar_hydrogen_parents=_names(data.get("polar_hydrogen_parents"), "polar_hydrogen_parents"),
        polar_hydrogen_source=_text(data.get("polar_hydrogen_source"), "polar_hydrogen_source"),
        radii_deviations=tuple(_text(d, "radii_deviations") for d in deviations),
        overlap_rule=_text(data.get("overlap_rule"), "overlap_rule"),
        serious_overlap=value,
        serious_comparison=_comparison(serious.get("comparison"), "serious_overlap.comparison"),
        serious_source=_text(serious.get("source"), "serious_overlap.source"),
        serious_inconsistency=_text(serious.get("inconsistency"), "serious_overlap.inconsistency"),
        excluded_bond_separation=separation,
        excluded_bond_separation_source=_text(
            data.get("excluded_bond_separation_source"), "excluded_bond_separation_source"
        ),
        hbond_limit=limit,
        salt_link_limit=salt,
        hbond_comparison=_comparison(hbond.get("comparison"), "hydrogen_bond.comparison"),
        hbond_source=_text(hbond.get("source"), "hydrogen_bond.source"),
        acceptor_elements=_names(hbond.get("acceptor_elements"), "acceptor_elements"),
        his_ring_nitrogens=_names(hbond.get("his_ring_nitrogens"), "his_ring_nitrogens"),
        acceptor_source=_text(hbond.get("acceptor_source"), "acceptor_source"),
        aromatic_faces=_text(hbond.get("aromatic_faces"), "aromatic_faces"),
        donor_source=_text(hbond.get("donor_source"), "donor_source"),
        salt_link_rule=_text(hbond.get("salt_link_rule"), "salt_link_rule"),
        charged_group_atoms=MappingProxyType(
            {str(k): _names(v, f"charged_group_atoms.{k}") for k, v in groups.items()}
        ),
    )


@lru_cache(maxsize=1)
def load_steric_overlap() -> StericOverlapRules:
    """`steric_overlap.yaml`, lu une fois."""
    return parse_steric_overlap(read_data_file(STERIC_OVERLAP))
