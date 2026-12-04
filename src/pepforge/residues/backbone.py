"""Géométrie de construction du squelette (module 5, M5.2.1).

Une seule source de nombres : `data/backbone_geometry.yaml` pour les valeurs internes au
résidu (N–CA, CA–C, C–O, N–CA–C, CA–C–O ; tableau 18.3.2.3, éd. 2012), les règles de
construction et les conformations ; `data/structure_geometry.yaml` pour les valeurs de
jonction (C–N, CA–C–N, O–C–N, C–N–CA), lues par `load_peptide_geometry`, jamais recopiées.

Ces valeurs servent à **construire**, jamais à juger : l'étape A juge une structure avec ses
propres références et ses propres seuils.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import load_default_library, read_data_file
from pepforge.residues.structure_components import (
    PeptideGeometryCriteria,
    load_peptide_geometry,
)

BACKBONE_GEOMETRY = "backbone_geometry.yaml"

INTERNAL_MEASURES = ("n_ca", "ca_c", "c_o", "n_ca_c", "ca_c_o")
"""Valeurs internes au résidu, dans l'ordre du fichier."""

JUNCTION_MEASURES = ("c_n", "ca_c_n", "o_c_n", "c_n_ca")
"""Valeurs de jonction, lues dans `structure_geometry.yaml`."""

GENERAL = "general"
OWN = "own"
FOLLOWING = "following"
CCD_IDEAL = "ccd_ideal"
COVALENT_GEOMETRY = "covalent_geometry"

EXTENDED = "extended"
ALPHA_HELIX = "alpha_helix"


@dataclass(frozen=True)
class BuildValue:
    """Valeur de construction : valeur, écart type de la source, source."""

    value: float
    sigma: float
    source: str


@dataclass(frozen=True)
class Conformation:
    """Dièdres de squelette demandés pour tous les résidus (degrés, convention IUPAC 1970)."""

    key: str
    phi: float
    psi: float
    omega: float
    source: str


@dataclass(frozen=True)
class BackboneGeometry:
    """Valeurs et règles de construction du squelette, avec leurs sources."""

    table_source: str
    edition_concordance: str
    internal: Mapping[str, Mapping[str, BuildValue]]
    rules: Mapping[str, str]
    planarity_sum: float
    planarity_tolerance: float
    oxygen_dihedral: float
    """Dièdre N(i+1)–CA(i)–C(i)–O(i) imposé par la planéité du carbonyle (règle)."""
    conformations: Mapping[str, Conformation]
    junction: PeptideGeometryCriteria
    standard_codes: frozenset[str]
    """Acides aminés standards de la bibliothèque (classe `general` sauf Gly et Pro)."""

    def residue_class(self, code: str) -> str | None:
        """Classe d'un acide aminé standard (`general`, `glycine`, `proline`), `None` sinon.

        Seuls les composants classés par `structure_geometry.yaml` (les vingt standards) ont
        une géométrie de squelette sourcée : HYP, MSE, N-méthylés et aza-β³ n'en ont pas.
        """
        explicit = self.junction.residue_classes.get(code)
        if explicit is not None:
            return explicit
        return GENERAL if code in self.standard_codes else None

    def internal_value(self, measure: str, class_name: str) -> BuildValue:
        """Valeur interne `measure` pour la classe `class_name` (règle déjà appliquée)."""
        values = self.internal.get(class_name)
        if values is None or measure not in values:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : aucune valeur {measure} pour la classe {class_name}"
            )
        return values[measure]

    def junction_value(self, measure: str, class_name: str) -> BuildValue:
        """Valeur de jonction (trans) de `structure_geometry.yaml` pour `class_name`."""
        reference = self.junction.reference(class_name, measure)
        if reference is None:
            reference = self.junction.reference(class_name, f"{measure}_trans")
        if reference is None:
            raise ReferenceDataError(
                f"structure_geometry.yaml : aucune référence {measure} pour la classe {class_name}"
            )
        return BuildValue(reference.value, reference.sigma, reference.source)

    def carbonyl(self, following_class: str) -> dict[str, BuildValue]:
        """C–O et les trois angles du carbonyle C(i), classe du résidu i+1 (règle).

        Vérifie que CA–C–N + O–C–N + CA–C–O vaut `planarity_sum` à `planarity_tolerance`
        près (C plan) ; sinon `ReferenceDataError`, jamais une construction déformée.
        """
        values = {
            "c_o": self.internal_value("c_o", following_class),
            "ca_c_o": self.internal_value("ca_c_o", following_class),
            "ca_c_n": self.junction_value("ca_c_n", following_class),
            "o_c_n": self.junction_value("o_c_n", following_class),
        }
        total = values["ca_c_n"].value + values["o_c_n"].value + values["ca_c_o"].value
        if abs(total - self.planarity_sum) > self.planarity_tolerance:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : classe {following_class}, CA–C–N + O–C–N + CA–C–O = "
                f"{total:.1f}° au lieu de {self.planarity_sum:.1f}° : carbonyle non plan, "
                "construction refusée"
            )
        return values

    def conformation(self, key: str) -> Conformation:
        found = self.conformations.get(key)
        if found is None:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : conformation {key!r} inconnue ; connues : "
                + ", ".join(sorted(self.conformations))
            )
        return found


def _text(raw: Mapping[str, Any], key: str, where: str) -> str:
    value = raw.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : « {where}{key} » absent ou vide")
    return " ".join(value.split())


def _number(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : « {where} » n'est pas un nombre")
    return float(value)


def _section(raw: Mapping[str, Any], key: str, where: str) -> Mapping[str, Any]:
    value = raw.get(key)
    if not isinstance(value, dict) or not value:
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : section « {where}{key} » absente")
    return value


def _internal(raw: Mapping[str, Any], classes: frozenset[str]) -> dict[str, dict[str, BuildValue]]:
    out: dict[str, dict[str, BuildValue]] = {}
    for name, entry in raw.items():
        where = f"internal.{name}"
        if name not in classes:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : classe {name!r} inconnue de structure_geometry.yaml"
            )
        if not isinstance(entry, dict):
            raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : « {where} » mal formé")
        source = _text(entry, "source", f"{where}.")
        unknown = set(entry) - set(INTERNAL_MEASURES) - {"source"}
        if unknown:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : « {where} » mesure(s) inconnue(s) {sorted(unknown)}"
            )
        values: dict[str, BuildValue] = {}
        for measure in INTERNAL_MEASURES:
            pair = entry.get(measure)
            if not isinstance(pair, list) or len(pair) != 2:
                raise ReferenceDataError(
                    f"{BACKBONE_GEOMETRY} : « {where}.{measure} » attendu [valeur, écart type]"
                )
            value = _number(pair[0], f"{where}.{measure}")
            sigma = _number(pair[1], f"{where}.{measure}")
            if value <= 0 or sigma <= 0:
                raise ReferenceDataError(
                    f"{BACKBONE_GEOMETRY} : « {where}.{measure} » valeur ou écart type non positif"
                )
            values[measure] = BuildValue(value, sigma, source)
        out[str(name)] = values
    if GENERAL not in out:
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : classe « general » absente")
    return out


_RULE_CHOICES: Mapping[str, tuple[str, ...]] = MappingProxyType(
    {
        "n_ca": (OWN,),
        "n_ca_c": (OWN,),
        "ca_c": (GENERAL,),
        "carbonyl": (FOLLOWING,),
        "terminal_cap_junction_class": (GENERAL,),
        "free_acid": (CCD_IDEAL,),
        "cap_atoms": (CCD_IDEAL,),
        "side_chains": (CCD_IDEAL,),
        "contact_guard": (COVALENT_GEOMETRY,),
    }
)
"""Règles que le constructeur sait appliquer : toute autre valeur est refusée, jamais ignorée."""

_PLANARITY_KEYS = (
    "carbonyl_oxygen_dihedral",
    "carbonyl_oxygen_dihedral_source",
    "carbonyl_planarity_sum",
    "carbonyl_planarity_tolerance",
    "carbonyl_planarity_tolerance_source",
)


def _rules(raw: Mapping[str, Any]) -> dict[str, str]:
    rules: dict[str, str] = {}
    for key, allowed in _RULE_CHOICES.items():
        value = raw.get(key)
        if value not in allowed:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : règle « rules.{key} » = {value!r}, attendu "
                + " ou ".join(allowed)
            )
        rules[key] = str(value)
    known = set(_RULE_CHOICES) | {f"{k}_source" for k in _RULE_CHOICES} | set(_PLANARITY_KEYS)
    unknown = sorted(str(k) for k in raw if k not in known)
    if unknown:
        raise ReferenceDataError(
            f"{BACKBONE_GEOMETRY} : règle(s) inconnue(s) {unknown} : refusée(s), jamais ignorée(s)"
        )
    for key in raw:
        if key.endswith("_source") and key not in _PLANARITY_KEYS:
            rules[key] = _text(raw, key, "rules.")
    for key in _RULE_CHOICES:
        if f"{key}_source" not in rules and key not in ("n_ca", "n_ca_c"):
            raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : « rules.{key}_source » absente")
    return rules


def _conformations(raw: Mapping[str, Any], trans_min_abs: float) -> dict[str, Conformation]:
    """Conformations demandables ; ω doit être trans au sens de `structure_geometry.yaml`.

    Les valeurs de jonction construites sont celles de la liaison trans : une conformation
    cis ou tordue serait construite avec des références qui ne la décrivent pas, donc refusée.
    """
    out: dict[str, Conformation] = {}
    for key, entry in raw.items():
        where = f"conformations.{key}"
        if not isinstance(entry, dict):
            raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : « {where} » mal formé")
        angles = [_number(entry.get(name), f"{where}.{name}") for name in ("phi", "psi", "omega")]
        if any(not -180.0 < a <= 180.0 for a in angles):
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : « {where} » dièdre hors de ]−180°, 180°] (IUPAC 1970)"
            )
        phi, psi, omega = angles
        if abs(omega) < trans_min_abs:
            raise ReferenceDataError(
                f"{BACKBONE_GEOMETRY} : « {where}.omega » = {omega}° n'est pas trans "
                f"(|ω| ≥ {trans_min_abs}°, structure_geometry.yaml) : construction cis non sourcée"
            )
        out[str(key)] = Conformation(str(key), phi, psi, omega, _text(entry, "source", f"{where}."))
    return out


@lru_cache(maxsize=1)
def load_backbone_geometry() -> BackboneGeometry:
    """Charge et vérifie `backbone_geometry.yaml` (lu une fois)."""
    data = read_data_file(BACKBONE_GEOMETRY)
    if data.get("version") != 1:
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : version {data.get('version')!r} inconnue")
    junction = load_peptide_geometry()
    raw_rules = _section(data, "rules", "")
    rules = _rules(raw_rules)
    planarity = _number(raw_rules.get("carbonyl_planarity_sum"), "rules.carbonyl_planarity_sum")
    tolerance = _number(
        raw_rules.get("carbonyl_planarity_tolerance"), "rules.carbonyl_planarity_tolerance"
    )
    if not tolerance > 0:
        raise ReferenceDataError(f"{BACKBONE_GEOMETRY} : tolérance de planéité non positive")
    _text(raw_rules, "carbonyl_planarity_tolerance_source", "rules.")
    oxygen = _number(raw_rules.get("carbonyl_oxygen_dihedral"), "rules.carbonyl_oxygen_dihedral")
    if oxygen != 180.0:
        raise ReferenceDataError(
            f"{BACKBONE_GEOMETRY} : « rules.carbonyl_oxygen_dihedral » = {oxygen}° : seul 180° "
            "découle de la planéité du carbonyle"
        )
    _text(raw_rules, "carbonyl_oxygen_dihedral_source", "rules.")
    conformations = _conformations(
        _section(data, "conformations", ""), junction.omega.trans_min_abs
    )
    return BackboneGeometry(
        table_source=_text(data, "table_source", ""),
        edition_concordance=_text(data, "edition_concordance", ""),
        internal=MappingProxyType(
            {
                k: MappingProxyType(v)
                for k, v in _internal(
                    _section(data, "internal", ""), frozenset(junction.classes)
                ).items()
            }
        ),
        rules=MappingProxyType(rules),
        planarity_sum=planarity,
        planarity_tolerance=tolerance,
        oxygen_dihedral=oxygen,
        conformations=MappingProxyType(conformations),
        junction=junction,
        standard_codes=frozenset(
            code for code, residue in load_default_library().residues.items() if residue.standard
        ),
    )
