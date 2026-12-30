"""Géométrie de construction d'un résidu aza-β³ (étape 11B, M11B.1).

Une seule source de nombres : `data/aza_geometry.yaml`. Ce module la lit, vérifie que **chaque
terme attendu est présent avec sa classe et sa source**, et refuse par `ReferenceDataError`
nommée tout terme absent — jamais une valeur par défaut (règle de code 3).

Les quatre classes, reprises telles quelles de la table de M11B.0 (section 3.1) :

- `publiee_analogie` : valeur publiée et lue, transférée par une analogie **écrite** ;
- `convention_projet` : règle de construction déjà appliquée partout dans PepForge ;
- `mesure_unique` : **une** mesure cristallographique de première main sur un autre composé,
  aucune plage publiée dans une source joignable (M11.0) ;
- `sans_source` : aucune valeur lue, d'aucune main ; la valeur est une **décision** déclarée,
  et le rapport le dit.

Ce que ce module ne porte pas, pour ne jamais double-sourcer un nombre (précision 2 de
l'arbitrage du 29 décembre 2026) : le `CA–C` du résidu aza, qui suit la règle Q-M5.2.0-7 de
`backbone_geometry.yaml` comme tous les CA–C du projet, et le carbonyle propre du résidu aza
avec la jonction vers `N(i+1)`, que la règle `carbonyl: following` prend dans la classe du
résidu *i+1* — un résidu α, qui a une vraie colonne d'Engh et Huber.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.backbone import load_backbone_geometry
from pepforge.residues.library import read_data_file

AZA_GEOMETRY = "aza_geometry.yaml"

FIRST_HAND = "premiere"
SECOND_HAND = "seconde"
HANDS: tuple[str, ...] = (FIRST_HAND, SECOND_HAND)
"""Marque de chaque valeur de référence : lue dans l'article qui l'a mesurée, ou reprise par
un article lu d'une source non lue. La règle des références de Firas (25 décembre 2026) veut
que la marque voyage avec la valeur : lister n'est pas citer."""

REFERENCE_MEASURES: tuple[str, ...] = ("n_n", "c_n_n")
"""Les deux grandeurs de la jonction N–N pour lesquelles des valeurs de référence sont
affichées à côté de la mesure (M11.0, section 6.1). Aucune borne ne s'en déduit."""

TOLERANCE_TERMS: tuple[str, ...] = (
    "coordinate",
    "distance",
    "angle",
    "rigid_body_determinant_safety",
)
"""Les quatre tolérances, chacune avec sa dérivation écrite dans le fichier.

Elles ne sont pas classées comme les termes de géométrie — une tolérance n'est pas une valeur
de construction — et **elles ne sont pas toutes de même nature** (revue de code n° 37) :

- `coordinate`, `distance` et `angle` sont des tolérances **de relecture**, qui ne sont ni
  publiées ni mesurées sur un composé mais se **déduisent** du pas du format `.pdb` (M11B.0,
  section 4) ;
- `rigid_body_determinant_safety` n'en est pas une : c'est une marge sur un plancher de bruit
  numérique, et sa propre dérivation finit par « Règle de construction du projet, à sourcer ».
"""

PUBLISHED_ANALOGY = "publiee_analogie"
PROJECT_CONVENTION = "convention_projet"
SINGLE_MEASUREMENT = "mesure_unique"
WITHOUT_SOURCE = "sans_source"

CLASSES: tuple[str, ...] = (
    PUBLISHED_ANALOGY,
    PROJECT_CONVENTION,
    SINGLE_MEASUREMENT,
    WITHOUT_SOURCE,
)
"""Les quatre classes de la table de M11B.0, dans l'ordre du document."""

JUNCTION_TERMS: tuple[str, ...] = ("c_n", "ca_c_n", "o_c_n", "ca_c_o", "c_o")
"""Carbonyle de C(i−1) et jonction C(i−1)–N, lus quand le résidu *i* est aza.

Mêmes noms de mesure que `structure_geometry.yaml` et `backbone_geometry.yaml` : le
branchement du constructeur remplace terme à terme et ne mélange aucune classe.

**ω n'en fait pas partie** : l'amide C(i−1)–N est tenu plan et trans par la *conformation*,
dont ω est un champ, et le constructeur comme le contrôle le lisent là. Une valeur écrite dans
`aza_geometry.yaml` aurait donné à une même grandeur deux sources, que rien n'aurait tenues en
accord (revue de code n° 37 de M11B.1, même écart que celui de `planarity_guard()`).
"""

INTERNAL_TERMS: tuple[str, ...] = (
    "c_n_nx",
    "n_nx",
    "nx_ca",
    "n_nx_ca",
    "n_nx_cb",
    "ca_nx_cb",
    "nx_cb",
    "nx_ca_c",
)
"""Termes internes au résidu aza-β³, dans l'ordre du fichier."""

HYDROGEN_TERMS: tuple[str, ...] = ("h_ca_h", "side_chain_root_h", "side_chain_root_h_dihedral")
"""Directions des hydrogènes portés par un carbone sp³ du résidu aza.

L'hydrogène d'amide n'y est pas : il suit la règle de bissectrice de M5.1 et la longueur de
la classe `nitrogen` de `hydrogens.yaml`, sans aucun nombre nouveau.
"""


def planarity_guard() -> tuple[float, float]:
    """Somme et tolérance de la garde de planéité du carbone de carbonyle, lues au module 5.

    La garde est la même qu'au module 5 et ses deux valeurs ont la même source : elles sont
    donc **lues** dans `backbone_geometry.yaml` (`rules.carbonyl_planarity_sum` et
    `rules.carbonyl_planarity_tolerance`), jamais recopiées ici. Une constante écrite dans ce
    fichier aurait donné à une même grandeur deux sources, que rien n'aurait tenues en accord
    (écart relevé par le vérificateur de M11B.1).
    """
    backbone = load_backbone_geometry()
    return backbone.planarity_sum, backbone.planarity_tolerance


_TEXTS: tuple[str, ...] = (
    "analogy_statement",
    "table_source",
    "first_hand_source",
    "no_published_range",
)


@dataclass(frozen=True)
class AzaValue:
    """Un terme géométrique du résidu aza : sa valeur, sa classe et sa provenance.

    `sigma` est `None` pour un terme dont aucune source ne donne d'écart type — c'est le cas
    de tous les `sans_source` et de la convention de planéité : il n'y a pas d'écart type
    d'une décision.
    """

    measure: str
    value: float
    sigma: float | None
    klass: str
    source: str
    reasoning: str = ""

    @property
    def published(self) -> bool:
        """Vrai si une valeur publiée et lue soutient ce terme."""
        return self.klass == PUBLISHED_ANALOGY

    @property
    def judged_later(self) -> bool:
        """Vrai si aucune référence ne permet de juger ce terme avant l'étape 11C.

        Les deux classes concernées sont `mesure_unique` (une mesure n'est pas une plage) et
        `sans_source` (rien n'est lu). Le contrôle correspondant rend `NOT_VERIFIED`.
        """
        return self.klass in (SINGLE_MEASUREMENT, WITHOUT_SOURCE)

    def describe(self) -> str:
        """Valeur, classe et source en une ligne, pour le journal et le rapport."""
        sigma = "" if self.sigma is None else f" (σ {self.sigma})"
        return f"{self.measure} = {self.value}{sigma} [{self.klass}] : {self.source}"


@dataclass(frozen=True)
class ReferenceValue:
    """Valeur de référence publiée, avec son composé, son incertitude et **sa main**.

    `uncertainty` à `None` veut dire que l'article lu donne la valeur sans incertitude, ce qui
    est le cas des deux valeurs de seconde main : elles sont recopiées d'une table, pas mesurées
    par lui. Rien dans PepForge ne tire de borne de ces valeurs.
    """

    compound: str
    value: float
    uncertainty: float | None
    hand: str
    source: str

    @property
    def first_hand(self) -> bool:
        return self.hand == FIRST_HAND

    def describe(self, unit: str) -> str:
        shown = (
            f"{self.value:g}"
            if self.uncertainty is None
            else (f"{self.value:g} ({self.uncertainty:g})")
        )
        mark = "première main" if self.first_hand else "seconde main"
        return f"{self.compound} : {shown} {unit} — {mark} ; {self.source}"


@dataclass(frozen=True)
class ReferenceSet:
    """Les valeurs de référence d'une grandeur, avec son unité et ce que la note en dit."""

    measure: str
    unit: str
    note: str
    values: tuple[ReferenceValue, ...]

    def describe(self) -> str:
        return " | ".join(value.describe(self.unit) for value in self.values)


@dataclass(frozen=True)
class AzaTolerance:
    """Tolérance de relecture, avec son unité et la dérivation qui la donne."""

    term: str
    value: float
    unit: str
    derivation: str

    def describe(self) -> str:
        return f"{self.term} : {self.value:g} ({self.unit}) — {self.derivation}"


@dataclass(frozen=True)
class AzaGeometry:
    """Géométrie de construction d'un résidu aza-β³, lue dans `aza_geometry.yaml`."""

    junction: Mapping[str, AzaValue]
    internal: Mapping[str, AzaValue]
    hydrogen: Mapping[str, AzaValue]
    analogy_statement: str
    table_source: str
    first_hand_source: str
    no_published_range: str
    tolerances: Mapping[str, AzaTolerance]
    reference_values: Mapping[str, ReferenceSet]
    """Valeurs de référence de la jonction N–N, affichées à côté de la mesure, jamais une borne.

    Le constructeur n'en lit aucune : `geometry.aza_junction` les montre, et rend « non
    vérifié » (M11.0, résultat 3 ; borne bloquante refusée par Firas le 26 décembre 2026,
    jugement transféré à 11C).
    """

    def tolerance(self, term: str) -> AzaTolerance:
        """Tolérance nommée ; absente : `ReferenceDataError` qui la nomme.

        Les contrôles de la substitution (étape 11B) lisent leurs bornes ici et nulle part
        ailleurs : aucune borne n'est écrite dans leur code (règle de code 3).
        """
        value = self.tolerances.get(term)
        if value is None:
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : tolérance « {term} » absente "
                f"(attendues : {', '.join(TOLERANCE_TERMS)}) ; aucune valeur par défaut"
            )
        return value

    def junction_value(self, measure: str) -> AzaValue:
        """Terme de jonction nommé ; absent : `ReferenceDataError` qui le nomme."""
        value = self.junction.get(measure)
        if value is None:
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : terme de jonction « {measure} » absent "
                f"(attendus : {', '.join(JUNCTION_TERMS)}) ; aucune valeur par défaut"
            )
        return value

    def internal_value(self, measure: str) -> AzaValue:
        """Terme interne nommé ; absent : `ReferenceDataError` qui le nomme."""
        value = self.internal.get(measure)
        if value is None:
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : terme interne « {measure} » absent "
                f"(attendus : {', '.join(INTERNAL_TERMS)}) ; aucune valeur par défaut"
            )
        return value

    def hydrogen_value(self, measure: str) -> AzaValue:
        """Terme d'hydrogène nommé ; absent : `ReferenceDataError` qui le nomme."""
        value = self.hydrogen.get(measure)
        if value is None:
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : terme d'hydrogène « {measure} » absent "
                f"(attendus : {', '.join(HYDROGEN_TERMS)}) ; aucune valeur par défaut"
            )
        return value

    def terms_judged_later(self) -> tuple[AzaValue, ...]:
        """Les termes qu'aucune référence lue ne permet de juger avant 11C, dans l'ordre.

        C'est exactement le contenu que le rapport présente comme valeurs de construction :
        les deux `mesure_unique` et les huit clés `sans_source`.
        """
        return tuple(value for value in self._all() if value.judged_later)

    def _all(self) -> tuple[AzaValue, ...]:
        return (*self.junction.values(), *self.internal.values(), *self.hydrogen.values())

    def without_source(self) -> tuple[AzaValue, ...]:
        """Les termes dont aucune valeur n'est lue, d'aucune main."""
        return tuple(value for value in self._all() if value.klass == WITHOUT_SOURCE)


def _entry(raw: object, section: str, measure: str) -> AzaValue:
    where = f"{AZA_GEOMETRY} : {section}.{measure}"
    if not isinstance(raw, Mapping):
        raise ReferenceDataError(f"{where} : dictionnaire attendu (valeur, classe, source)")
    unknown = sorted(set(raw) - {"value", "sigma", "class", "source", "reasoning"})
    if unknown:
        raise ReferenceDataError(f"{where} : clé(s) inconnue(s) {unknown}")
    value = raw.get("value")
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ReferenceDataError(f"{where} : « value » numérique attendue ({value!r})")
    sigma = raw.get("sigma")
    if sigma is not None and (isinstance(sigma, bool) or not isinstance(sigma, (int, float))):
        raise ReferenceDataError(f"{where} : « sigma » numérique ou null attendu ({sigma!r})")
    klass = raw.get("class")
    if klass not in CLASSES:
        raise ReferenceDataError(
            f"{where} : classe {klass!r} inconnue (attendues : {', '.join(CLASSES)})"
        )
    source = raw.get("source")
    if not isinstance(source, str) or not source.strip():
        raise ReferenceDataError(f"{where} : « source » absente ou vide")
    reasoning = raw.get("reasoning", "")
    if not isinstance(reasoning, str):
        raise ReferenceDataError(f"{where} : « reasoning » doit être du texte")
    if klass == WITHOUT_SOURCE and not reasoning.strip():
        # Un terme posé sans source doit porter le raisonnement de son choix : c'est la
        # condition de la précision 5 de Firas (29 décembre 2026), sans quoi la valeur serait
        # indiscernable d'une valeur inventée.
        raise ReferenceDataError(
            f"{where} : terme « {WITHOUT_SOURCE} » sans « reasoning » ; le raisonnement du "
            "choix est obligatoire (précision 5 du 29 décembre 2026)"
        )
    if klass != WITHOUT_SOURCE and reasoning.strip():
        raise ReferenceDataError(
            f"{where} : « reasoning » n'est attendu que pour un terme « {WITHOUT_SOURCE} »"
        )
    return AzaValue(
        measure,
        float(value),
        None if sigma is None else float(sigma),
        klass,
        source,
        reasoning,
    )


def _section(data: Mapping[str, Any], name: str, expected: tuple[str, ...]) -> dict[str, AzaValue]:
    raw = data.get(name)
    if not isinstance(raw, Mapping):
        raise ReferenceDataError(f"{AZA_GEOMETRY} : section « {name} » absente ou invalide")
    missing = [measure for measure in expected if measure not in raw]
    if missing:
        raise ReferenceDataError(
            f"{AZA_GEOMETRY} : terme(s) absent(s) de « {name} » : {', '.join(missing)} ; "
            "aucune valeur par défaut (règle de code 3)"
        )
    unknown = sorted(set(raw) - set(expected))
    if unknown:
        raise ReferenceDataError(f"{AZA_GEOMETRY} : « {name} » terme(s) inconnu(s) {unknown}")
    return {measure: _entry(raw[measure], name, measure) for measure in expected}


def _tolerances(data: Mapping[str, Any]) -> dict[str, AzaTolerance]:
    """Les quatre tolérances, chacune avec son unité et sa dérivation (trois de relecture)."""
    raw = data.get("tolerances")
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{AZA_GEOMETRY} : section « tolerances » absente")
    unknown = sorted(set(raw) - set(TOLERANCE_TERMS))
    if unknown:
        raise ReferenceDataError(
            f"{AZA_GEOMETRY} : tolérance(s) inconnue(s) dans « tolerances » : "
            f"{', '.join(unknown)} (attendues : {', '.join(TOLERANCE_TERMS)})"
        )
    read: dict[str, AzaTolerance] = {}
    for term in TOLERANCE_TERMS:
        entry = raw.get(term)
        if not isinstance(entry, dict):
            raise ReferenceDataError(f"{AZA_GEOMETRY} : tolérance « {term} » absente")
        value, unit, derivation = entry.get("value"), entry.get("unit"), entry.get("derivation")
        if not isinstance(value, (int, float)) or isinstance(value, bool) or value <= 0.0:
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : tolérance « {term} » : nombre strictement positif attendu, "
                f"reçu {value!r}"
            )
        if not isinstance(unit, str) or not unit.strip():
            raise ReferenceDataError(f"{AZA_GEOMETRY} : tolérance « {term} » sans unité")
        if not isinstance(derivation, str) or not derivation.strip():
            raise ReferenceDataError(
                f"{AZA_GEOMETRY} : tolérance « {term} » sans dérivation écrite ; une tolérance "
                "déduite du format dit toujours de quel pas elle se déduit"
            )
        read[term] = AzaTolerance(term, float(value), unit.strip(), derivation.strip())
    return read


def _reference_values(data: Mapping[str, Any]) -> dict[str, ReferenceSet]:
    """Valeurs de référence, chacune avec sa main ; une main inconnue est refusée."""
    raw = data.get("reference_values")
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{AZA_GEOMETRY} : section « reference_values » absente")
    unknown = sorted(set(raw) - set(REFERENCE_MEASURES))
    if unknown:
        raise ReferenceDataError(
            f"{AZA_GEOMETRY} : grandeur(s) inconnue(s) dans « reference_values » : "
            f"{', '.join(unknown)} (attendues : {', '.join(REFERENCE_MEASURES)})"
        )
    read: dict[str, ReferenceSet] = {}
    for measure in REFERENCE_MEASURES:
        entry = raw.get(measure)
        if not isinstance(entry, dict):
            raise ReferenceDataError(f"{AZA_GEOMETRY} : « reference_values.{measure} » absente")
        unit, note, values = entry.get("unit"), entry.get("note"), entry.get("values")
        if not isinstance(unit, str) or not unit.strip():
            raise ReferenceDataError(f"{AZA_GEOMETRY} : « {measure} » sans unité")
        if not isinstance(note, str) or not note.strip():
            raise ReferenceDataError(f"{AZA_GEOMETRY} : « {measure} » sans note")
        if not isinstance(values, list) or not values:
            raise ReferenceDataError(f"{AZA_GEOMETRY} : « {measure} » sans valeur de référence")
        collected: list[ReferenceValue] = []
        for position, item in enumerate(values, start=1):
            if not isinstance(item, dict):
                raise ReferenceDataError(
                    f"{AZA_GEOMETRY} : « {measure} », valeur {position} : entrée attendue"
                )
            where = f"{AZA_GEOMETRY} : « {measure} », valeur {position}"
            value, hand = item.get("value"), item.get("hand")
            compound, source = item.get("compound"), item.get("source")
            uncertainty = item.get("uncertainty")
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise ReferenceDataError(f"{where} : nombre attendu, reçu {value!r}")
            if hand not in HANDS:
                raise ReferenceDataError(
                    f"{where} : main {hand!r} inconnue (attendues : {', '.join(HANDS)}) ; une "
                    "valeur de référence sans main ne peut pas être affichée"
                )
            if not isinstance(compound, str) or not compound.strip():
                raise ReferenceDataError(f"{where} : composé non nommé")
            if not isinstance(source, str) or not source.strip():
                raise ReferenceDataError(f"{where} : source absente")
            if uncertainty is not None and (
                not isinstance(uncertainty, (int, float)) or isinstance(uncertainty, bool)
            ):
                raise ReferenceDataError(f"{where} : incertitude {uncertainty!r} mal formée")
            collected.append(
                ReferenceValue(
                    compound.strip(),
                    float(value),
                    None if uncertainty is None else float(uncertainty),
                    hand,
                    source.strip(),
                )
            )
        read[measure] = ReferenceSet(measure, unit.strip(), note.strip(), tuple(collected))
    return read


def load_aza_geometry() -> AzaGeometry:
    """Lit `aza_geometry.yaml` et vérifie chaque terme ; rien n'est deviné ni complété."""
    data = read_data_file(AZA_GEOMETRY)
    texts: dict[str, str] = {}
    for key in _TEXTS:
        text = data.get(key)
        if not isinstance(text, str) or not text.strip():
            raise ReferenceDataError(f"{AZA_GEOMETRY} : « {key} » absent ou vide")
        texts[key] = text.strip()
    junction = _section(data, "junction", JUNCTION_TERMS)
    internal = _section(data, "internal", INTERNAL_TERMS)
    hydrogen = _section(data, "hydrogen_geometry", HYDROGEN_TERMS)
    total = junction["ca_c_n"].value + junction["o_c_n"].value + junction["ca_c_o"].value
    planarity_sum, planarity_tolerance = planarity_guard()
    if abs(total - planarity_sum) > planarity_tolerance:
        raise ReferenceDataError(
            f"{AZA_GEOMETRY} : CA–C–N + O–C–N + CA–C–O = {total:.1f}° au lieu de "
            f"{planarity_sum}° (carbone de carbonyle plan) ; aucune valeur n'est déduite ici"
        )
    return AzaGeometry(
        junction=MappingProxyType(junction),
        internal=MappingProxyType(internal),
        hydrogen=MappingProxyType(hydrogen),
        analogy_statement=texts["analogy_statement"],
        table_source=texts["table_source"],
        first_hand_source=texts["first_hand_source"],
        no_published_range=texts["no_published_range"],
        tolerances=MappingProxyType(_tolerances(data)),
        reference_values=MappingProxyType(_reference_values(data)),
    )


@lru_cache(maxsize=1)
def aza_geometry() -> AzaGeometry:
    """Géométrie aza versionnée, lue une fois."""
    return load_aza_geometry()
