"""Composants chimiques reconnus à la lecture d'une structure (eau, groupes terminaux).

Les données viennent de `data/structure_components.yaml`, avec leur source
(dictionnaire des composants chimiques de la wwPDB). Le fichier est vérifié au
chargement : chaque groupe terminal renvoie à une extrémité connue de
`termini.yaml`, sinon `ReferenceDataError`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import ResidueLibrary, load_default_library, read_data_file

DATA_FILE = "structure_components.yaml"


@dataclass(frozen=True)
class StructureComponents:
    """Noms de composants que l'inventaire et la correspondance savent classer."""

    water: frozenset[str]
    n_terminal_caps: dict[str, str]
    """Composant (`ACE`) → clé d'extrémité N (`acetyl`)."""

    c_terminal_caps: dict[str, str]
    """Composant (`NH2`, `NME`) → clé d'extrémité C (`amide`, `n_methylamide`)."""

    free_c_terminus: str
    """Extrémité C prouvée par un atome de `free_c_terminus_atoms` (carboxyle libre)."""

    free_c_terminus_atoms: frozenset[str]
    free_n_terminus: str
    """Extrémité N prouvée par un hydrogène de `free_n_terminus_hydrogens` (amine libre)."""

    free_n_terminus_hydrogens: frozenset[str]
    source: str


def _names(data: dict[str, Any], key: str) -> frozenset[str]:
    value = data.get(key)
    if not isinstance(value, list) or not value:
        raise ReferenceDataError(f"{DATA_FILE} : liste « {key} » absente ou vide")
    return frozenset(str(v).upper() for v in value)


def _caps(data: dict[str, Any], key: str, known: dict[str, Any]) -> dict[str, str]:
    caps: dict[str, str] = {}
    for entry in data.get(key) or []:
        component = str(entry["component"]).upper()
        terminus = str(entry["terminus"])
        if terminus not in known:
            raise ReferenceDataError(
                f"{DATA_FILE} : le groupe {component} renvoie à l'extrémité inconnue {terminus!r}"
            )
        caps[component] = terminus
    return caps


def _terminus(data: dict[str, Any], key: str, known: dict[str, Any]) -> str:
    value = data.get(key)
    if value not in known:
        raise ReferenceDataError(
            f"{DATA_FILE} : « {key} » renvoie à l'extrémité inconnue {value!r}"
        )
    return str(value)


def load_structure_components(library: ResidueLibrary | None = None) -> StructureComponents:
    """Charge et vérifie `structure_components.yaml`."""
    library = library or load_default_library()
    data = read_data_file(DATA_FILE)
    source = data.get("source")
    if not source:
        raise ReferenceDataError(f"{DATA_FILE} : source non déclarée")
    return StructureComponents(
        water=_names(data, "water"),
        n_terminal_caps=_caps(data, "n_terminal_caps", dict(library.n_termini)),
        c_terminal_caps=_caps(data, "c_terminal_caps", dict(library.c_termini)),
        free_c_terminus=_terminus(data, "free_c_terminus", dict(library.c_termini)),
        free_c_terminus_atoms=_names(data, "free_c_terminus_atoms"),
        free_n_terminus=_terminus(data, "free_n_terminus", dict(library.n_termini)),
        free_n_terminus_hydrogens=_names(data, "free_n_terminus_hydrogens"),
        source=str(source),
    )


GEOMETRY_FILE = "structure_geometry.yaml"


@dataclass(frozen=True)
class PeptideBondCriterion:
    """Seuil C(i)–N(i+1) au-delà duquel deux résidus consécutifs ne sont pas liés."""

    max_c_n_distance: float
    """Seuil en Å."""

    source: str
    reference_length: float
    reference_source: str
    reference_sigma: float
    """Écart type de `reference_length`, en Å (même source)."""

    def describe(self) -> str:
        return f"C–N ≤ {self.max_c_n_distance} Å"


def load_peptide_bond_criterion(
    max_c_n_distance: float | None = None, *, covalent: CovalentCriteria | None = None
) -> PeptideBondCriterion:
    """Charge le seuil de `structure_geometry.yaml` ; une autre valeur peut être imposée.

    Une valeur imposée remplace celle du fichier et sa source devient « valeur
    imposée par l'utilisateur » : elle est recopiée telle quelle dans le rapport.

    Le seuil doit vérifier `référence < seuil ≤ borne covalente C–N`, la borne
    étant `CovalentCriteria.max_distance("C", "N")` de l'étape C (calculée, jamais
    recopiée) ; sinon `ReferenceDataError`. Au-delà de cette borne, la zone
    « distance ambiguë » de l'étape A disparaîtrait et une liaison du module 3
    serait hors de la fenêtre covalente de l'étape C.
    """
    data = read_data_file(GEOMETRY_FILE).get("peptide_bond")
    if not isinstance(data, dict):
        raise ReferenceDataError(f"{GEOMETRY_FILE} : section « peptide_bond » absente")
    keys = ("max_c_n_distance", "source", "reference_length", "reference_sigma", "reference_source")
    for key in keys:
        if data.get(key) in (None, ""):
            raise ReferenceDataError(f"{GEOMETRY_FILE} : « peptide_bond.{key} » absent")
    threshold = float(data["max_c_n_distance"])
    source = str(data["source"])
    if max_c_n_distance is not None:
        threshold = float(max_c_n_distance)
        source = f"valeur imposée par l'utilisateur (fichier : {data['max_c_n_distance']} Å)"
    reference = float(data["reference_length"])
    sigma = float(data["reference_sigma"])
    if not sigma > 0:
        raise ReferenceDataError(
            f"{GEOMETRY_FILE} : « peptide_bond.reference_sigma » doit être positif, lu {sigma}"
        )
    if not threshold > reference:
        raise ReferenceDataError(
            f"Seuil C–N de {threshold} Å inférieur ou égal à la longueur de référence "
            f"{reference} Å : aucune liaison réelle ne serait reconnue"
        )
    bound = (covalent or load_covalent_criteria()).max_distance("C", "N")
    if not threshold <= bound:
        raise ReferenceDataError(
            f"Seuil C–N de {threshold} Å supérieur à la borne covalente C–N de {bound} Å "
            f"({COVALENT_FILE}) : une liaison du module 3 serait hors de la fenêtre covalente "
            "de l'étape C"
        )
    return PeptideBondCriterion(
        threshold, source, reference, str(data["reference_source"]), reference_sigma=sigma
    )


COVALENT_FILE = "covalent_geometry.yaml"


@dataclass(frozen=True)
class CovalentCriteria:
    """Fenêtre de distance d'une liaison covalente entre deux atomes lourds (étape C).

    Une liaison est possible entre deux atomes quand
    `min_distance ≤ d ≤ r1 + r2 + tolerance`. Ce critère ne prouve jamais une
    liaison : il dit seulement quand poser la question.
    """

    radii: dict[str, float]
    """Rayon covalent par élément (symbole en majuscules), en Å."""

    tolerance: float
    min_distance: float
    metals: frozenset[str]
    radii_source: str
    tolerance_source: str
    min_distance_source: str
    metals_source: str

    def is_metal(self, element: str) -> bool:
        return element.upper() in self.metals

    def max_distance(self, first: str, second: str) -> float:
        """Distance au-delà de laquelle deux atomes ne sont pas liés, en Å.

        Un élément sans rayon sourcé lève `ReferenceDataError` : jamais de valeur supposée.
        """
        missing = [e for e in (first, second) if e.upper() not in self.radii]
        if missing:
            raise ReferenceDataError(
                f"{COVALENT_FILE} : aucun rayon covalent sourcé pour l'élément "
                f"{', '.join(sorted(set(missing)))} ; la connectivité ne peut pas être vérifiée"
            )
        return self.radii[first.upper()] + self.radii[second.upper()] + self.tolerance

    @property
    def largest_distance(self) -> float:
        """Plus grande distance de liaison possible entre deux éléments connus."""
        return 2 * max(self.radii.values()) + self.tolerance

    def describe(self) -> dict[str, object]:
        """Valeurs et sources, telles qu'elles sont recopiées dans le rapport."""
        return {
            "rule": "min_distance <= d <= r1 + r2 + tolerance",
            "tolerance": self.tolerance,
            "min_distance": self.min_distance,
            "radii_source": self.radii_source,
            "tolerance_source": self.tolerance_source,
            "min_distance_source": self.min_distance_source,
            "metals_source": self.metals_source,
        }


def _section(data: dict[str, Any], key: str) -> dict[str, Any]:
    section = data.get(key)
    if not isinstance(section, dict):
        raise ReferenceDataError(f"{COVALENT_FILE} : section « {key} » absente")
    return section


def _text(section: dict[str, Any], key: str, where: str) -> str:
    value = section.get(key)
    if not value:
        raise ReferenceDataError(f"{COVALENT_FILE} : « {where}.{key} » absent")
    return str(value)


def _positive(section: dict[str, Any], key: str, where: str) -> float:
    value = section.get(key)
    if isinstance(value, bool) or not isinstance(value, int | float) or not value > 0:
        raise ReferenceDataError(
            f"{COVALENT_FILE} : « {where}.{key} » doit être un nombre positif, lu {value!r}"
        )
    return float(value)


def load_covalent_criteria() -> CovalentCriteria:
    """Charge et vérifie `covalent_geometry.yaml` ; chaque valeur doit avoir sa source."""
    data = read_data_file(COVALENT_FILE)
    radii_section = _section(data, "covalent_radii")
    detection = _section(data, "detection")
    metals_section = _section(data, "metals")
    values = radii_section.get("values")
    if not isinstance(values, dict) or not values:
        raise ReferenceDataError(f"{COVALENT_FILE} : « covalent_radii.values » absent ou vide")
    radii = {str(k).upper(): _positive(values, k, "covalent_radii.values") for k in values}
    metals_list = metals_section.get("elements")
    if not isinstance(metals_list, list) or not metals_list:
        raise ReferenceDataError(f"{COVALENT_FILE} : « metals.elements » absent ou vide")
    metals = frozenset(str(e).upper() for e in metals_list)
    both = sorted(metals & set(radii))
    if both:
        raise ReferenceDataError(
            f"{COVALENT_FILE} : élément(s) à la fois métal et rayon covalent : {both}"
        )
    tolerance = _positive(detection, "tolerance", "detection")
    min_distance = _positive(detection, "min_distance", "detection")
    criteria = CovalentCriteria(
        radii=radii,
        tolerance=tolerance,
        min_distance=min_distance,
        metals=metals,
        radii_source=_text(radii_section, "source", "covalent_radii"),
        tolerance_source=_text(detection, "tolerance_source", "detection"),
        min_distance_source=_text(detection, "min_distance_source", "detection"),
        metals_source=_text(metals_section, "source", "metals"),
    )
    smallest = 2 * min(radii.values()) + tolerance
    if not min_distance < smallest:
        raise ReferenceDataError(
            f"{COVALENT_FILE} : distance minimale {min_distance} Å supérieure à la plus courte "
            f"liaison possible ({smallest} Å) : aucune liaison ne serait reconnue"
        )
    return criteria


# --- Étape A : références de la géométrie locale d'une jonction C(i)–N(i+1) ----------

LENGTH_MEASURES = ("c_n",)
"""Longueurs d'une jonction, en Å."""

ANGLE_MEASURES = ("ca_c_n", "o_c_n", "c_n_ca")
"""Angles d'une jonction, en degrés : CA(i)–C(i)–N(i+1), O(i)–C(i)–N(i+1), C(i)–N(i+1)–CA(i+1)."""

OMEGA_DEPENDENT_SUFFIXES = ("_trans", "_cis")
"""Une mesure peut être donnée séparément pour trans et cis (C–N–CA de la proline)."""


@dataclass(frozen=True)
class GeometryReference:
    """Valeur de référence d'une mesure, avec son écart type et sa source."""

    value: float
    sigma: float
    source: str


@dataclass(frozen=True)
class OmegaBounds:
    """Classes de ω : cis si |ω| ≤ `cis_max_abs`, trans si |ω| ≥ `trans_min_abs`, sinon tordu."""

    cis_max_abs: float
    trans_min_abs: float
    source: str


@dataclass(frozen=True)
class PeptideGeometryCriteria:
    """Références et seuils de la géométrie d'une jonction peptidique (étape A, section A1).

    Ces données ne classent rien par elles-mêmes : elles disent seulement contre
    quelle valeur, avec quel écart type et quelle source, une mesure sera
    comparée. Une mesure sans référence est « non évaluable », jamais normale.
    """

    outlier_sigma: float
    """Une mesure est atypique si |écart| / σ est strictement supérieur à ce nombre."""

    outlier_source: str
    omega: OmegaBounds
    class_residue_source: str
    classes: dict[str, dict[str, GeometryReference]]
    """Classe (`general`, `glycine`, `proline`) → mesure → référence."""

    residue_classes: dict[str, str]
    """Composant (`GLY`, `PRO`) → classe ; les autres standards ont la classe `general`."""

    residue_classes_source: str
    imide_residues: frozenset[str]
    """Résidus dont l'azote de squelette est un amide tertiaire (cis X–Pro ≠ cis non-Pro)."""

    imide_residues_source: str

    def reference(self, class_name: str, measure: str) -> GeometryReference | None:
        """Référence d'une mesure pour une classe, ou `None` si aucune n'est publiée."""
        return self.classes.get(class_name, {}).get(measure)

    def describe(self) -> dict[str, object]:
        """Valeurs et sources, telles qu'elles seront recopiées dans le rapport."""
        return {
            "outlier_sigma": self.outlier_sigma,
            "outlier_rule": "strictly_greater",
            "outlier_source": self.outlier_source,
            "omega": {
                "cis_max_abs": self.omega.cis_max_abs,
                "trans_min_abs": self.omega.trans_min_abs,
                "bounds": "inclusive",
                "source": self.omega.source,
            },
            "class_residue": "following",
            "classes": {
                name: {m: [r.value, r.sigma] for m, r in refs.items()}
                for name, refs in self.classes.items()
            },
            "residue_classes": dict(self.residue_classes),
            "imide_residues": sorted(self.imide_residues),
        }


def _g_section(data: dict[str, Any], key: str, where: str) -> dict[str, Any]:
    section = data.get(key)
    if not isinstance(section, dict):
        raise ReferenceDataError(f"{GEOMETRY_FILE} : section « {where}{key} » absente")
    return section


def _g_text(section: dict[str, Any], key: str, where: str) -> str:
    value = section.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ReferenceDataError(f"{GEOMETRY_FILE} : « {where}.{key} » absent ou vide")
    return value


def _g_number(value: object, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise ReferenceDataError(f"{GEOMETRY_FILE} : « {where} » doit être un nombre, lu {value!r}")
    return float(value)


def _g_choice(section: dict[str, Any], key: str, allowed: str, where: str) -> None:
    """Une seule convention est prise en charge : une autre valeur est refusée, pas interprétée."""
    if section.get(key) != allowed:
        raise ReferenceDataError(
            f"{GEOMETRY_FILE} : « {where}.{key} » doit valoir {allowed!r}, lu {section.get(key)!r}"
        )


def _measure_kind(measure: str) -> str:
    base = measure
    for suffix in OMEGA_DEPENDENT_SUFFIXES:
        if measure.endswith(suffix):
            base = measure[: -len(suffix)]
    if base in LENGTH_MEASURES:
        return "length"
    if base in ANGLE_MEASURES:
        return "angle"
    raise ReferenceDataError(
        f"{GEOMETRY_FILE} : mesure inconnue {measure!r} (attendues : "
        f"{', '.join(LENGTH_MEASURES + ANGLE_MEASURES)}, éventuellement suffixées "
        f"{' ou '.join(OMEGA_DEPENDENT_SUFFIXES)})"
    )


def _reference(raw: object, where: str, kind: str, source: str) -> GeometryReference:
    if not isinstance(raw, list) or len(raw) != 2:
        raise ReferenceDataError(f"{GEOMETRY_FILE} : « {where} » doit être [valeur, écart type]")
    value = _g_number(raw[0], f"{where}[0]")
    sigma = _g_number(raw[1], f"{where}[1]")
    if not sigma > 0:
        raise ReferenceDataError(
            f"{GEOMETRY_FILE} : écart type de « {where} » non positif ({sigma})"
        )
    if kind == "length" and not value > 0:
        raise ReferenceDataError(f"{GEOMETRY_FILE} : longueur « {where} » non positive ({value})")
    if kind == "angle" and not 0 < value < 180:
        raise ReferenceDataError(
            f"{GEOMETRY_FILE} : angle « {where} » hors de ]0°, 180°[ ({value})"
        )
    return GeometryReference(value, sigma, source)


def _class_references(name: str, raw: dict[str, Any]) -> dict[str, GeometryReference]:
    where = f"peptide_geometry.classes.{name}"
    source = _g_text(raw, "source", where)
    refs = {
        measure: _reference(value, f"{where}.{measure}", _measure_kind(measure), source)
        for measure, value in raw.items()
        if measure != "source"
    }
    for base in LENGTH_MEASURES + ANGLE_MEASURES:
        split = [base + suffix in refs for suffix in OMEGA_DEPENDENT_SUFFIXES]
        if base in refs and any(split):
            raise ReferenceDataError(
                f"{GEOMETRY_FILE} : « {where} » donne {base} à la fois groupé et séparé cis/trans"
            )
        if base not in refs and not all(split):
            raise ReferenceDataError(
                f"{GEOMETRY_FILE} : « {where} » sans référence complète pour {base} "
                "(valeur unique, ou valeurs trans et cis)"
            )
    return refs


def load_peptide_geometry(library: ResidueLibrary | None = None) -> PeptideGeometryCriteria:
    """Charge et vérifie la section `peptide_geometry` de `structure_geometry.yaml`.

    Chaque valeur doit avoir sa source ; une valeur manquante, un écart type non
    positif, des bornes de ω incohérentes, une classe incomplète, une mesure
    inconnue (par exemple C–N–CD, exclu de A1) ou une classe attribuée à un
    composant non standard lèvent `ReferenceDataError`.
    """
    library = library or load_default_library()
    data = _g_section(read_data_file(GEOMETRY_FILE), "peptide_geometry", "")
    where = "peptide_geometry"
    outlier_sigma = _g_number(data.get("outlier_sigma"), f"{where}.outlier_sigma")
    if not outlier_sigma > 0:
        raise ReferenceDataError(f"{GEOMETRY_FILE} : « {where}.outlier_sigma » non positif")
    _g_choice(data, "outlier_rule", "strictly_greater", where)
    _g_choice(data, "class_residue", "following", where)

    raw_omega = _g_section(data, "omega", f"{where}.")
    _g_choice(raw_omega, "bounds", "inclusive", f"{where}.omega")
    cis_max = _g_number(raw_omega.get("cis_max_abs"), f"{where}.omega.cis_max_abs")
    trans_min = _g_number(raw_omega.get("trans_min_abs"), f"{where}.omega.trans_min_abs")
    if not 0 < cis_max < trans_min <= 180:
        raise ReferenceDataError(
            f"{GEOMETRY_FILE} : bornes de ω incohérentes (cis ≤ {cis_max}°, trans ≥ {trans_min}°) ;"
            " attendu 0 < cis_max_abs < trans_min_abs ≤ 180"
        )
    omega = OmegaBounds(cis_max, trans_min, _g_text(raw_omega, "source", f"{where}.omega"))

    raw_classes = _g_section(data, "classes", f"{where}.")
    classes = {
        str(name): _class_references(
            str(name), _g_section(raw_classes, str(name), f"{where}.classes.")
        )
        for name in raw_classes
    }
    if "general" not in classes:
        raise ReferenceDataError(f"{GEOMETRY_FILE} : classe « general » absente")

    raw_residue_classes = _g_section(data, "residue_classes", f"{where}.")
    residue_classes: dict[str, str] = {}
    for component, class_name in raw_residue_classes.items():
        code = str(component).upper()
        if code not in library.residues:
            raise ReferenceDataError(
                f"{GEOMETRY_FILE} : classe attribuée au composant non standard {code} ; "
                "aucune référence publiée ne le couvre (non évaluable)"
            )
        if class_name not in classes:
            raise ReferenceDataError(
                f"{GEOMETRY_FILE} : {code} renvoie à la classe inconnue {class_name!r}"
            )
        residue_classes[code] = str(class_name)

    imides = data.get("imide_residues")
    if not isinstance(imides, list) or not imides:
        raise ReferenceDataError(f"{GEOMETRY_FILE} : « {where}.imide_residues » absent ou vide")

    return PeptideGeometryCriteria(
        outlier_sigma=outlier_sigma,
        outlier_source=_g_text(data, "outlier_source", where),
        omega=omega,
        class_residue_source=_g_text(data, "class_residue_source", where),
        classes=classes,
        residue_classes=residue_classes,
        residue_classes_source=_g_text(data, "residue_classes_source", where),
        imide_residues=frozenset(str(code).upper() for code in imides),
        imide_residues_source=_g_text(data, "imide_residues_source", where),
    )
