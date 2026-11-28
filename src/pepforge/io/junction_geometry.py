"""Géométrie locale d'une jonction C(i)–N(i+1) entre deux résidus consécutifs (étape A2).

Pour une paire de résidus donnée, ce module mesure la distance C(i)–N(i+1), les
angles CA(i)–C(i)–N(i+1), O(i)–C(i)–N(i+1) et C(i)–N(i+1)–CA(i+1), la torsion
ω = CA(i)–C(i)–N(i+1)–CA(i+1), puis classe chaque mesure contre les références
sourcées de l'étape A1 (`PeptideGeometryCriteria`). Il ne conclut **jamais** à la
présence ni à l'absence d'une liaison : une rupture reste décidée par le module 3,
une liaison déclarée par l'étape C. Il ne modifie aucune structure, aucune
`Junction` et aucune `Connection`, et rien ne l'applique à l'extraction avant A3.

Règles fixées par Firas le 28 novembre 2026 (proposition A2 approuvée) :

- **Aucun résultat masqué.** Le résultat d'une jonction n'est pas un statut seul :
  il garde chaque conformation compatible, chaque mesure brute et chaque
  constatation (`Finding`). Le statut principal n'est qu'un résumé, choisi par
  une table de décision où les anomalies mesurables passent avant les manques :
  une anomalie mesurable n'est jamais masquée par une mesure manquante.
- **Aucune conformation choisie.** Toutes les combinaisons d'atomes compatibles
  (`altlocs_compatible` de l'étape C) sont évaluées ; des statuts différents
  donnent `ambiguous_conformations`, bloquant. Un atome d'occupation nulle n'est
  jamais une preuve (`occupancy_is_evidence` de l'étape C).
- **Squelette α reconnu par la bibliothèque, jamais par les noms d'atomes.**
  α si le code est l'un des acides aminés standards de `standard_amino_acids.yaml`,
  ou s'il est déclaré dans `imide_residues` avec un parent standard (HYP → PRO) ;
  tout autre code est inconnu et ses mesures sont non évaluables.
- **Fenêtres sans chevauchement.** Zones de distance et classes de ω forment des
  partitions vérifiées à la construction du contexte (`ReferenceDataError`
  sinon). Hors de la zone « candidate », les valeurs brutes sont gardées sans
  classement (`unclassified`).

Aucun seuil numérique n'est écrit ici : tous viennent des données de A1 et de
l'étape C, avec leurs sources. Calcul en `math` pur, sans numpy ni gemmi.
"""

from __future__ import annotations

import math
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from enum import StrEnum
from itertools import product

from pepforge.core.structure import Atom, ResidueId
from pepforge.exceptions import ReferenceDataError, StructureError
from pepforge.io.connectivity import AtomRef, altlocs_compatible, occupancy_is_evidence
from pepforge.residues.library import ResidueLibrary, load_default_library
from pepforge.residues.structure_components import (
    ANGLE_MEASURES,
    LENGTH_MEASURES,
    CovalentCriteria,
    GeometryReference,
    OmegaBounds,
    PeptideBondCriterion,
    PeptideGeometryCriteria,
    StructureComponents,
    check_peptide_bond_criterion,
    load_covalent_criteria,
    load_peptide_bond_criterion,
    load_peptide_geometry,
    load_structure_components,
)

OMEGA = "omega"
"""Nom de la torsion ω dans les résultats."""

JUNCTION_MEASURES = (*LENGTH_MEASURES, *ANGLE_MEASURES, OMEGA)
"""Mesures d'une jonction, dans l'ordre du rapport : `c_n`, `ca_c_n`, `o_c_n`, `c_n_ca`, ω."""

PEPTIDE_BOND_ELEMENTS = ("C", "N")
"""Éléments de la liaison peptidique, pour la borne covalente de l'étape C."""

ROLE_ATOMS: Mapping[str, tuple[str, str]] = {
    "ca_i": ("before", "CA"),
    "c": ("before", "C"),
    "o": ("before", "O"),
    "n": ("after", "N"),
    "ca_j": ("after", "CA"),
}
"""Atomes du squelette d'une jonction : rôle → (résidu i ou i+1, nom PDB).

Les noms servent seulement à trouver les atomes, une fois le squelette α confirmé
par la bibliothèque (`backbone_kind`) ; ils ne prouvent jamais un squelette."""

MEASURE_ATOMS: Mapping[str, tuple[str, ...]] = {
    "c_n": ("c", "n"),
    "ca_c_n": ("ca_i", "c", "n"),
    "o_c_n": ("o", "c", "n"),
    "c_n_ca": ("c", "n", "ca_j"),
    OMEGA: ("ca_i", "c", "n", "ca_j"),
}
"""Rôles des atomes de chaque mesure, dans l'ordre du calcul."""


class DistanceZone(StrEnum):
    """Zone de la distance C(i)–N(i+1). Les quatre zones forment une partition."""

    OVERLAP = "overlap"
    """d < `CovalentCriteria.min_distance` : atomes superposés."""

    CANDIDATE = "candidate"
    """min_distance ≤ d ≤ seuil du module 3 (`PeptideBondCriterion.max_c_n_distance`)."""

    AMBIGUOUS = "ambiguous_distance"
    """Seuil du module 3 < d ≤ borne covalente C–N de l'étape C."""

    BEYOND = "beyond_bond_window"
    """d > borne covalente C–N. A2 n'en déduit jamais une rupture."""


class OmegaClass(StrEnum):
    """Classe de ω : cis si |ω| ≤ `cis_max_abs`, trans si |ω| ≥ `trans_min_abs`, bornes incluses."""

    TRANS = "trans"
    CIS = "cis"
    TWISTED = "twisted"


class BackboneKind(StrEnum):
    """Type de squelette d'un résidu, lu dans la bibliothèque et jamais deviné."""

    ALPHA_STANDARD = "alpha_standard"
    """Acide aminé standard de `standard_amino_acids.yaml`."""

    ALPHA_DECLARED_IMIDE = "alpha_declared_imide"
    """Déclaré dans `imide_residues` avec un parent standard (HYP → PRO)."""

    TERMINAL_CAP = "terminal_cap"
    """Groupe terminal de `structure_components.yaml` (ACE, NH2, NME)."""

    UNKNOWN = "unknown"
    """Tout autre code (MSE, D-acide aminé, N-méthylé, aza-β³...) : non évaluable."""


class AmideClass(StrEnum):
    """Nature de l'azote du résidu i+1, qui décide du traitement d'un ω cis."""

    SECONDARY = "secondary"
    """Acide aminé standard non imide : un cis y est un « cis non-Pro »."""

    IMIDE_STANDARD = "imide_standard"
    """Acide aminé standard imide (PRO) : cis accepté et signalé."""

    IMIDE_DERIVED = "imide_derived"
    """Imide déclaré dérivé d'un standard (HYP) : cis non évaluable, bloquant."""


class MeasureState(StrEnum):
    """État d'une mesure."""

    NORMAL = "normal"
    ATYPICAL = "atypical"
    NOT_ASSESSABLE = "not_assessable"
    """Aucune référence publiée ne s'applique ; jamais converti en normal."""

    INSUFFICIENT_DATA = "insufficient_data"
    """Mesure impossible : atome absent, d'occupation nulle, ou géométrie dégénérée."""

    UNCLASSIFIED = "unclassified"
    """Mesurée, mais non classée parce que la zone de distance n'est pas « candidate »."""


class FindingKind(StrEnum):
    """Constatations, dans l'ordre des lignes de la table de décision (section 0.2)."""

    OVERLAP = "overlap"
    AMBIGUOUS_DISTANCE = "ambiguous_distance"
    BEYOND_BOND_WINDOW = "beyond_bond_window"
    TERMINAL_CAP = "terminal_cap"
    ATYPICAL_MEASURE = "atypical_measure"
    OMEGA_TWISTED = "omega_twisted"
    CIS_NON_IMIDE = "cis_non_imide"
    CIS_IMIDE_NOT_ASSESSABLE = "cis_imide_not_assessable"
    CIS_NOT_CLASSIFIED = "cis_not_classified"
    MEASURE_INSUFFICIENT_DATA = "measure_insufficient_data"
    MEASURE_NOT_ASSESSABLE = "measure_not_assessable"
    CIS_IMIDE = "cis_imide"
    AMBIGUOUS_CONFORMATIONS = "ambiguous_conformations"
    """Constatation de la jonction entière : des conformations aux statuts différents."""


BLOCKING_FINDINGS = frozenset(
    {
        FindingKind.OVERLAP,
        FindingKind.AMBIGUOUS_DISTANCE,
        FindingKind.ATYPICAL_MEASURE,
        FindingKind.OMEGA_TWISTED,
        FindingKind.CIS_NON_IMIDE,
        FindingKind.CIS_IMIDE_NOT_ASSESSABLE,
        FindingKind.CIS_NOT_CLASSIFIED,
        FindingKind.AMBIGUOUS_CONFORMATIONS,
    }
)
"""Constatations bloquantes par défaut (décisions A0, Q3, Q-A). Une constatation non
bloquante (`not_assessable`, `insufficient_data`, `terminal_cap`, `cis_imide`,
`beyond_bond_window`) reste visible ; elle ne bloque simplement pas à elle seule."""


class JunctionGeometryStatus(StrEnum):
    """Statut principal d'une conformation ou d'une jonction (douze statuts)."""

    OVERLAP = "overlap"
    AMBIGUOUS_DISTANCE = "ambiguous_distance"
    BEYOND_BOND_WINDOW = "beyond_bond_window"
    AMBIGUOUS_CONFORMATIONS = "ambiguous_conformations"
    TERMINAL_CAP = "terminal_cap"
    ATYPICAL = "atypical"
    CIS_IMIDE_NOT_ASSESSABLE = "cis_imide_not_assessable"
    CIS_NOT_CLASSIFIED = "cis_not_classified"
    INSUFFICIENT_DATA = "insufficient_data"
    NOT_ASSESSABLE = "not_assessable"
    CIS_IMIDE = "cis_imide"
    NORMAL = "normal"


DECISION_TABLE: tuple[tuple[frozenset[FindingKind], JunctionGeometryStatus], ...] = (
    (frozenset({FindingKind.OVERLAP}), JunctionGeometryStatus.OVERLAP),
    (frozenset({FindingKind.AMBIGUOUS_DISTANCE}), JunctionGeometryStatus.AMBIGUOUS_DISTANCE),
    (frozenset({FindingKind.BEYOND_BOND_WINDOW}), JunctionGeometryStatus.BEYOND_BOND_WINDOW),
    (frozenset({FindingKind.TERMINAL_CAP}), JunctionGeometryStatus.TERMINAL_CAP),
    (
        frozenset(
            {FindingKind.ATYPICAL_MEASURE, FindingKind.OMEGA_TWISTED, FindingKind.CIS_NON_IMIDE}
        ),
        JunctionGeometryStatus.ATYPICAL,
    ),
    (
        frozenset({FindingKind.CIS_IMIDE_NOT_ASSESSABLE}),
        JunctionGeometryStatus.CIS_IMIDE_NOT_ASSESSABLE,
    ),
    (frozenset({FindingKind.CIS_NOT_CLASSIFIED}), JunctionGeometryStatus.CIS_NOT_CLASSIFIED),
    (
        frozenset({FindingKind.MEASURE_INSUFFICIENT_DATA}),
        JunctionGeometryStatus.INSUFFICIENT_DATA,
    ),
    (frozenset({FindingKind.MEASURE_NOT_ASSESSABLE}), JunctionGeometryStatus.NOT_ASSESSABLE),
    (frozenset({FindingKind.CIS_IMIDE}), JunctionGeometryStatus.CIS_IMIDE),
)
"""Table de décision d'une conformation : la première ligne dont une constatation est
présente donne le statut principal ; sans aucune, le statut est `normal`."""


# --- Contexte : données de référence déjà chargées ------------------------------------


@dataclass(frozen=True)
class GeometryContext:
    """Données de référence d'une évaluation, chargées ailleurs (A1, étape C, module 1).

    La construction vérifie que les fenêtres ne se recouvrent pas ; sinon
    `ReferenceDataError`, jamais un classement qui dépendrait de l'ordre des tests.
    """

    geometry: PeptideGeometryCriteria
    bond: PeptideBondCriterion
    covalent: CovalentCriteria
    components: StructureComponents
    library: ResidueLibrary

    def __post_init__(self) -> None:
        check_windows(self.bond, self.covalent, self.geometry.omega)
        if not self.geometry.outlier_sigma > 0:
            raise ReferenceDataError(
                f"Seuil d'anomalie de {self.geometry.outlier_sigma} σ non positif"
            )

    def describe(self) -> dict[str, object]:
        """Valeurs et sources appliquées, telles qu'elles seront recopiées dans le rapport."""
        return {
            "distance_zones": {
                "overlap_below": self.covalent.min_distance,
                "candidate_max": self.bond.max_c_n_distance,
                "ambiguous_max": self.covalent.max_distance(*PEPTIDE_BOND_ELEMENTS),
                "candidate_source": self.bond.source,
                "covalent": self.covalent.describe(),
            },
            "peptide_geometry": self.geometry.describe(),
        }


def check_windows(
    bond: PeptideBondCriterion, covalent: CovalentCriteria, omega: OmegaBounds
) -> None:
    """Vérifie que zones de distance et classes de ω forment des partitions.

    Distance : `min_distance < seuil du module 3 ≤ borne covalente C–N`, avec la
    garde de A1 (`référence < seuil`). ω : `0 < cis_max_abs < trans_min_abs ≤ 180`.
    Des bornes qui se recouvrent lèvent `ReferenceDataError`.
    """
    check_peptide_bond_criterion(bond, covalent)
    if not covalent.min_distance < bond.max_c_n_distance:
        raise ReferenceDataError(
            f"Fenêtres de distance qui se recouvrent : recouvrement sous {covalent.min_distance} Å "
            f"et zone candidate jusqu'à {bond.max_c_n_distance} Å"
        )
    if not 0 < omega.cis_max_abs < omega.trans_min_abs <= 180:
        raise ReferenceDataError(
            f"Classes de ω qui se recouvrent : cis si |ω| ≤ {omega.cis_max_abs}°, "
            f"trans si |ω| ≥ {omega.trans_min_abs}° ; attendu 0 < cis < trans ≤ 180"
        )


def load_geometry_context() -> GeometryContext:
    """Assemble le contexte depuis les chargeurs existants (aucun fichier lu ici)."""
    library = load_default_library()
    covalent = load_covalent_criteria()
    return GeometryContext(
        geometry=load_peptide_geometry(library),
        bond=load_peptide_bond_criterion(covalent=covalent),
        covalent=covalent,
        components=load_structure_components(library),
        library=library,
    )


# --- Calcul pur -------------------------------------------------------------------------

Vector = tuple[float, float, float]


def _vector(start: Atom, end: Atom) -> Vector:
    return (end.x - start.x, end.y - start.y, end.z - start.z)


def _dot(u: Vector, v: Vector) -> float:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _cross(u: Vector, v: Vector) -> Vector:
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _norm(u: Vector) -> float:
    return math.sqrt(_dot(u, u))


def distance(a: Atom, b: Atom) -> float:
    """Distance entre deux atomes, en Å."""
    return math.dist((a.x, a.y, a.z), (b.x, b.y, b.z))


def angle(a: Atom, b: Atom, c: Atom) -> float | None:
    """Angle a–b–c en degrés, dans [0°, 180°] ; `None` si un vecteur est nul.

    Calculé par `atan2(|u × v|, u · v)`, plus stable que `acos` près de 0° et 180°.
    """
    u, v = _vector(b, a), _vector(b, c)
    if _norm(u) == 0 or _norm(v) == 0:
        return None
    return math.degrees(math.atan2(_norm(_cross(u, v)), _dot(u, v)))


def dihedral(a: Atom, b: Atom, c: Atom, d: Atom) -> float | None:
    """Dièdre a–b–c–d en degrés, dans ]−180°, 180°], convention de signe IUPAC.

    `None` si la liaison centrale est nulle ou si trois atomes consécutifs sont
    alignés (dièdre indéfini). Aucune tolérance numérique n'est ajoutée.
    """
    b1, b2, b3 = _vector(a, b), _vector(b, c), _vector(c, d)
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    if _norm(b2) == 0 or _norm(n1) == 0 or _norm(n2) == 0:
        return None
    return normalize_dihedral(math.degrees(math.atan2(_norm(b2) * _dot(b1, n2), _dot(n1, n2))))


def normalize_dihedral(value: float) -> float:
    """Ramène un angle en degrés dans ]−180°, 180°]."""
    if not math.isfinite(value):
        raise ValueError(f"Dièdre non fini : {value!r}")
    turned = math.fmod(value, 360)
    if turned <= -180:
        turned += 360
    elif turned > 180:
        turned -= 360
    return turned


def classify_omega(value: float, bounds: OmegaBounds) -> OmegaClass:
    """cis si |ω| ≤ `cis_max_abs`, trans si |ω| ≥ `trans_min_abs`, tordu entre (bornes incluses)."""
    magnitude = abs(normalize_dihedral(value))
    if magnitude <= bounds.cis_max_abs:
        return OmegaClass.CIS
    if magnitude >= bounds.trans_min_abs:
        return OmegaClass.TRANS
    return OmegaClass.TWISTED


def classify_measure(
    value: float, reference: GeometryReference, outlier_sigma: float
) -> tuple[MeasureState, float]:
    """Atypique si `abs(value − référence) > outlier_sigma × σ` (comparaison stricte, Q7).

    Renvoie l'état et l'écart signé exprimé en σ. La forme multiplicative est
    exacte aux bornes : un écart d'exactement 4σ est normal.
    """
    deviation = value - reference.value
    state = (
        MeasureState.ATYPICAL
        if abs(deviation) > outlier_sigma * reference.sigma
        else MeasureState.NORMAL
    )
    return state, deviation / reference.sigma


def distance_zone(d: float, bond: PeptideBondCriterion, covalent: CovalentCriteria) -> DistanceZone:
    """Zone de la distance C–N : recouvrement, candidate, ambiguë, au-delà de la fenêtre."""
    if d < covalent.min_distance:
        return DistanceZone.OVERLAP
    if d <= bond.max_c_n_distance:
        return DistanceZone.CANDIDATE
    if d <= covalent.max_distance(*PEPTIDE_BOND_ELEMENTS):
        return DistanceZone.AMBIGUOUS
    return DistanceZone.BEYOND


# --- Nature des résidus, d'après la bibliothèque seule --------------------------------


def backbone_kind(code: str, context: GeometryContext) -> BackboneKind:
    """Type de squelette d'un code de résidu, d'après les données seules (section 0.8).

    1. acide aminé standard de la bibliothèque : α ;
    2. code de `imide_residues` dont le parent satisfait la règle 1 : α ;
    3. groupe terminal de `structure_components.yaml` : capuchon ;
    4. tout autre code : inconnu.

    Le code est pris tel qu'il est écrit, sans correction de casse.
    """
    residue = context.library.residues.get(code)
    if residue is not None and residue.standard:
        return BackboneKind.ALPHA_STANDARD
    parent_code = context.geometry.imide_parents.get(code)
    if parent_code is not None and parent_code != code:
        parent = context.library.residues.get(parent_code)
        if parent is not None and parent.standard:
            return BackboneKind.ALPHA_DECLARED_IMIDE
    if code in context.components.n_terminal_caps or code in context.components.c_terminal_caps:
        return BackboneKind.TERMINAL_CAP
    return BackboneKind.UNKNOWN


def amide_class(code: str, context: GeometryContext) -> AmideClass | None:
    """Nature de l'azote d'un résidu α ; `None` si elle n'est pas classée (ou pas α)."""
    kind = backbone_kind(code, context)
    if kind is BackboneKind.ALPHA_STANDARD:
        if context.geometry.imide_parents.get(code) == code:
            return AmideClass.IMIDE_STANDARD
        return AmideClass.SECONDARY
    if kind is BackboneKind.ALPHA_DECLARED_IMIDE:
        return AmideClass.IMIDE_DERIVED
    return None


def cis_finding(amide: AmideClass | None) -> FindingKind:
    """Constatation d'un ω cis selon l'azote du résidu i+1 (décisions A0, Q3, Q-A).

    Un azote non classé donne `cis_not_classified`, distinct des états Pro et Hyp :
    il n'est jamais assimilé à un imide, ni jugé par la règle cis non-Pro.
    """
    if amide is AmideClass.SECONDARY:
        return FindingKind.CIS_NON_IMIDE
    if amide is AmideClass.IMIDE_STANDARD:
        return FindingKind.CIS_IMIDE
    if amide is AmideClass.IMIDE_DERIVED:
        return FindingKind.CIS_IMIDE_NOT_ASSESSABLE
    return FindingKind.CIS_NOT_CLASSIFIED


# --- Résultats --------------------------------------------------------------------------


@dataclass(frozen=True)
class GeometryValue:
    """Une mesure d'une conformation : valeur brute, référence appliquée et état."""

    measure: str
    atoms: tuple[str, ...]
    """Étiquettes des atomes mesurés (avec leur conformation), ou attendus s'ils manquent."""

    value: float | None
    """Valeur brute (Å ou degrés), gardée dès qu'elle est définie, même non classée."""

    state: MeasureState
    reason: str
    reference_class: str | None = None
    reference_measure: str | None = None
    """Clé de référence appliquée (`c_n_ca_cis`, par exemple)."""

    reference: GeometryReference | None = None
    deviation_sigma: float | None = None
    """Écart signé à la référence, en σ."""

    relative_to_trans: bool = False
    """Vrai si la référence, établie sur des liaisons trans, juge une jonction non trans."""

    def to_dict(self) -> dict[str, object]:
        return {
            "measure": self.measure,
            "atoms": list(self.atoms),
            "value": self.value,
            "state": self.state.value,
            "reason": self.reason,
            "reference_class": self.reference_class,
            "reference_measure": self.reference_measure,
            "reference": None
            if self.reference is None
            else {
                "value": self.reference.value,
                "sigma": self.reference.sigma,
                "source": self.reference.source,
            },
            "deviation_sigma": self.deviation_sigma,
            "relative_to_trans": self.relative_to_trans,
        }


@dataclass(frozen=True)
class Finding:
    """Une constatation, rattachée à une conformation et, s'il y a lieu, à une mesure."""

    kind: FindingKind
    conformation: str
    """Étiquette de la conformation (vide : sans indicateur) ; `*` pour la jonction entière."""

    measure: str | None
    detail: str

    @property
    def blocking(self) -> bool:
        return self.kind in BLOCKING_FINDINGS

    def to_dict(self) -> dict[str, object]:
        return {
            "kind": self.kind.value,
            "conformation": self.conformation,
            "measure": self.measure,
            "detail": self.detail,
            "blocking": self.blocking,
        }


@dataclass(frozen=True)
class ConformationGeometry:
    """Résultat complet d'une combinaison compatible d'atomes."""

    label: str
    """Indicateur de conformation (vide si aucun), suffixé `#k` si plusieurs combinaisons
    partagent le même indicateur (atomes en double)."""

    alt_loc: str
    atoms: tuple[AtomRef, ...]
    """Atomes réellement utilisés, dans l'ordre CA(i), C(i), O(i), N(i+1), CA(i+1)."""

    distance: float | None
    zone: DistanceZone | None
    omega_class: OmegaClass | None
    measures: tuple[GeometryValue, ...]
    findings: tuple[Finding, ...]
    status: JunctionGeometryStatus

    def measure(self, name: str) -> GeometryValue:
        for value in self.measures:
            if value.measure == name:
                return value
        raise KeyError(name)

    def to_dict(self) -> dict[str, object]:
        return {
            "label": self.label,
            "alt_loc": self.alt_loc,
            "atoms": [a.label() for a in self.atoms],
            "distance": self.distance,
            "zone": None if self.zone is None else self.zone.value,
            "omega_class": None if self.omega_class is None else self.omega_class.value,
            "status": self.status.value,
            "measures": [m.to_dict() for m in self.measures],
            "findings": [f.to_dict() for f in self.findings],
        }


@dataclass(frozen=True)
class JunctionGeometry:
    """Géométrie d'une jonction : statut principal et tout ce qui le justifie."""

    before: ResidueId
    after: ResidueId
    backbone: tuple[BackboneKind, BackboneKind]
    status: JunctionGeometryStatus
    conformations: tuple[ConformationGeometry, ...]
    junction_findings: tuple[Finding, ...]
    """Constatations de la jonction entière (`ambiguous_conformations`)."""

    reason: str

    @property
    def findings(self) -> tuple[Finding, ...]:
        """Toutes les constatations, de chaque conformation puis de la jonction."""
        return tuple(f for c in self.conformations for f in c.findings) + self.junction_findings

    def _of(self, kinds: frozenset[FindingKind]) -> tuple[Finding, ...]:
        return tuple(f for f in self.findings if f.kind in kinds)

    @property
    def atypical_measures(self) -> tuple[Finding, ...]:
        return self._of(
            frozenset(
                {FindingKind.ATYPICAL_MEASURE, FindingKind.OMEGA_TWISTED, FindingKind.CIS_NON_IMIDE}
            )
        )

    @property
    def not_assessable_measures(self) -> tuple[Finding, ...]:
        return self._of(frozenset({FindingKind.MEASURE_NOT_ASSESSABLE}))

    @property
    def insufficient_measures(self) -> tuple[Finding, ...]:
        return self._of(frozenset({FindingKind.MEASURE_INSUFFICIENT_DATA}))

    @property
    def blocking_reasons(self) -> tuple[Finding, ...]:
        return tuple(f for f in self.findings if f.blocking)

    def label(self) -> str:
        return f"{self.before.label()}–{self.after.label()}"

    def to_dict(self) -> dict[str, object]:
        return {
            "junction": self.label(),
            "before": self.before.label(),
            "after": self.after.label(),
            "backbone": [k.value for k in self.backbone],
            "status": self.status.value,
            "blocks_by_default": blocks_by_default(self),
            "reason": self.reason,
            "conformations": [c.to_dict() for c in self.conformations],
            "junction_findings": [f.to_dict() for f in self.junction_findings],
            "blocking_reasons": [f.to_dict() for f in self.blocking_reasons],
        }


def status_from_findings(kinds: frozenset[FindingKind]) -> JunctionGeometryStatus:
    """Statut principal d'une conformation : première ligne vraie de `DECISION_TABLE`."""
    for row, status in DECISION_TABLE:
        if kinds & row:
            return status
    return JunctionGeometryStatus.NORMAL


def blocks_by_default(junction: JunctionGeometry) -> bool:
    """Vrai si le statut est `ambiguous_conformations` ou si une constatation, dans
    n'importe quelle conformation, est bloquante. Porte sur le résultat complet,
    jamais sur le seul statut principal (interprétation I1 : rien ne l'applique avant A3)."""
    return junction.status is JunctionGeometryStatus.AMBIGUOUS_CONFORMATIONS or any(
        f.blocking for f in junction.findings
    )


# --- Évaluation d'une jonction ----------------------------------------------------------


@dataclass(frozen=True)
class _Combination:
    alt_loc: str
    atoms: Mapping[str, Atom | None]
    missing: Mapping[str, str]
    """Rôle → raison de l'absence (atome absent, occupation nulle, autre conformation)."""


def _role_label(role: str, residues: Mapping[str, ResidueId]) -> str:
    side, name = ROLE_ATOMS[role]
    return f"{residues[side].label()}:{name}"


def _combinations(
    copies: Mapping[str, Sequence[Atom]], residues: Mapping[str, ResidueId]
) -> Iterator[_Combination]:
    """Toutes les combinaisons compatibles, par indicateur de conformation, sans choix.

    Pour un indicateur L, un atome peut venir de la conformation L ou d'aucune
    conformation ; jamais deux indicateurs différents ensemble. Un atome
    d'occupation nulle n'est jamais une preuve : il est absent, avec sa raison.
    Plusieurs copies du même atome pour un même indicateur donnent plusieurs
    combinaisons, toutes évaluées.
    """
    labels = sorted({a.alt_loc for atoms in copies.values() for a in atoms if a.alt_loc})
    for alt_loc in labels or [""]:
        options: dict[str, list[Atom | None]] = {}
        missing: dict[str, str] = {}
        for role in ROLE_ATOMS:
            candidates = [a for a in copies[role] if not a.alt_loc or a.alt_loc == alt_loc]
            evidence = sorted(
                (a for a in candidates if occupancy_is_evidence(a)),
                key=lambda a: (a.alt_loc or "", a.serial),
            )
            if evidence:
                options[role] = list(evidence)
                continue
            options[role] = [None]
            label = _role_label(role, residues)
            if candidates:
                missing[role] = f"{label} d'occupation nulle"
            elif copies[role]:
                missing[role] = f"{label} absent de la conformation {alt_loc}"
            else:
                missing[role] = f"{label} absent"
        for chosen in product(*options.values()):
            atoms = dict(zip(options, chosen, strict=True))
            present = [a for a in atoms.values() if a is not None]
            if not all(altlocs_compatible(a, b) for a in present for b in present):
                raise AssertionError("combinaison d'indicateurs incompatibles")  # pragma: no cover
            yield _Combination(alt_loc, atoms, missing)


def _raw_value(measure: str, atoms: Mapping[str, Atom | None]) -> float | None:
    used = [atoms[role] for role in MEASURE_ATOMS[measure]]
    if any(a is None for a in used):
        return None
    present = [a for a in used if a is not None]
    if measure in LENGTH_MEASURES:
        return distance(present[0], present[1])
    if measure in ANGLE_MEASURES:
        return angle(present[0], present[1], present[2])
    return dihedral(present[0], present[1], present[2], present[3])


def _atom_labels(
    measure: str, combination: _Combination, residues: Mapping[str, ResidueId]
) -> tuple[str, ...]:
    labels = []
    for role in MEASURE_ATOMS[measure]:
        atom = combination.atoms[role]
        if atom is None:
            labels.append(_role_label(role, residues))
        else:
            labels.append(
                AtomRef(atom.residue_id, atom.name, atom.element, atom.alt_loc or "").label()
            )
    return tuple(labels)


def _missing_reason(measure: str, combination: _Combination) -> str:
    reasons = [
        combination.missing[role] for role in MEASURE_ATOMS[measure] if role in combination.missing
    ]
    if reasons:
        return "données insuffisantes : " + ", ".join(dict.fromkeys(reasons))
    return "géométrie dégénérée (vecteur nul ou atomes alignés) : mesure indéfinie"


def _reference_for(
    measure: str,
    class_name: str,
    omega_class: OmegaClass | None,
    criteria: PeptideGeometryCriteria,
) -> tuple[str | None, GeometryReference | None, MeasureState | None, str]:
    """Référence d'une mesure, ou l'état et la raison qui l'empêchent."""
    grouped = criteria.reference(class_name, measure)
    if grouped is not None:
        return measure, grouped, None, ""
    if omega_class is None:
        return (
            None,
            None,
            MeasureState.INSUFFICIENT_DATA,
            f"référence {class_name} séparée trans et cis : ω non mesurable",
        )
    if omega_class is OmegaClass.TWISTED:
        return (
            None,
            None,
            MeasureState.NOT_ASSESSABLE,
            f"jonction tordue : aucune référence publiée pour {measure} ({class_name})",
        )
    key = f"{measure}_{omega_class.value}"
    split = criteria.reference(class_name, key)
    if split is None:
        return None, None, MeasureState.NOT_ASSESSABLE, f"aucune référence {key} ({class_name})"
    return key, split, None, ""


def _measure_finding(value: GeometryValue, label: str) -> Finding | None:
    kinds = {
        MeasureState.ATYPICAL: FindingKind.ATYPICAL_MEASURE,
        MeasureState.NOT_ASSESSABLE: FindingKind.MEASURE_NOT_ASSESSABLE,
        MeasureState.INSUFFICIENT_DATA: FindingKind.MEASURE_INSUFFICIENT_DATA,
    }
    kind = kinds.get(value.state)
    return None if kind is None else Finding(kind, label, value.measure, value.reason)


def _zone_detail(zone: DistanceZone, d: float, context: GeometryContext) -> str:
    bound = context.covalent.max_distance(*PEPTIDE_BOND_ELEMENTS)
    if zone is DistanceZone.OVERLAP:
        return (
            f"C–N de {d:.3f} Å sous la distance minimale {context.covalent.min_distance} Å : "
            "atomes superposés ; mesures brutes gardées, aucune classée"
        )
    if zone is DistanceZone.AMBIGUOUS:
        return (
            f"C–N de {d:.3f} Å entre le seuil du module 3 ({context.bond.max_c_n_distance} Å) "
            f"et la borne covalente C–N ({bound:.2f} Å) : distance ambiguë ; mesures brutes "
            "gardées, aucune classée"
        )
    return (
        f"C–N de {d:.3f} Å au-delà de la borne covalente C–N ({bound:.2f} Å) ; A2 ne décide "
        "jamais d'une rupture (module 3) ; mesures brutes gardées, aucune classée"
    )


def _assess_combination(
    combination: _Combination,
    label: str,
    residues: Mapping[str, ResidueId],
    kinds: tuple[BackboneKind, BackboneKind],
    context: GeometryContext,
) -> ConformationGeometry:
    raw = {m: _raw_value(m, combination.atoms) for m in JUNCTION_MEASURES}
    labels = {m: _atom_labels(m, combination, residues) for m in JUNCTION_MEASURES}
    used = tuple(
        AtomRef(a.residue_id, a.name, a.element, a.alt_loc or "")
        for a in combination.atoms.values()
        if a is not None
    )
    findings: list[Finding] = []
    values: dict[str, GeometryValue] = {}

    def keep(
        measure: str,
        state: MeasureState,
        reason: str,
        *,
        reference_class: str | None = None,
        reference_measure: str | None = None,
        reference: GeometryReference | None = None,
        deviation_sigma: float | None = None,
        relative_to_trans: bool = False,
    ) -> None:
        values[measure] = GeometryValue(
            measure,
            labels[measure],
            raw[measure],
            state,
            reason,
            reference_class=reference_class,
            reference_measure=reference_measure,
            reference=reference,
            deviation_sigma=deviation_sigma,
            relative_to_trans=relative_to_trans,
        )

    def missing(measure: str) -> None:
        keep(measure, MeasureState.INSUFFICIENT_DATA, _missing_reason(measure, combination))

    d = raw["c_n"]
    zone = None if d is None else distance_zone(d, context.bond, context.covalent)
    omega_class: OmegaClass | None = None
    cap = BackboneKind.TERMINAL_CAP in kinds
    if cap:
        capped = [
            residues[side].label()
            for side, k in zip(("before", "after"), kinds, strict=True)
            if k is BackboneKind.TERMINAL_CAP
        ]
        findings.append(
            Finding(
                FindingKind.TERMINAL_CAP,
                label,
                None,
                f"groupe terminal {', '.join(capped)} : C–N rapporté sans jugement en σ, "
                "aucune référence de capuchon",
            )
        )

    if zone is not None and zone is not DistanceZone.CANDIDATE:
        assert d is not None
        findings.append(
            Finding(FindingKind(zone.value), label, "c_n", _zone_detail(zone, d, context))
        )
        for measure in JUNCTION_MEASURES:
            if raw[measure] is None:
                missing(measure)
            else:
                keep(
                    measure,
                    MeasureState.UNCLASSIFIED,
                    f"zone de distance {zone.value} : valeur brute, non classée",
                )
    elif zone is None:
        for measure in JUNCTION_MEASURES:
            missing(measure)
    elif cap:
        for measure in JUNCTION_MEASURES:
            if raw[measure] is None:
                missing(measure)
            else:
                keep(measure, MeasureState.NOT_ASSESSABLE, "groupe terminal : aucune référence")
    else:
        alpha = all(
            k in (BackboneKind.ALPHA_STANDARD, BackboneKind.ALPHA_DECLARED_IMIDE) for k in kinds
        )
        unconfirmed = ", ".join(
            residues[side].label()
            for side, k in zip(("before", "after"), kinds, strict=True)
            if k is BackboneKind.UNKNOWN
        )
        # ω : évalué seulement si les deux squelettes α sont confirmés par la bibliothèque.
        omega = raw[OMEGA]
        if not alpha:
            keep(
                OMEGA,
                MeasureState.NOT_ASSESSABLE,
                f"squelette α non confirmé par la bibliothèque : {unconfirmed}",
            )
        elif omega is None:
            missing(OMEGA)
        else:
            omega_class = classify_omega(omega, context.geometry.omega)
            if omega_class is OmegaClass.TRANS:
                keep(OMEGA, MeasureState.NORMAL, f"ω = {omega:.1f}° : trans")
            elif omega_class is OmegaClass.TWISTED:
                keep(OMEGA, MeasureState.ATYPICAL, f"ω = {omega:.1f}° : tordu")
                findings.append(
                    Finding(
                        FindingKind.OMEGA_TWISTED,
                        label,
                        OMEGA,
                        f"ω = {omega:.1f}° entre {context.geometry.omega.cis_max_abs}° et "
                        f"{context.geometry.omega.trans_min_abs}° : jonction tordue",
                    )
                )
            else:
                kind = cis_finding(amide_class(residues["after"].name, context))
                state = {
                    FindingKind.CIS_NON_IMIDE: MeasureState.ATYPICAL,
                    FindingKind.CIS_IMIDE: MeasureState.NORMAL,
                }.get(kind, MeasureState.NOT_ASSESSABLE)
                detail = {
                    FindingKind.CIS_NON_IMIDE: "cis devant un acide aminé standard non imide",
                    FindingKind.CIS_IMIDE: "cis devant une proline : accepté et signalé",
                    FindingKind.CIS_IMIDE_NOT_ASSESSABLE: (
                        "cis devant un imide dérivé déclaré : longueurs et angles non "
                        "évaluables, ni normal ni atypique"
                    ),
                }.get(kind, "cis devant un azote dont la nature n'est pas classée")
                keep(OMEGA, state, f"ω = {omega:.1f}° : {detail}")
                findings.append(
                    Finding(
                        kind,
                        label,
                        OMEGA,
                        f"ω = {omega:.1f}° ({residues['after'].label()}) : {detail}",
                    )
                )
        # Longueurs et angles : seulement entre deux acides aminés standards.
        standard = all(k is BackboneKind.ALPHA_STANDARD for k in kinds)
        class_name = context.geometry.residue_classes.get(residues["after"].name, "general")
        for measure in (*LENGTH_MEASURES, *ANGLE_MEASURES):
            if not standard:
                other = ", ".join(
                    residues[side].label()
                    for side, k in zip(("before", "after"), kinds, strict=True)
                    if k is not BackboneKind.ALPHA_STANDARD
                )
                keep(
                    measure,
                    MeasureState.NOT_ASSESSABLE,
                    f"résidu non standard ({other}) : aucune référence publiée",
                )
                continue
            key, reference, blocked, why = _reference_for(
                measure, class_name, omega_class, context.geometry
            )
            if raw[measure] is None:
                missing(measure)
                continue
            if reference is None:
                assert blocked is not None
                keep(measure, blocked, why, reference_class=class_name)
                continue
            value = raw[measure]
            assert value is not None
            state, deviation = classify_measure(value, reference, context.geometry.outlier_sigma)
            relative = key == measure and omega_class in (OmegaClass.CIS, OmegaClass.TWISTED)
            keep(
                measure,
                state,
                f"{value:.3f} contre {reference.value} ± {reference.sigma} ({class_name}, "
                f"{key}) : écart de {deviation:+.2f} σ"
                + (" ; référence trans appliquée à une jonction non trans" if relative else ""),
                reference_class=class_name,
                reference_measure=key,
                reference=reference,
                deviation_sigma=deviation,
                relative_to_trans=relative,
            )

    ordered = tuple(values[m] for m in JUNCTION_MEASURES)
    for entry in ordered:
        if entry.measure == OMEGA and omega_class is not None:
            continue  # ω classé : sa constatation propre (tordu, cis) est déjà écrite
        finding = _measure_finding(entry, label)
        if finding is not None:
            findings.append(finding)
    order = {kind: i for i, kind in enumerate(FindingKind)}
    rank = {m: i for i, m in enumerate(JUNCTION_MEASURES)}
    findings.sort(key=lambda f: (order[f.kind], -1 if f.measure is None else rank[f.measure]))
    status = status_from_findings(frozenset(f.kind for f in findings))
    if status is JunctionGeometryStatus.NORMAL and not (
        omega_class is OmegaClass.TRANS and all(v.state is MeasureState.NORMAL for v in ordered)
    ):
        raise AssertionError(f"statut normal incohérent pour {label!r}")  # pragma: no cover
    return ConformationGeometry(
        label=label,
        alt_loc=combination.alt_loc,
        atoms=used,
        distance=d,
        zone=zone,
        omega_class=omega_class,
        measures=ordered,
        findings=tuple(findings),
        status=status,
    )


def assess_junction(
    before: tuple[ResidueId, Sequence[Atom]],
    after: tuple[ResidueId, Sequence[Atom]],
    context: GeometryContext,
) -> JunctionGeometry:
    """Mesure et classe la jonction C(i)–N(i+1) entre `before` (i) et `after` (i+1).

    Chaque argument est `(identifiant du résidu, atomes du résidu)`, la forme de
    l'extraction du module 3. Un atome qui n'appartient pas au résidu annoncé lève
    `StructureError` : il ne serait jamais ignoré en silence. Les atomes ne sont
    pas modifiés. Le résultat est déterministe : conformations triées par
    indicateur, constatations par ligne de la table de décision puis par mesure.
    """
    residues = {"before": before[0], "after": after[0]}
    for rid, atoms in (before, after):
        stray = sorted({a.residue_id.label() for a in atoms if a.residue_id != rid})
        if stray:
            raise StructureError(
                f"Atomes de {', '.join(stray)} transmis comme atomes de {rid.label()}"
            )
    sides = {"before": before[1], "after": after[1]}
    copies = {
        role: [a for a in sides[side] if a.name == name]
        for role, (side, name) in ROLE_ATOMS.items()
    }
    kinds = (backbone_kind(before[0].name, context), backbone_kind(after[0].name, context))
    combinations = list(_combinations(copies, residues))
    counts: dict[str, int] = {}
    for combination in combinations:
        counts[combination.alt_loc] = counts.get(combination.alt_loc, 0) + 1
    seen: dict[str, int] = {}
    conformations = []
    for combination in combinations:
        seen[combination.alt_loc] = seen.get(combination.alt_loc, 0) + 1
        label = combination.alt_loc
        if counts[combination.alt_loc] > 1:
            label = f"{combination.alt_loc}#{seen[combination.alt_loc]}"
        conformations.append(_assess_combination(combination, label, residues, kinds, context))
    statuses = {c.status for c in conformations}
    junction_findings: tuple[Finding, ...] = ()
    if len(statuses) == 1:
        status = conformations[0].status
        reason = (
            f"{len(conformations)} conformation(s), statut commun {status.value}"
            if len(conformations) > 1
            else f"statut {status.value}"
        )
    else:
        status = JunctionGeometryStatus.AMBIGUOUS_CONFORMATIONS
        shown = ", ".join(
            f"{c.label or '(sans indicateur)'} : {c.status.value}" for c in conformations
        )
        reason = f"conformations aux statuts différents ({shown}) : aucune n'est choisie"
        junction_findings = (Finding(FindingKind.AMBIGUOUS_CONFORMATIONS, "*", None, reason),)
    return JunctionGeometry(
        before=before[0],
        after=after[0],
        backbone=kinds,
        status=status,
        conformations=tuple(conformations),
        junction_findings=junction_findings,
        reason=reason,
    )
