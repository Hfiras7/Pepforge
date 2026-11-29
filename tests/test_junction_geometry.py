"""Tests de l'étape A, section A2 : géométrie locale d'une jonction C(i)–N(i+1).

Ce que vérifient ces tests, d'après la proposition A2 approuvée par Firas le
28 novembre 2026 :

- le calcul (distance, angle, dièdre) sur des coordonnées construites à la main,
  puis contre gemmi, oracle indépendant, sur les structures versionnées ;
- chaque frontière numérique, exacte et au flottant voisin, sur des nombres ;
- chaque ligne de la matrice des cas (section 5), sur une jonction construite à
  partir des références de A1 puis déformée une mesure à la fois ;
- l'agrégation : aucune constatation perdue, une anomalie mesurable jamais
  masquée par un manque, aucune conformation choisie ;
- la reconnaissance du squelette α par la bibliothèque seule.

Les longueurs de construction (CA–C, C=O, N–CA) ne sont pas des références :
elles placent les atomes, et aucune n'est jugée par A2.
"""

from __future__ import annotations

import ast
import json
import math
from collections import defaultdict
from dataclasses import replace
from itertools import pairwise
from pathlib import Path

import gemmi
import pytest

from pepforge.core.structure import Atom, Connection, ResidueId
from pepforge.exceptions import ReferenceDataError, StructureError
from pepforge.io import connectivity
from pepforge.io.connectivity import altlocs_compatible, occupancy_is_evidence
from pepforge.io.junction_geometry import (
    BLOCKING_FINDINGS,
    DECISION_TABLE,
    JUNCTION_MEASURES,
    MEASURE_ATOMS,
    OMEGA,
    AmideClass,
    BackboneKind,
    DistanceZone,
    Finding,
    FindingKind,
    GeometryContext,
    JunctionGeometry,
    JunctionGeometryStatus,
    MeasureState,
    OmegaClass,
    amide_class,
    angle,
    assess_junction,
    backbone_kind,
    blocks_by_default,
    check_windows,
    cis_finding,
    classify_measure,
    classify_omega,
    dihedral,
    distance,
    distance_zone,
    load_geometry_context,
    normalize_dihedral,
    status_from_findings,
)
from pepforge.io.structure import read_structure
from pepforge.report import Journal
from pepforge.residues.structure_components import (
    ANGLE_MEASURES,
    LENGTH_MEASURES,
    GeometryReference,
    OmegaBounds,
)

CTX = load_geometry_context()
S = JunctionGeometryStatus
K = FindingKind
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "structures"

# Longueurs de construction des atomes voisins (Å) : placement seulement, jamais jugées.
L_CA_C, L_C_O, L_N_CA = 1.52, 1.23, 1.46

# Les 20 acides aminés standards (IUPAC-IUB 1984), témoin indépendant du fichier YAML.
IUPAC_20 = frozenset(
    {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE"}
    | {"LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
)


def _ref(code: str, measure: str, omega: float = 180.0) -> float:
    """Valeur de référence de A1 pour la classe du résidu i+1 `code`."""
    class_name = CTX.geometry.residue_classes.get(code, "general")
    grouped = CTX.geometry.reference(class_name, measure)
    if grouped is not None:
        return grouped.value
    suffix = "cis" if abs(omega) <= CTX.geometry.omega.cis_max_abs else "trans"
    split = CTX.geometry.reference(class_name, f"{measure}_{suffix}")
    assert split is not None
    return split.value


def _sigma(code: str, measure: str, omega: float = 180.0) -> float:
    class_name = CTX.geometry.residue_classes.get(code, "general")
    grouped = CTX.geometry.reference(class_name, measure)
    if grouped is None:
        suffix = "cis" if abs(omega) <= CTX.geometry.omega.cis_max_abs else "trans"
        grouped = CTX.geometry.reference(class_name, f"{measure}_{suffix}")
    assert grouped is not None
    return grouped.sigma


def _atom(
    name: str,
    residue: ResidueId,
    xyz: tuple[float, float, float],
    *,
    serial: int,
    alt: str | None = None,
    occupancy: float | None = 1.0,
) -> Atom:
    return Atom(
        serial,
        name,
        name[0],
        residue.name,
        residue.number,
        residue.chain_id,
        *xyz,
        alt_loc=alt,
        insertion_code=residue.insertion_code,
        occupancy=occupancy,
    )


Residue = tuple[ResidueId, list[Atom]]


def build(
    before: str = "ALA",
    after: str = "ALA",
    *,
    d: float | None = None,
    ca_c_n: float | None = None,
    o_c_n: float | None = None,
    c_n_ca: float | None = None,
    omega: float = 180.0,
    alt: str | None = None,
    alt_roles: tuple[str, ...] = ("ca_i", "c", "o", "n", "ca_j"),
    occupancy: dict[str, float | None] | None = None,
    drop: tuple[str, ...] = (),
    numbers: tuple[int, int] = (1, 2),
    insertion: tuple[str, str] = ("", ""),
    serial: int = 1,
) -> tuple[Residue, Residue]:
    """Jonction placée à la géométrie de référence de A1, sauf les valeurs imposées."""
    rid_i = ResidueId("A", numbers[0], insertion[0], before)
    rid_j = ResidueId("A", numbers[1], insertion[1], after)
    d = _ref(after, "c_n") if d is None else d
    t1 = math.radians(_ref(after, "ca_c_n") if ca_c_n is None else ca_c_n)
    t2 = math.radians(_ref(after, "o_c_n") if o_c_n is None else o_c_n)
    t3 = math.radians(_ref(after, "c_n_ca", omega) if c_n_ca is None else c_n_ca)
    w = math.radians(omega)
    positions = {
        "ca_i": (L_CA_C * math.cos(t1), L_CA_C * math.sin(t1), 0.0),
        "c": (0.0, 0.0, 0.0),
        "o": (L_C_O * math.cos(t2), -L_C_O * math.sin(t2), 0.0),
        "n": (d, 0.0, 0.0),
        "ca_j": (
            d - L_N_CA * math.cos(t3),
            L_N_CA * math.sin(t3) * math.cos(w),
            L_N_CA * math.sin(t3) * math.sin(w),
        ),
    }
    names = {"ca_i": "CA", "c": "C", "o": "O", "n": "N", "ca_j": "CA"}
    occupancy = occupancy or {}
    first: list[Atom] = []
    second: list[Atom] = []
    for k, role in enumerate(positions):
        if role in drop:
            continue
        atom = _atom(
            names[role],
            rid_i if role in ("ca_i", "c", "o") else rid_j,
            positions[role],
            serial=serial + k,
            alt=alt if role in alt_roles else None,
            occupancy=occupancy.get(role, 1.0),
        )
        (first if role in ("ca_i", "c", "o") else second).append(atom)
    return (rid_i, first), (rid_j, second)


def merge(*junctions: tuple[Residue, Residue]) -> tuple[Residue, Residue]:
    """Réunit plusieurs conformations d'une même jonction, comme dans un fichier réel :
    tous les atomes de la première, puis seulement les atomes à indicateur des suivantes."""
    (rid_i, first), (rid_j, second) = junctions[0]
    for other in junctions[1:]:
        first = first + [a for a in other[0][1] if a.alt_loc]
        second = second + [a for a in other[1][1] if a.alt_loc]
    return (rid_i, first), (rid_j, second)


def assess(junction: tuple[Residue, Residue], context: GeometryContext = CTX) -> JunctionGeometry:
    return assess_junction(junction[0], junction[1], context)


def kinds(result: JunctionGeometry) -> list[tuple[str, str, str | None]]:
    return [(f.kind.value, f.conformation, f.measure) for f in result.findings]


def deviated(code: str, measure: str, n_sigma: float, omega: float = 180.0) -> float:
    return _ref(code, measure, omega) + n_sigma * _sigma(code, measure, omega)


# --- Calcul pur ---------------------------------------------------------------------------


def _p(x: float, y: float, z: float, name: str = "X") -> Atom:
    return Atom(1, name, "C", "ALA", 1, "A", x, y, z)


@pytest.mark.parametrize(
    ("c", "expected"),
    [
        ((1.0, 0.0, 0.0), 0.0),
        ((0.0, 1.0, 0.0), 90.0),
        ((-1.0, 0.0, 0.0), 180.0),
        ((0.5, math.sqrt(3) / 2, 0.0), 60.0),
    ],
)
def test_angle_on_hand_built_points(c: tuple[float, float, float], expected: float) -> None:
    result = angle(_p(2.0, 0.0, 0.0), _p(0.0, 0.0, 0.0), _p(*c))
    assert result == pytest.approx(expected, abs=1e-12)


def test_angle_with_a_null_vector_is_undefined() -> None:
    assert angle(_p(0.0, 0.0, 0.0), _p(0.0, 0.0, 0.0), _p(1.0, 0.0, 0.0)) is None
    assert angle(_p(1.0, 0.0, 0.0), _p(0.0, 0.0, 0.0), _p(0.0, 0.0, 0.0)) is None


@pytest.mark.parametrize("expected", [0.0, 60.0, -60.0, 90.0, -90.0, 120.0, -150.0, 180.0])
def test_dihedral_on_hand_built_points_keeps_the_iupac_sign(expected: float) -> None:
    """a sur +x, d tourné de `expected` autour de l'axe b→c (+z) : dièdre = `expected`."""
    w = math.radians(expected)
    a, b, c = _p(1.0, 0.0, 0.0), _p(0.0, 0.0, 0.0), _p(0.0, 0.0, 1.0)
    d = _p(math.cos(w), math.sin(w), 1.0)
    value = dihedral(a, b, c, d)
    assert value is not None
    assert abs(normalize_dihedral(value - expected)) < 1e-9
    assert abs(normalize_dihedral(value - _expected(a, b, c, d))) < 1e-9


def _expected(a: Atom, b: Atom, c: Atom, d: Atom) -> float:
    pos = [gemmi.Position(x.x, x.y, x.z) for x in (a, b, c, d)]
    return math.degrees(gemmi.calculate_dihedral(*pos))


def test_dihedral_is_undefined_for_aligned_atoms_or_a_null_central_bond() -> None:
    assert dihedral(_p(0, 0, 0), _p(1, 0, 0), _p(2, 0, 0), _p(2, 1, 0)) is None
    assert dihedral(_p(0, 1, 0), _p(1, 0, 0), _p(1, 0, 0), _p(2, 1, 0)) is None
    assert dihedral(_p(0, 1, 0), _p(1, 0, 0), _p(2, 0, 0), _p(3, 0, 0)) is None


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (-180.0, 180.0),
        (180.0, 180.0),
        (210.0, -150.0),
        (-210.0, 150.0),
        (540.0, 180.0),
        (-540.0, 180.0),
        (360.0, 0.0),
        (0.0, 0.0),
        (-0.0, 0.0),
        (179.5, 179.5),
    ],
)
def test_normalize_dihedral_into_the_half_open_interval(value: float, expected: float) -> None:
    assert normalize_dihedral(value) == expected


@pytest.mark.parametrize("value", [math.inf, -math.inf, math.nan])
def test_normalize_dihedral_refuses_a_non_finite_value(value: float) -> None:
    with pytest.raises(ValueError):
        normalize_dihedral(value)


def _corpus() -> list[tuple[str, Atom, Atom, Atom, Atom, Atom]]:
    """Jonctions des structures versionnées : (nom, CA(i), C(i), O(i), N(i+1), CA(i+1))."""
    found = []
    files = [
        (DATA / "capped_peptide.cif", None),
        (DATA / "nmr_two_models.pdb", 1),
        (DATA / "reference" / "4ZHL.cif.gz", None),
        (DATA / "reference" / "6WQA.cif.gz", None),
        (DATA / "reference" / "7DDO.pdb.gz", 1),
    ]
    for path, model in files:
        structure = read_structure(path, journal=Journal(), model=model)
        atoms: dict[tuple[ResidueId, str], Atom] = {}
        for a in structure.atoms:
            atoms.setdefault((a.residue_id, a.name), a)
        rids = structure.residue_ids()
        for i, j in pairwise(rids):
            needed = [(i, "CA"), (i, "C"), (i, "O"), (j, "N"), (j, "CA")]
            if all(k in atoms for k in needed):
                ca, c, o, n, ca2 = (atoms[k] for k in needed)
                found.append((f"{path.name}:{i.label()}", ca, c, o, n, ca2))
    return found


CORPUS = _corpus()


def test_the_gemmi_oracle_covers_real_junctions() -> None:
    assert len(CORPUS) > 1000


def test_calculation_agrees_with_gemmi_on_every_real_junction() -> None:
    """gemmi, oracle indépendant (tests seulement) : 1e-9 Å, 1e-6° sur toutes les jonctions."""
    worst = {"distance": 0.0, "angle": 0.0, "omega": 0.0}
    for _, ca, c, o, n, ca2 in CORPUS:
        p = {
            k: gemmi.Position(a.x, a.y, a.z)
            for k, a in zip("acons", (ca, c, o, n, ca2), strict=True)
        }
        worst["distance"] = max(worst["distance"], abs(distance(c, n) - p["c"].dist(p["n"])))
        for ours, theirs in (
            (angle(ca, c, n), gemmi.calculate_angle(p["a"], p["c"], p["n"])),
            (angle(o, c, n), gemmi.calculate_angle(p["o"], p["c"], p["n"])),
            (angle(c, n, ca2), gemmi.calculate_angle(p["c"], p["n"], p["s"])),
        ):
            assert ours is not None
            worst["angle"] = max(worst["angle"], abs(ours - math.degrees(theirs)))
        ours_w = dihedral(ca, c, n, ca2)
        assert ours_w is not None
        theirs_w = math.degrees(gemmi.calculate_dihedral(p["a"], p["c"], p["n"], p["s"]))
        gap = abs(normalize_dihedral(ours_w - theirs_w))
        worst["omega"] = max(worst["omega"], gap)
    assert worst["distance"] < 1e-9
    assert worst["angle"] < 1e-6
    assert worst["omega"] < 1e-6


def test_the_builder_places_atoms_at_the_requested_geometry() -> None:
    (_, first), (_, second) = build(ca_c_n=110.0, o_c_n=125.0, c_n_ca=118.0, omega=-170.0, d=1.31)
    ca, c, o = first
    n, ca2 = second
    assert distance(c, n) == pytest.approx(1.31)
    assert angle(ca, c, n) == pytest.approx(110.0)
    assert angle(o, c, n) == pytest.approx(125.0)
    assert angle(c, n, ca2) == pytest.approx(118.0)
    assert dihedral(ca, c, n, ca2) == pytest.approx(-170.0)


# --- Frontières, sur des nombres ------------------------------------------------------------

BOUNDS = CTX.geometry.omega
CIS, TRANS = BOUNDS.cis_max_abs, BOUNDS.trans_min_abs


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (180.0, OmegaClass.TRANS),
        (-180.0, OmegaClass.TRANS),
        (TRANS, OmegaClass.TRANS),
        (-TRANS, OmegaClass.TRANS),
        (math.nextafter(TRANS, 0.0), OmegaClass.TWISTED),
        (-math.nextafter(TRANS, 0.0), OmegaClass.TWISTED),
        (CIS, OmegaClass.CIS),
        (-CIS, OmegaClass.CIS),
        (math.nextafter(CIS, 90.0), OmegaClass.TWISTED),
        (-math.nextafter(CIS, 90.0), OmegaClass.TWISTED),
        (0.0, OmegaClass.CIS),
        (90.0, OmegaClass.TWISTED),
        (210.0, OmegaClass.TRANS),
        (330.0, OmegaClass.CIS),
    ],
)
def test_omega_classes_have_inclusive_bounds(value: float, expected: OmegaClass) -> None:
    assert classify_omega(value, BOUNDS) is expected


REF = GeometryReference(1.0, 0.25, "test")


@pytest.mark.parametrize(
    ("value", "state"),
    [
        (2.0, MeasureState.NORMAL),  # écart d'exactement 4σ : normal (comparaison stricte)
        (0.0, MeasureState.NORMAL),
        (math.nextafter(2.0, 3.0), MeasureState.ATYPICAL),
        (-math.ulp(1.0), MeasureState.ATYPICAL),  # 1 − (−ulp) > 1 : premier écart au-delà de 4σ
        (1.0, MeasureState.NORMAL),
    ],
)
def test_four_sigma_is_a_strict_bound(value: float, state: MeasureState) -> None:
    assert classify_measure(value, REF, 4.0)[0] is state


def test_deviation_is_signed_and_expressed_in_sigma() -> None:
    assert classify_measure(1.5, REF, 4.0)[1] == 2.0
    assert classify_measure(0.5, REF, 4.0)[1] == -2.0


MIN_D = CTX.covalent.min_distance
CAND = CTX.bond.max_c_n_distance
BOUND = CTX.covalent.max_distance("C", "N")


@pytest.mark.parametrize(
    ("d", "zone"),
    [
        (math.nextafter(MIN_D, 0.0), DistanceZone.OVERLAP),
        (MIN_D, DistanceZone.CANDIDATE),
        (CAND, DistanceZone.CANDIDATE),
        (math.nextafter(CAND, 3.0), DistanceZone.AMBIGUOUS),
        (BOUND, DistanceZone.AMBIGUOUS),
        (math.nextafter(BOUND, 3.0), DistanceZone.BEYOND),
        (14.1, DistanceZone.BEYOND),
    ],
)
def test_distance_zones_at_their_exact_bounds(d: float, zone: DistanceZone) -> None:
    assert distance_zone(d, CTX.bond, CTX.covalent) is zone


def test_distance_zone_values_are_the_a1_and_step_c_ones() -> None:
    """0,63 Å (étape C), 1,80 Å (module 3), 1,92 Å = 0,76 + 0,71 + 0,45 (étape C, calculé)."""
    assert (MIN_D, CAND) == (0.63, 1.8)
    assert pytest.approx(1.92) == BOUND


def test_the_ambiguous_bound_follows_the_covalent_criteria_given() -> None:
    """La borne de la zone ambiguë est celle de `CovalentCriteria`, jamais recopiée."""
    wider = replace(CTX.covalent, tolerance=0.6)
    assert distance_zone(2.0, CTX.bond, wider) is DistanceZone.AMBIGUOUS
    assert distance_zone(2.0, CTX.bond, CTX.covalent) is DistanceZone.BEYOND


# --- Contexte et fenêtres -------------------------------------------------------------------


def test_default_context_describes_its_values_and_sources() -> None:
    described = CTX.describe()
    zones = described["distance_zones"]
    assert isinstance(zones, dict)
    assert zones["overlap_below"] == MIN_D
    assert zones["candidate_max"] == CAND
    assert zones["ambiguous_max"] == pytest.approx(BOUND)
    json.dumps(described)


def test_overlapping_distance_windows_are_refused() -> None:
    with pytest.raises(ReferenceDataError, match="se recouvrent"):
        check_windows(CTX.bond, replace(CTX.covalent, min_distance=1.8), BOUNDS)
    with pytest.raises(ReferenceDataError, match="se recouvrent"):
        replace(CTX, covalent=replace(CTX.covalent, min_distance=2.0))


def test_a_candidate_window_beyond_the_covalent_bound_is_refused() -> None:
    with pytest.raises(ReferenceDataError, match="borne covalente"):
        check_windows(replace(CTX.bond, max_c_n_distance=1.95), CTX.covalent, BOUNDS)


@pytest.mark.parametrize(("cis", "trans"), [(30.0, 30.0), (150.0, 30.0), (0.0, 150.0), (30, 181)])
def test_overlapping_omega_classes_are_refused(cis: float, trans: float) -> None:
    with pytest.raises(ReferenceDataError, match="ω"):
        check_windows(CTX.bond, CTX.covalent, OmegaBounds(cis, trans, "test"))


def test_a_non_positive_outlier_sigma_is_refused() -> None:
    with pytest.raises(ReferenceDataError, match="σ"):
        replace(CTX, geometry=replace(CTX.geometry, outlier_sigma=0.0))


# --- Squelette α, d'après la bibliothèque seule -----------------------------------------------


def test_exactly_the_twenty_iupac_codes_are_standard_alpha_residues() -> None:
    """Un ajout ou un retrait dans `standard_amino_acids.yaml` doit faire échouer ce test."""
    assert set(CTX.library.residues) == IUPAC_20
    for code in IUPAC_20:
        assert backbone_kind(code, CTX) is BackboneKind.ALPHA_STANDARD


def test_hyp_is_alpha_only_through_its_declared_standard_parent() -> None:
    assert CTX.geometry.imide_parents["HYP"] == "PRO"
    assert backbone_kind("HYP", CTX) is BackboneKind.ALPHA_DECLARED_IMIDE
    parents = {k: v for k, v in CTX.geometry.imide_parents.items() if k != "HYP"}
    undeclared = replace(CTX, geometry=replace(CTX.geometry, imide_parents=parents))
    assert backbone_kind("HYP", undeclared) is BackboneKind.UNKNOWN


def test_a_declared_parent_that_is_not_standard_confirms_nothing() -> None:
    parents = {**CTX.geometry.imide_parents, "XYZ": "HYP"}
    context = replace(CTX, geometry=replace(CTX.geometry, imide_parents=parents))
    assert backbone_kind("XYZ", context) is BackboneKind.UNKNOWN


@pytest.mark.parametrize("code", ["ACE", "NH2", "NME"])
def test_terminal_caps_come_from_structure_components(code: str) -> None:
    assert backbone_kind(code, CTX) is BackboneKind.TERMINAL_CAP


@pytest.mark.parametrize("code", ["MSE", "DAL", "MAA", "SAR", "AZB", "ala", "", "UNK"])
def test_any_other_code_is_unknown(code: str) -> None:
    assert backbone_kind(code, CTX) is BackboneKind.UNKNOWN
    assert amide_class(code, CTX) is None


def test_amide_classes() -> None:
    assert amide_class("ALA", CTX) is AmideClass.SECONDARY
    assert amide_class("GLY", CTX) is AmideClass.SECONDARY
    assert amide_class("PRO", CTX) is AmideClass.IMIDE_STANDARD
    assert amide_class("HYP", CTX) is AmideClass.IMIDE_DERIVED
    assert amide_class("NH2", CTX) is None


def test_cis_findings_by_amide_class_keep_four_distinct_states() -> None:
    table = {
        AmideClass.SECONDARY: K.CIS_NON_IMIDE,
        AmideClass.IMIDE_STANDARD: K.CIS_IMIDE,
        AmideClass.IMIDE_DERIVED: K.CIS_IMIDE_NOT_ASSESSABLE,
        None: K.CIS_NOT_CLASSIFIED,
    }
    for amide, kind in table.items():
        assert cis_finding(amide) is kind
    assert len(set(table.values())) == 4
    assert K.CIS_NOT_CLASSIFIED in BLOCKING_FINDINGS  # Q-A
    assert status_from_findings(frozenset({K.CIS_NOT_CLASSIFIED})) is S.CIS_NOT_CLASSIFIED


# --- Table de décision et blocage ----------------------------------------------------------


def test_blocking_findings_are_the_decided_ones() -> None:
    assert (
        frozenset(
            {
                K.OVERLAP,
                K.AMBIGUOUS_DISTANCE,
                K.ATYPICAL_MEASURE,
                K.OMEGA_TWISTED,
                K.CIS_NON_IMIDE,
                K.CIS_IMIDE_NOT_ASSESSABLE,
                K.CIS_NOT_CLASSIFIED,
                K.AMBIGUOUS_CONFORMATIONS,
            }
        )
        == BLOCKING_FINDINGS
    )


@pytest.mark.parametrize(
    ("found", "status"),
    [
        ({K.OVERLAP, K.TERMINAL_CAP}, S.OVERLAP),
        ({K.AMBIGUOUS_DISTANCE, K.MEASURE_INSUFFICIENT_DATA}, S.AMBIGUOUS_DISTANCE),
        ({K.BEYOND_BOND_WINDOW, K.TERMINAL_CAP}, S.BEYOND_BOND_WINDOW),
        ({K.TERMINAL_CAP, K.MEASURE_NOT_ASSESSABLE}, S.TERMINAL_CAP),
        ({K.ATYPICAL_MEASURE, K.MEASURE_INSUFFICIENT_DATA}, S.ATYPICAL),
        ({K.OMEGA_TWISTED, K.MEASURE_NOT_ASSESSABLE}, S.ATYPICAL),
        ({K.CIS_NON_IMIDE}, S.ATYPICAL),
        ({K.CIS_IMIDE, K.ATYPICAL_MEASURE}, S.ATYPICAL),
        ({K.CIS_IMIDE_NOT_ASSESSABLE, K.MEASURE_NOT_ASSESSABLE}, S.CIS_IMIDE_NOT_ASSESSABLE),
        ({K.CIS_NOT_CLASSIFIED, K.MEASURE_INSUFFICIENT_DATA}, S.CIS_NOT_CLASSIFIED),
        ({K.MEASURE_INSUFFICIENT_DATA, K.MEASURE_NOT_ASSESSABLE}, S.INSUFFICIENT_DATA),
        ({K.MEASURE_NOT_ASSESSABLE, K.CIS_IMIDE}, S.NOT_ASSESSABLE),
        ({K.CIS_IMIDE}, S.CIS_IMIDE),
        (set(), S.NORMAL),
    ],
)
def test_decision_table_rows(found: set[FindingKind], status: JunctionGeometryStatus) -> None:
    assert status_from_findings(frozenset(found)) is status


def test_measurable_anomalies_come_before_missing_data_in_the_table() -> None:
    order = [row for row, _ in DECISION_TABLE]
    atypical = next(i for i, row in enumerate(order) if K.ATYPICAL_MEASURE in row)
    missing = next(i for i, row in enumerate(order) if K.MEASURE_INSUFFICIENT_DATA in row)
    not_assessable = next(i for i, row in enumerate(order) if K.MEASURE_NOT_ASSESSABLE in row)
    assert atypical < missing < not_assessable


def test_blocks_by_default_reads_every_finding_not_only_the_status() -> None:
    result = assess(build())
    assert not blocks_by_default(result)
    conformation = replace(
        result.conformations[0],
        findings=(Finding(K.ATYPICAL_MEASURE, "", "c_n", "injecté"),),
    )
    hidden = replace(result, conformations=(conformation,))
    assert hidden.status is S.NORMAL
    assert blocks_by_default(hidden)


def test_blocks_by_default_for_an_ambiguous_status_without_any_other_finding() -> None:
    result = replace(assess(build()), status=S.AMBIGUOUS_CONFORMATIONS)
    assert blocks_by_default(result)


# --- Matrice des cas particuliers (section 5) ------------------------------------------------


def test_trans_between_two_standards_within_four_sigma_is_normal() -> None:
    result = assess(build())
    assert result.status is S.NORMAL
    assert result.findings == ()
    (conformation,) = result.conformations
    assert conformation.omega_class is OmegaClass.TRANS
    assert conformation.zone is DistanceZone.CANDIDATE
    assert [m.state for m in conformation.measures] == [MeasureState.NORMAL] * 5
    assert not blocks_by_default(result)


@pytest.mark.parametrize("measure", ["c_n", "ca_c_n", "o_c_n", "c_n_ca"])
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_one_measure_beyond_four_sigma_is_atypical_and_named(measure: str, sign: float) -> None:
    value = deviated("ALA", measure, sign * 4.5)
    result = assess(build(**{"d" if measure == "c_n" else measure: value}))  # type: ignore[arg-type]
    assert result.status is S.ATYPICAL
    assert kinds(result) == [("atypical_measure", "", measure)]
    entry = result.conformations[0].measure(measure)
    assert entry.state is MeasureState.ATYPICAL
    assert entry.value == pytest.approx(value)
    assert entry.reference is not None
    assert entry.deviation_sigma == pytest.approx(sign * 4.5)
    assert entry.reference_class == "general"
    assert blocks_by_default(result)


@pytest.mark.parametrize("n_sigma", [3.9, -3.9])
def test_a_measure_within_four_sigma_stays_normal(n_sigma: float) -> None:
    result = assess(build(c_n_ca=deviated("ALA", "c_n_ca", n_sigma)))
    assert result.status is S.NORMAL


def test_missing_oxygen_never_hides_a_measurable_anomaly() -> None:
    """Exemple imposé : O(i) absent et C–N–CA à plus de 4σ → atypique, bloquant."""
    result = assess(build(c_n_ca=deviated("ALA", "c_n_ca", 5.0), drop=("o",)))
    assert result.status is S.ATYPICAL
    assert kinds(result) == [
        ("atypical_measure", "", "c_n_ca"),
        ("measure_insufficient_data", "", "o_c_n"),
    ]
    assert blocks_by_default(result)
    assert result.atypical_measures[0].measure == "c_n_ca"
    assert result.insufficient_measures[0].measure == "o_c_n"
    assert "A:ALA1:O absent" in result.insufficient_measures[0].detail


@pytest.mark.parametrize(
    ("dropped", "missing"),
    [
        (("o",), ["o_c_n"]),
        (("ca_i",), ["ca_c_n", OMEGA]),
        (("ca_j",), ["c_n_ca", OMEGA]),
    ],
)
def test_a_missing_ca_or_o_with_the_rest_normal_is_insufficient(
    dropped: tuple[str, ...], missing: list[str]
) -> None:
    result = assess(build(drop=dropped))
    assert result.status is S.INSUFFICIENT_DATA
    assert [f.measure for f in result.insufficient_measures] == missing
    assert not blocks_by_default(result)


def test_a_proline_c_n_ca_without_omega_cannot_choose_its_reference() -> None:
    """C–N–CA de la proline dépend de ω (trans ou cis) : sans CA(i), ni l'un ni l'autre."""
    result = assess(build(after="PRO", drop=("ca_i",)))
    assert result.status is S.INSUFFICIENT_DATA
    entry = result.conformations[0].measure("c_n_ca")
    assert entry.value is not None
    assert entry.state is MeasureState.INSUFFICIENT_DATA
    assert "ω non mesurable" in entry.reason
    assert [f.measure for f in result.insufficient_measures] == ["ca_c_n", "c_n_ca", OMEGA]


@pytest.mark.parametrize("role", ["c", "n"])
def test_a_missing_carbon_or_nitrogen_leaves_no_measure(role: str) -> None:
    result = assess(build(drop=(role,)))
    assert result.status is S.INSUFFICIENT_DATA
    (conformation,) = result.conformations
    assert conformation.distance is None
    assert conformation.zone is None
    assert [f.measure for f in result.findings] == list(JUNCTION_MEASURES)
    assert not blocks_by_default(result)


@pytest.mark.parametrize("role", ["c", "n", "ca_i", "o", "ca_j"])
@pytest.mark.parametrize("occupancy", [0.0, -0.0])
def test_zero_occupancy_is_never_evidence(role: str, occupancy: float) -> None:
    result = assess(build(occupancy={role: occupancy}))
    assert result.status is S.INSUFFICIENT_DATA
    assert any("d'occupation nulle" in f.detail for f in result.findings)


def test_absent_occupancy_is_accepted() -> None:
    occupancy: dict[str, float | None] = {r: None for r in ("ca_i", "c", "o", "n", "ca_j")}
    assert assess(build(occupancy=occupancy)).status is S.NORMAL


@pytest.mark.parametrize("omega", [90.0, -90.0, 149.0, -31.0])
def test_twisted_omega_is_atypical_and_blocking(omega: float) -> None:
    result = assess(build(omega=omega))
    assert result.status is S.ATYPICAL
    assert ("omega_twisted", "", OMEGA) in kinds(result)
    assert result.conformations[0].measure(OMEGA).state is MeasureState.ATYPICAL
    assert blocks_by_default(result)


def test_cis_before_a_standard_non_imide_is_atypical_against_trans_references() -> None:
    result = assess(build(omega=0.0))
    assert result.status is S.ATYPICAL
    assert kinds(result) == [("cis_non_imide", "", OMEGA)]
    conformation = result.conformations[0]
    for measure in ("c_n", "ca_c_n", "o_c_n", "c_n_ca"):
        assert conformation.measure(measure).relative_to_trans
        assert "référence trans" in conformation.measure(measure).reason
    assert blocks_by_default(result)


def test_cis_pro_with_normal_measures_is_accepted_and_reported() -> None:
    result = assess(build(after="PRO", omega=-5.0))
    assert result.status is S.CIS_IMIDE
    assert kinds(result) == [("cis_imide", "", OMEGA)]
    c_n_ca = result.conformations[0].measure("c_n_ca")
    assert c_n_ca.reference_measure == "c_n_ca_cis"
    assert c_n_ca.reference is not None and c_n_ca.reference.value == 127.0
    assert not c_n_ca.relative_to_trans
    assert not blocks_by_default(result)
    # Défaut F2-34 (A4.3) : cis-Pro accepté et signalé, ω normal, jamais atypique.
    assert result.conformations[0].measure(OMEGA).state is MeasureState.NORMAL, (
        "cis-Pro accepté : la mesure ω doit rester normale"
    )


def test_cis_pro_with_another_anomaly_is_atypical_and_keeps_cis_imide() -> None:
    result = assess(build(after="PRO", omega=0.0, o_c_n=deviated("PRO", "o_c_n", 6.0)))
    assert result.status is S.ATYPICAL
    assert kinds(result) == [("atypical_measure", "", "o_c_n"), ("cis_imide", "", OMEGA)]
    assert blocks_by_default(result)


def test_trans_pro_uses_its_own_c_n_ca_reference() -> None:
    normal = assess(build(after="PRO"))
    assert normal.status is S.NORMAL
    entry = normal.conformations[0].measure("c_n_ca")
    assert entry.reference_measure == "c_n_ca_trans"
    assert entry.reference is not None and entry.reference.value == 119.3
    # La valeur cis (127,0°) en trans est à plus de 4σ de 119,3 ± 1,5.
    shifted = assess(build(after="PRO", c_n_ca=127.0))
    assert shifted.status is S.ATYPICAL
    assert kinds(shifted) == [("atypical_measure", "", "c_n_ca")]


def test_twisted_x_pro_leaves_c_n_ca_not_assessable_and_stays_blocked_by_omega() -> None:
    result = assess(build(after="PRO", omega=100.0, c_n_ca=123.0))
    assert result.status is S.ATYPICAL
    assert kinds(result) == [
        ("omega_twisted", "", OMEGA),
        ("measure_not_assessable", "", "c_n_ca"),
    ]
    assert result.conformations[0].measure("c_n_ca").reference is None
    assert blocks_by_default(result)
    # Défaut F2-35, ex-EQ-02 (A4.3) : motif exact de la mesure non évaluable.
    c_n_ca = result.conformations[0].measure("c_n_ca")
    assert c_n_ca.state is MeasureState.NOT_ASSESSABLE
    assert c_n_ca.reason == "jonction tordue : aucune référence publiée pour c_n_ca (proline)"


@pytest.mark.parametrize(("before", "after"), [("ALA", "HYP"), ("HYP", "ALA"), ("HYP", "HYP")])
def test_trans_junction_with_hyp_evaluates_omega_only(before: str, after: str) -> None:
    result = assess(build(before, after))
    assert result.status is S.NOT_ASSESSABLE
    conformation = result.conformations[0]
    assert conformation.measure(OMEGA).state is MeasureState.NORMAL
    assert conformation.omega_class is OmegaClass.TRANS
    for measure in ("c_n", "ca_c_n", "o_c_n", "c_n_ca"):
        assert conformation.measure(measure).state is MeasureState.NOT_ASSESSABLE
        assert conformation.measure(measure).reference is None
    assert not blocks_by_default(result)


def test_cis_before_hyp_is_blocking_and_neither_normal_nor_atypical() -> None:
    result = assess(build(after="HYP", omega=10.0))
    assert result.status is S.CIS_IMIDE_NOT_ASSESSABLE
    assert ("cis_imide_not_assessable", "", OMEGA) in kinds(result)
    assert ("cis_non_imide", "", OMEGA) not in kinds(result)
    assert result.conformations[0].measure(OMEGA).state is MeasureState.NOT_ASSESSABLE
    assert blocks_by_default(result)


def test_twisted_x_hyp_keeps_its_blocking_power() -> None:
    result = assess(build(after="HYP", omega=120.0))
    assert result.status is S.ATYPICAL
    assert ("omega_twisted", "", OMEGA) in kinds(result)


def test_hyp_without_its_declaration_is_unknown_and_omega_not_assessed() -> None:
    parents = {k: v for k, v in CTX.geometry.imide_parents.items() if k != "HYP"}
    undeclared = replace(CTX, geometry=replace(CTX.geometry, imide_parents=parents))
    result = assess(build(after="HYP", omega=10.0), undeclared)
    assert result.status is S.NOT_ASSESSABLE
    assert result.conformations[0].measure(OMEGA).state is MeasureState.NOT_ASSESSABLE
    assert result.conformations[0].omega_class is None
    assert not any(f.kind.value.startswith("cis") for f in result.findings)


@pytest.mark.parametrize("code", ["MAA", "SAR", "MLE"])
@pytest.mark.parametrize("omega", [0.0, 180.0])
def test_n_methylated_residues_are_never_judged_by_the_cis_non_pro_rule(
    code: str, omega: float
) -> None:
    """Q5 : aucune classification N-méthyle dans le dépôt : non évaluable, jamais cis non-Pro."""
    result = assess(build(after=code, omega=omega))
    assert result.status is S.NOT_ASSESSABLE
    assert result.status not in (S.NORMAL, S.ATYPICAL)
    assert not any(f.kind.value.startswith("cis") for f in result.findings)
    assert result.conformations[0].measure(OMEGA).value == pytest.approx(omega, abs=1e-9)
    assert not blocks_by_default(result)


@pytest.mark.parametrize(("before", "after"), [("MSE", "ALA"), ("ALA", "MSE"), ("ALA", "DAL")])
def test_unconfirmed_backbones_are_not_assessable(before: str, after: str) -> None:
    result = assess(build(before, after))
    assert result.status is S.NOT_ASSESSABLE
    omega = result.conformations[0].measure(OMEGA)
    assert omega.state is MeasureState.NOT_ASSESSABLE
    assert "squelette α non confirmé" in omega.reason


def test_an_aza_like_residue_with_an_atom_named_ca_is_not_treated_as_alpha() -> None:
    """Q6 : les noms N, CA, C ne prouvent jamais un squelette α."""
    result = assess(build(after="AZB", omega=0.0))
    conformation = result.conformations[0]
    assert conformation.measure(OMEGA).value is not None
    assert conformation.measure(OMEGA).state is MeasureState.NOT_ASSESSABLE
    assert conformation.omega_class is None
    assert result.status is S.NOT_ASSESSABLE


@pytest.mark.parametrize(("before", "after"), [("ACE", "ALA"), ("ALA", "NH2"), ("ALA", "NME")])
def test_terminal_caps_report_c_n_without_judging_it(before: str, after: str) -> None:
    result = assess(build(before, after, d=1.5))
    assert result.status is S.TERMINAL_CAP
    c_n = result.conformations[0].measure("c_n")
    assert c_n.state is MeasureState.NOT_ASSESSABLE
    assert c_n.value == pytest.approx(1.5)
    assert c_n.deviation_sigma is None
    assert c_n.reason == "groupe terminal : aucune référence"
    assert kinds(result)[0] == ("terminal_cap", "", None)
    assert not blocks_by_default(result)


def test_overlap_is_blocking_before_any_sigma_and_keeps_raw_values() -> None:
    result = assess(build(d=0.5, c_n_ca=60.0))
    assert result.status is S.OVERLAP
    assert kinds(result) == [("overlap", "", "c_n")]
    conformation = result.conformations[0]
    assert conformation.distance == pytest.approx(0.5)
    for entry in conformation.measures:
        assert entry.state is MeasureState.UNCLASSIFIED
        assert entry.value is not None
        assert entry.reference is None
    assert conformation.omega_class is None
    assert blocks_by_default(result)


def test_overlap_with_a_terminal_cap_is_an_overlap() -> None:
    result = assess(build("ALA", "NH2", d=0.5))
    assert result.status is S.OVERLAP
    assert ("terminal_cap", "", None) in kinds(result)
    assert blocks_by_default(result)


def test_ambiguous_distance_is_blocking_and_keeps_raw_angles_unclassified() -> None:
    result = assess(build(d=1.85, ca_c_n=90.0, omega=0.0))
    assert result.status is S.AMBIGUOUS_DISTANCE
    assert kinds(result) == [("ambiguous_distance", "", "c_n")]
    conformation = result.conformations[0]
    assert conformation.measure("ca_c_n").value == pytest.approx(90.0)
    assert conformation.measure(OMEGA).value == pytest.approx(0.0, abs=1e-9)
    assert {m.state for m in conformation.measures} == {MeasureState.UNCLASSIFIED}
    assert blocks_by_default(result)


def test_beyond_the_bond_window_is_reported_without_deciding_a_break() -> None:
    result = assess(build(d=2.5))
    assert result.status is S.BEYOND_BOND_WINDOW
    assert kinds(result) == [("beyond_bond_window", "", "c_n")]
    assert "jamais d'une rupture" in result.findings[0].detail
    assert {m.state for m in result.conformations[0].measures} == {MeasureState.UNCLASSIFIED}
    assert not blocks_by_default(result)


def test_missing_atoms_outside_the_candidate_zone_are_still_reported() -> None:
    result = assess(build(d=2.5, drop=("o",)))
    assert result.status is S.BEYOND_BOND_WINDOW
    assert ("measure_insufficient_data", "", "o_c_n") in kinds(result)


@pytest.mark.parametrize(
    ("numbers", "insertion"), [((1, 2), ("", "")), ((52, 52), ("", "A")), ((10, 40), ("", ""))]
)
def test_numbering_never_changes_the_geometry(
    numbers: tuple[int, int], insertion: tuple[str, str]
) -> None:
    assert assess(build(numbers=numbers, insertion=insertion)).status is S.NORMAL


def test_the_class_is_carried_by_residue_i_plus_one() -> None:
    to_gly = assess(build("ALA", "GLY"))
    from_gly = assess(build("GLY", "ALA"))
    assert to_gly.conformations[0].measure("c_n").reference_class == "glycine"
    assert from_gly.conformations[0].measure("c_n").reference_class == "general"
    assert to_gly.status is S.NORMAL and from_gly.status is S.NORMAL
    # La glycine en i+1 est jugée contre ses propres valeurs : 1,336 Å y est à moins de 4σ.
    assert assess(build("ALA", "GLY", d=1.336)).status is S.NORMAL


def test_degenerate_geometry_makes_the_measure_insufficient() -> None:
    (rid_i, first), after = build()
    ca, c, o = first
    stacked = replace(ca, x=c.x, y=c.y, z=c.z)
    result = assess(((rid_i, [stacked, c, o]), after))
    assert result.status is S.INSUFFICIENT_DATA
    assert [f.measure for f in result.insufficient_measures] == ["ca_c_n", OMEGA]
    assert "dégénérée" in result.insufficient_measures[0].detail


# --- Conformations alternatives ---------------------------------------------------------------


def test_same_statuses_give_the_common_status_with_every_conformation_kept() -> None:
    junction = merge(
        build(alt="A", alt_roles=("ca_j",), serial=1),
        build(alt="B", alt_roles=("ca_j",), c_n_ca=120.0, serial=11),
    )
    result = assess(junction)
    assert result.status is S.NORMAL
    assert [c.label for c in result.conformations] == ["A", "B"]
    assert [c.status for c in result.conformations] == [S.NORMAL, S.NORMAL]


def test_cis_and_trans_conformations_are_ambiguous_and_both_kept() -> None:
    junction = merge(
        build(alt="A", alt_roles=("ca_j",), omega=0.0, serial=1),
        build(alt="B", alt_roles=("ca_j",), serial=11),
    )
    result = assess(junction)
    assert result.status is S.AMBIGUOUS_CONFORMATIONS
    assert [c.status for c in result.conformations] == [S.ATYPICAL, S.NORMAL]
    assert [c.omega_class for c in result.conformations] == [OmegaClass.CIS, OmegaClass.TRANS]
    assert ("cis_non_imide", "A", OMEGA) in kinds(result)
    assert ("ambiguous_conformations", "*", None) in kinds(result)
    assert "aucune n'est choisie" in result.reason
    # Q-D : les valeurs brutes de chaque conformation restent disponibles.
    assert all(c.measure(OMEGA).value is not None for c in result.conformations)
    assert blocks_by_default(result)


def test_normal_and_atypical_conformations_are_ambiguous_with_labels_kept() -> None:
    junction = merge(
        build(alt="A", alt_roles=("o",), serial=1),
        build(alt="B", alt_roles=("o",), o_c_n=deviated("ALA", "o_c_n", 6.0), serial=11),
    )
    result = assess(junction)
    assert result.status is S.AMBIGUOUS_CONFORMATIONS
    assert ("atypical_measure", "B", "o_c_n") in kinds(result)
    assert [c.label for c in result.conformations] == ["A", "B"]


def test_evaluable_and_insufficient_conformations_are_ambiguous() -> None:
    """Q-B : comparaison sur les statuts stricts (O de B d'occupation nulle)."""
    junction = merge(
        build(alt="A", alt_roles=("o",), serial=1),
        build(alt="B", alt_roles=("o",), occupancy={"o": 0.0}, serial=11),
    )
    result = assess(junction)
    assert result.status is S.AMBIGUOUS_CONFORMATIONS
    assert [c.status for c in result.conformations] == [S.NORMAL, S.INSUFFICIENT_DATA]
    assert blocks_by_default(result)


def test_two_atypical_conformations_on_different_measures_keep_both_findings() -> None:
    both = merge(
        build(alt="A", alt_roles=("o", "ca_j"), o_c_n=deviated("ALA", "o_c_n", 6.0), serial=1),
        build(alt="B", alt_roles=("o", "ca_j"), c_n_ca=deviated("ALA", "c_n_ca", -6.0), serial=11),
    )
    result = assess(both)
    assert result.status is S.ATYPICAL
    assert ("atypical_measure", "A", "o_c_n") in kinds(result)
    assert ("atypical_measure", "B", "c_n_ca") in kinds(result)
    assert len(result.atypical_measures) == 2


def test_labels_without_correspondence_are_never_paired() -> None:
    """C en A/B, N en C/D : aucune combinaison, jamais de produit entre indicateurs."""
    (rid_i, first_a), (rid_j, _) = build(alt="A", alt_roles=("c",), serial=1)
    (_, first_b), (_, _) = build(alt="B", alt_roles=("c",), serial=11)
    (_, _), (_, second_c) = build(alt="C", alt_roles=("n",), serial=21)
    (_, _), (_, second_d) = build(alt="D", alt_roles=("n",), serial=31)
    carbons = [a for a in first_a + first_b if a.name == "C"]
    others = [a for a in first_a if a.name != "C"]
    nitrogens = [a for a in second_c + second_d if a.name == "N"]
    ca_j = [a for a in second_c if a.name == "CA"]
    result = assess(((rid_i, others + carbons), (rid_j, nitrogens + ca_j)))
    assert result.status is S.INSUFFICIENT_DATA
    assert [c.label for c in result.conformations] == ["A", "B", "C", "D"]
    assert all(c.distance is None for c in result.conformations)
    assert not blocks_by_default(result)


def test_a_label_missing_on_the_other_side_makes_the_junction_ambiguous() -> None:
    (rid_i, first_a), (rid_j, second_a) = build(alt="A", alt_roles=("c", "n"), serial=1)
    (_, first_b), _ = build(alt="B", alt_roles=("c",), serial=11)
    carbons_b = [a for a in first_b if a.name == "C"]
    result = assess(((rid_i, first_a + carbons_b), (rid_j, second_a)))
    assert result.status is S.AMBIGUOUS_CONFORMATIONS
    assert [c.status for c in result.conformations] == [S.NORMAL, S.INSUFFICIENT_DATA]
    assert "absent de la conformation B" in result.conformations[1].measure("c_n").reason


@pytest.mark.parametrize(
    "roles", [("c",), ("n",), ("ca_i",), ("o",), ("ca_j",), ("c", "n"), ("o", "ca_j")]
)
def test_alternate_locations_on_any_backbone_atom(roles: tuple[str, ...]) -> None:
    """La conformation B déplace ses atomes de 1 Å hors du plan : rien n'est choisi."""
    (rid_i, first), (rid_j, second) = build(alt="A", alt_roles=roles)
    shifted = [
        replace(a, alt_loc="B", serial=a.serial + 100, z=a.z + 1.0)
        for a in first + second
        if a.alt_loc
    ]
    junction = (
        (rid_i, first + [a for a in shifted if a.residue_id == rid_i]),
        (rid_j, second + [a for a in shifted if a.residue_id == rid_j]),
    )
    result = assess(junction)
    a, b = result.conformations
    assert (a.label, b.label) == ("A", "B")
    assert a.status is S.NORMAL
    assert [m.value for m in a.measures] != [m.value for m in b.measures]
    expected = a.status if a.status is b.status else S.AMBIGUOUS_CONFORMATIONS
    assert result.status is expected


def test_atom_order_does_not_change_the_result() -> None:
    junction = merge(
        build(alt="A", alt_roles=("ca_j", "o"), serial=1),
        build(alt="B", alt_roles=("ca_j", "o"), omega=0.0, serial=11),
    )
    (rid_i, first), (rid_j, second) = junction
    reversed_junction = ((rid_i, first[::-1]), (rid_j, second[::-1]))
    assert assess(junction).to_dict() == assess(reversed_junction).to_dict()


def test_duplicated_atoms_give_several_conformations_none_chosen() -> None:
    (rid_i, first), (rid_j, second) = build()
    twisted = build(omega=90.0, serial=21)[1][1]
    extra_ca = [a for a in twisted if a.name == "CA"]
    result = assess(((rid_i, first), (rid_j, second + extra_ca)))
    assert [c.label for c in result.conformations] == ["#1", "#2"]
    assert result.status is S.AMBIGUOUS_CONFORMATIONS


# --- Contrat ------------------------------------------------------------------------------


def test_result_is_deterministic_serialisable_and_atoms_are_untouched() -> None:
    junction = merge(
        build(alt="A", alt_roles=("ca_j",), serial=1),
        build(alt="B", alt_roles=("ca_j",), omega=45.0, serial=11),
    )
    before = repr(junction)
    first, second = assess(junction), assess(junction)
    assert first == second
    assert repr(junction) == before
    text = json.dumps(first.to_dict(), ensure_ascii=False)
    assert '"ambiguous_conformations"' in text
    assert first.to_dict()["blocks_by_default"] is True


def test_atoms_of_another_residue_are_refused() -> None:
    (rid_i, first), (rid_j, second) = build()
    with pytest.raises(StructureError, match="transmis comme atomes"):
        assess_junction((rid_i, first + second), (rid_j, second), CTX)


def test_not_assessable_is_never_converted_to_normal() -> None:
    for code in ("HYP", "MSE", "MAA", "AZB"):
        result = assess(build("ALA", code))
        for conformation in result.conformations:
            for entry in conformation.measures:
                if entry.measure != OMEGA:
                    assert entry.state is MeasureState.NOT_ASSESSABLE


def test_measure_names_follow_the_a1_constants() -> None:
    assert (*LENGTH_MEASURES, *ANGLE_MEASURES, OMEGA) == JUNCTION_MEASURES
    assert set(MEASURE_ATOMS) == set(JUNCTION_MEASURES)


MODULE = ROOT / "src" / "pepforge" / "io" / "junction_geometry.py"


def test_no_decimal_constant_is_written_in_the_module() -> None:
    tree = ast.parse(MODULE.read_text(encoding="utf-8"))
    floats = [
        node.lineno
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, float)
    ]
    assert floats == []


def test_the_module_imports_neither_the_extraction_nor_numpy_nor_gemmi() -> None:
    tree = ast.parse(MODULE.read_text(encoding="utf-8"))
    imported = {
        node.module for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.module
    } | {
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
    }
    assert "pepforge.io.peptide_extraction" not in imported
    assert not {"numpy", "gemmi"} & {name.split(".")[0] for name in imported}


def test_real_files_are_accepted_and_give_no_blocking_junction_on_the_corpus() -> None:
    """Contrôle d'intégration minimal : les paires lues d'un vrai fichier sont acceptées."""
    structure = read_structure(DATA / "capped_peptide.cif", journal=Journal())
    residues: dict[ResidueId, list[Atom]] = defaultdict(list)
    for a in structure.atoms:
        residues[a.residue_id].append(a)
    polymer = [r for r in structure.residue_ids() if r.name not in ("HOH", "ZN")]
    statuses = [
        assess_junction((i, residues[i]), (j, residues[j]), CTX).status
        for i, j in pairwise(polymer)
    ]
    assert S.TERMINAL_CAP in statuses
    assert S.NORMAL in statuses


# --- Exposition des fonctions de l'étape C (section 0.5, Q-E) ---------------------------------


def test_the_private_name_is_the_public_function() -> None:
    assert connectivity._compatible is altlocs_compatible


@pytest.mark.parametrize(
    ("first", "second", "expected"),
    [
        (None, None, True),
        ("A", None, True),
        (None, "A", True),
        ("A", "A", True),
        ("A", "B", False),
        ("", "B", True),
    ],
)
def test_altloc_truth_table(first: str | None, second: str | None, expected: bool) -> None:
    a = replace(_p(0, 0, 0), alt_loc=first)
    b = replace(_p(1, 0, 0), alt_loc=second)
    assert altlocs_compatible(a, b) is expected
    assert altlocs_compatible(b, a) is expected


@pytest.mark.parametrize(
    ("occupancy", "expected"),
    [(None, True), (0.0, False), (-0.0, False), (5e-324, True), (1.0, True), (-0.5, False)],
)
def test_occupancy_truth_table(occupancy: float | None, expected: bool) -> None:
    assert occupancy_is_evidence(replace(_p(0, 0, 0), occupancy=occupancy)) is expected


def _declared(occupancy: float | None, alt: tuple[str | None, str | None] = (None, None)) -> str:
    """Statut de `assess_declared` pour une liaison C–N déclarée à 1,40 Å."""
    first = ResidueId("A", 1, "", "LYS")
    second = ResidueId("A", 101, "", "DOT")
    nz = Atom(1, "NZ", "N", "LYS", 1, "A", 0.0, 0.0, 0.0, alt_loc=alt[0], occupancy=occupancy)
    c1 = Atom(2, "C1", "C", "DOT", 101, "A", 1.4, 0.0, 0.0, alt_loc=alt[1], occupancy=1.0)
    bond = Connection("covalent", first, "NZ", second, "C1", records=("LINK",))
    return connectivity.assess_declared(bond, {first: [nz], second: [c1]}, CTX.covalent).status


@pytest.mark.parametrize(
    ("occupancy", "status"),
    [(None, "accepted"), (1.0, "accepted"), (5e-324, "accepted"), (0.0, "insufficient_data")],
)
def test_assess_declared_keeps_its_occupancy_rule(occupancy: float | None, status: str) -> None:
    """Q-E : le prédicat remplace l'expression en ligne, à comportement identique."""
    assert _declared(occupancy) == status


def test_assess_declared_keeps_its_altloc_rule() -> None:
    assert _declared(1.0, ("A", "A")) == "accepted"
    assert _declared(1.0, ("A", None)) == "accepted"
    assert _declared(1.0, ("A", "B")) == "insufficient_data"
