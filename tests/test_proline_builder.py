"""Construction de Pro (module 5, M5.2.2) : cycle de Ho et al. 2005, pucker déclaré.

Décisions de Firas du 4 décembre 2026 (9 h 28 et 9 h 51 UTC) : Q1 N–Cα = 1,468 Å (Engh et
Huber, colonne Proline) ; Q2 angles fixés = moyennes UP du tableau 2 de Ho pour les deux
puckers ; Q3 CA–C–O avant Pro = 121,8° déduit de la planéité ; Q4 refus nommé hors de la
plage de fermeture, φ jamais remplacé ; pucker déclaré par résidu.

Toutes les valeurs attendues sont écrites ici en clair. χ1 attendu est recalculé par une
fonction **indépendante** du constructeur (balayage de χ1 puis bissection, au lieu de la forme
fermée du code testé), avec ses propres valeurs recopiées de Ho et al. 2005.
"""

from __future__ import annotations

import copy
import dataclasses
import math
from pathlib import Path
from typing import Any

import pytest

from pepforge.build import PROLINE_REFUSAL, BuiltPeptide, PeptideBuilder, peptide_builder
from pepforge.build.rotamers import RotamerPolicy
from pepforge.checks import Status
from pepforge.exceptions import BuildRefusedError, ConfigurationError, ReferenceDataError
from pepforge.io.sequence import parse_sequence
from pepforge.report.journal import Journal
from pepforge.residues import backbone
from pepforge.residues.backbone import Conformation, load_backbone_geometry
from pepforge.residues.library import read_data_file
from pepforge.residues.structure_components import load_covalent_criteria
from test_peptide_builder import (
    _angle,
    _dihedral,
    _dist,
    _end_to_end,
    _load_with,
    _protonate,
    _set,
    _xyz,
)

Vec = tuple[float, float, float]

HELIX = "alpha_helix"
EXTENDED = "extended"
LENGTH_TOL = 1e-6
ANGLE_TOL = 1e-4

# Ho et al. 2005, tableau 1 (p. 1013) et tableau 2 (p. 1016), colonne UP.
RING = {"CA_CB": 1.530, "CB_CG": 1.501, "CG_CD": 1.513, "CD_N": 1.476}
FIXED = {"N_CA_CB": 103.7, "CA_CB_CG": 103.8, "CD_N_CA": 111.3}
N_CA_EH = 1.468  # Engh et Huber 2012, colonne Proline (Q1)
N_CA_HO = 1.464  # Ho et al. 2005, tableau 1 (figure 2A)
C_N_CA_PRO = 119.3  # structure_geometry.yaml, colonne Proline (trans)
CA_C_O_BEFORE_PRO = 121.8  # 360,0 − 117,1 − 121,1 (Q3)
CHI1_PUBLISHED = {"UP": -24.9, "DOWN": 27.5}
# Ho et al. 2005, tableau 2 : angles laissés libres par la fermeture, par pucker.
FREE_PUBLISHED = {
    "UP": {"cb_cg_cd": (104.0, 2.4), "cg_cd_n": (102.6, 1.3)},
    "DOWN": {"cb_cg_cd": (104.4, 2.4), "cg_cd_n": (102.8, 1.2)},
}
CA_C_O_PROLINE_COLUMN = (120.2, 2.4)  # Engh et Huber 2012, tableau 18.3.2.3, colonne Proline

# Table attendue Ac-GPG-NH2 (M5.2.0, §3.1) : 19 atomes lourds, 18 H, charge 0.
HEAVY, HYDROGENS = 19, 18


# --- Fonction indépendante (balayage + bissection) -------------------------------------------


def _norm(a: Vec) -> Vec:
    n = math.sqrt(sum(x * x for x in a))
    return (a[0] / n, a[1] / n, a[2] / n)


def _put(a: Vec, b: Vec, c: Vec, bond: float, angle: float, torsion: float) -> Vec:
    """Point D : |CD| = bond, angle B–C–D, dièdre A–B–C–D (formule NeRF, écrite à part)."""
    bc = _norm((c[0] - b[0], c[1] - b[1], c[2] - b[2]))
    ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    n = _norm(
        (
            ab[1] * bc[2] - ab[2] * bc[1],
            ab[2] * bc[0] - ab[0] * bc[2],
            ab[0] * bc[1] - ab[1] * bc[0],
        )
    )
    m = (n[1] * bc[2] - n[2] * bc[1], n[2] * bc[0] - n[0] * bc[2], n[0] * bc[1] - n[1] * bc[0])
    t, p = math.radians(angle), math.radians(torsion)
    d = (-bond * math.cos(t), bond * math.sin(t) * math.cos(p), bond * math.sin(t) * math.sin(p))
    return tuple(c[i] + d[0] * bc[i] + d[1] * m[i] + d[2] * n[i] for i in range(3))  # type: ignore[return-value]


def independent_chi1(phi: float, n_ca: float) -> dict[str, float]:
    """χ1 de chaque pucker pour φ donné (UP : χ2 > 0), ou {} sans fermeture."""
    n: Vec = (0.0, 0.0, 0.0)
    ca: Vec = (n_ca, 0.0, 0.0)
    x: Vec = (n_ca - 0.5, 1.0, 0.0)
    cb = _put(x, n, ca, RING["CA_CB"], FIXED["N_CA_CB"], 0.0)
    cd = _put(cb, ca, n, RING["CD_N"], FIXED["CD_N_CA"], phi + 60.0)

    def gap(chi1: float) -> float:
        return _dist(_put(n, ca, cb, RING["CB_CG"], FIXED["CA_CB_CG"], chi1), cd) - RING["CG_CD"]

    out: dict[str, float] = {}
    previous = gap(-180.0)
    for step in range(1, 3601):
        chi = -180.0 + step * 0.1
        here = gap(chi)
        if previous * here < 0:
            lo, hi = chi - 0.1, chi
            for _ in range(80):
                mid = (lo + hi) / 2
                if (gap(mid) > 0) == (gap(lo) > 0):
                    lo = mid
                else:
                    hi = mid
            cg = _put(n, ca, cb, RING["CB_CG"], FIXED["CA_CB_CG"], lo)
            out["UP" if _dihedral(ca, cb, cg, cd) > 0 else "DOWN"] = lo
        previous = here
    return out


def independent_bounds(n_ca: float) -> tuple[float, float]:
    def edge(inside: float, outside: float) -> float:
        for _ in range(60):
            mid = (inside + outside) / 2
            if independent_chi1(mid, n_ca):
                inside = mid
            else:
                outside = mid
        return inside

    return edge(-60.0, -120.0), edge(-60.0, 0.0)


# --- Aides -----------------------------------------------------------------------------------


def _gpg(conformation: str, pucker: str | None, **kwargs: Any) -> tuple[BuiltPeptide, Journal]:
    peptide = parse_sequence("Ac-GPG-NH2", notation="one_letter")
    journal = Journal()
    puckers = None if pucker is None else {"PRO2": pucker}
    built = PeptideBuilder(
        conformation,
        _protonate(peptide, 7.4, {}),
        proline_puckers=puckers,
        **kwargs,
        rotamers=RotamerPolicy.ccd_ideal(),
    ).construct(peptide, journal)
    return built, journal


def _probe(phi: float) -> Any:
    """Géométrie avec une seule conformation « probe » (φ demandé, ψ et ω de l'hélice)."""
    geometry = load_backbone_geometry()
    probe = Conformation("probe", phi, -41.0, 180.0, "test : φ au bord de la plage")
    return dataclasses.replace(geometry, conformations={"probe": probe})


# --- Fonction indépendante contre Ho et contre la figure ---------------------------------------


def test_independent_function_gives_the_chi1_of_ho_at_minus_62() -> None:
    """Géométrie propre de Ho (N–Cα 1,464) : χ1 −22,9 (UP), +25,3 (DOWN) (Firas, 9 h 51)."""
    chi1 = independent_chi1(-62.0, N_CA_HO)
    assert chi1["UP"] == pytest.approx(-22.9, abs=0.05)
    assert chi1["DOWN"] == pytest.approx(25.3, abs=0.05)
    assert independent_chi1(180.0, N_CA_HO) == {}


def test_independent_bounds_are_those_written_in_the_limitation() -> None:
    assert independent_bounds(N_CA_EH) == pytest.approx((-91.97, -28.03), abs=0.005)
    assert independent_bounds(N_CA_HO) == pytest.approx((-92.22, -27.78), abs=0.005)
    text = load_backbone_geometry().proline_ring.figure_2a_limitation
    assert "−91,97° et −28,03°" in text and "−92,2° à −27,8°" in text
    assert "−90,3° à" in text and "cause non trouvée" in text
    assert "aucune borne" in text and "n'est une règle" in text


# --- Table Ac-GPG-NH2 en hélice, UP et DOWN --------------------------------------------------


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_gpg_helix_matches_the_expected_table(pucker: str) -> None:
    built, _ = _gpg(HELIX, pucker)
    assert built.protonation.net_charge == 0
    elements = [a.element for a in built.structure.atoms]
    assert (len(elements) - elements.count("H"), elements.count("H")) == (HEAVY, HYDROGENS)
    xyz = _xyz(built.structure)
    n, ca, c = xyz[(2, "N")], xyz[(2, "CA")], xyz[(2, "C")]
    cb, cg, cd = xyz[(2, "CB")], xyz[(2, "CG")], xyz[(2, "CD")]
    c_prev, o_prev, ca_prev = xyz[(1, "C")], xyz[(1, "O")], xyz[(1, "CA")]
    # Squelette de Pro : φ demandé, N–Cα d'Engh et Huber (Q1).
    assert _dihedral(c_prev, n, ca, c) == pytest.approx(-62.0, abs=ANGLE_TOL)
    assert _dist(n, ca) == pytest.approx(N_CA_EH, abs=LENGTH_TOL)
    assert _angle(n, ca, c) == pytest.approx(112.1, abs=ANGLE_TOL)
    # Cycle : longueurs du tableau 1, angles fixés UP pour les deux puckers (Q2).
    for (a, b), value in {
        (ca, cb): RING["CA_CB"],
        (cb, cg): RING["CB_CG"],
        (cg, cd): RING["CG_CD"],
        (cd, n): RING["CD_N"],
    }.items():
        assert _dist(a, b) == pytest.approx(value, abs=LENGTH_TOL)
    assert _angle(n, ca, cb) == pytest.approx(FIXED["N_CA_CB"], abs=ANGLE_TOL)
    assert _angle(ca, cb, cg) == pytest.approx(FIXED["CA_CB_CG"], abs=ANGLE_TOL)
    assert _angle(cd, n, ca) == pytest.approx(FIXED["CD_N_CA"], abs=ANGLE_TOL)
    # χ5 = φ + 60 ; azote plan : C–N–Cδ = 360 − 119,3 − 111,3 = 129,4 (déduit).
    assert _dihedral(cd, n, ca, cb) == pytest.approx(-2.0, abs=ANGLE_TOL)
    assert _angle(c_prev, n, ca) == pytest.approx(C_N_CA_PRO, abs=ANGLE_TOL)
    assert _angle(c_prev, n, cd) == pytest.approx(129.4, abs=ANGLE_TOL)
    # χ1 contre la fonction indépendante (valeurs retenues) ; χ2 du signe du pucker.
    expected = independent_chi1(-62.0, N_CA_EH)[pucker]
    assert _dihedral(n, ca, cb, cg) == pytest.approx(expected, abs=1e-6)
    assert _dihedral(n, ca, cb, cg) == pytest.approx(
        {"UP": -22.6958, "DOWN": 25.1154}[pucker], abs=ANGLE_TOL
    )
    assert (_dihedral(ca, cb, cg, cd) > 0) == (pucker == "UP")
    # Carbonyle qui précède Pro : CA–C–O déduit de la planéité (Q3), somme 360,0.
    assert _angle(ca_prev, c_prev, o_prev) == pytest.approx(CA_C_O_BEFORE_PRO, abs=ANGLE_TOL)
    total = _angle(ca_prev, c_prev, n) + _angle(o_prev, c_prev, n) + _angle(ca_prev, c_prev, o_prev)
    assert total == pytest.approx(360.0, abs=ANGLE_TOL)
    # Aucun H amide sur Pro ; sept H sur Pro (HA, HB2, HB3, HG2, HG3, HD2, HD3).
    pro_h = sorted(
        a.name for a in built.structure.atoms if a.residue_number == 2 and a.element == "H"
    )
    assert pro_h == ["HA", "HB2", "HB3", "HD2", "HD3", "HG2", "HG3"]
    # La chiralité de Cα (L) est jugée à la relecture : structure.chirality PASS ci-dessous.


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_gpg_written_file_passes_the_structure_checks(tmp_path: Path, pucker: str) -> None:
    built, _ = _gpg(HELIX, pucker)
    context, rehydrogenated = _end_to_end(built, tmp_path, 7.4, {}, "pdb")
    statuses = {r.check_id: r.status for rs in context.check_results.values() for r in rs}
    assert statuses == {
        "structure.altlocs_resolved": Status.PASS,
        "structure.junction_assessment": Status.PASS,
        "structure.missing_heavy_atoms": Status.PASS,
        "structure.terminal_caps": Status.PASS,
        "structure.chirality": Status.PASS,
        "structure.clashes_intrachain": Status.FAIL,  # attendu (M5.3), MacArthur 1991 fig. 5
        "structure.hydrogens": Status.PASS,
    }
    elements = [a.element for a in rehydrogenated.atoms]
    assert (len(elements) - elements.count("H"), elements.count("H")) == (HEAVY, HYDROGENS)


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_gpg_deviations_and_limitations_are_reported(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    text = "\n".join(built.deviations)
    assert "A:PRO2 : N–Cα 1.468 Å (Engh et Huber, Q1) au lieu de 1.464 Å" in text
    published = CHI1_PUBLISHED[pucker]
    assert f"contre {published}° (Ho et al. 2005, tableau 2)" in text and "non jugé" in text
    assert "A:GLY1 : CA–C–O 121.8° déduit de la planéité (Q3) au lieu de 120.2°" in text
    assert "écart +1.6°" in text
    limitations = "\n".join(built.limitations)
    assert "MacArthur et Thornton 1991" in limitations and "p. 401, fig. 5" in limitations
    assert "−90,3° à" in limitations  # figure 2A
    assert "angles H–C–X non réajustés au pucker construit : A:PRO2, écart maximal" in limitations
    assert ("angles fixés UP" in limitations) == (pucker == "DOWN")
    (entry,) = [e for e in journal.entries if e.action == "build_peptide"]
    rings = entry.parameters["proline_rings"]
    assert len(rings) == 1
    ring = rings[0]
    assert ring["residue"] == "A:PRO2" and ring["pucker"] == pucker
    assert ring["c_n_cd"] == pytest.approx(129.4, abs=ANGLE_TOL)
    assert "Ho B. K." in entry.parameters["proline_ring_source"]


def test_ring_hydrogen_limitation_is_quantified_per_residue() -> None:
    built, _ = _gpg(HELIX, "UP")
    (line,) = [
        x for x in built.limitations if x.startswith(peptide_builder.RING_HYDROGENS_LIMITATION)
    ]
    value = float(line.split("écart maximal ")[1].split("°")[0])
    assert 0.0 < abs(value) < 5.0


# --- Refus et pucker -------------------------------------------------------------------------


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_extended_proline_is_a_named_refusal(pucker: str) -> None:
    peptide = parse_sequence("Ac-GPG-NH2", notation="one_letter")
    builder = PeptideBuilder(
        EXTENDED,
        _protonate(peptide, 7.4, {}),
        proline_puckers={"PRO2": pucker},
        rotamers=RotamerPolicy.ccd_ideal(),
    )
    journal = Journal()
    with pytest.raises(BuildRefusedError) as error:
        builder.construct(peptide, journal)
    assert PROLINE_REFUSAL == "Pro : φ hors de la plage de fermeture du cycle"
    assert str(error.value).startswith(f"{PROLINE_REFUSAL} : A:PRO2, φ = 180.0°")
    assert "jamais remplacé" in str(error.value)
    assert error.value.refusal == "proline_ring_no_closure"
    assert journal.entries[-1].action == "build_refused"
    assert journal.entries[-1].parameters["refusal"] == "proline_ring_no_closure"


@pytest.mark.parametrize("side", [0, 1])
@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_closure_bounds_inside_builds_outside_refuses(side: int, pucker: str) -> None:
    """Juste à l'intérieur (0,01°) de chaque borne calculée : construit ; juste à l'extérieur :
    refus nommé. Les bornes sont celles de la fonction indépendante (valeurs retenues)."""
    bound = independent_bounds(N_CA_EH)[side]
    inward = 1.0 if side == 0 else -1.0
    built, _ = _gpg("probe", pucker, geometry=_probe(round(bound + 0.01 * inward, 4)))
    xyz = _xyz(built.structure)
    chi2 = _dihedral(xyz[(2, "CA")], xyz[(2, "CB")], xyz[(2, "CG")], xyz[(2, "CD")])
    assert (chi2 > 0) == (pucker == "UP")
    assert any("PLANAR" in d for d in built.deviations)  # |χ2| < 10° au bord (Ho p. 1012)
    # Au-delà de la borne : refus nommé, jamais une exception Python non nommée (Firas).
    try:
        _gpg("probe", pucker, geometry=_probe(round(bound - 0.01 * inward, 4)))
    except Exception as caught:  # le type exact est l'objet du test
        error: Exception | None = caught
    else:
        error = None
    assert isinstance(error, BuildRefusedError), f"refus non nommé : {error!r}"
    assert error.refusal == "proline_ring_no_closure"


def test_missing_pucker_is_a_named_configuration_error() -> None:
    with pytest.raises(ConfigurationError, match="pucker du cycle non déclaré pour PRO2"):
        _gpg(HELIX, None)


@pytest.mark.parametrize(
    ("puckers", "message"),
    [
        ({"PRO2": "up"}, "pucker inconnu"),
        ({"PRO2": "UP", "PRO3": "UP"}, "PRO3, qui n'est pas une Pro"),
        ({"PRO1": "UP"}, "non déclaré pour PRO2"),
        ({"PRO2": "UP", "GLY1": "UP"}, "GLY1, qui n'est pas une Pro"),
        ({"PRO2": "UP", "PRO7": "DOWN"}, "PRO7, qui n'est pas une Pro"),
    ],
)
def test_wrong_pucker_declarations_are_named_errors(puckers: dict[str, str], message: str) -> None:
    peptide = parse_sequence("Ac-GPG-NH2", notation="one_letter")
    with pytest.raises(ConfigurationError, match=message):
        PeptideBuilder(
            HELIX,
            _protonate(peptide, 7.4, {}),
            proline_puckers=puckers,
            rotamers=RotamerPolicy.ccd_ideal(),
        ).build(peptide, Journal())


def test_a_closure_without_the_declared_sign_of_chi2_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Les deux solutions sont symétriques (χ2 de signes opposés) : ce refus n'arrive
    naturellement qu'à la tangence (χ2 = 0). Provoqué ici en forçant χ2 > 0 partout."""
    monkeypatch.setattr(peptide_builder, "_dihedral", lambda *points: 5.0)
    with pytest.raises(BuildRefusedError) as error:
        _gpg(HELIX, "DOWN")
    assert error.value.refusal == "proline_pucker_mismatch"
    assert "A:PRO2, DOWN" in str(error.value)


def test_n_terminal_free_proline_is_refused_and_acetylated_proline_is_built() -> None:
    peptide = parse_sequence("H-PG-OH", notation="one_letter")
    with pytest.raises(BuildRefusedError) as error:
        PeptideBuilder(
            HELIX,
            _protonate(peptide, 7.4, {}),
            proline_puckers={"PRO1": "UP"},
            rotamers=RotamerPolicy.ccd_ideal(),
        ).build(peptide, Journal())
    assert error.value.refusal == "proline_n_terminal_no_phi"
    capped = parse_sequence("Ac-PG-NH2", notation="one_letter")
    built = PeptideBuilder(
        HELIX,
        _protonate(capped, 7.4, {}),
        proline_puckers={"PRO1": "DOWN"},
        rotamers=RotamerPolicy.ccd_ideal(),
    ).construct(capped, Journal())
    xyz = _xyz(built.structure)
    assert _dihedral(xyz[(0, "C")], xyz[(1, "N")], xyz[(1, "CA")], xyz[(1, "C")]) == pytest.approx(
        -62.0, abs=ANGLE_TOL
    )
    # Carbonyle d'ACE avant Pro : CA–C–O déduit, écart rapporté sur ACE0.
    assert any(
        d.startswith("A:ACE0 : CA–C–O 121.8° déduit de la planéité (Q3)") for d in built.deviations
    )
    # Seul ACE précède Pro : la limitation de MacArthur et Thornton est sans objet.
    assert peptide_builder.PROLINE_HELIX_LIMITATION not in built.limitations


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_contact_guard_skips_the_c_cd_pair_bonded_through_n(pucker: str) -> None:
    """C(i−1)–Cδ(i) est lié par deux liaisons à travers N (C–N–Cδ) : jamais évalué ni rapporté
    parmi les contacts les plus proches, comme les autres paires 1-3 de jonction."""
    built, journal = _gpg(HELIX, pucker)
    (entry,) = [e for e in journal.entries if e.action == "build_peptide"]
    assert not any("A:GLY1:C–A:PRO2:CD" in c for c in entry.parameters["closest_contacts"])
    pairs = peptide_builder.contact_pairs(
        tuple(a for a in built.structure.atoms if a.element != "H"),
        frozenset({(0, 1), (1, 2), (2, 3), (3, 4)}),
        load_covalent_criteria(),
    )
    assert not any(p.label == "A:GLY1:C–A:PRO2:CD" for p in pairs)


# --- Données ---------------------------------------------------------------------------------


def test_proline_carbonyl_is_deduced_from_planarity_and_the_guard_stays() -> None:
    geometry = load_backbone_geometry()
    values = geometry.carbonyl("proline")
    assert values["ca_c_o"].value == pytest.approx(CA_C_O_BEFORE_PRO, abs=1e-9)
    assert "déduit de la planéité" in values["ca_c_o"].source
    assert geometry.internal_value("ca_c_o", "proline").value == 120.2  # colonne, rapportée
    without = dataclasses.replace(geometry, ca_c_o_from_planarity=frozenset())
    with pytest.raises(ReferenceDataError, match=r"358\.4"):
        without.carbonyl("proline")


def test_ring_data_and_sources() -> None:
    ring = load_backbone_geometry().proline_ring
    assert {k: v.value for k, v in ring.lengths.items()} == {
        "ca_cb": 1.530,
        "cb_cg": 1.501,
        "cg_cd": 1.513,
        "cd_n": 1.476,
    }
    assert {k: v.value for k, v in ring.fixed_angles.items()} == {
        "n_ca_cb": 103.7,
        "ca_cb_cg": 103.8,
        "cd_n_ca": 111.3,
    }
    assert {k: v.value for k, v in ring.down_angles.items()} == {
        "n_ca_cb": 103.4,
        "ca_cb_cg": 103.7,
        "cd_n_ca": 111.6,
    }
    assert ring.n_ca_ho.value == N_CA_HO and ring.phi_to_chi5 == 60.0
    assert ring.planar_chi2 == 10.0  # Ho p. 1012 : PLANAR (−10° < χ2 < 10°)
    assert {p: v.value for p, v in ring.chi1_published.items()} == CHI1_PUBLISHED
    assert "10.1110/ps.041156905" in ring.source and "p. 1016" in ring.source


@pytest.mark.parametrize(
    ("path", "value", "message"),
    [
        ("proline_ring.lengths.ca_cb", "_DELETE", "ca_cb"),
        ("proline_ring.lengths.cb_cd", [1.5, 0.01], "inconnue"),
        ("proline_ring.fixed_angles.n_ca_cb", [103.7, 0.0], "non positif"),
        ("proline_ring.phi_to_chi5", "60", "nombre"),
        ("proline_ring.planar_chi2", "_DELETE", "planar_chi2"),
        ("proline_ring.planar_chi2_source", "_DELETE", "planar_chi2_source"),
        ("proline_ring.source", " ", "source"),
        ("proline_ring.chi1_published", {"UP": [-24.9, 8.3]}, "chi1_published"),
        ("proline_ring.pucker", "UP", "inconnue"),
        ("proline_ring", "_DELETE", "proline_ring"),
        ("rules.carbonyl_ca_c_o_from_planarity", ["aza"], "inconnue"),
        ("rules.carbonyl_ca_c_o_from_planarity", "proline", "liste"),
        ("rules.carbonyl_ca_c_o_from_planarity_source", "_DELETE", "from_planarity_source"),
    ],
)
def test_malformed_ring_data_is_refused(
    monkeypatch: pytest.MonkeyPatch, path: str, value: Any, message: str
) -> None:
    from test_peptide_builder import _DELETE

    with pytest.raises(ReferenceDataError, match=message):
        _load_with(monkeypatch, _set(path, _DELETE if value == "_DELETE" else value))


def test_data_file_is_not_modified_by_the_tests() -> None:
    data = read_data_file(backbone.BACKBONE_GEOMETRY)
    assert copy.deepcopy(data)["proline_ring"]["phi_to_chi5"] == 60.0


def test_close_ring_refuses_an_unknown_pucker_by_a_named_error() -> None:
    """Garde propre à `_close_ring` : un pucker hors de UP/DOWN n'atteint jamais les tables."""
    ring = load_backbone_geometry().proline_ring
    origin = (0.0, 0.0, 0.0)
    with pytest.raises(ConfigurationError, match=r"fermeture du cycle de A:PRO2 : pucker 'up'"):
        peptide_builder._close_ring(origin, origin, origin, origin, -62.0, "up", ring, "A:PRO2")


# --- Écarts rapportés : valeur, signe (construit − référence), référence et source -----------


def _reported(journal: Journal, measure: str) -> dict[str, Any]:
    (entry,) = [e for e in journal.entries if e.action == "build_peptide"]
    found = [r for r in entry.parameters["reported_deviations"] if r["measure"] == measure]
    assert len(found) == 1, found
    return dict(found[0])


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_n_ca_deviation_is_built_minus_ho_with_its_source(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    xyz = _xyz(built.structure)
    measured = _dist(xyz[(2, "N")], xyz[(2, "CA")])
    entry = _reported(journal, "n_ca")
    assert entry["residue"] == "A:PRO2" and entry["unit"] == "Å"
    assert entry["reference"] == N_CA_HO and entry["reference_sigma"] == 0.012
    assert entry["built"] == pytest.approx(measured, abs=LENGTH_TOL)
    assert entry["difference"] == pytest.approx(N_CA_EH - N_CA_HO, abs=LENGTH_TOL)  # +0,004
    assert entry["difference"] > 0
    assert "Ho et al. 2005, tableau 1" in entry["source"]
    assert any(d.endswith("écart +0.004 Å") and "N–Cα" in d for d in built.deviations)


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_chi1_deviation_is_built_minus_ho_with_its_source(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    xyz = _xyz(built.structure)
    chi1 = _dihedral(xyz[(2, "N")], xyz[(2, "CA")], xyz[(2, "CB")], xyz[(2, "CG")])
    entry = _reported(journal, "chi1")
    assert entry["reference"] == CHI1_PUBLISHED[pucker]
    assert entry["built"] == pytest.approx(chi1, abs=ANGLE_TOL)
    assert entry["difference"] == pytest.approx(chi1 - CHI1_PUBLISHED[pucker], abs=ANGLE_TOL)
    assert (entry["difference"] > 0) == (pucker == "UP")  # UP +2,2° ; DOWN −2,4°
    assert "Ho et al. 2005, tableau 2" in entry["source"]
    text = f"écart {chi1 - CHI1_PUBLISHED[pucker]:+.1f}°, non jugé"
    assert any("χ1" in d and text in d for d in built.deviations)


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_free_angle_deviations_are_built_minus_table_2_with_their_source(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    xyz = _xyz(built.structure)
    measured = {
        "cb_cg_cd": _angle(xyz[(2, "CB")], xyz[(2, "CG")], xyz[(2, "CD")]),
        "cg_cd_n": _angle(xyz[(2, "CG")], xyz[(2, "CD")], xyz[(2, "N")]),
    }
    for name, (value, sigma) in FREE_PUBLISHED[pucker].items():
        entry = _reported(journal, name)
        assert (entry["reference"], entry["reference_sigma"]) == (value, sigma)
        assert entry["built"] == pytest.approx(measured[name], abs=ANGLE_TOL)
        assert entry["difference"] == pytest.approx(measured[name] - value, abs=ANGLE_TOL)
        assert entry["difference"] < 0  # angles libres construits plus fermés que le tableau 2
        assert "Ho et al. 2005, tableau 2" in entry["source"]
        text = f"{name} {measured[name]:.1f}° (libre) contre {value}° ({pucker}, tableau 2), "
        text += f"écart {measured[name] - value:+.1f}°"
        assert f"A:PRO2 : {text}" in built.deviations


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_deduced_ca_c_o_deviation_in_degrees_and_sigma_is_an_open_point(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    xyz = _xyz(built.structure)
    measured = _angle(xyz[(1, "CA")], xyz[(1, "C")], xyz[(1, "O")])
    entry = _reported(journal, "ca_c_o")
    value, sigma = CA_C_O_PROLINE_COLUMN
    assert entry["residue"] == "A:GLY1"
    assert (entry["reference"], entry["reference_sigma"]) == (value, sigma)
    assert entry["built"] == pytest.approx(measured, abs=ANGLE_TOL)
    assert entry["difference"] == pytest.approx(CA_C_O_BEFORE_PRO - value, abs=ANGLE_TOL)  # +1,6°
    assert entry["difference_in_sigma"] == pytest.approx(
        (CA_C_O_BEFORE_PRO - value) / sigma, abs=1e-4
    )
    assert "Proline (297)" in entry["source"] and "p. 482" in entry["source"]
    (line,) = [d for d in built.deviations if "CA–C–O" in d]
    assert (
        "écart +1.6° (+0.67 σ, σ = 2.4°, Tableau 18.3.2.3 (éd. 2012, p. 482), colonne "
        "« Proline (297) »)" in line
    )
    assert line.endswith("point ouvert : valeur déduite de la planéité, aucune borne sourcée")


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_journal_chi5_is_cd_n_ca_cb_and_equals_phi_plus_60(pucker: str) -> None:
    built, journal = _gpg(HELIX, pucker)
    xyz = _xyz(built.structure)
    (entry,) = [e for e in journal.entries if e.action == "build_peptide"]
    (ring,) = entry.parameters["proline_rings"]
    assert ring["chi5_atoms"] == "CD-N-CA-CB"
    independent = _dihedral(xyz[(2, "CD")], xyz[(2, "N")], xyz[(2, "CA")], xyz[(2, "CB")])
    assert ring["chi5"] == pytest.approx(independent, abs=ANGLE_TOL)
    assert ring["chi5"] == pytest.approx(-62.0 + 60.0, abs=ANGLE_TOL)  # χ5 = φ + 60 (Ho p. 1012)


@pytest.mark.parametrize("section", ["chi1_published", "free_angles_published"])
def test_an_extra_pucker_key_in_the_ring_data_is_refused(
    monkeypatch: pytest.MonkeyPatch, section: str
) -> None:
    """Une clé de pucker en trop dans les données (ici « PLANAR ») n'est jamais ignorée."""
    data = load_backbone_geometry()  # chargement de référence : la clé n'y est pas
    assert "PLANAR" not in getattr(data.proline_ring, section)
    raw = read_data_file(backbone.BACKBONE_GEOMETRY)["proline_ring"][section]
    extra = {**copy.deepcopy(raw), "PLANAR": copy.deepcopy(raw["UP"])}
    with pytest.raises(ReferenceDataError, match=f"proline_ring.{section}"):
        _load_with(monkeypatch, _set(f"proline_ring.{section}", extra))


def test_gly_ca_c_deviation_is_in_the_structured_list() -> None:
    """Q-M5.2.0-7 : CA–C de la colonne Peptide pour Gly, écart rapporté aussi en liste."""
    _, journal = _gpg(HELIX, "UP")
    (entry,) = [e for e in journal.entries if e.action == "build_peptide"]
    ca_c = [r for r in entry.parameters["reported_deviations"] if r["measure"] == "ca_c"]
    # Colonne Peptide 1,525 Å pour tous : Gly (1,514) et Pro (1,524) rapportés.
    expected = {"A:GLY1": (1.514, "Glycine (83)"), "A:PRO2": (1.524, "Proline (297)")}
    expected["A:GLY3"] = expected["A:GLY1"]
    assert [r["residue"] for r in ca_c] == list(expected)
    for record in ca_c:
        reference, source = expected[str(record["residue"])]
        assert (record["built"], record["reference"]) == (1.525, reference)
        assert record["difference"] == pytest.approx(1.525 - reference, abs=LENGTH_TOL)
        assert source in record["source"]
