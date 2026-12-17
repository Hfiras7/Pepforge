"""Placement de l'eau et des ions (étape 8, M8.1) : `build.solvation`, sur la boîte synthétique.

La boîte de CHARMM-GUI n'est jamais versionnée : ces tests tournent en CI sur la boîte construite
par `solvation_synthetic.py` ; ceux qui demandent la vraie boîte sont dans
`test_solvation_stage.py`, facultatifs.
"""

from __future__ import annotations

import hashlib
import math
import pickle
import random
from dataclasses import replace
from pathlib import Path

import pytest

from pepforge.build.solvation import (
    IonRequest,
    Motif,
    OverlapAtom,
    bounding_center,
    box_center,
    canonical_order,
    direct_candidates,
    max_extent,
    nearest_integer,
    pair_overlap_fails,
    periodic_distance,
    place_ions,
    reconstruct_motif,
    retain_waters,
    salt_pairs,
    solute_volume,
    solvate_solute,
    tiled_candidates,
    water_water_fails,
)
from pepforge.core.solvent import SoluteAtom, WaterBox
from pepforge.exceptions import ConfigurationError, SolvationRefusedError, WaterBoxError
from pepforge.io.water_box import read_water_box
from pepforge.residues.solvation_rules import (
    TilingDeclaration,
    load_solvation_rules,
    load_water_boxes,
)
from pepforge.residues.steric import load_steric_overlap
from solvation_synthetic import SPACING, motif, write_box

STERIC = load_steric_overlap()
RULES = load_solvation_rules()
REQUEST = IonRequest(0.15, "SOD", "CLA", 1, -1, 5.0, 5.0, 1)


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, WaterBox, TilingDeclaration]:
    path, reference = write_box(tmp_path_factory.mktemp("boite") / "boite.crd")
    assert reference.tiling is not None
    return path, read_water_box(path, reference), reference.tiling


def _solute(*positions: tuple[float, float, float]) -> tuple[SoluteAtom, ...]:
    return tuple(
        SoluteAtom(i + 1, f"1:C{i}", "C", False, False, p) for i, p in enumerate(positions)
    )


# ------------------------------------------------------------------ géométrie et comptes


def test_extent_center_and_periodic_distance() -> None:
    points = [(0.0, 0.0, 0.0), (3.0, 4.0, 0.0), (1.0, -2.0, 6.0)]
    assert max_extent(points) == pytest.approx(math.dist(points[1], points[2]))
    assert bounding_center(points) == (1.5, 1.0, 3.0)
    assert periodic_distance((0.5, 0.0, 0.0), (9.5, 0.0, 0.0), 10.0) == pytest.approx(1.0)
    with pytest.raises(ConfigurationError, match="moins de deux atomes"):
        max_extent([(0.0, 0.0, 0.0)])


def test_nearest_integer_rounds_half_up() -> None:
    """Q-M8-6 : arrondi au plus proche, demi-unité vers le haut (jamais l'arrondi du banquier)."""
    assert [nearest_integer(x) for x in (2.5, 3.5, 2.4999, 5.3754, 0.5)] == [3, 4, 2, 5, 1]


def test_salt_pairs_case_12_by_hand() -> None:
    """Test V : cas 12 de la table M8.0 (côté 40,1177 Å, V_soluté 203,27 Å³) → n = 5,8141, 6."""
    exact, pairs = salt_pairs(40.1177, 203.27, 0.15, RULES)
    by_hand = 0.15 * 6.02214076e23 * (40.1177**3 - 203.27) * 1e-27
    assert exact == pytest.approx(by_hand, rel=1e-12)
    assert round(exact, 4) == 5.8141 and pairs == 6


def test_solute_volume_of_one_sphere_is_the_sphere() -> None:
    """Union des sphères sur la grille de 0,1 Å : une sphère seule ≈ 4/3 π r³."""
    r = STERIC.radius("C")
    volume = solute_volume(_solute((0.0, 0.0, 0.0)), STERIC, 0.1)
    assert volume == pytest.approx(4 / 3 * math.pi * r**3, rel=1e-2)
    # Deux sphères confondues : le volume ne double pas (union).
    assert solute_volume(_solute((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)), STERIC, 0.1) == volume


# ------------------------------------------------------------------ règle de M5.3


def _atom(
    p: tuple[float, float, float],
    radius: float,
    *,
    donor: bool = False,
    acceptor: bool = False,
    owner: int = 0,
    hydrogen: bool = False,
) -> OverlapAtom:
    return OverlapAtom(p, radius, donor, acceptor, owner, hydrogen)


def test_pair_rule_serious_overlap_and_hydrogen_bond_limit() -> None:
    o = STERIC.radius("O")
    h = STERIC.radius("H_polar")
    a, b = _atom((0, 0, 0), o, acceptor=True), _atom((0, 0, 0), o, acceptor=True, owner=1)
    assert pair_overlap_fails(a, b, 2 * o - STERIC.serious_overlap - 0.01, STERIC)
    assert not pair_overlap_fails(a, b, 2 * o - STERIC.serious_overlap + 0.01, STERIC)
    donor = _atom((0, 0, 0), h, donor=True, owner=1, hydrogen=True)
    # Paire liaison H : jugée seulement au-delà de 0,6 Å (Word 1999a p. 1715).
    assert not pair_overlap_fails(a, donor, o + h - 0.5, STERIC)
    assert pair_overlap_fails(a, donor, o + h - 0.61, STERIC)


def test_water_water_hydrogen_acceptor_pairs_are_not_judged_in_v2() -> None:
    """Q-M8.0-11, lecture V2 : H…O entre eaux non jugée ; O–O et H–H jugées."""
    assert RULES.water_water_hydrogen_acceptor_judged is False
    o = _atom((0, 0, 0), STERIC.radius("O"), acceptor=True)
    h = _atom((0, 0, 0), STERIC.radius("H_polar"), donor=True, owner=1, hydrogen=True)
    assert not water_water_fails(o, h, 0.5, STERIC, RULES)
    judged = replace(RULES, water_water_hydrogen_acceptor_judged=True)
    assert water_water_fails(o, h, 0.5, STERIC, judged)
    o2 = _atom((0, 0, 0), STERIC.radius("O"), acceptor=True, owner=1)
    assert water_water_fails(o, o2, 2.0, STERIC, RULES)


# ------------------------------------------------------------------ motif et pavage


def test_motif_is_reconstructed_with_deduced_tolerances(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, tiling = synthetic
    motif = reconstruct_motif(box, tiling, STERIC)
    assert len(motif.waters) == tiling.motif_waters == 8
    assert motif.period == tiling.period_angstrom
    # Tolérances déduites des 10 décimales (Q-M8.0-15, précision 1), non choisies.
    assert motif.shift_tolerance == pytest.approx(1e-10)
    assert motif.vector_tolerance == pytest.approx(2e-10)
    assert motif.max_shift_deviation <= motif.shift_tolerance


def test_tiling_refused_when_the_declared_count_is_not_found(synthetic) -> None:  # type: ignore[no-untyped-def]
    """Q-M8.0-15, précision 2 : 216 (ici 8) jamais codé en dur, refus si non redonné."""
    _, box, tiling = synthetic
    with pytest.raises(SolvationRefusedError, match="9 eaux déclarées") as info:
        reconstruct_motif(box, replace(tiling, motif_waters=9), STERIC)
    assert info.value.refusal == "tiling_reconstruction"
    with pytest.raises(SolvationRefusedError) as wrong_period:
        reconstruct_motif(box, replace(tiling, period_angstrom=2 * SPACING + 0.01), STERIC)
    assert wrong_period.value.refusal == "tiling_reconstruction"


def test_tiling_refused_when_a_copy_moves_beyond_the_file_precision(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, tiling = synthetic
    waters = list(box.waters)
    o, h1, h2 = waters[100]
    waters[100] = ((o[0] + 3e-10, o[1], o[2]), h1, h2)
    moved = replace(box, waters=tuple(waters))
    with pytest.raises(SolvationRefusedError, match="tolérance déduite") as info:
        reconstruct_motif(moved, tiling, STERIC)
    assert info.value.refusal == "tiling_reconstruction"


def test_tiling_groups_copies_within_the_precision_of_a_coarser_file(synthetic) -> None:  # type: ignore[no-untyped-def]
    """Revue M8.1 : le regroupement ne dépend d'aucune échelle codée en dur ; à 3 décimales
    (tolérance déduite 10⁻³), une copie décalée de 4 × 10⁻⁴ Å reste dans son groupe."""
    _, box, tiling = synthetic
    waters = list(box.waters)
    o, h1, h2 = waters[100]
    shift = 4e-4
    waters[100] = tuple((p[0] + shift, p[1], p[2]) for p in (o, h1, h2))  # type: ignore[assignment]
    coarse = replace(box, waters=tuple(waters), decimals=3)
    motif = reconstruct_motif(coarse, tiling, STERIC)
    assert len(motif.waters) == tiling.motif_waters
    assert motif.max_shift_deviation == pytest.approx(shift, abs=1e-9)
    assert motif.shift_tolerance == pytest.approx(1e-3)


def test_tiling_refused_when_the_motif_overlaps_its_own_image(synthetic) -> None:  # type: ignore[no-untyped-def]
    """Un motif qui chevauche son image sous sa période est refusé, jamais pavé."""
    _, box, tiling = synthetic
    period = tiling.period_angstrom
    first = box.waters[0]
    near = tuple((p[0] + period - 1.0, p[1], p[2]) for p in first)
    crowded = replace(box, waters=(*box.waters[:8], near))  # type: ignore[arg-type]
    # Depuis la revue M8.1, une eau à moins de la distance O–O de chevauchement d'une autre
    # (modulo la période) rejoint son groupe : son écart à la translation exacte la refuse.
    with pytest.raises(SolvationRefusedError, match="tolérance déduite") as info:
        reconstruct_motif(crowded, replace(tiling, motif_waters=8), STERIC)
    assert info.value.refusal == "tiling_reconstruction"


def test_tiled_and_direct_candidates_are_identical(synthetic) -> None:  # type: ignore[no-untyped-def]
    """Test V (Q-M8.0-15, précision 3) sur la boîte synthétique : mêmes eaux, coordonnée par
    coordonnée, dans l'ordre canonique."""
    _, box, tiling = synthetic
    motif = reconstruct_motif(box, tiling, STERIC)
    center, side = (1.234, -0.5, 2.0), 30.0
    direct = canonical_order(direct_candidates(box, center, side), RULES.order_decimals)
    tiled, tiles = tiled_candidates(box, motif, center, side)
    assert canonical_order(tiled, RULES.order_decimals) == direct
    assert tiles > 0 and len(direct) > 0


def test_direct_cut_refuses_a_cube_the_box_does_not_contain(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, _ = synthetic
    with pytest.raises(SolvationRefusedError, match="non contenu") as info:
        direct_candidates(box, (0.0, 0.0, 0.0), 40.0)
    assert info.value.refusal == "box_not_contained"


def test_tiling_fills_a_cube_larger_than_the_box(synthetic) -> None:  # type: ignore[no-untyped-def]
    """Cube de 45 Å, plus grand que la boîte de 37,2 Å : le pavage pose chaque nœud du réseau
    synthétique (pas de 3,1 Å) dont l'oxygène tombe dans le cube, et lui seul."""
    _, box, tiling = synthetic
    motif = reconstruct_motif(box, tiling, STERIC)
    side = 45.0
    tiled, _ = tiled_candidates(box, motif, (0.0, 0.0, 0.0), side)
    first = min(w[0][0] for w in box.waters) - box_center(box)[0]
    nodes = [
        first + k * SPACING for k in range(-30, 30) if -side / 2 <= first + k * SPACING < side / 2
    ]
    assert len(tiled) == len(nodes) ** 3
    assert all(-side / 2 <= w[0][k] < side / 2 for w in tiled for k in range(3))


# ------------------------------------------------------------------ retrait et ions


def test_waters_touching_the_solute_or_a_kept_water_are_removed() -> None:
    o = (0.0, 0.0, 0.0)
    far = (10.0, 0.0, 0.0)
    water_a = (o, (0.9572, 0.0, 0.0), (-0.24, 0.93, 0.0))
    water_b = ((1.5, 0.0, 0.0), (2.4, 0.3, 0.0), (1.3, 0.9, 0.0))  # O–O 1,5 Å : retirée
    water_c = (far, (10.9572, 0.0, 0.0), (9.76, 0.93, 0.0))
    solute = _solute((10.5, 0.0, 0.0))  # chevauche water_c
    kept = retain_waters([water_a, water_b, water_c], solute, 30.0, (0.0, 0.0, 0.0), STERIC, RULES)
    assert kept.kept == (water_a,)
    assert kept.removed_water == 1 and kept.removed_solute == 1


def test_overlap_through_the_cube_image_is_judged() -> None:
    side = 20.0
    a = ((-9.6, 0.0, 0.0), (-9.6, 0.9572, 0.0), (-9.6, -0.24, 0.93))
    b = ((9.6, 0.0, 0.0), (9.6, 0.9572, 0.0), (9.6, -0.24, 0.93))  # 0,8 Å par l'image
    kept = retain_waters([a, b], _solute((0.0, 0.0, 0.0)), side, (0.0, 0.0, 0.0), STERIC, RULES)
    assert kept.kept == (a,) and kept.removed_water == 1


def test_ion_placement_is_reproducible_and_never_relaxed() -> None:
    waters = tuple(
        ((x, y, 0.0), (x + 0.9572, y, 0.0), (x - 0.24, y + 0.93, 0.0))
        for x in (-12.0, -6.0, 6.0, 12.0)
        for y in (-12.0, 12.0)
    )
    solute = _solute((0.0, 0.0, 0.0))
    first = place_ions(waters, solute, 40.0, 2, 2, REQUEST)
    assert first == place_ions(waters, solute, 40.0, 2, 2, REQUEST)
    other = place_ions(waters, solute, 40.0, 2, 2, replace(REQUEST, seed=2))
    assert [i.position for i in first[0]] != [i.position for i in other[0]]
    ions, remaining, sites = first
    assert [i.residue for i in ions] == ["SOD", "SOD", "CLA", "CLA"]
    assert len(remaining) == len(waters) - 4 and sites == len(waters)
    with pytest.raises(SolvationRefusedError, match="jamais relâchée") as info:
        place_ions(waters, solute, 40.0, 5, 5, REQUEST)
    assert info.value.refusal == "not_enough_ion_sites"
    assert pickle.loads(pickle.dumps(info.value)).refusal == "not_enough_ion_sites"


def test_ion_sites_respect_the_solute_distance() -> None:
    waters = (((3.0, 0.0, 0.0), (3.9, 0.0, 0.0), (2.8, 0.9, 0.0)),)
    with pytest.raises(SolvationRefusedError, match="0 sites"):
        place_ions(waters, _solute((0.0, 0.0, 0.0)), 40.0, 1, 0, REQUEST)


# ------------------------------------------------------------------ ensemble


def test_solvate_solute_end_to_end_on_the_synthetic_box(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (4.0, 4.0, 0.0))
    system = solvate_solute(solute, -1, box, 12.0, 14.0, tiling, REQUEST, STERIC, RULES)
    assert system.side == pytest.approx(max_extent([a.position for a in solute]) + 24.0)
    assert system.tiled and system.tiles > 0
    # Charge −1 : un cation de plus que d'anions.
    assert system.counts["cations"] == system.salt_pairs + 1
    assert system.counts["anions"] == system.salt_pairs
    assert len(system.ions) == system.counts["cations"] + system.counts["anions"]
    assert system.counts["final_waters"] == system.counts["kept_waters"] - len(system.ions)
    again = solvate_solute(solute, -1, box, 12.0, 14.0, tiling, REQUEST, STERIC, RULES)
    assert again == system


def test_cell_below_twice_pairlistdist_is_refused(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (4.0, 0.0, 0.0))
    with pytest.raises(SolvationRefusedError, match="pairlistdist") as info:
        solvate_solute(solute, 0, box, 12.0, 14.0001, tiling, REQUEST, STERIC, RULES)
    assert info.value.refusal == "cell_below_pairlist"


def test_only_a_1_1_salt_is_supported(synthetic) -> None:  # type: ignore[no-untyped-def]
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (6.0, 0.0, 0.0))
    with pytest.raises(ConfigurationError, match="sel 1:1"):
        solvate_solute(
            solute, 0, box, 12.0, 14.0, tiling, replace(REQUEST, cation_charge=2), STERIC, RULES
        )


# ------------------------------------------------------------------ boîte déclarée


def test_declared_box_has_its_tiling_and_limitations() -> None:
    box = load_water_boxes()["charmm_gui_9743015367"]
    assert box.tiling is not None
    assert box.tiling.period_angstrom == 18.856 and box.tiling.motif_waters == 216
    assert "step2.1_waterbox.inp" in box.tiling.period_source
    assert box.waters == 3916 and box.decimals == 10
    assert any("redistribution" in text for text in box.limitations)
    assert any("tip216.crd" in text for text in box.limitations)


def test_water_box_with_another_fingerprint_is_refused(synthetic, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
    path, _, _ = synthetic
    _, reference = write_box(tmp_path / "copie.crd")
    altered = tmp_path / "modifiee.crd"
    altered.write_bytes(path.read_bytes().replace(b"BOITE", b"BOITX"))
    with pytest.raises(WaterBoxError, match="fichier refusé"):
        read_water_box(altered, reference)
    with pytest.raises(WaterBoxError, match="illisible"):
        read_water_box(tmp_path / "absente.crd", reference)


# ------------------------------------------------------------------ campagne M8.1, passage 2
# Tests demandés par Firas le 17 décembre 2026 (arbitrage de la campagne de défauts de M8.1),
# chacun nommant le défaut qu'il doit tuer.


def test_side_is_extent_plus_twice_the_margin_by_hand(synthetic) -> None:  # type: ignore[no-untyped-def]
    """A01 : étendue 5 Å (triangle 3-4-5), marge 12 Å → côté 29 Å, calculé à la main ; liste de
    paires réduite pour que la garde ne s'en mêle pas."""
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (3.0, 4.0, 0.0))
    system = solvate_solute(solute, 0, box, 12.0, 1.0, tiling, REQUEST, STERIC, RULES)
    assert system.side == 29.0


def test_side_equal_to_twice_pairlistdist_is_refused(synthetic) -> None:  # type: ignore[no-untyped-def]
    """A02 : côté 4 + 2 × 12 = 28 Å = 2 × 14 Å exactement : refusé (garde stricte, côté > 2 ×
    pairlistdist)."""
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (4.0, 0.0, 0.0))
    with pytest.raises(SolvationRefusedError) as info:
        solvate_solute(solute, 0, box, 12.0, 14.0, tiling, REQUEST, STERIC, RULES)
    assert info.value.refusal == "cell_below_pairlist"


def test_overlap_exactly_at_the_serious_limit_fails() -> None:
    """A09 : chevauchement de 0,4 Å exactement (0,5 + 0,5 − 0,6, exact en flottant) : échec,
    comparaison « ≥ » de Word 1999a p. 1718."""
    assert STERIC.serious_comparison == ">="
    a, b = _atom((0, 0, 0), 0.5), _atom((0, 0, 0), 0.5, owner=1)
    assert STERIC.serious_overlap == 0.5 + 0.5 - 0.6
    assert pair_overlap_fails(a, b, 0.6, STERIC)


def _water_at(o: tuple[float, float, float]) -> tuple[tuple[float, float, float], ...]:
    return (o, (o[0], o[1] + 0.9572, o[2]), (o[0] - 0.24, o[1], o[2] + 0.93))


def test_water_pair_beyond_one_radius_but_within_two_is_judged() -> None:
    """A12 : O–O à 2,1 Å (plus que le plus grand rayon, 1,9 Å ; chevauchement 0,7 Å) : retirée."""
    assert max(STERIC.radii.values()) < 2.1 < 2 * STERIC.radius("O") - STERIC.serious_overlap
    a, b = _water_at((0.0, 0.0, 0.0)), _water_at((2.1, 0.0, 0.0))
    kept = retain_waters([a, b], _solute((15.0, 15.0, 15.0)), 40.0, (0.0, 0.0, 0.0), STERIC, RULES)
    assert kept.kept == (a,) and kept.removed_water == 1


def test_tiling_refused_when_fewer_waters_are_declared(synthetic) -> None:  # type: ignore[no-untyped-def]
    """B02 : 8 groupes trouvés, 7 déclarés : refusé (égalité exacte, Q-M8.0-15 précision 2)."""
    _, box, tiling = synthetic
    with pytest.raises(SolvationRefusedError, match="7 eaux déclarées") as info:
        reconstruct_motif(box, replace(tiling, motif_waters=7), STERIC)
    assert info.value.refusal == "tiling_reconstruction"


def test_tiling_refused_when_a_hydrogen_moves_beyond_the_file_precision(synthetic) -> None:  # type: ignore[no-untyped-def]
    """B03 : H1 d'une copie déplacé de 3 × 10⁻¹⁰ Å (tolérance O→H déduite 2 × 10⁻¹⁰) : refusé."""
    _, box, tiling = synthetic
    waters = list(box.waters)
    o, h1, h2 = waters[100]
    waters[100] = (o, (h1[0] + 3e-10, h1[1], h1[2]), h2)
    with pytest.raises(SolvationRefusedError, match="vecteurs O→H") as info:
        reconstruct_motif(replace(box, waters=tuple(waters)), tiling, STERIC)
    assert info.value.refusal == "tiling_reconstruction"


def test_tiling_refused_when_the_motif_has_a_hydrogen_hydrogen_overlap(tmp_path: Path) -> None:
    """B05, B11 : motif synthétique où le H1 de l'eau 0 est à 0,8 Å du H1 de l'eau 1 ; oxygènes
    inchangés. Le contrôle H–H du motif le refuse et le nomme."""
    base = motif()
    o0, _, h2 = base[0]
    h1_other = base[1][1]
    base[0] = (o0, (h1_other[0] + 0.8, h1_other[1], h1_other[2]), h2)
    path, reference = write_box(tmp_path / "hh.crd", base=base)
    assert reference.tiling is not None
    box = read_water_box(path, reference)
    with pytest.raises(SolvationRefusedError, match="chevauchement H–H") as info:
        reconstruct_motif(box, reference.tiling, STERIC)
    assert info.value.refusal == "tiling_reconstruction"


def test_tiling_covers_the_lower_face_and_excludes_the_upper_face() -> None:
    """B07, B10 : période 4 Å, côté 8 Å (rapport entier), un oxygène du motif exactement sur la
    face basse (−4 Å). Les copies n = −1 et 0 par axe sont dans le cube : 8 eaux ; la copie
    n = 1, exactement sur la face haute (+4 Å), en est exclue. Ici floor + 1 (= 0) ≠ ceil
    (= −1)."""
    water = ((0.0, 0.0, 0.0), (0.5, 0.75, 0.0), (-0.5, 0.75, 0.0))
    box = WaterBox("unite", (water,), 10, "-")
    motif_ = Motif(4.0, (water,), 0.0, 0.0, 1e-10, 2e-10)
    tiled, tiles = tiled_candidates(box, motif_, (0.0, 0.0, 0.0), 8.0)
    oxygens = sorted(w[0] for w in tiled)
    assert len(oxygens) == 8 and tiles == 8
    assert {c for o in oxygens for c in o} == {-4.0, 0.0}


def test_canonical_order_sorts_by_z_then_y_then_x() -> None:
    """C01 : ordre canonique z, y, x (solvation.yaml)."""
    a, b, c = _water_at((0.0, 5.0, 1.0)), _water_at((5.0, 0.0, 1.0)), _water_at((9.0, 9.0, 0.0))
    assert canonical_order([a, b, c], RULES.order_decimals) == (c, b, a)


def test_solvation_does_not_depend_on_the_file_order(synthetic) -> None:  # type: ignore[no-untyped-def]
    """C02 (test V sur la boîte synthétique, sans --run-external) : découpage direct (ordre du
    fichier) et pavage (ordre du motif) donnent les mêmes eaux, ions et comptes, et une boîte aux
    eaux mélangées aussi."""
    _, box, tiling = synthetic
    solute = _solute((0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (4.0, 4.0, 0.0))
    direct = solvate_solute(solute, 1, box, 12.0, 14.0, None, REQUEST, STERIC, RULES)
    tiled = solvate_solute(solute, 1, box, 12.0, 14.0, tiling, REQUEST, STERIC, RULES)
    shuffled_waters = list(box.waters)
    random.Random(7).shuffle(shuffled_waters)
    shuffled = solvate_solute(
        solute,
        1,
        replace(box, waters=tuple(shuffled_waters)),
        12.0,
        14.0,
        None,
        REQUEST,
        STERIC,
        RULES,
    )
    for other in (tiled, shuffled):
        assert other.waters == direct.waters
        assert other.ions == direct.ions
        assert other.counts == direct.counts


def test_solute_water_overlap_through_the_image_is_judged() -> None:
    """C03 : soluté à −9,6 Å, eau à +9,6 Å dans un cube de 20 Å : 0,8 Å par l'image, retirée."""
    water = ((9.6, 0.0, 0.0), (9.6, 0.9572, 0.0), (9.84, 0.0, 0.93))
    kept = retain_waters([water], _solute((-9.6, 0.0, 0.0)), 20.0, (0.0, 0.0, 0.0), STERIC, RULES)
    assert kept.kept == () and kept.removed_solute == 1


def test_water_water_hydrogen_acceptor_pair_keeps_both_waters() -> None:
    """C04 : H…O à 1,54 Å entre deux eaux (O–O 2,5 Å, H–H 2,0 Å) : les deux sont gardées en
    lecture V2 (Q-M8.0-11), alors que la règle complète de M5.3 retirerait la seconde."""
    a = ((0.0, 0.0, 0.0), (0.9572, 0.0, 0.0), (-0.24, 0.93, 0.0))
    b = ((2.5, 0.0, 0.0), (3.4572, 0.0, 0.0), (2.74, 0.93, 0.0))
    kept = retain_waters([a, b], _solute((15.0, 15.0, 15.0)), 40.0, (0.0, 0.0, 0.0), STERIC, RULES)
    assert kept.kept == (a, b)


def test_ion_ion_distance_is_never_relaxed() -> None:
    """C07 : deux sites admissibles à 2 Å l'un de l'autre, deux cations demandés : refus."""
    waters = (_water_at((10.0, 0.0, 0.0)), _water_at((12.0, 0.0, 0.0)))
    with pytest.raises(SolvationRefusedError) as info:
        place_ions(waters, _solute((0.0, 0.0, 0.0)), 40.0, 2, 0, REQUEST)
    assert info.value.refusal == "not_enough_ion_sites"


def test_ion_draw_follows_the_declared_seed() -> None:
    """C08 : le tirage est celui de random.Random(graine) de la bibliothèque standard, recalculé
    ici : premier ion sur le site d'indice int(tirage × nombre de sites)."""
    waters = tuple(_water_at((x, y, 0.0)) for x in (-12.0, 12.0) for y in (-12.0, 12.0))
    ions, _, _ = place_ions(waters, _solute((0.0, 0.0, 0.0)), 40.0, 1, 0, REQUEST)
    index = int(random.Random(REQUEST.seed).random() * len(waters))
    assert ions[0].position == waters[index][0]


def _altered_box(tmp_path: Path, edit) -> tuple[Path, object]:  # type: ignore[no-untyped-def]
    path, reference = write_box(tmp_path / "boite.crd")
    lines = path.read_text().splitlines()
    path.write_text("\n".join(edit(lines)) + "\n")
    return path, replace(reference, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def test_box_reader_refuses_another_number_of_decimals(tmp_path: Path) -> None:
    """D02 : une coordonnée écrite à 9 décimales (10 déclarées) : refusée."""

    def edit(lines: list[str]) -> list[str]:
        line = lines[3]
        x = float(line[40:60])
        lines[3] = f"{line[:40]}{x:20.9f}{line[60:]}"
        return lines

    path, reference = _altered_box(tmp_path, edit)
    with pytest.raises(WaterBoxError, match="9 décimales"):
        read_water_box(path, reference)  # type: ignore[arg-type]


def test_box_reader_refuses_an_atom_out_of_order(tmp_path: Path) -> None:
    """D03 : premier atome nommé H1 au lieu de OH2 (permutation silencieuse, relevé R6)."""

    def edit(lines: list[str]) -> list[str]:
        lines[3] = lines[3].replace("TIP3      OH2     ", "TIP3      H1      ")
        return lines

    path, reference = _altered_box(tmp_path, edit)
    with pytest.raises(WaterBoxError, match="OH2 attendu"):
        read_water_box(path, reference)  # type: ignore[arg-type]


def test_box_reader_refuses_another_announced_atom_count(tmp_path: Path) -> None:
    """D04 : en-tête « N EXT » de 3 atomes de moins que les eaux déclarées : refusé."""

    def edit(lines: list[str]) -> list[str]:
        count = int(lines[2].split()[0])
        lines[2] = f"{count - 3:10d}  EXT"
        return lines

    path, reference = _altered_box(tmp_path, edit)
    with pytest.raises(WaterBoxError, match="annoncés"):
        read_water_box(path, reference)  # type: ignore[arg-type]
