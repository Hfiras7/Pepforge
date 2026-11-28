"""Étape A3 : géométrie des jonctions dans l'extraction.

A3.1 : l'aide `ideal_backbone`, qui construit les chaînes synthétiques des tests de
l'extraction et de l'étape C, produit des jonctions que A2 classe `normal`, à
leurs valeurs de référence exactes, sans déplacer aucun atome le long de x.
"""

from __future__ import annotations

import math
from itertools import pairwise

import pytest

from ideal_backbone import CONTEXT, N_TO_C, backbone_positions, reference
from pepforge.core.structure import Atom, ResidueId
from pepforge.io.junction_geometry import (
    JunctionGeometryStatus,
    MeasureState,
    assess_junction,
    blocks_by_default,
)

BOND = 1.33
"""Distance C–N des chaînes des tests (`test_peptide_extraction.BOND`)."""


def _chain(codes: list[str], gap: float = BOND) -> list[tuple[ResidueId, list[Atom]]]:
    residues: list[tuple[ResidueId, list[Atom]]] = []
    x = 0.0
    serial = 0
    for k, code in enumerate(codes):
        rid = ResidueId("A", k + 1, "", code)
        next_code = codes[k + 1] if k + 1 < len(codes) else None
        atoms = []
        for name, xyz in backbone_positions(code, next_code, x, 1 if k % 2 == 0 else -1).items():
            serial += 1
            atoms.append(Atom(serial, name, name[0], code, k + 1, "A", *xyz))
        residues.append((rid, atoms))
        x += N_TO_C + gap
    return residues


CODES = ["ALA", "GLY", "PRO", "SER", "PRO", "GLY", "LYS", "ALA"]


@pytest.mark.parametrize("index", range(len(CODES) - 1))
def test_synthetic_junctions_are_normal_at_their_reference_values(index: int) -> None:
    chain = _chain(CODES)
    result = assess_junction(chain[index], chain[index + 1], CONTEXT)
    assert result.status is JunctionGeometryStatus.NORMAL
    assert not blocks_by_default(result)
    (conformation,) = result.conformations
    values = {v.measure: v for v in conformation.measures}
    after = CODES[index + 1]
    for measure in ("ca_c_n", "o_c_n", "c_n_ca"):
        assert values[measure].value == pytest.approx(reference(after, measure), abs=1e-9)
        assert values[measure].state is MeasureState.NORMAL
    assert abs(values["omega"].value) == pytest.approx(180.0, abs=1e-9)
    assert values["c_n"].value == pytest.approx(BOND, abs=1e-12)


def test_synthetic_positions_along_x_are_those_of_the_former_helpers() -> None:
    """N(i) en x, C(i) en x + 2,0 Å, N(i+1) en x + 2,0 Å + écart : rien ne bouge sur x."""
    chain = _chain(CODES)
    for k, (_, atoms) in enumerate(chain):
        by_name = {a.name: a for a in atoms}
        x = k * (N_TO_C + BOND)
        assert by_name["N"].x == pytest.approx(x)
        assert by_name["C"].x == pytest.approx(x + N_TO_C)
        assert (by_name["N"].y, by_name["N"].z, by_name["C"].y, by_name["C"].z) == (0, 0, 0, 0)


def test_synthetic_o_to_next_n_distance_stays_outside_the_covalent_window() -> None:
    """O(i)–N(i+1) reste celle d'une vraie liaison peptidique (2,23 à 2,25 Å selon la
    classe du résidu suivant, 2,25 Å avec les anciennes aides) : au-delà de la borne
    covalente O–N de l'étape C, qui ne doit pas y voir un contact."""
    chain = _chain(CODES)
    bound = CONTEXT.covalent.max_distance("O", "N")
    for (_, first), (_, second) in pairwise(chain):
        o = next(a for a in first if a.name == "O")
        n = next(a for a in second if a.name == "N")
        d = math.dist((o.x, o.y, o.z), (n.x, n.y, n.z))
        assert d > bound
        assert d == pytest.approx(2.24, abs=0.02)


def test_ca_alternates_sides_so_that_omega_is_trans() -> None:
    chain = _chain(CODES)
    signs = [math.copysign(1.0, next(a for a in atoms if a.name == "CA").z) for _, atoms in chain]
    assert signs == [1.0 if k % 2 == 0 else -1.0 for k in range(len(CODES))]
