"""Étape A5 : géométrie des jonctions sur les structures cis réelles, sans réseau.

Quatre entrées de la PDB téléchargées de `files.rcsb.org` le 1er décembre 2026 et
versionnées dans `tests/data/structures/reference/` (README) : 1ORC, 1G1Z, 1KV0, 1NLS.
Attentes tirées de la table A5.0 définitive, approuvée par Firas le 1er décembre 2026.
Ces tests ne sont pas désignés dans le catalogue des défauts injectés (Q-A5-7).
"""

from __future__ import annotations

import gzip
import hashlib
from functools import cache
from pathlib import Path

import pytest

from pepforge.core.structure import Structure
from pepforge.io import read_structure
from pepforge.io.junction_geometry import JunctionGeometryStatus as S
from pepforge.io.peptide_extraction import (
    Decision,
    ExtractionDecisions,
    ExtractionReport,
    Junction,
    analyze_chain,
)
from pepforge.report.journal import Journal

REFERENCE = Path(__file__).parent / "data" / "structures" / "reference"

# SHA-256 du fichier décompressé (README de reference/).
SHA256 = {
    "1ORC.cif": "761ef55499ef3d4ef70d314327d3b4d14c4f23fd1d35f48279b5c41f0228a2eb",
    "1ORC.pdb": "19696c7c5eea487a537560a29382b8969e60e133836ed54acf2ec5896de089c1",
    "1G1Z.cif": "91a3b682e50962f9477ac4d116e42ee01428d9d9de4883e9c3aea990228ec298",
    "1G1Z.pdb": "724017d7d9a2710d49d306a1f2e1550dc558e3c6f08e4f1e2427e7f607e4bb5a",
    "1KV0.cif": "207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd",
    "1KV0.pdb": "0d1f2c14ecc10f425b0c88dfd1e4bbf5074561ab1628980b8f5d6b3a197996ac",
    "1NLS.cif": "d79c6bdf4e5f2abb8e21a3ca76a2dd8830144c7f69bc9c10b678b032bead979b",
    "1NLS.pdb": "a6a6c366632a1f335ecf377ea361406fad7ef132d559d4662f51508afb40e1ff",
}
FORMATS = ["cif", "pdb"]


@cache
def _structure(name: str, model: int | None = None) -> Structure:
    path = REFERENCE / f"{name}.gz"
    assert hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest() == SHA256[name]
    return read_structure(path, journal=Journal(), model=model)


def _junction(name: str, chain: str, label: str, model: int | None = None) -> Junction:
    report = analyze_chain(_structure(name, model), chain)
    assert isinstance(report, ExtractionReport)
    (junction,) = [j for j in report.junctions if j.label() == label]
    return junction


@pytest.mark.parametrize("name", sorted(SHA256))
def test_versioned_cis_structures_are_the_canonical_downloads(name: str) -> None:
    content = gzip.decompress((REFERENCE / f"{name}.gz").read_bytes())
    assert hashlib.sha256(content).hexdigest() == SHA256[name]
    # gzip -n : ni nom ni date dans l'en-tête (octets 4 à 7 nuls, drapeau FNAME absent).
    header = (REFERENCE / f"{name}.gz").read_bytes()[:10]
    assert header[3] & 0x08 == 0
    assert header[4:8] == b"\0\0\0\0"


@pytest.mark.parametrize("fmt", FORMATS)
def test_cis_proline_of_1orc_is_accepted_and_reported(fmt: str) -> None:
    junction = _junction(f"1ORC.{fmt}", "A", "A:PHE58–A:PRO59")
    geometry = junction.geometry
    assert geometry is not None
    assert junction.geometry_status is S.CIS_IMIDE
    assert junction.geometry_blocking is False
    assert junction.geometry_decision is None
    assert [f.kind.value for f in geometry.findings] == ["cis_imide"]
    (conformation,) = geometry.conformations
    omega = conformation.measure("omega").value
    assert omega is not None
    assert abs(omega) < 1.0  # −0,65° dans la table A5.0
    # C–N–CA jugé contre la référence cis-Pro d'Engh et Huber (127,0 ± 2,4°).
    c_n_ca = conformation.measure("c_n_ca")
    assert c_n_ca.reference_measure == "c_n_ca_cis"
    assert c_n_ca.state.value == "normal"


@pytest.mark.parametrize("fmt", FORMATS)
def test_cis_non_imide_of_1nls_blocks_with_its_atypical_angles(fmt: str) -> None:
    junction = _junction(f"1NLS.{fmt}", "A", "A:THR120–A:HIS121")
    geometry = junction.geometry
    assert geometry is not None
    assert junction.geometry_status is S.ATYPICAL
    assert junction.geometry_blocking is True
    assert junction.geometry_decision is Decision.REJECT
    kinds = sorted(f"{f.kind.value}:{f.measure}" for f in geometry.findings)
    assert kinds == ["atypical_measure:c_n_ca", "atypical_measure:ca_c_n", "cis_non_imide:omega"]
    (conformation,) = geometry.conformations
    sigma = conformation.measure("c_n_ca").deviation_sigma
    assert sigma is not None and sigma > 13.0  # +13,80 σ, référence trans signalée
    assert conformation.measure("c_n_ca").relative_to_trans is True


@pytest.mark.parametrize("fmt", FORMATS)
def test_twisted_omega_of_1g1z_blocks_only_in_model_15(fmt: str) -> None:
    label = "A:ASP1–A:ASP2"
    twisted = _junction(f"1G1Z.{fmt}", "A", label, model=15)
    assert twisted.geometry_status is S.ATYPICAL
    assert twisted.geometry_blocking is True
    assert twisted.geometry is not None
    assert [f.kind.value for f in twisted.geometry.findings] == ["omega_twisted"]
    for model in (1, 14, 16):
        assert _junction(f"1G1Z.{fmt}", "A", label, model=model).geometry_status is S.NORMAL
    # Le cis LEU12–PRO13 est présent, non bloquant, au modèle 15 comme ailleurs.
    cis = _junction(f"1G1Z.{fmt}", "A", "A:LEU12–A:PRO13", model=15)
    assert (cis.geometry_status, cis.geometry_blocking) == (S.CIS_IMIDE, False)


@pytest.mark.parametrize("fmt", FORMATS)
def test_divergent_altlocs_of_1kv0_b_are_ambiguous_and_none_is_chosen(fmt: str) -> None:
    label = "B:PRO9–B:HIS10"
    junction = _junction(f"1KV0.{fmt}", "B", label)
    geometry = junction.geometry
    assert geometry is not None
    assert junction.geometry_status is S.AMBIGUOUS_CONFORMATIONS
    assert junction.geometry_blocking is True
    statuses = {c.label: c.status for c in geometry.conformations}
    assert statuses == {"A": S.ATYPICAL, "B": S.NORMAL}
    kinds = {c.label: [f.kind.value for f in c.findings] for c in geometry.conformations}
    assert kinds == {"A": ["cis_non_imide"], "B": []}
    assert [f.kind.value for f in geometry.junction_findings] == ["ambiguous_conformations"]
    # Chaque atome de la jonction existe en A et en B, à l'occupation 0,5 : rien ne départage.
    structure = _structure(f"1KV0.{fmt}")
    occupancies = {
        (a.residue_number, a.name, a.alt_loc): a.occupancy
        for a in structure.atoms
        if a.chain_id == "B"
        and (a.residue_number, a.name) in {(9, "CA"), (9, "C"), (9, "O"), (10, "N"), (10, "CA")}
    }
    assert len(occupancies) == 10
    assert set(occupancies.values()) == {0.5}
    # accept_geometry lève le blocage sans choisir de conformation : le statut reste ambigu.
    accepted = analyze_chain(
        structure, "B", decisions=ExtractionDecisions(junctions={label: "accept_geometry"})
    )
    (kept,) = [j for j in accepted.junctions if j.label() == label]
    assert kept.geometry_decision is Decision.ACCEPT_GEOMETRY
    assert kept.geometry_status is S.AMBIGUOUS_CONFORMATIONS
    assert kept.geometry == geometry
