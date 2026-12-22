"""Étape 9, M9.3.1 : `geometry.after_minimization` et lecture du `.coor` de NAMD.

Définition de Firas (document M9.1, section 8, acceptée le 22 décembre 2026 avec ses quatre
remarques) ; arbitrages Q-M9.3-9 à 11 (niveau 2, groupes terminaux jugés, aucune
superposition) et Q-M9.3.0-1 à 3 (relevé de minimisation sous un autre nom, Cβ de Thr et d'Ile
par un test construit par le module 5, atomes lourds seulement). Données versionnées : `.psf`
et `.pdb` réels de M7.0 (`tests/data/engines/m7_0/peptides/`), système de M8.1 et relevé
`minimisation_m9_3.coor` (`tests/data/engines/m9_1/`, `releve_m9_3.py`).
"""

from __future__ import annotations

import dataclasses
import hashlib
import math
import re
import struct
import tempfile
from collections.abc import Sequence
from decimal import Decimal
from functools import cache
from pathlib import Path

import pytest
import yaml

from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.build.hydrogens import place_by_internal
from pepforge.build.rotamers import dihedral
from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import CONTROLS, NAMD_OPTION
from pepforge.config import PrepConfig, SimulationGoal, ValidationLevel
from pepforge.engines.amide_bonds import (
    AMIDE_BONDS_FILE,
    amide_class,
    dihedral_degrees,
    load_amide_bonds,
)
from pepforge.engines.namd_trajectory import first_non_finite, read_namdbin
from pepforge.engines.psf import PsfAtom, PsfFile, read_psf, read_psfgen_pdb
from pepforge.engines.psfgen import INPUT_PDB, write_psfgen_inputs
from pepforge.exceptions import StructureFormatError
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.charmm36m import element_from_mass, load_charmm36m
from pepforge.forcefields.charmm_rtf import expected_topology, read_rtf
from pepforge.io import parse_sequence
from pepforge.pipeline.geometry_checks import (
    GEOMETRY_CONTROL,
    judge_minimization_geometry,
    measure_minimization_geometry,
)
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import ProtonationStage
from pepforge.report import Journal
from pepforge.residues.ccd import load_ccd_components

Point = tuple[float, float, float]
ENGINES = Path(__file__).parent / "data" / "engines"
PEPTIDES = ENGINES / "m7_0" / "peptides"
M8_1 = ENGINES / "m8_1"
M9_1 = ENGINES / "m9_1"
RTF = Path(__file__).parents[1] / "src/pepforge/forcefields/data/charmm36m/top_all36_prot.rtf"

COUNTS = {
    1: (0, 2),
    2: (0, 4),
    3: (1, 4),
    4: (4, 5),
    5: (4, 5),
    6: (1, 2),
    7: (1, 4),
    8: (1, 4),
    9: (1, 1),
    10: (3, 5),
    11: (3, 3),
    12: (0, 4),
}
"""(centres R/S, liaisons amide) des 12 cas de M7.0 : 19 centres et 43 dièdres en tout, les
comptes de la table M9.3.0 (mêmes 12 peptides, solvatés), acceptée par Firas."""


# ------------------------------------------------------------------ aides


def _coords(pdb: Path) -> list[Point]:
    return [(a.x, a.y, a.z) for a in read_psfgen_pdb(pdb)]


def _case(case: int) -> tuple[PsfFile, list[Point]]:
    return read_psf(PEPTIDES / f"cas{case:02d}.psf"), _coords(PEPTIDES / f"cas{case:02d}.pdb")


def _index(psf: PsfFile, residue: int, name: str) -> int:
    found = [k for k, a in enumerate(psf.atoms) if (a.residue_number, a.name) == (residue, name)]
    assert len(found) == 1, (residue, name, found)
    return found[0]


def _swap(psf: PsfFile, points: Sequence[Point], residue: int, a: str, b: str) -> list[Point]:
    out = list(points)
    i, j = _index(psf, residue, a), _index(psf, residue, b)
    out[i], out[j] = out[j], out[i]
    return out


def _judge(psf: PsfFile, before: Sequence[Point], after: Sequence[Point]) -> CheckResult:
    from pepforge.pipeline.geometry_checks import geometry_result

    return geometry_result(measure_minimization_geometry(psf, before, after))


def _write_namdbin(path: Path, points: Sequence[Point], order: str = "<") -> None:
    """`.coor` « namdbin » (guide de NAMD 3.0, p. 26) : nombre d'atomes (int32), puis x, y, z
    de chaque atome en doubles, dans le boutisme demandé."""
    data = struct.pack(f"{order}i", len(points))
    data += b"".join(struct.pack(f"{order}3d", *p) for p in points)
    path.write_bytes(data)


def _rtf_masses() -> dict[str, Decimal]:
    masses: dict[str, Decimal] = {}
    for line in RTF.read_text(encoding="ascii").splitlines():
        words = line.split("!", 1)[0].split()
        if words[:1] == ["MASS"]:
            masses[words[2]] = Decimal(words[3])
    return masses


@cache
def _thr_ile() -> tuple[PsfFile, tuple[Point, ...]]:
    """Ac-TI-NH2 construit par le module 5 (hélice α, chaînes latérales du CCD idéal : la forme
    `rule` refuse ce peptide, `no_rotamer_without_overlap`), puis un `.psf` reconstitué sans
    psfgen depuis `input.pdb` (noms CHARMM, segment P) et la topologie attendue du `.rtf`."""
    peptide = parse_sequence("Ac-TI-NH2", notation="one_letter")
    config = PrepConfig(ph=7.4, goal=SimulationGoal.FREE_PEPTIDE)
    protonated = ProtonationStage().run(peptide, StageContext(config=config, workdir=Path(".")))
    structure = (
        PeptideBuilder(
            "alpha_helix", protonated, proline_puckers=None, rotamers=RotamerPolicy.ccd_ideal()
        )
        .construct(peptide, Journal())
        .structure
    )
    parameters = Charmm36mAdapter().parametrize(protonated)
    with tempfile.TemporaryDirectory() as raw:
        write_psfgen_inputs(structure, parameters, Path(raw))
        pdb = read_psfgen_pdb(Path(raw) / INPUT_PDB)
    expected = expected_topology(parameters, read_rtf(RTF))
    assert {(a.residue_number, a.name) for a in pdb} == set(expected.atoms)
    masses = _rtf_masses()
    atoms = []
    for k, a in enumerate(pdb, start=1):
        atom_type, charge = expected.atoms[(a.residue_number, a.name)]
        atoms.append(
            PsfAtom(
                k,
                a.segment,
                a.residue_number,
                a.residue_name,
                a.name,
                atom_type,
                charge,
                masses[atom_type],
            )
        )
    number = {(a.residue_number, a.name): k for k, a in enumerate(pdb, start=1)}
    bonds = tuple(sorted(tuple(sorted(number[key] for key in bond)) for bond in expected.bonds))
    remarks = tuple(f"REMARKS patch {p.name} P:{p.positions[0]}" for p in parameters.patches)
    psf = PsfFile(("PSF",), remarks, tuple(atoms), {"NBOND": bonds})
    return psf, tuple((a.x, a.y, a.z) for a in pdb)


# ------------------------------------------------------------------ catalogue


def test_geometry_control_is_level_2_with_the_namd_option_q9() -> None:
    """Q-M9.3-9 (a) : niveau 2, option psfgen et NAMD, implémenté."""
    control = next(c for c in CONTROLS if c.control_id == GEOMETRY_CONTROL)
    assert control.level is ValidationLevel.STRUCTURAL_COHERENCE
    assert control.available is True
    assert control.required_option == NAMD_OPTION
    assert "sans superposition" in control.expected_face
    assert "amide_bonds.yaml" in control.expected_face


def test_threonine_and_isoleucine_cb_are_in_the_ccd_catalogue_q2() -> None:
    """Q-M9.3.0-2 (a) : les Cβ de Thr et d'Ile sont des centres R/S du CCD versionné, avec leurs
    voisins lourds dans l'ordre du CIF (aucun des 12 cas de validation n'en porte)."""
    ccd = load_ccd_components()
    thr = {c.atom: c for c in ccd.get("THR").stereo_centers}  # type: ignore[union-attr]
    ile = {c.atom: c for c in ccd.get("ILE").stereo_centers}  # type: ignore[union-attr]
    assert (thr["CB"].neighbours, thr["CB"].config) == (("CA", "OG1", "CG2"), "R")
    assert (ile["CB"].neighbours, ile["CB"].config) == (("CA", "CG1", "CG2"), "S")
    assert thr["CA"].neighbours == ile["CA"].neighbours == ("N", "C", "CB")


# ------------------------------------------------------------------ amide_bonds.yaml


def test_amide_bonds_are_read_in_the_versioned_rtf_q10() -> None:
    """Q-M9.3-10 (a) : chaque ligne citée par `amide_bonds.yaml` est relue dans le `.rtf`
    versionné (SHA-256 comparé) ; l'IC « CA C +N +CA » est compté dans tout le fichier."""
    raw = yaml.safe_load(AMIDE_BONDS_FILE.read_text(encoding="utf-8"))
    rtf_bytes = RTF.read_bytes()
    assert hashlib.sha256(rtf_bytes).hexdigest() == raw["rtf_sha256"]
    lines = rtf_bytes.decode("ascii").splitlines()

    def words(number: int) -> list[str]:
        return lines[number - 1].split("!", 1)[0].split()

    between = raw["between_residues"]
    ic = between["ic"].split()
    found = [k for k, line in enumerate(lines, start=1) if line.split()[:5] == ic]
    assert found == between["ic_lines"]
    assert len(found) == 23
    for entry in raw["patches"]:
        name = entry["patch"]
        assert words(entry["pres_line"])[:2] == ["PRES", name]
        if entry["atoms"] is None:
            continue
        end = next(
            k
            for k in range(entry["pres_line"] + 1, len(lines) + 1)
            if words(k)[:1] in (["PRES"], ["RESI"])
        )
        declared = {words(k)[1] for k in range(entry["pres_line"], end) if words(k)[:1] == ["ATOM"]}
        for atom in entry["atoms"]:
            assert atom in declared or atom in ("N", "CA"), (name, atom)
        assert entry["pres_line"] < entry["ic_line"] < end
        assert words(entry["ic_line"])[0] == "IC"
        ic_atoms = [w.lstrip("*") for w in words(entry["ic_line"])[1:5]]
        if name == "CT2":
            assert ic_atoms == ["CA", "C", "NT", "HT1"]
            assert words(entry["ic_line"])[7] == "180.0000"
            assert "HT1 is cis to O" in lines[entry["comment_line"] - 1]
        else:
            assert ic_atoms == entry["atoms"]
            assert words(entry["ic_line"])[7] == "180.0000"


def test_every_patch_pepforge_can_write_is_declared_in_amide_bonds() -> None:
    """Un patch absent rendrait le contrôle « non calculable » : la liste suit la table
    CHARMM36m (14 patches), ni plus ni moins."""
    table = load_charmm36m()
    writable = {p for row in table.residues for p in row.patches} | {
        row.patch for row in (*table.n_terminus, *table.c_terminus) if row.patch
    }
    assert set(load_amide_bonds().patches) == writable
    assert len(writable) == 14


def test_amide_class_uses_the_limit_read_in_amide_cis() -> None:
    table = load_amide_bonds()
    limit = table.cis_limit_degrees
    assert limit == 90.0
    assert amide_class(math.nextafter(limit, 0.0), table) == "cis"
    assert amide_class(limit, table) == "trans"
    assert amide_class(-math.nextafter(limit, 0.0), table) == "cis"
    assert amide_class(-limit, table) == "trans"
    assert amide_class(0.0, table) == "cis"
    assert amide_class(180.0, table) == "trans"


def test_dihedral_follows_the_iupac_sign_of_the_builder() -> None:
    """Même convention que le module 5 : un point posé à ω par `place_by_internal` est relu à ω,
    et les deux calculs de dièdre concordent."""
    a, b, c = (0.3, 1.4, -0.2), (0.0, 0.0, 0.0), (1.33, 0.1, 0.05)
    for omega in (-179.0, -120.0, -90.0, -30.0, 0.0, 30.0, 89.0, 90.0, 150.0, 179.5):
        d = place_by_internal(a, b, c, 1.45, 121.0, omega)
        measured = dihedral_degrees([a, b, c, d])
        assert measured is not None
        assert measured == pytest.approx(omega, abs=1e-9)
        assert measured == pytest.approx(dihedral(a, b, c, d), abs=1e-12)
    assert dihedral_degrees([(1, 0, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1)]) == 90.0


def test_dihedral_is_undefined_on_aligned_or_merged_atoms() -> None:
    assert dihedral_degrees([(1, 0, 0), (0, 0, 0), (0, 0, 0), (0, 1, 1)]) is None
    assert dihedral_degrees([(0, 0, 2), (0, 0, 0), (0, 0, 1), (0, 1, 1)]) is None
    assert dihedral_degrees([(1, 0, 0), (0, 0, 0), (0, 0, 1), (0, 0, 3)]) is None


# ------------------------------------------------------------------ lecteur namdbin


def test_read_namdbin_in_both_byte_orders(tmp_path: Path) -> None:
    points = [(1.5, -2.25, 3.0), (0.125, 4.0, -7.5), (1e-3, 2e3, -0.0)]
    for order in ("<", ">"):
        path = tmp_path / f"c{order == '<'}.coor"
        _write_namdbin(path, points, order)
        assert read_namdbin(path, 3) == tuple(points)


def test_read_namdbin_refuses_another_atom_count(tmp_path: Path) -> None:
    path = tmp_path / "c.coor"
    _write_namdbin(path, [(0.0, 0.0, 0.0)] * 4)
    with pytest.raises(StructureFormatError, match=r"compte lu 4 \(petit-boutiste\)"):
        read_namdbin(path, 3)


def test_read_namdbin_refuses_an_undecidable_byte_order(tmp_path: Path) -> None:
    """Guide p. 28 : le compte détecte le boutisme « for most atom counts » ; un compte qui se
    lit pareil dans les deux sens est refusé, jamais deviné."""
    path = tmp_path / "c.coor"
    path.write_bytes(struct.pack("<i", 0x01000001))
    with pytest.raises(StructureFormatError, match="boutisme indécidable"):
        read_namdbin(path, 0x01000001)


def test_read_namdbin_refuses_a_truncated_file(tmp_path: Path) -> None:
    path = tmp_path / "c.coor"
    _write_namdbin(path, [(0.0, 0.0, 0.0)] * 3)
    path.write_bytes(path.read_bytes()[:-8])
    with pytest.raises(StructureFormatError, match=r"68 octets, 76 attendus"):
        read_namdbin(path, 3)
    path.write_bytes(b"\x03\x00")
    with pytest.raises(StructureFormatError, match="compte d'atomes absent"):
        read_namdbin(path, 3)


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf])
def test_read_namdbin_refuses_a_non_finite_coordinate(tmp_path: Path, value: float) -> None:
    """Refus nommé des coordonnées non finies, accepté par Firas (22 décembre 2026, 13 h UTC)."""
    path = tmp_path / "c.coor"
    _write_namdbin(path, [(0.0, 0.0, 0.0), (1.0, value, 2.0), (3.0, 4.0, 5.0)])
    with pytest.raises(StructureFormatError, match=r"atome 2, coordonnée y non finie .*refusée"):
        read_namdbin(path, 3)


def test_first_non_finite_names_the_first_bad_value() -> None:
    from array import array

    assert first_non_finite(array("d", [0.0, 1.0])) is None
    assert first_non_finite(array("d", [0.0, math.inf, math.nan])) == 1


# ------------------------------------------------------------------ les 12 peptides de M7.0


@pytest.mark.parametrize("case", sorted(COUNTS))
def test_unchanged_coordinates_pass_on_the_twelve_m7_0_peptides(case: int) -> None:
    psf, points = _case(case)
    measures = measure_minimization_geometry(psf, points, points)
    assert (len(measures.centres), len(measures.amides)) == COUNTS[case]
    assert measures.problems == ()
    assert (measures.max_displacement, measures.rmsd) == (0.0, 0.0)
    result = _judge(psf, points, points)
    assert result.status is Status.PASS, result.message
    for amide in measures.amides:
        expected = "cis" if amide.nature == "CT2" else "trans"
        assert amide.class_before == amide.class_after == expected, amide


def test_the_twelve_m7_0_peptides_carry_19_centres_and_43_dihedrals() -> None:
    assert sum(c for c, _ in COUNTS.values()) == 19
    assert sum(d for _, d in COUNTS.values()) == 43


def test_inverted_alpha_carbon_fails() -> None:
    psf, points = _case(9)
    result = _judge(psf, points, _swap(psf, points, 1, "CB", "HA"))
    assert result.status is Status.FAIL
    assert "CYS1:CA : chiralité inversée" in result.message
    assert "+→-" in result.details["centres"]


def test_cis_peptide_bond_after_minimization_fails() -> None:
    psf, points = _case(9)
    result = _judge(psf, points, _swap(psf, points, 2, "CA", "HN"))
    assert result.status is Status.FAIL
    assert "CYS1–GLY2 : classe changée trans→cis" in result.message


def test_terminal_groups_are_judged_q10() -> None:
    """Q-M9.3-10 (a) : acétyle, amide C-terminal (HT1 cis à O) et N-méthylamide jugés."""
    psf, points = _case(2)
    ace = _judge(psf, points, _swap(psf, points, 1, "CAY", "OY"))
    assert "ACE GLY1 : classe changée trans→cis" in ace.message
    ct2 = _judge(psf, points, _swap(psf, points, 3, "HT1", "HT2"))
    assert "CT2 GLY3 : classe changée cis→trans" in ct2.message
    psf, points = _case(12)
    ct3 = _judge(psf, points, _swap(psf, points, 3, "CAT", "HNT"))
    assert "CT3 GLY3 : classe changée trans→cis" in ct3.message
    assert {r.status for r in (ace, ct2, ct3)} == {Status.FAIL}


def test_displacement_and_rmsd_use_heavy_atoms_only_without_verdict_q3() -> None:
    """Q-M9.3.0-3 (a) : un hydrogène déplacé ne compte pas ; aucune superposition (Q-M9.3-11)."""
    psf, points = _case(9)
    after = list(points)
    ha = _index(psf, 1, "HA")
    after[ha] = (after[ha][0] + 5.0, after[ha][1], after[ha][2])
    measures = measure_minimization_geometry(psf, points, after)
    assert measures.max_displacement == 0.0
    sg = _index(psf, 1, "SG")
    after[sg] = (after[sg][0] + 0.5, after[sg][1], after[sg][2])
    measures = measure_minimization_geometry(psf, points, after)
    heavy = [a for a in psf.atoms if element_from_mass(a.mass) != "H"]
    assert measures.heavy_atoms == len(heavy)
    assert measures.max_displacement_atom == "CYS1:SG"
    assert measures.max_displacement == pytest.approx(0.5, abs=1e-12)
    assert measures.rmsd == pytest.approx(math.sqrt(0.25 / len(heavy)), abs=1e-12)
    result = _judge(psf, points, after)
    assert result.status is Status.PASS
    assert result.details["déplacement_max"] == "0.5000 Å (CYS1:SG), rapporté sans verdict"
    assert "sans superposition, rapporté sans verdict" in result.details["rmsd_lourds"]


def test_a_whole_translation_is_reported_never_superposed_q11() -> None:
    psf, points = _case(4)
    after = [(x + 3.0, y - 4.0, z) for x, y, z in points]
    result = _judge(psf, points, after)
    assert result.status is Status.PASS
    assert result.details["déplacement_max"].startswith("5.0000 Å")
    assert result.details["rmsd_lourds"].startswith("5.0000 Å")


def test_zero_volume_or_undefined_dihedral_is_not_verified_never_passed() -> None:
    psf, points = _case(9)
    after = list(points)
    after[_index(psf, 1, "CB")] = after[_index(psf, 1, "CA")]
    result = _judge(psf, points, after)
    assert result.status is Status.NOT_VERIFIED
    assert "CYS1:CA : volume nul" in result.message
    after = list(points)
    after[_index(psf, 2, "CA")] = after[_index(psf, 2, "N")]
    result = _judge(psf, points, after)
    assert result.status is Status.NOT_VERIFIED
    assert "CYS1–GLY2 : dièdre indéfini" in result.message


def test_unknown_patch_is_not_computable_never_passed() -> None:
    psf, points = _case(2)
    psf = dataclasses.replace(
        psf, remarks=tuple(r.replace("patch CT2", "patch XCT2") for r in psf.remarks)
    )
    result = _judge(psf, points, points)
    assert result.status is Status.FAIL
    assert "patch XCT2 du résidu 3 absent de amide_bonds.yaml : non calculable" in result.message


def test_missing_peptide_bond_is_not_computable() -> None:
    psf, points = _case(9)
    c, n = _index(psf, 1, "C") + 1, _index(psf, 2, "N") + 1
    bonds = tuple(t for t in psf.terms["NBOND"] if set(t) != {c, n})
    assert len(bonds) == len(psf.terms["NBOND"]) - 1
    psf = dataclasses.replace(psf, terms={**psf.terms, "NBOND": bonds})
    result = _judge(psf, points, points)
    assert result.status is Status.FAIL
    assert "CYS1–GLY2 : liaison C–N absente du .psf, ω non calculable" in result.message


def test_residue_outside_the_ccd_or_missing_atom_is_not_computable() -> None:
    psf, points = _case(9)
    renamed = dataclasses.replace(
        psf,
        atoms=tuple(
            dataclasses.replace(a, residue_name="XYZ") if a.residue_number == 2 else a
            for a in psf.atoms
        ),
    )
    result = _judge(renamed, points, points)
    assert result.status is Status.FAIL
    assert "XYZ2 : résidu hors du CCD versionné ou de la table CHARMM36m" in result.message
    missing = dataclasses.replace(
        psf,
        atoms=tuple(
            dataclasses.replace(a, name="CBX") if (a.residue_number, a.name) == (1, "CB") else a
            for a in psf.atoms
        ),
    )
    result = _judge(missing, points, points)
    assert result.status is Status.FAIL
    assert "CYS1:CA : atome(s) absent(s) du .psf CB (CB), chiralité non calculable" in (
        result.message
    )


# ------------------------------------------------------------------ Thr et Ile (Q-M9.3.0-2)


def test_threonine_and_isoleucine_cb_built_by_module_5_are_judged() -> None:
    psf, points = _thr_ile()
    measures = measure_minimization_geometry(psf, points, points)
    assert [c.label for c in measures.centres] == ["THR1:CA", "THR1:CB", "ILE2:CA", "ILE2:CB"]
    assert all(c.before > 0 for c in measures.centres)
    assert [a.label for a in measures.amides] == ["THR1–ILE2", "ACE THR1", "CT2 ILE2"]
    assert _judge(psf, points, points).status is Status.PASS
    thr = _judge(psf, points, _swap(psf, points, 1, "OG1", "HB"))
    assert thr.status is Status.FAIL
    assert re.findall(r"(\w+\d:\w+) : chiralité inversée", thr.message) == ["THR1:CB"]
    ile = _judge(psf, points, _swap(psf, points, 2, "CG1", "HB"))
    assert re.findall(r"(\w+\d:\w+) : chiralité inversée", ile.message) == ["ILE2:CB"]


# ------------------------------------------------------------------ fichiers relus


def test_relevé_m9_3_minimization_passes_q1() -> None:
    """Relevé de M9.3.1 (Q-M9.3.0-1 (a)) : `.coor` d'une minimisation du système de M8.1,
    versionné sous un autre nom que le relevé M9.1, avec son propre journal."""
    psf = read_psf(M8_1 / "systeme.psf")
    result = judge_minimization_geometry(psf, M8_1 / "systeme.pdb", M9_1 / "minimisation_m9_3.coor")
    assert result.status is Status.PASS, result.message
    assert result.details["centres"].startswith("CYS1:CA +→+")
    assert result.details["liaisons_amide"].startswith("CYS1–GLY2 (CYS1:CA–CYS1:C–GLY2:N–GLY2:CA)")
    assert float(result.details["déplacement_max"].split()[0]) > 0.0
    assert (M9_1 / "minimisation_m9_3.rc").read_text(encoding="ascii") == "0\n"


def test_unreadable_or_misordered_files_are_not_computable(tmp_path: Path) -> None:
    psf, points = _case(9)
    pdb = PEPTIDES / "cas09.pdb"
    coor = tmp_path / "min.coor"
    _write_namdbin(coor, points)
    assert judge_minimization_geometry(psf, pdb, coor).status is Status.PASS
    missing = judge_minimization_geometry(psf, pdb, tmp_path / "absent.coor")
    assert missing.status is Status.FAIL
    assert "non calculable : coordonnées illisibles" in missing.message
    _write_namdbin(coor, points[:-1])
    short = judge_minimization_geometry(psf, pdb, coor)
    assert "compte lu" in short.message
    _write_namdbin(coor, points)
    lines = pdb.read_text(encoding="ascii").splitlines(keepends=True)
    atoms = [k for k, line in enumerate(lines) if line.startswith("ATOM")]
    swapped = list(lines)
    swapped[atoms[0]], swapped[atoms[1]] = swapped[atoms[1]], swapped[atoms[0]]
    (tmp_path / "ordre.pdb").write_text("".join(swapped), encoding="ascii")
    misordered = judge_minimization_geometry(psf, tmp_path / "ordre.pdb", coor)
    assert misordered.status is Status.FAIL
    assert "dans un autre ordre que le .psf (2 atome(s), premier n° 1)" in misordered.message
    (tmp_path / "court.pdb").write_text("".join(lines[: atoms[-1]]), encoding="ascii")
    truncated = judge_minimization_geometry(psf, tmp_path / "court.pdb", coor)
    assert f"porte {len(atoms) - 1} atomes, {len(atoms)} au .psf" in truncated.message


def test_without_measures_the_result_is_a_failure() -> None:
    from pepforge.pipeline.geometry_checks import geometry_result

    result = geometry_result(None)
    assert result.status is Status.FAIL
    assert result.message.endswith("non calculable : aucune mesure")
