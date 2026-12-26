"""Tests de M7.1 : topologie NAMD par psfgen, relecture, outils figés (étape 7).

Construits sur les fichiers **réels** de M7.0 (`tests/data/engines/m7_0/`, copies octet pour
octet des relevés, SHA-256 contrôlés) : chaque défaillance silencieuse de psfgen (E3, E5,
E10, E16, E19, patches par défaut) est attrapée par un contrôle de relecture nommé, et
chaque catégorie de `FAIL` est rendue sur le journal de l'erreur provoquée correspondante.

Les tests qui lancent psfgen portent le marqueur `external` et sont **exclus par défaut**
(arbitrage de Firas, Q-M7.0-7) : ils ne tournent qu'avec `--run-external`, et sont
rapportés « sautés » avec leur raison sinon.
"""

from __future__ import annotations

import dataclasses
import hashlib
import math
import os
import shutil
import sys
from decimal import Decimal
from functools import cache
from pathlib import Path

import pytest

import pepforge.engines.namd as namd_module
from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.config import PrepConfig, SolvationSpec
from pepforge.core.solvent import SolventSystem
from pepforge.core.structure import Structure
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd import NOT_VERIFIED, OPTION_DISABLED, NamdWriter, verify_psfgen_outputs
from pepforge.engines.namd_tools import (
    TOOL_CRASH,
    UNEXPECTED_OUTPUT,
    UNEXPECTED_WARNING,
    NamdToolchain,
    RunStatus,
    RunVerdict,
    classify_output,
    load_tools_table,
)
from pepforge.engines.psf import read_psf, read_psfgen_pdb
from pepforge.engines.psfgen import (
    INPUT_PDB,
    OUTPUT_PDB,
    OUTPUT_PSF,
    SCRIPT_NAME,
    TOPOLOGY_NAME,
    write_psfgen_inputs,
)
from pepforge.engines.reread import Finding
from pepforge.exceptions import (
    ConfigurationError,
    ExternalRunFailedError,
    ExternalToolError,
    ReferenceDataError,
    StructureError,
    StructureFormatError,
    UnsupportedFeatureError,
)
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.base import ParameterSet
from pepforge.forcefields.charmm_rtf import (
    ExpectedTopology,
    RtfBlock,
    expected_topology,
    read_rtf,
)
from pepforge.io import parse_sequence
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import ProtonationStage
from pepforge.report import Journal
from pepforge.tools import ExternalTool

sys.path.insert(0, str(Path(__file__).parent))
from contracts import assert_engine_writer_contract

DATA = Path(__file__).parent / "data" / "engines" / "m7_0"
ERRORS = DATA / "erreurs"
PEPTIDES = DATA / "peptides"
M7_1 = Path(__file__).parent / "data" / "engines" / "m7_1"
NQ_PSF = M7_1 / "ac_nq_nh2_helice.psf"
NQ_PDB = M7_1 / "ac_nq_nh2_helice.pdb"
RTF = (
    Path(__file__).parents[1]
    / "src"
    / "pepforge"
    / "forcefields"
    / "data"
    / "charmm36m"
    / "top_all36_prot.rtf"
)
LINUX = "Linux-x86_64-multicore"


# ------------------------------------------------------------------ aides


@cache
def _blocks() -> dict[str, RtfBlock]:
    return read_rtf(RTF)


@cache
def _protonated(sequence: str, ph: float = 7.4) -> object:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(config=PrepConfig(ph=ph, protonation={}), workdir=Path("."))
    return ProtonationStage().run(peptide, context)


@cache
def _parameters(sequence: str) -> ParameterSet:
    return Charmm36mAdapter().parametrize(_protonated(sequence))  # type: ignore[arg-type]


@cache
def _expected(sequence: str) -> ExpectedTopology:
    return expected_topology(_parameters(sequence), _blocks())


@cache
def _structure(sequence: str, conformation: str) -> Structure:
    peptide = parse_sequence(sequence, notation="one_letter")
    return (
        PeptideBuilder(
            conformation,
            _protonated(sequence),  # type: ignore[arg-type]
            proline_puckers=None,
            rotamers=RotamerPolicy.rule(),
        )
        .construct(peptide, Journal())
        .structure
    )


def _findings(sequence: str, psf: Path, pdb: Path) -> dict[str, Finding]:
    return {f.check: f for f in verify_psfgen_outputs(_expected(sequence), psf, pdb)}


def _failed(findings: dict[str, Finding]) -> set[str]:
    return {name for name, f in findings.items() if not f.passed}


def _edit(source: Path, target: Path, old: str, new: str, count: int = 1) -> Path:
    text = source.read_text(encoding="ascii")
    assert text.count(old) >= count, f"motif absent de {source.name} : {old!r}"
    target.write_text(text.replace(old, new, count), encoding="ascii")
    return target


def _psf_sections(text: str) -> list[str]:
    return text.split("\n\n")


def _rewrite_section(source: Path, target: Path, label: str, width: int, edit: object) -> Path:
    """Réécrit la section `!label` du `.psf` : `edit(termes) -> termes` (compte recalculé)."""
    text = source.read_text(encoding="ascii")
    blocks = _psf_sections(text)
    index = next(i for i, block in enumerate(blocks) if f"!{label}" in block.split("\n", 1)[0])
    header, body = blocks[index].split("\n", 1) if "\n" in blocks[index] else (blocks[index], "")
    numbers = [int(x) for x in body.split()]
    terms = [numbers[k : k + width] for k in range(0, len(numbers), width)]
    terms = edit(terms)  # type: ignore[operator]
    flat = [n for term in terms for n in term]
    per_line = 8 if width in (2, 4, 8) else 9
    lines = [
        "".join(f"{n:8d}" for n in flat[k : k + per_line]) for k in range(0, len(flat), per_line)
    ]
    label_text = header.split("!", 1)[1]
    blocks[index] = f"{len(terms):8d} !{label_text}" + ("\n" + "\n".join(lines) if lines else "")
    target.write_text("\n\n".join(blocks), encoding="ascii")
    return target


# ------------------------------------------------------------------ données


@pytest.mark.parametrize(("folder", "count"), [(DATA, 73), (M7_1, 3)])
def test_test_files_are_byte_identical(folder: Path, count: int) -> None:
    lines = (folder / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    assert len(lines) == count
    for line in lines:
        digest, name = line.split(None, 1)
        assert hashlib.sha256((folder / name.strip()).read_bytes()).hexdigest() == digest, name


# ------------------------------------------------------------------ lecteur .rtf et topologie


def test_expected_topology_ac_ggg_nhme_matches_m7_0_psf() -> None:
    expected = _expected("Ac-GGG-NHMe")
    assert len(expected.atoms) == 33
    assert expected.net_charge == Decimal("0.00")
    assert (len(expected.bonds), len(expected.angles), len(expected.dihedrals)) == (32, 54, 64)
    assert len(expected.impropers) == 8
    assert len(expected.cmaps) == 3, "CT3 porte un CMAP sur le dernier résidu"


def test_ct2_last_residue_has_no_cmap() -> None:
    expected = _expected("Ac-GGG-NH2")
    assert len(expected.cmaps) == 2
    assert {term[2][0] for term in expected.cmaps} == {1, 2}


def test_expected_topology_refuses_absent_block() -> None:
    blocks = dict(_blocks())
    del blocks["CT3"]
    with pytest.raises(ReferenceDataError, match=r"CT3 absent du \.rtf"):
        expected_topology(_parameters("Ac-GGG-NHMe"), blocks)


def test_expected_topology_refuses_explicit_angles() -> None:
    blocks = dict(_blocks())
    blocks["GLY"] = dataclasses.replace(blocks["GLY"], explicit_angles_or_dihedrals=True)
    with pytest.raises(ReferenceDataError, match="angles ou des dièdres explicites"):
        expected_topology(_parameters("Ac-GGG-NHMe"), blocks)


@pytest.mark.parametrize("position", [0, 4, 9])
def test_expected_topology_refuses_patch_outside_chain(position: int) -> None:
    """Arbitrage F05 : patch hors chaîne refusé par une erreur nommée, jugée par assertion
    (une IndexError, ou un patch appliqué en silence au dernier résidu pour la position 0,
    échoue ici sur l'assertion et non sur une exception non nommée)."""
    params = _parameters("Ac-GGG-NHMe")
    patch = dataclasses.replace(params.patches[0], positions=(position,))
    broken = dataclasses.replace(params, patches=[patch, *params.patches[1:]])
    raised: Exception | None = None
    try:
        expected_topology(broken, _blocks())
    except Exception as error:  # le type exact est jugé ci-dessous
        raised = error
    assert type(raised) is ReferenceDataError, f"erreur nommée attendue, obtenu {raised!r}"
    assert "hors de la chaîne" in str(raised)


def test_psfgen_inputs_refuse_patch_outside_chain(tmp_path: Path) -> None:
    params = _parameters("Ac-GGG-NHMe")
    patch = dataclasses.replace(params.patches[0], positions=(9,))
    broken = dataclasses.replace(params, patches=[patch, *params.patches[1:]])
    with pytest.raises(ConfigurationError, match="patch hors de la chaîne"):
        write_psfgen_inputs(_structure("Ac-GGG-NHMe", "extended"), broken, tmp_path / "out")
    assert not (tmp_path / "out").exists()  # refus jugé avant toute écriture


def test_read_rtf_refuses_incomplete_cmap(tmp_path: Path) -> None:
    rtf = tmp_path / "x.rtf"
    rtf.write_text("RESI XXX 0.00\nATOM C C 0.00\nCMAP A B C D\nEND\n", encoding="ascii")
    with pytest.raises(ReferenceDataError, match="huit atomes"):
        read_rtf(rtf)


# ------------------------------------------------------------------ lecteurs .psf et .pdb


def test_read_psf_xplor() -> None:
    psf = read_psf(ERRORS / "gggnme.psf")
    assert "CMAP" in psf.header
    assert len(psf.atoms) == 33
    counts = {name: len(terms) for name, terms in psf.terms.items()}
    assert counts == {"NBOND": 32, "NTHETA": 54, "NPHI": 64, "NIMPHI": 8, "NCRTERM": 3}


def test_read_psf_without_cmap_section() -> None:
    """psfgen n'écrit ni `CMAP` en tête ni `!NCRTERM` pour un peptide sans CMAP (H-CG-OH)."""
    psf = read_psf(PEPTIDES / "cas09.psf")
    assert psf.header == ("PSF",)
    assert psf.terms["NCRTERM"] == ()


def test_read_psf_refuses_cmap_header_without_section(tmp_path: Path) -> None:
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    cut = text[: text.index("!NCRTERM")].rsplit("\n", 1)[0] + "\n"
    target = tmp_path / "x.psf"
    target.write_text(cut, encoding="ascii")
    with pytest.raises(StructureFormatError, match="sections absentes : NCRTERM"):
        read_psf(target)


def test_read_psf_refuses_section_without_cmap_header(tmp_path: Path) -> None:
    target = _edit(ERRORS / "gggnme.psf", tmp_path / "x.psf", "PSF CMAP", "PSF")
    with pytest.raises(StructureFormatError, match="NCRTERM sans le mot CMAP"):
        read_psf(target)


def test_read_psf_refuses_charmm_format() -> None:
    """E17 : NAMD refuse le format CHARMM (types numériques) ; le lecteur aussi."""
    with pytest.raises(StructureFormatError, match="psf_format"):
        read_psf(ERRORS / "gggnme_charmmfmt.psf")


def test_read_psf_refuses_count_mismatch(tmp_path: Path) -> None:
    target = _edit(ERRORS / "gggnme.psf", tmp_path / "x.psf", "32 !NBOND", "33 !NBOND")
    with pytest.raises(StructureFormatError, match="psf_format"):
        read_psf(target)


def test_read_psf_refuses_count_too_small(tmp_path: Path) -> None:
    """P02 : compte annoncé plus petit que les numéros écrits."""
    target = _edit(ERRORS / "gggnme.psf", tmp_path / "x.psf", "32 !NBOND", "31 !NBOND")
    with pytest.raises(StructureFormatError, match="31 termes annoncés"):
        read_psf(target)


def test_read_psf_refuses_index_out_of_range(tmp_path: Path) -> None:
    """P03."""
    target = _rewrite_section(
        ERRORS / "gggnme.psf", tmp_path / "x.psf", "NBOND", 2, lambda t: [[1, 99], *t[1:]]
    )
    with pytest.raises(StructureFormatError, match="hors de la liste"):
        read_psf(target)


def test_read_psf_refuses_non_consecutive_atoms(tmp_path: Path) -> None:
    """P06."""
    target = _edit(ERRORS / "gggnme.psf", tmp_path / "x.psf", "       2 P    1", "       3 P    1")
    with pytest.raises(StructureFormatError, match="non consécutifs"):
        read_psf(target)


def test_read_psf_refuses_missing_section(tmp_path: Path) -> None:
    """P09 : section obligatoire absente."""
    target = _edit(ERRORS / "gggnme.psf", tmp_path / "x.psf", "!NIMPHI", "!NXXXXX")
    with pytest.raises(StructureFormatError, match="sections absentes : NIMPHI"):
        read_psf(target)


def test_read_psfgen_pdb_refuses_non_finite(tmp_path: Path) -> None:
    """P08."""
    lines = (ERRORS / "gggnme_out.pdb").read_text(encoding="ascii").splitlines(keepends=True)
    index = next(i for i, line in enumerate(lines) if line.startswith("ATOM"))
    lines[index] = lines[index][:30] + f"{'nan':>8s}" + lines[index][38:]
    target = tmp_path / "x.pdb"
    target.write_text("".join(lines), encoding="ascii")
    with pytest.raises(StructureFormatError, match="non finie"):
        read_psfgen_pdb(target)


def test_read_psfgen_pdb() -> None:
    atoms = read_psfgen_pdb(ERRORS / "gggnme_out.pdb")
    assert len(atoms) == 33
    assert {a.occupancy for a in atoms} == {"1.00"}
    assert {a.segment for a in atoms} == {"P"}


# ------------------------------------------------------------------ relecture (toujours active)


def test_reread_conform_on_m7_0_outputs() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "gggnme.psf", ERRORS / "gggnme_out.pdb")
    assert len(findings) == 16
    assert _failed(findings) == set()


def test_reread_conform_with_proline_ring_and_ct2() -> None:
    findings = _findings("Ac-GPG-NH2", PEPTIDES / "cas03.psf", PEPTIDES / "cas03.pdb")
    assert _failed(findings) == set()


def test_reread_conform_without_cmap() -> None:
    findings = _findings("H-CG-OH", PEPTIDES / "cas09.psf", PEPTIDES / "cas09.pdb")
    assert _failed(findings) == set()
    assert "0, identiques" in findings["reread.cmap"].message


def test_e3_unset_atom_caught_by_occupancy() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "out_manquant.psf", ERRORS / "out_manquant.pdb")
    assert "reread.occupancy" in _failed(findings)
    assert "-1.00" in findings["reread.occupancy"].message
    assert "atome sans coordonnée" in findings["reread.occupancy"].message


def test_e19_guessed_coordinate_caught_by_occupancy() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "out_guess.psf", ERRORS / "out_guess.pdb")
    assert _failed(findings) == {"reread.occupancy"}
    assert "coordonnée devinée" in findings["reread.occupancy"].message


def test_e5_patch_on_wrong_residue_caught_by_atoms_per_residue() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "out.psf", ERRORS / "gggnme_out.pdb")
    # ASPP sur GLY2 : atomes ajoutés de charge totale nulle, la charge nette ne le voit pas
    assert _failed(findings) == {"reread.atoms_per_residue", "reread.bonds", "reread.pdb_order"}
    assert findings["reread.net_charge"].passed


def test_e10_regenerate_omitted_caught() -> None:
    findings = _findings(
        "Ac-GGG-NHMe", ERRORS / "out_sans_regenerate.psf", ERRORS / "gggnme_out.pdb"
    )
    assert _failed(findings) == {
        "reread.angles_dihedrals_from_bonds",
        "reread.angles",
        "reread.dihedrals",
    }


def test_e16_pdb_in_another_order_caught() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "gggnme.psf", ERRORS / "gggnme.pdb")
    assert "reread.pdb_order" in _failed(findings)


def test_default_patch_caught() -> None:
    findings = _findings("Ac-GGG-NHMe", ERRORS / "out_defaut.psf", ERRORS / "gggnme_out.pdb")
    assert "reread.default_patch" in _failed(findings)
    assert "defaultpatch" in findings["reread.default_patch"].message


def test_cmap_omitted_caught(tmp_path: Path) -> None:
    """Piège nommé de l'architecture (section 17) : terme CMAP omis."""
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    cut = text[: text.index("!NCRTERM")].rsplit("\n", 1)[0] + "\n"
    target = tmp_path / "x.psf"
    target.write_text(cut.replace("PSF CMAP", "PSF", 1), encoding="ascii")
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.cmap"}


def test_duplicate_term_caught(tmp_path: Path) -> None:
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    block = text.split("!NBOND: bonds\n", 1)[1].split("\n\n", 1)[0]
    first_pair = " ".join(block.split()[:2])
    new = text.replace("      32 !NBOND", "      33 !NBOND", 1).replace(
        block + "\n\n", block + f"\n{first_pair}\n\n", 1
    )
    target = tmp_path / "x.psf"
    target.write_text(new, encoding="ascii")
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert "reread.duplicate_terms" in _failed(findings)


def test_reversed_duplicate_bond_caught(tmp_path: Path) -> None:
    """Une liaison écrite (i, j) puis (j, i) est un doublon (revue high M7.1)."""
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    block = text.split("!NBOND: bonds\n", 1)[1].split("\n\n", 1)[0]
    i, j = block.split()[:2]
    new = text.replace("      32 !NBOND", "      33 !NBOND", 1).replace(
        block + "\n\n", block + f"\n{j} {i}\n\n", 1
    )
    target = tmp_path / "x.psf"
    target.write_text(new, encoding="ascii")
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.duplicate_terms"}
    assert "NBOND" in findings["reread.duplicate_terms"].message


def test_duplicate_atom_named(tmp_path: Path) -> None:
    """R07 : un atome écrit deux fois dans le .psf est nommé, même si les ensembles concordent."""
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    last = next(line for line in text.splitlines() if line.startswith("      33 P"))
    new = text.replace("      33 !NATOM", "      34 !NATOM", 1).replace(
        last + "\n", last + "\n" + "      34" + last[8:] + "\n", 1
    )
    target = tmp_path / "x.psf"
    target.write_text(new, encoding="ascii")
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert "reread.atoms_per_residue" in _failed(findings)
    assert "atomes en double dans le .psf" in findings["reread.atoms_per_residue"].message


def test_residue_name_changed_caught(tmp_path: Path) -> None:
    """R08 : un nom de résidu relu différent du `RESI` attendu.

    Depuis l'étape 11A, le même défaut fait échouer **deux** contrôles : la comparaison
    à la topologie attendue (`reread.residue_names`) et celle des deux fichiers produits
    (`reread.pdb_residue_names`), qui voit le `.pdb` rester sur `GLY`. Les deux sources
    sont gardées exprès (« un même défaut peut faire échouer plusieurs contrôles », M7.2b).
    """
    text = (ERRORS / "gggnme.psf").read_text(encoding="ascii")
    target = tmp_path / "x.psf"
    target.write_text(text.replace(" P    2    GLY ", " P    2    ALA "), encoding="ascii")
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.residue_names", "reread.pdb_residue_names"}
    assert "GLY dans gggnme_out.pdb, ALA dans x.psf" in (
        findings["reread.pdb_residue_names"].message
    )


def test_atom_type_changed_caught(tmp_path: Path) -> None:
    """R10 : un type d'atome changé, charge identique."""
    target = _edit(
        ERRORS / "gggnme.psf",
        tmp_path / "x.psf",
        "GLY  CAY  CT3   -0.270000",
        "GLY  CAY  CT2   -0.270000",
    )
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.types_and_charges"}
    assert "CT2" in findings["reread.types_and_charges"].message


def test_improper_removed_caught(tmp_path: Path) -> None:
    """R15 : un impropre absent du .psf."""
    target = _rewrite_section(
        ERRORS / "gggnme.psf", tmp_path / "x.psf", "NIMPHI", 4, lambda t: t[:-1]
    )
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.impropers"}


def test_one_angle_removed_caught_alone(tmp_path: Path) -> None:
    """R12 : un angle seul retiré : contrôle intrinsèque des angles et comparaison."""
    target = _rewrite_section(
        ERRORS / "gggnme.psf", tmp_path / "x.psf", "NTHETA", 3, lambda t: t[:-1]
    )
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.angles_dihedrals_from_bonds", "reread.angles"}
    assert "angles : 53 dans le .psf" in findings["reread.angles_dihedrals_from_bonds"].message


def test_one_dihedral_removed_caught_alone(tmp_path: Path) -> None:
    """R13 : un dièdre seul retiré."""
    target = _rewrite_section(
        ERRORS / "gggnme.psf", tmp_path / "x.psf", "NPHI", 4, lambda t: t[:-1]
    )
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.angles_dihedrals_from_bonds", "reread.dihedrals"}
    assert "dièdres : 63 dans le .psf" in findings["reread.angles_dihedrals_from_bonds"].message


def test_changed_charge_caught(tmp_path: Path) -> None:
    target = _edit(
        ERRORS / "gggnme.psf",
        tmp_path / "x.psf",
        "GLY  CAY  CT3   -0.270000",
        "GLY  CAY  CT3   -0.260000",
    )
    findings = _findings("Ac-GGG-NHMe", target, ERRORS / "gggnme_out.pdb")
    assert _failed(findings) == {"reread.types_and_charges", "reread.net_charge"}


def test_amide_cis_ct2(tmp_path: Path) -> None:
    """HT1 de `CT2` cis à O (rtf l. 1540) ; HT1 et HT2 échangés : refus nommé."""
    target = _swap_coordinates(PEPTIDES / "cas02.pdb", tmp_path / "x.pdb", 3, "HT1", "HT2")
    good = _findings("Ac-GGG-NH2", PEPTIDES / "cas02.psf", PEPTIDES / "cas02.pdb")
    assert _failed(good) == set()
    bad = _findings("Ac-GGG-NH2", PEPTIDES / "cas02.psf", target)
    assert _failed(bad) == {"reread.amide_cis"}
    assert "HT1" in bad["reread.amide_cis"].message


def _swap_coordinates(source: Path, target: Path, residue: int, a: str, b: str) -> Path:
    lines = source.read_text(encoding="ascii").splitlines(keepends=True)

    def find(name: str) -> int:
        return next(
            i
            for i, line in enumerate(lines)
            if line.startswith("ATOM")
            and int(line[22:26]) == residue
            and line[12:16].strip() == name
        )

    i, j = find(a), find(b)
    swapped = list(lines)
    swapped[i] = lines[i][:30] + lines[j][30:54] + lines[i][54:]
    swapped[j] = lines[j][:30] + lines[i][30:54] + lines[j][54:]
    target.write_text("".join(swapped), encoding="ascii")
    return target


def test_amide_cis_asn_gln_conform() -> None:
    findings = _findings("Ac-NQ-NH2", NQ_PSF, NQ_PDB)
    assert _failed(findings) == set()
    message = findings["reread.amide_cis"].message
    assert "1:ASN OD1-CG-ND2-HD21" in message
    assert "2:GLN OE1-CD-NE2-HE21" in message
    assert "2:CT2 O-C-NT-HT1" in message


@pytest.mark.parametrize(
    ("residue", "a", "b", "label"),
    [(1, "HD21", "HD22", "HD21 non cis à OD1"), (2, "HE21", "HE22", "HE21 non cis à OE1")],
)
def test_amide_cis_asn_gln_swapped(
    tmp_path: Path, residue: int, a: str, b: str, label: str
) -> None:
    target = _swap_coordinates(NQ_PDB, tmp_path / "x.pdb", residue, a, b)
    findings = _findings("Ac-NQ-NH2", NQ_PSF, target)
    assert _failed(findings) == {"reread.amide_cis"}
    assert label in findings["reread.amide_cis"].message


def test_amide_cis_missing_atom_named(tmp_path: Path) -> None:
    lines = NQ_PDB.read_text(encoding="ascii").splitlines(keepends=True)
    kept = [
        line for line in lines if not (line.startswith("ATOM") and line[12:16].strip() == "HD21")
    ]
    target = tmp_path / "x.pdb"
    target.write_text("".join(kept), encoding="ascii")
    findings = _findings("Ac-NQ-NH2", NQ_PSF, target)
    assert not findings["reread.amide_cis"].passed, "atome d'amide absent = échec"
    assert "atomes absents du .pdb ['HD21']" in findings["reread.amide_cis"].message


def _rotate_to_dihedral(source: Path, target: Path, angle: float) -> Path:
    """Place HT1 de CT2 (cas02, résidu 3) au dièdre O-C-NT-HT1 voulu, autour de C-NT."""
    lines = source.read_text(encoding="ascii").splitlines(keepends=True)

    def find(name: str) -> int:
        return next(
            i
            for i, line in enumerate(lines)
            if line.startswith("ATOM") and int(line[22:26]) == 3 and line[12:16].strip() == name
        )

    def xyz(i: int) -> tuple[float, float, float]:
        line = lines[i]
        return float(line[30:38]), float(line[38:46]), float(line[46:54])

    o, c, n, h = (xyz(find(name)) for name in ("O", "C", "NT", "HT1"))

    def sub(u: tuple[float, ...], v: tuple[float, ...]) -> tuple[float, ...]:
        return tuple(a - b for a, b in zip(u, v, strict=True))

    def cross(u: tuple[float, ...], v: tuple[float, ...]) -> tuple[float, ...]:
        return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

    def dot(u: tuple[float, ...], v: tuple[float, ...]) -> float:
        return sum(a * b for a, b in zip(u, v, strict=True))

    def unit(u: tuple[float, ...]) -> tuple[float, ...]:
        norm = math.sqrt(dot(u, u))
        return tuple(a / norm for a in u)

    axis = unit(sub(n, c))
    bond = sub(h, n)
    along = dot(bond, axis)
    radial = math.sqrt(dot(bond, bond) - along * along)
    # repère : x dans le plan O-C-NT (côté O, perpendiculaire à l'axe), y = axe × x
    co = sub(o, c)
    x = unit(tuple(a - dot(co, axis) * b for a, b in zip(co, axis, strict=True)))
    y = cross(axis, x)
    t = math.radians(angle)
    new = tuple(
        n[k] + along * axis[k] + radial * (math.cos(t) * x[k] + math.sin(t) * y[k])
        for k in range(3)
    )
    i = find("HT1")
    lines[i] = lines[i][:30] + "".join(f"{v:8.3f}" for v in new) + lines[i][54:]
    target.write_text("".join(lines), encoding="ascii")
    return target


@pytest.mark.parametrize(("angle", "cis"), [(60.0, True), (-60.0, True), (120.0, False)])
def test_amide_cis_limit_90(tmp_path: Path, angle: float, cis: bool) -> None:
    """R18 : seuil de 90° (amide_cis.yaml) jugé de part et d'autre, pas seulement à 180°."""
    target = _rotate_to_dihedral(PEPTIDES / "cas02.pdb", tmp_path / "x.pdb", angle)
    findings = _findings("Ac-GGG-NH2", PEPTIDES / "cas02.psf", target)
    assert findings["reread.amide_cis"].passed is cis
    # Le signe dépend de l'orientation du repère de rotation : seule |dièdre| compte (|x| < 90°).
    assert f"{abs(angle):.1f}°" in findings["reread.amide_cis"].message


def test_clean_psfgen_log_is_pass() -> None:
    output = (M7_1 / "ac_nq_nh2_helice_psfgen.log").read_text(encoding="utf-8")
    assert classify_output("psfgen", 0, output).status is RunStatus.PASS
    assert "PSFGEN 2.0 from NAMD 3.0.3 for Linux-x86_64-multicore" in output


# ------------------------------------------------------------------ classement des sorties

FAIL_CASES = [
    # (journal M7.0, outil, catégorie, cas provoqué)
    ("cas_namd_cmap_sans_parametre", "namd3", "missing_parameters", "E14"),
    ("cas_namd_liaison_sans_parametre", "namd3", "missing_parameters", "E13"),
    ("cas_namd_psf_format_charmm", "namd3", "psf_format", "E17"),
    ("cas_namd_pdb_trop_court", "namd3", "atom_count_mismatch", "E15"),
    ("cas_namd_parametres_absents", "namd3", "input_missing", "E12"),
    ("cas_psfgen_topologie_absente", "psfgen", "input_missing", "E7"),
    ("cas_psfgen_pdb_absent", "psfgen", "input_missing", "E8"),
    ("cas_psfgen_patch_inconnu", "psfgen", "patch_error", "E4"),
    ("cas_psfgen_patch_residu_absent", "psfgen", "patch_error", "E6"),
    ("cas_psfgen_guesscoord", "psfgen", "guessed_coordinates", "E19"),
    ("cas_psfgen_atome_absent_de_la_topologie", "psfgen", "coordinate_mismatch", "E2"),
    ("cas_psfgen_patches_par_defaut", "psfgen", "coordinate_mismatch", "E9"),
    ("cas_psfgen_residu_inconnu", "psfgen", TOOL_CRASH, "E1"),
    ("cas_namd_option_obsolete", "namd3", UNEXPECTED_WARNING, "E18"),
]

SILENT_CASES = [
    # Aucun message, code 0 : E3, E5, E10, E16 (seule la relecture les voit) ; E11 (format
    # CHARMM, refusé ensuite par NAMD, E17, et par le lecteur de `.psf`).
    ("cas_psfgen_coordonnee_manquante", "psfgen"),
    ("cas_psfgen_patch_sur_mauvais_residu", "psfgen"),
    ("cas_psfgen_sans_regenerate", "psfgen"),
    ("cas_psfgen_format_charmm", "psfgen"),
    ("cas_namd_pdb_autre_ordre", "namd3"),
]


def _log(name: str) -> tuple[int, str]:
    returncode = int((ERRORS / f"{name}.rc").read_text(encoding="ascii").split()[0])
    return returncode, (ERRORS / f"{name}.log").read_text(encoding="utf-8")


@pytest.mark.parametrize(("name", "tool", "category", "case"), FAIL_CASES)
def test_classify_one_fail_per_category(name: str, tool: str, category: str, case: str) -> None:
    returncode, output = _log(name)
    log = ERRORS / f"{name}.log"
    verdict = classify_output(tool, returncode, output, log)
    assert verdict.status is RunStatus.FAIL
    assert verdict.category == category
    assert verdict.returncode == returncode
    assert verdict.line and verdict.line in output, "ligne exacte de la sortie"
    assert verdict.log == log
    text = verdict.describe()
    assert category in text and f"code {returncode}" in text and str(log) in text


M9_0 = Path(__file__).parent / "data" / "engines" / "m9_0"
FAIL_CASES_M9 = [
    # (journal M9.0 versionné, catégorie, cas provoqué) : étape 9, relevés de M9.0
    ("P01_pas_trop_long", "constraint_failure", "M9.0 P01"),
    ("P02_shake_non_converge", "constraint_failure", "M9.0 P02"),
    ("P06_pme_sans_cellule", "pme_without_cell", "M9.0 P06"),
    ("npt_pld16_cas10", "cell_too_small", "M9.0 npt_pld16 cas10"),
]


@pytest.mark.parametrize(("name", "category", "case"), FAIL_CASES_M9)
def test_classify_m9_provoked_failures(name: str, category: str, case: str) -> None:
    log = M9_0 / f"{name}.log"
    output = log.read_text(encoding="utf-8")
    returncode = int((M9_0 / f"{name}.rc").read_text(encoding="ascii").split()[0])
    verdict = classify_output("namd3", returncode, output, log)
    assert verdict.status is RunStatus.FAIL
    assert verdict.category == category, case
    assert verdict.line and verdict.line in output


def test_m9_provoked_logs_match_their_sha256() -> None:
    for line in (M9_0 / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split()
        assert hashlib.sha256((M9_0 / name).read_bytes()).hexdigest() == digest, name


def test_every_category_has_a_provoked_case() -> None:
    table_categories = {c.category for c in load_tools_table().categories}
    tested = {category for _, _, category, _ in FAIL_CASES} | {c for _, c, _ in FAIL_CASES_M9}
    assert table_categories | {TOOL_CRASH, UNEXPECTED_WARNING} == tested
    declared = {case for c in load_tools_table().categories for case in c.cases}
    assert declared <= {case for *_, case in FAIL_CASES} | {case for *_, case in FAIL_CASES_M9}


def test_segfault_139_is_tool_crash() -> None:
    returncode, output = _log("cas_psfgen_residu_inconnu")
    assert returncode == 139
    assert classify_output("psfgen", returncode, output).category == TOOL_CRASH


@pytest.mark.parametrize(("name", "tool"), SILENT_CASES)
def test_silent_failures_pass_classification(name: str, tool: str) -> None:
    """Le classement ne les voit pas : c'est pourquoi la relecture est toujours active."""
    returncode, output = _log(name)
    assert classify_output(tool, returncode, output).status is RunStatus.PASS


def test_classify_unknown_tool() -> None:
    with pytest.raises(ConfigurationError, match="outil inconnu"):
        classify_output("vmd", 0, "")


def test_accepted_flagged_lines_only_the_rattle_tolerance_info_line() -> None:
    """Étape 9 : seule la ligne « Info: ERROR TOLERANCE » de rigidBonds (relevée dans chaque
    journal M9.0 et M9.1 avec rigidBonds) est acceptée ; la même ligne sans « Info: » reste
    signalée."""
    table = load_tools_table()
    assert table.accepted_flagged_lines == ("Info:         ERROR TOLERANCE : 1e-08",)
    log = Path(__file__).parent / "data" / "engines" / "m9_1" / "nvt_r1.log"
    assert table.accepted_flagged_lines[0] in log.read_text(encoding="utf-8").splitlines()
    verdict = classify_output("namd3", 0, "ERROR TOLERANCE : 1e-08\n")
    assert verdict.status is RunStatus.FAIL and verdict.category == UNEXPECTED_WARNING


# ------------------------------------------------------------------ outils figés : SKIPPED


def test_unknown_platform_refused() -> None:
    with pytest.raises(ConfigurationError, match="plateforme"):
        NamdToolchain(platform="Darwin")


def test_skipped_when_tool_not_declared() -> None:
    verdict = NamdToolchain(platform=LINUX).check("psfgen")
    assert verdict is not None and verdict.status is RunStatus.SKIPPED
    assert "non déclaré" in verdict.reason


def test_skipped_when_tool_absent(tmp_path: Path) -> None:
    verdict = NamdToolchain(platform=LINUX, psfgen=tmp_path / "psfgen").check("psfgen")
    assert verdict is not None and verdict.status is RunStatus.SKIPPED
    assert "outil absent" in verdict.reason


def test_skipped_when_sha256_differs(tmp_path: Path) -> None:
    fake = tmp_path / "psfgen"
    fake.write_bytes(b"pas psfgen")
    fake.chmod(0o755)
    toolchain = NamdToolchain(platform=LINUX, psfgen=fake)
    verdict = toolchain.run("psfgen", ["x"], tmp_path, "psfgen.log")
    assert verdict.status is RunStatus.SKIPPED
    assert "SHA-256" in verdict.reason and "PSFGEN 2.0 from NAMD 3.0.3" in verdict.reason
    assert not (tmp_path / "psfgen.log").exists(), "aucun lancement"


@pytest.mark.skipif(sys.platform == "win32", reason="bit d'exécution : POSIX seulement")
def test_skipped_when_not_executable(tmp_path: Path) -> None:
    fake = tmp_path / "psfgen"
    fake.write_bytes(b"pas psfgen")
    fake.chmod(0o644)
    verdict = NamdToolchain(platform=LINUX, psfgen=fake).check("psfgen")
    assert verdict is not None and verdict.status is RunStatus.SKIPPED
    assert "non exécutable" in verdict.reason


def test_skipped_on_platform_never_run(tmp_path: Path) -> None:
    """Win64 : binaire jamais exécuté, bannière à relever (Q-M7.0-1) : jamais lancé."""
    fake = tmp_path / "psfgen.exe"
    fake.write_bytes(b"x")
    fake.chmod(0o755)
    verdict = NamdToolchain(platform="Win64-multicore", psfgen=fake).check("psfgen")
    assert verdict is not None and verdict.status is RunStatus.SKIPPED
    assert "jamais exécuté" in verdict.reason


def test_relative_path_is_made_absolute(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path("psfgen"))
    assert toolchain.psfgen == tmp_path / "psfgen"


def _accept_any_binary(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(NamdToolchain, "check", lambda self, tool: None)


def test_run_without_banner_is_unexpected_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable))
    verdict = toolchain.run("psfgen", ["-c", "print('ok')"], tmp_path, "psfgen.log")
    assert verdict.status is RunStatus.FAIL and verdict.category == UNEXPECTED_OUTPUT
    assert (tmp_path / "psfgen.log").read_text(encoding="utf-8") == "ok\n"


def test_run_records_versions(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable))
    banner = "PSFGEN 2.0 from NAMD 3.0.3 for Linux-x86_64-multicore"
    verdict = toolchain.run("psfgen", ["-c", f"print({banner!r})"], tmp_path, "psfgen.log")
    assert verdict.status is RunStatus.PASS
    assert verdict.versions["psfgen_banner_read"] == banner
    assert verdict.versions["psfgen_platform"] == LINUX
    assert verdict.versions["psfgen_sha256"].startswith("46c99e17")


def test_run_nonzero_is_tool_crash(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable))
    verdict = toolchain.run("psfgen", ["-c", "import sys; sys.exit(3)"], tmp_path, "p.log")
    assert verdict.status is RunStatus.FAIL and verdict.category == TOOL_CRASH
    assert verdict.returncode == 3


def test_run_banner_of_another_platform_is_unexpected_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable))
    banner = "PSFGEN 2.0 from NAMD 3.0.3 for Win64-multicore"
    verdict = toolchain.run("psfgen", ["-c", f"print({banner!r})"], tmp_path, "psfgen.log")
    assert verdict.status is RunStatus.FAIL and verdict.category == UNEXPECTED_OUTPUT
    assert verdict.line == banner


def _run_without_exception(toolchain: NamdToolchain, args: list[str], cwd: Path) -> RunVerdict:
    """Arbitrage T14 : un lancement impossible est classé, jamais une exception."""
    raised: Exception | None = None
    verdict: RunVerdict | None = None
    try:
        verdict = toolchain.run("psfgen", args, cwd, "psfgen.log")
    except Exception as error:  # jugé par assertion
        raised = error
    assert raised is None, f"lancement non classé : {raised!r}"
    assert verdict is not None
    return verdict


def test_run_tool_missing_at_launch_is_skipped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=tmp_path / "absent")
    verdict = _run_without_exception(toolchain, ["x"], tmp_path)
    assert verdict.status is RunStatus.SKIPPED
    assert "absent ou non exécutable au lancement" in verdict.reason
    assert verdict.versions == {}  # rien n'a tourné : aucune version rapportée


def _shell_tool(directory: Path) -> Path:
    tool = directory / "outil.sh"
    tool.write_text("#!/bin/sh\necho ok\n", encoding="ascii")
    tool.chmod(0o755)
    return tool


@pytest.mark.skipif(sys.platform == "win32", reason="droits d'exécution POSIX")
@pytest.mark.parametrize("error", [PermissionError, ExternalToolError])
def test_run_tool_lost_during_launch_is_skipped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, error: type[Exception]
) -> None:
    """Outil devenu non exécutable (PermissionError) ou retiré (ExternalToolError de path())."""
    _accept_any_binary(monkeypatch)
    tool = _shell_tool(tmp_path)

    def lost(*args: object, **kwargs: object) -> None:
        if error is PermissionError:
            tool.chmod(0o644)
        else:
            tool.unlink()
        raise error("outil perdu")

    monkeypatch.setattr(ExternalTool, "capture", lost)
    toolchain = NamdToolchain(platform=LINUX, psfgen=tool)
    verdict = _run_without_exception(toolchain, ["x"], tmp_path)
    assert verdict.status is RunStatus.SKIPPED
    assert error.__name__ in verdict.reason and verdict.versions == {}


@pytest.mark.skipif(sys.platform == "win32", reason="droits d'exécution POSIX")
def test_run_unreachable_workdir_is_tool_crash(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Outil présent et exécutable, dossier de travail absent : FAIL, jamais SKIPPED."""
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=_shell_tool(tmp_path))
    verdict = _run_without_exception(toolchain, [], tmp_path / "absent")
    assert verdict.status is RunStatus.FAIL and verdict.category == TOOL_CRASH
    assert verdict.reason.startswith("lancement impossible, outil présent et exécutable")
    assert "ce n'est pas un plantage de l'outil : FileNotFoundError" in verdict.reason
    assert verdict.log is None  # journal impossible à écrire dans un dossier absent


@pytest.mark.skipif(sys.platform == "win32", reason="format exécutable POSIX")
def test_run_unlaunchable_binary_is_tool_crash(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Binaire présent et exécutable mais pas lançable (ENOEXEC) : FAIL tool_crash, journal."""
    _accept_any_binary(monkeypatch)
    tool = tmp_path / "pas_un_binaire"
    tool.write_bytes(b"\x00\x01\x02\x03")
    tool.chmod(0o755)
    toolchain = NamdToolchain(platform=LINUX, psfgen=tool)
    verdict = _run_without_exception(toolchain, [], tmp_path)
    assert verdict.status is RunStatus.FAIL and verdict.category == TOOL_CRASH
    assert verdict.reason.startswith("lancement impossible, outil présent et exécutable")
    assert "ce n'est pas un plantage de l'outil : OSError" in verdict.reason
    assert verdict.log == tmp_path / "psfgen.log" and verdict.log.exists()


def test_run_timeout_is_tool_crash(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable), timeout_seconds=0.2)
    verdict = _run_without_exception(toolchain, ["-c", "import time; time.sleep(5)"], tmp_path)
    assert verdict.status is RunStatus.FAIL and verdict.category == TOOL_CRASH
    assert "délai" in verdict.reason
    assert (tmp_path / "psfgen.log").exists()


def test_stdout_without_newline_does_not_hide_stderr_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _accept_any_binary(monkeypatch)
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(sys.executable))
    code = "import sys; sys.stdout.write('psfgen) exiting'); sys.stderr.write('ERROR: y\\n')"
    verdict = toolchain.run("psfgen", ["-c", code], tmp_path, "psfgen.log")
    assert verdict.status is RunStatus.FAIL and verdict.category == UNEXPECTED_WARNING
    assert verdict.line == "ERROR: y"


def test_capture_does_not_judge() -> None:
    result = ExternalTool(sys.executable).capture(["-c", "print('ERROR'); raise SystemExit(2)"])
    assert result.returncode == 2 and result.stdout == "ERROR\n" and result.version is None


def test_capture_timeout_is_named() -> None:
    with pytest.raises(ExternalToolError, match="délai"):
        ExternalTool(sys.executable).capture(["-c", "import time; time.sleep(5)"], timeout=0.2)


# ------------------------------------------------------------------ entrées de psfgen


def test_psfgen_inputs(tmp_path: Path) -> None:
    structure = _structure("Ac-GGG-NHMe", "extended")
    inputs = write_psfgen_inputs(structure, _parameters("Ac-GGG-NHMe"), tmp_path)
    script = inputs.script.read_text(encoding="ascii")
    commands = [line.strip() for line in script.splitlines() if not line.strip().startswith("#")]
    assert f"topology {TOPOLOGY_NAME}" in commands
    assert "first none" in commands and "last none" in commands
    assert "patch ACE P:1" in commands and "patch CT3 P:3" in commands
    assert "regenerate angles dihedrals" in commands
    assert f"writepsf x-plor {OUTPUT_PSF}" in commands
    assert f"writepdb {OUTPUT_PDB}" in commands
    assert not any("guesscoord" in c for c in commands)
    assert not any(c.startswith("/") or ":\\" in c for c in commands), "aucun chemin absolu"
    pdb = read_psfgen_pdb(tmp_path / INPUT_PDB)
    assert len(pdb) == inputs.atom_count == 33
    assert {a.occupancy for a in pdb} == {"1.00"}
    assert inputs.topology.read_bytes() == RTF.read_bytes()
    assert inputs.topology_sha256 == hashlib.sha256(RTF.read_bytes()).hexdigest()


def test_psfgen_inputs_refuse_unmapped_atom(tmp_path: Path) -> None:
    params = _parameters("Ac-GGG-NHMe")
    names = {site: dict(table) for site, table in params.atom_names.items()}
    names["2"].pop("CA")
    broken = dataclasses.replace(params, atom_names=names)
    with pytest.raises(StructureError):
        write_psfgen_inputs(_structure("Ac-GGG-NHMe", "extended"), broken, tmp_path)


def test_psfgen_inputs_require_one_rtf(tmp_path: Path) -> None:
    params = _parameters("Ac-GGG-NHMe")
    broken = dataclasses.replace(
        params,
        parameter_files=[
            s for s in params.parameter_files if s.path is None or s.path.name != TOPOLOGY_NAME
        ],
    )
    with pytest.raises(ConfigurationError):
        write_psfgen_inputs(_structure("Ac-GGG-NHMe", "extended"), broken, tmp_path)


# ------------------------------------------------------------------ écrivain NAMD


def test_psfgen_inputs_refuse_multi_residue_patch(tmp_path: Path) -> None:
    params = _parameters("Ac-GGG-NHMe")
    patch = dataclasses.replace(params.patches[0], positions=(1, 3))
    broken = dataclasses.replace(params, patches=[patch, *params.patches[1:]])
    with pytest.raises(UnsupportedFeatureError, match="plusieurs résidus"):
        write_psfgen_inputs(_structure("Ac-GGG-NHMe", "extended"), broken, tmp_path)
    with pytest.raises(UnsupportedFeatureError, match="plusieurs résidus"):
        expected_topology(broken, _blocks())


def test_structure_missing_expected_atom_refused_option_disabled(tmp_path: Path) -> None:
    """Inventaire attendu contre input.pdb, même sans psfgen (revue high M7.1)."""
    structure = _structure("Ac-GGG-NHMe", "extended")
    atoms = [a for a in structure.atoms if not (a.residue_number == 2 and a.name == "HA2")]
    assert len(atoms) == len(structure.atoms) - 1
    broken = dataclasses.replace(structure, atoms=tuple(atoms))
    with pytest.raises(StructureError, match="manquants 2:HA"):
        NamdWriter().write_topology(broken, _parameters("Ac-GGG-NHMe"), tmp_path)


def test_psfgen_inputs_refuse_duplicate_atom(tmp_path: Path) -> None:
    """G06."""
    structure = _structure("Ac-GGG-NHMe", "extended")
    doubled = dataclasses.replace(structure, atoms=(*structure.atoms, structure.atoms[-1]))
    with pytest.raises(StructureError, match="écrit deux fois"):
        write_psfgen_inputs(doubled, _parameters("Ac-GGG-NHMe"), tmp_path)


def test_psfgen_inputs_refuse_two_rtf(tmp_path: Path) -> None:
    """G08."""
    params = _parameters("Ac-GGG-NHMe")
    rtf = next(
        s for s in params.parameter_files if s.path is not None and s.path.name == TOPOLOGY_NAME
    )
    broken = dataclasses.replace(params, parameter_files=[*params.parameter_files, rtf])
    with pytest.raises(ConfigurationError, match="2 fichier"):
        write_psfgen_inputs(_structure("Ac-GGG-NHMe", "extended"), broken, tmp_path)


def test_engine_writer_contract(tmp_path: Path) -> None:
    assert_engine_writer_contract(NamdWriter(), _structure("Ac-GGG-NHMe", "extended"), tmp_path)


def test_option_disabled_by_default_launches_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def forbidden(*args: object, **kwargs: object) -> None:
        raise AssertionError("aucun outil externe ne doit être lancé sans l'option")

    monkeypatch.setattr(ExternalTool, "capture", forbidden)
    monkeypatch.setattr(ExternalTool, "run", forbidden)
    files = NamdWriter().write_topology(
        _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
    )
    assert files.notes == (OPTION_DISABLED,)
    assert files.net_charge is None and files.atom_count is None
    assert set(files.files) == {
        "psfgen_script",
        "psfgen_input_pdb",
        "topology_rtf",
        "namd_config",
        "parameters_prm",
    }
    assert not (tmp_path / OUTPUT_PSF).exists()


def test_skipped_tool_keeps_inputs_not_verified(tmp_path: Path) -> None:
    toolchain = NamdToolchain(platform=LINUX, psfgen=tmp_path / "absent")
    files = NamdWriter(toolchain).write_topology(
        _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path / "w"
    )
    assert len(files.notes) == 1
    assert "SKIPPED" in files.notes[0] and "fichiers non vérifiés" in files.notes[0]
    assert files.net_charge is None


def _fake_run(
    monkeypatch: pytest.MonkeyPatch, verdict: RunVerdict, outputs: tuple[Path, Path] | None
) -> None:
    def run(self: NamdToolchain, tool: str, args: list[str], cwd: Path, log: str) -> RunVerdict:
        (cwd / log).write_text("journal factice\n", encoding="utf-8")
        if outputs is not None:
            shutil.copyfile(outputs[0], cwd / OUTPUT_PSF)
            shutil.copyfile(outputs[1], cwd / OUTPUT_PDB)
        return dataclasses.replace(verdict, log=cwd / log)

    monkeypatch.setattr(NamdToolchain, "run", run)


def _toolchain() -> NamdToolchain:
    return NamdToolchain(platform=LINUX, psfgen=Path("psfgen"))


def test_fail_verdict_raises_with_category_and_keeps_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    returncode, output = _log("cas_psfgen_residu_inconnu")
    verdict = classify_output("psfgen", returncode, output)
    _fake_run(monkeypatch, verdict, None)
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
        )
    error = caught.value
    assert error.category == TOOL_CRASH and error.returncode == 139
    assert error.line == verdict.line and error.log == tmp_path / "psfgen.log"
    assert NOT_VERIFIED in str(error)
    assert (tmp_path / SCRIPT_NAME).exists() and "psfgen_log" in error.files


def test_reread_failure_raises_after_pass(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0)
    _fake_run(monkeypatch, passed, (ERRORS / "gggnme.psf", ERRORS / "gggnme.pdb"))
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
        )
    assert caught.value.category == "reread"
    assert "reread.pdb_order" in str(caught.value)


def test_produced_files_with_a_default_patch_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """I25 de M7.2b.1 (équivalence acceptée sous condition, 11 décembre 2026) : fichiers
    **produits** portant une ligne `REMARKS defaultpatch` refusés par la relecture (E16) après
    un passage psfgen conforme. Fichiers déclarés : `test_topology_checks.py`."""
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0)
    _fake_run(monkeypatch, passed, (ERRORS / "out_defaut.psf", ERRORS / "gggnme_out.pdb"))
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
        )
    assert caught.value.category == "reread"
    assert "reread.default_patch" in str(caught.value)


def test_conform_outputs_reread_charge_and_count(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0, versions={"psfgen": "x"})
    _fake_run(monkeypatch, passed, (ERRORS / "gggnme.psf", ERRORS / "gggnme_out.pdb"))
    files = NamdWriter(_toolchain()).write_topology(
        _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
    )
    assert isinstance(files, EngineFiles)
    assert files.atom_count == 33 and files.net_charge == 0.0
    assert files.notes == ("relecture : 16 contrôles conformes",)
    assert files.files["topology"] == tmp_path / OUTPUT_PSF


def test_missing_output_after_pass_is_classified(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Sortie d'un passage précédent retirée : psfgen PASS sans .psf = FAIL output_missing."""
    (tmp_path / OUTPUT_PSF).write_text("ancien", encoding="ascii")
    (tmp_path / OUTPUT_PDB).write_text("ancien", encoding="ascii")
    _fake_run(monkeypatch, RunVerdict("psfgen", RunStatus.PASS, returncode=0), None)
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
        )
    assert caught.value.category == "output_missing"
    assert caught.value.log == tmp_path / "psfgen.log"
    assert NOT_VERIFIED in str(caught.value)


def test_unreadable_output_after_pass_is_psf_format(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0)
    _fake_run(monkeypatch, passed, (ERRORS / "gggnme_charmmfmt.psf", ERRORS / "gggnme_out.pdb"))
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path
        )
    assert caught.value.category == "psf_format"


def test_reread_charge_failure_shows_read_value(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """N04 : charge relue différente de l'attendue : le FAIL affiche la valeur relue."""
    changed = _edit(
        ERRORS / "gggnme.psf",
        tmp_path / "changed.psf",
        "GLY  CAY  CT3   -0.270000",
        "GLY  CAY  CT3   -0.260000",
    )
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0)
    _fake_run(monkeypatch, passed, (changed, ERRORS / "gggnme_out.pdb"))
    with pytest.raises(ExternalRunFailedError) as caught:
        NamdWriter(_toolchain()).write_topology(
            _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path / "w"
        )
    assert caught.value.category == "reread"
    assert "charge nette relue 0.010000, attendue 0.00" in str(caught.value)


def test_reported_charge_is_read_from_psf(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """N04 : la charge rendue vient du .psf relu, jamais de la topologie attendue."""
    changed = _edit(
        ERRORS / "gggnme.psf",
        tmp_path / "changed.psf",
        "GLY  CAY  CT3   -0.270000",
        "GLY  CAY  CT3   -0.260000",
    )
    passed = RunVerdict("psfgen", RunStatus.PASS, returncode=0)
    _fake_run(monkeypatch, passed, (changed, ERRORS / "gggnme_out.pdb"))
    # relecture neutralisée pour isoler la provenance de la charge rendue
    monkeypatch.setattr(namd_module, "verify_psfgen_outputs", lambda *args: [])
    files = NamdWriter(_toolchain()).write_topology(
        _structure("Ac-GGG-NHMe", "extended"), _parameters("Ac-GGG-NHMe"), tmp_path / "w"
    )
    assert files.net_charge == pytest.approx(0.01)


def test_solvate_needs_the_solute_psf(tmp_path: Path) -> None:
    """Étape 8 : `solvate` sérialise un `SolventSystem` placé ; sans `.psf` ni `.pdb` du soluté
    relus, rien à solvater (`ConfigurationError`), aucun fichier écrit."""
    files = EngineFiles(engine=NamdWriter.engine, files={})
    system = SolventSystem(
        side=30.0,
        center=(0.0, 0.0, 0.0),
        extent=6.0,
        waters=(),
        ions=(),
        solute_volume=0.0,
        salt_pairs_exact=0.0,
        salt_pairs=0,
        net_charge=0,
    )
    with pytest.raises(ConfigurationError, match=r"sans \.psf ni \.pdb du soluté"):
        NamdWriter().solvate(files, SolvationSpec(), system, tmp_path / "s", Journal())
    assert not (tmp_path / "s").exists()


# ------------------------------------------------------------------ psfgen réel (external)


@pytest.mark.external
@pytest.mark.parametrize(
    ("sequence", "conformation"), [("Ac-GGG-NHMe", "extended"), ("Ac-RGDS-NH2", "alpha_helix")]
)
def test_psfgen_real_run(tmp_path: Path, sequence: str, conformation: str) -> None:
    """psfgen figé lancé pour de vrai ; chemin dans `PEPFORGE_PSFGEN`."""
    path = os.environ.get("PEPFORGE_PSFGEN")
    if not path:
        pytest.skip("PEPFORGE_PSFGEN non déclaré : psfgen figé introuvable")
    toolchain = NamdToolchain(platform=LINUX, psfgen=Path(path))
    # Le binaire déclaré doit être le binaire figé : un SKIPPED ici est un échec du test.
    skipped = toolchain.check("psfgen")
    assert skipped is None, skipped.describe() if skipped else ""
    files = NamdWriter(toolchain).write_topology(
        _structure(sequence, conformation), _parameters(sequence), tmp_path
    )
    assert files.notes == ("relecture : 16 contrôles conformes",)
    assert files.atom_count == len(_expected(sequence).atoms)
    assert files.tool_versions["psfgen_banner_read"].startswith("PSFGEN 2.0 from NAMD 3.0.3")
