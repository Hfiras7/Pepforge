"""Tests des noms de résidus écrits dans les fichiers du moteur (étape 11A).

Deux contrôles répondent à la cinquième défaillance silencieuse mesurée en M11.0
(`writepdb` tronque un nom à quatre caractères, code 0, aucun avertissement) :

- **prévention** : l'écriture des entrées de psfgen refuse un nom trop long par une
  erreur nommée, et n'écrit rien ;
- **détection** : la relecture compare les noms de résidus du `.pdb` à ceux du `.psf`,
  ce qui attrape aussi une troncature venue d'ailleurs.

S'y ajoute le test d'unicité du plan : un nom nouveau tient dans la limite **et** ne
reprend aucun des 64 `RESI`/`PRES` du toppar figé, relus ici dans les fichiers versionnés.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from pepforge.config import PrepConfig
from pepforge.engines.namd import verify_psfgen_outputs
from pepforge.engines.psf import read_psf, read_psfgen_pdb
from pepforge.engines.reread import Finding
from pepforge.engines.residue_names import (
    RESIDUE_NAMES_FILE,
    check_residue_names,
    names_within_limit,
    residue_name_rule,
    truncated,
)
from pepforge.exceptions import ResidueNameTooLongError
from pepforge.forcefields.charmm36m import Charmm36mAdapter
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.io.sequence import parse_sequence
from pepforge.pipeline.stages import ProtonationStage, StageContext

TOPPAR = Path(__file__).parents[1] / "src" / "pepforge" / "forcefields" / "data" / "charmm36m"
M7_1 = Path(__file__).parent / "data" / "engines" / "m7_1"
RTF = TOPPAR / "top_all36_prot.rtf"
NQ_PSF = M7_1 / "ac_nq_nh2_helice.psf"
NQ_PDB = M7_1 / "ac_nq_nh2_helice.pdb"

_DECLARATION = re.compile(r"^(?:RESI|PRES)\s+(\S+)", re.MULTILINE)


def toppar_names() -> set[str]:
    """Les `RESI` et `PRES` déclarés par le toppar figé, relus dans les fichiers versionnés."""
    names: set[str] = set()
    for name in ("top_all36_prot.rtf", "toppar_water_ions.str"):
        names.update(_DECLARATION.findall((TOPPAR / name).read_text(encoding="utf-8")))
    return names


# --- la règle, lue dans son fichier de données --------------------------------


def test_the_rule_comes_from_its_data_file_with_its_measurement() -> None:
    rule = residue_name_rule()
    assert rule.max_length == 4
    assert "psfgen" in rule.source and "tronque" in rule.source
    assert "M11.0" in rule.source
    assert "18 à 21" in rule.pdb_columns
    assert RESIDUE_NAMES_FILE.exists()


def test_the_toppar_names_all_fit_in_the_limit() -> None:
    """Relevé de M11.0 : 64 noms, 41 de trois caractères, 21 de quatre, 2 de deux."""
    names = toppar_names()
    assert len(names) == 64
    lengths = {length: sum(1 for name in names if len(name) == length) for length in (2, 3, 4)}
    assert lengths == {2: 2, 3: 41, 4: 21}
    assert names_within_limit(names)


def test_a_new_name_must_fit_and_must_not_repeat_a_toppar_name() -> None:
    """Test d'unicité du plan : il porte sur les nouveaux noms **et** sur les 64 du toppar."""
    taken = toppar_names()
    new_names = ("AZAL", "AZAG")
    assert names_within_limit(new_names)
    assert not set(new_names) & taken
    # Un nom déjà pris est détecté comme tel, même s'il tient dans la limite.
    assert "ALA" in taken
    assert names_within_limit(("ALA",))


# --- prévention ---------------------------------------------------------------


def test_a_name_longer_than_the_limit_is_refused_by_a_named_error() -> None:
    with pytest.raises(ResidueNameTooLongError, match=r"AZALA \(5\)"):
        check_residue_names(["ALA", "AZALA"], written_by="psfgen (input.pdb)")


def test_the_refusal_names_the_writing_and_says_that_nothing_was_written() -> None:
    with pytest.raises(ResidueNameTooLongError) as error:
        check_residue_names(["AZALAN"], written_by="psfgen (input.pdb)")
    message = str(error.value)
    assert message.startswith("psfgen (input.pdb) :")
    assert "Rien n'a été écrit." in message
    assert "writepdb" in message


def test_names_within_the_limit_pass() -> None:
    check_residue_names(["ALA", "GLY", "HSD", "TIP3", "AZAL"], written_by="essai")


def test_the_truncation_is_the_one_measured_on_the_tool() -> None:
    assert truncated("ABCDE") == "ABCD"
    assert truncated("ALA") == "ALA"


# --- détection, sur les fichiers de M7.1 --------------------------------------


def _expected_nq() -> ExpectedTopology:
    """Topologie attendue d'Ac-NQ-NH2, construite comme en M7.1 (mêmes fichiers figés)."""
    peptide = parse_sequence("Ac-NQ-NH2", notation="one_letter")
    context = StageContext(config=PrepConfig(ph=7.4, protonation={}), workdir=Path("."))
    parameters = Charmm36mAdapter().parametrize(ProtonationStage().run(peptide, context))
    return expected_topology(parameters, read_rtf(RTF))


def _findings(psf: Path, pdb: Path) -> dict[str, Finding]:
    return {finding.check: finding for finding in verify_psfgen_outputs(_expected_nq(), psf, pdb)}


def test_the_reread_sees_the_same_residue_names_in_both_files() -> None:
    findings = _findings(NQ_PSF, NQ_PDB)
    assert findings["reread.pdb_residue_names"].passed is True
    assert "mêmes noms" in findings["reread.pdb_residue_names"].message


def _rename(psf_name: str, pdb_name: str, tmp_path: Path) -> tuple[Path, Path]:
    """Écrit un `.psf` et un `.pdb` de M7.1 où `ASN` est renommé de part et d'autre.

    Les deux fichiers sont ceux de M7.1, renommés chacun de son côté : c'est la
    situation que `writepdb` produit tout seul quand le nom dépasse la limite.
    """
    psf = tmp_path / "renomme.psf"
    psf.write_text(
        "\n".join(
            line.replace("    ASN  ", f"    {psf_name}  ", 1)
            if line.strip().endswith("0") and "    ASN  " in line
            else line
            for line in NQ_PSF.read_text(encoding="ascii").splitlines()
        )
        + "\n",
        encoding="ascii",
    )
    pdb = tmp_path / "renomme.pdb"
    pdb.write_text(
        "\n".join(
            line[:17] + f"{pdb_name:<4s}" + line[21:] if line.startswith("ATOM") else line
            for line in NQ_PDB.read_text(encoding="ascii").splitlines()
        )
        + "\n",
        encoding="ascii",
    )
    return psf, pdb


def test_the_reread_catches_a_truncated_residue_name(tmp_path: Path) -> None:
    """Le `.psf` garde `AZALA`, le `.pdb` n'en écrit que les quatre premiers caractères."""
    psf, pdb = _rename("AZALA", "AZAL", tmp_path)
    assert {atom.residue_name for atom in read_psf(psf).atoms} >= {"AZALA"}
    assert {atom.residue_name for atom in read_psfgen_pdb(pdb)} >= {"AZAL"}
    result = _findings(psf, pdb)["reread.pdb_residue_names"]
    assert result.passed is False
    assert "AZAL dans renomme.pdb" in result.message
    assert "exactement la troncature à 4 caractères mesurée sur psfgen" in result.message


def test_the_reread_catches_a_difference_that_is_not_the_truncation(tmp_path: Path) -> None:
    """Un autre écart est rapporté comme tel, sans être présenté comme la troncature."""
    psf, pdb = _rename("ASN", "HSD", tmp_path)
    result = _findings(psf, pdb)["reread.pdb_residue_names"]
    assert result.passed is False
    assert "HSD dans renomme.pdb, ASN dans renomme.psf" in result.message
    assert "troncature" not in result.message


def test_the_reread_sees_a_difference_on_a_single_atom_of_a_residue(tmp_path: Path) -> None:
    """Une comparaison par numéro de résidu ne verrait que le dernier atome du résidu."""
    psf = tmp_path / "un_atome.psf"
    psf.write_text(NQ_PSF.read_text(encoding="ascii"), encoding="ascii")
    lines = NQ_PDB.read_text(encoding="ascii").splitlines()
    changed = False
    for index, line in enumerate(lines):
        if line.startswith("ATOM") and line[17:21].strip() == "ASN" and not changed:
            lines[index] = line[:17] + "HSD " + line[21:]
            changed = True
    assert changed
    pdb = tmp_path / "un_atome.pdb"
    pdb.write_text("\n".join(lines) + "\n", encoding="ascii")
    result = _findings(psf, pdb)["reread.pdb_residue_names"]
    assert result.passed is False
    assert "1 écart(s)" in result.message
    assert "atome CAY" in result.message
