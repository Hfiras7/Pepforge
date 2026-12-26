"""Tests de la lecture d'un fragment chimique (étape 11A) : SMILES, MOL/SDF, refus.

Tests **U** : une chaîne et un bloc corrects donnent un template ; chaque perception non
déclarée, chaque désaccord avec la déclaration et chaque entrée illisible donnent un refus
**nommé**, jamais une valeur devinée. Test **K** : RDKit n'est importé que par
`io/fragment.py` (`tests/test_architecture.py` le vérifie pour tout `src/`), et la version
lue est celle de la distribution installée.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from pepforge.core.residue_template import (
    AnchorSite,
    BondOrder,
    StereoCenter,
    StereoTag,
    TemplateAnchor,
)
from pepforge.exceptions import (
    ConfigurationError,
    FragmentChemistryError,
    FragmentFormatError,
    FragmentPerceptionError,
)
from pepforge.io.fragment import (
    ACCEPTED_FROM_RDKIT,
    DECIDED_BY_PEPFORGE,
    RDKIT_DISTRIBUTION,
    AromaticityDeclaration,
    FragmentDeclaration,
    FragmentFormat,
    HydrogenDeclaration,
    StereoSource,
    library_version,
    read_fragment,
    read_fragment_file,
)

FRAGMENTS = Path(__file__).parent / "data" / "fragments"
ALANINE_2D = FRAGMENTS / "l_alanine_2d.mol"

AZA_ALANINE = "NN(C)CC(=O)O"
"""Fragment d'essai du squelette aza-β³ : `H2N–N(CH3)–CH2–COOH`.

Chaîne écrite pour les tests seulement. Aucun paramètre n'en est tiré : les types
d'atomes et les charges de l'aza-β³ viennent de l'étape 11C (programme CGenFF puis
calcul quantique), jamais d'ici.
"""

L_ALANINE = "N[C@@H](C)C(=O)O"
"""L-alanine : la seule déclaration stéréochimique dont le sens soit lisible dans la chaîne."""


def _aza_declaration(**changes: object) -> FragmentDeclaration:
    values: dict[str, object] = {
        "code": "AZAL",
        "label": "aza-β³-alanine (fragment d'essai)",
        "atom_names": ("N", "NX", "CB", "CA", "C", "O", "OXT"),
        "anchors": (
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ("OXT", "HXT")),
        ),
        "net_charge": 0,
        "hydrogens": HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        "aromaticity": AromaticityDeclaration.NONE_EXPECTED,
        "added_hydrogen_names": {
            "N": ("H1", "H2"),
            "CB": ("HB1", "HB2", "HB3"),
            "CA": ("HA1", "HA2"),
            "OXT": ("HXT",),
        },
    }
    values.update(changes)
    return FragmentDeclaration(**values)  # type: ignore[arg-type]


def _alanine_declaration(**changes: object) -> FragmentDeclaration:
    values: dict[str, object] = {
        "code": "ALAT",
        "label": "L-alanine (fragment d'essai)",
        "atom_names": ("N", "CA", "CB", "C", "O", "OXT"),
        "anchors": (
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ("OXT", "HXT")),
        ),
        "net_charge": 0,
        "hydrogens": HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        "aromaticity": AromaticityDeclaration.NONE_EXPECTED,
        "added_hydrogen_names": {
            "N": ("H1", "H2"),
            "CA": ("HA",),
            "CB": ("HB1", "HB2", "HB3"),
            "OXT": ("HXT",),
        },
        "stereo_centers": (StereoCenter("CA", ("N", "CB", "C", "HA"), StereoTag.CLOCKWISE),),
    }
    values.update(changes)
    return FragmentDeclaration(**values)  # type: ignore[arg-type]


# --- U : lectures qui réussissent --------------------------------------------


def test_a_smiles_fragment_gives_a_template_with_its_declared_names() -> None:
    reading = read_fragment(AZA_ALANINE, _aza_declaration(), FragmentFormat.SMILES)
    template = reading.template
    assert [atom.name for atom in template.atoms] == [
        "N",
        "NX",
        "CB",
        "CA",
        "C",
        "O",
        "OXT",
        "H1",
        "H2",
        "HB1",
        "HB2",
        "HB3",
        "HA1",
        "HA2",
        "HXT",
    ]
    assert template.neighbors_of("NX") == ("N", "CB", "CA")
    assert template.net_charge == 0
    assert template.leaving_atoms == frozenset({"H2", "OXT", "HXT"})
    assert reading.stereo_source is None
    assert reading.library_messages == ()


def test_a_reading_reports_the_library_version_and_the_input_digest() -> None:
    reading = read_fragment(AZA_ALANINE, _aza_declaration(), FragmentFormat.SMILES)
    assert reading.library == library_version()
    assert reading.library.startswith("rdkit ")
    assert len(reading.source_sha256) == 64
    assert reading.template.provenance["sha256"] == reading.source_sha256
    assert reading.template.provenance["entrée"] == AZA_ALANINE
    assert reading.template.provenance["bibliothèque"] == reading.library


def test_a_reading_carries_what_is_accepted_and_what_is_decided() -> None:
    """Condition 2 de l'arbitrage de M11.0 : la lecture dit ce qu'elle accepte de RDKit."""
    reading = read_fragment(AZA_ALANINE, _aza_declaration(), FragmentFormat.SMILES)
    assert reading.accepted_from_library == ACCEPTED_FROM_RDKIT
    assert reading.decided_by_pepforge == DECIDED_BY_PEPFORGE
    assert any("valence" in sentence for sentence in reading.accepted_from_library)
    assert any("jamais devinés" in sentence for sentence in reading.decided_by_pepforge)


def test_the_implicit_hydrogens_made_explicit_are_reported_one_by_one() -> None:
    reading = read_fragment(AZA_ALANINE, _aza_declaration(), FragmentFormat.SMILES)
    assert len(reading.perceptions) == 1
    note = reading.perceptions[0]
    assert "8 hydrogènes implicites" in note
    assert "N → H1, H2" in note


def test_a_declared_stereo_center_matches_the_tags_of_the_chain() -> None:
    reading = read_fragment(L_ALANINE, _alanine_declaration(), FragmentFormat.SMILES)
    assert reading.stereo_source is StereoSource.SMILES_TAGS
    assert reading.template.stereo_centers[0].tag is StereoTag.CLOCKWISE
    assert "centres stéréogènes perçus" in reading.perceptions[-1]


def test_the_sense_follows_the_declared_neighbour_order() -> None:
    """Deux voisins échangés inversent le sens : la déclaration reste lisible seule."""
    swapped = _alanine_declaration(
        stereo_centers=(StereoCenter("CA", ("CB", "N", "C", "HA"), StereoTag.COUNTERCLOCKWISE),)
    )
    reading = read_fragment(L_ALANINE, swapped, FragmentFormat.SMILES)
    assert reading.template.stereo_centers[0].tag is StereoTag.COUNTERCLOCKWISE


def test_a_declared_aromatic_fragment_is_written_in_kekule_form() -> None:
    declaration = FragmentDeclaration(
        code="BENT",
        label="benzène (fragment d'essai)",
        atom_names=("C1", "C2", "C3", "C4", "C5", "C6"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "C1", ("H1",)),
            TemplateAnchor(AnchorSite.C, "C4", ("H4",)),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        aromaticity=AromaticityDeclaration.KEKULE_DECLARED,
        added_hydrogen_names={f"C{index}": (f"H{index}",) for index in range(1, 7)},
    )
    reading = read_fragment("c1ccccc1", declaration, FragmentFormat.SMILES)
    orders = {bond.order for bond in reading.template.bonds}
    assert orders == {BondOrder.SINGLE, BondOrder.DOUBLE}
    assert any("forme de Kekulé" in note for note in reading.perceptions)


def test_a_two_dimensional_molfile_reports_where_its_stereochemistry_comes_from() -> None:
    declaration = FragmentDeclaration(
        code="ALAT",
        label="L-alanine dessinée en 2D (fragment d'essai)",
        atom_names=("N", "CA", "CB", "C", "O", "OXT", "H1", "H2", "HA", "HB1", "HB2", "HB3", "HXT"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ("OXT", "HXT")),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.EXPLICIT_IN_INPUT,
        aromaticity=AromaticityDeclaration.NONE_EXPECTED,
        stereo_centers=(StereoCenter("CA", ("N", "CB", "C", "HA"), StereoTag.CLOCKWISE),),
    )
    reading = read_fragment_file(ALANINE_2D, declaration)
    assert reading.fragment_format is FragmentFormat.MOLFILE
    assert reading.stereo_source is StereoSource.DRAWING_2D
    assert any("jamais retenue" in note for note in reading.perceptions)
    assert reading.template.provenance["entrée"] == "(bloc MOL/SDF)"
    assert reading.template.stereo_centers[0].tag is StereoTag.CLOCKWISE


# --- U : refus nommés ---------------------------------------------------------


def test_an_unreadable_chain_is_refused_by_a_named_error() -> None:
    with pytest.raises(FragmentFormatError, match="illisible dans le format smiles"):
        read_fragment("N[C@@H](C", _alanine_declaration(), FragmentFormat.SMILES)


def test_an_impossible_valence_is_refused_by_the_sanitization() -> None:
    declaration = FragmentDeclaration(
        code="PENT",
        label="carbone pentavalent (fragment d'essai)",
        atom_names=("C1", "C2", "C3", "C4", "C5", "C6"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "C2", ()),
            TemplateAnchor(AnchorSite.C, "C3", ()),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.EXPLICIT_IN_INPUT,
        aromaticity=AromaticityDeclaration.NONE_EXPECTED,
    )
    with pytest.raises(FragmentChemistryError, match="refusé par la sanitisation"):
        read_fragment("C(C)(C)(C)(C)C", declaration, FragmentFormat.SMILES)


def test_implicit_hydrogens_are_refused_when_the_input_should_carry_them_all() -> None:
    declaration = _alanine_declaration(
        hydrogens=HydrogenDeclaration.EXPLICIT_IN_INPUT, added_hydrogen_names={}
    )
    with pytest.raises(FragmentPerceptionError, match="hydrogènes implicites"):
        read_fragment(L_ALANINE, declaration, FragmentFormat.SMILES)


def test_a_missing_hydrogen_name_is_refused() -> None:
    declaration = _aza_declaration(
        added_hydrogen_names={"N": ("H1",), "CB": ("HB1", "HB2", "HB3"), "CA": ("HA1", "HA2")}
    )
    with pytest.raises(ConfigurationError, match="noms d'hydrogènes ajoutés déclarés"):
        read_fragment(AZA_ALANINE, declaration, FragmentFormat.SMILES)


def test_perceived_aromaticity_is_never_accepted_in_silence() -> None:
    declaration = FragmentDeclaration(
        code="BENT",
        label="benzène (fragment d'essai)",
        atom_names=("C1", "C2", "C3", "C4", "C5", "C6"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "C1", ("H1",)),
            TemplateAnchor(AnchorSite.C, "C4", ("H4",)),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        aromaticity=AromaticityDeclaration.NONE_EXPECTED,
        added_hydrogen_names={f"C{index}": (f"H{index}",) for index in range(1, 7)},
    )
    with pytest.raises(FragmentPerceptionError, match="perçues aromatiques"):
        read_fragment("c1ccccc1", declaration, FragmentFormat.SMILES)


def test_a_declared_aromaticity_that_the_reading_does_not_see_is_refused() -> None:
    declaration = _aza_declaration(aromaticity=AromaticityDeclaration.KEKULE_DECLARED)
    with pytest.raises(FragmentPerceptionError, match="n'en perçoit aucune"):
        read_fragment(AZA_ALANINE, declaration, FragmentFormat.SMILES)


def test_a_perceived_stereo_center_that_is_not_declared_is_refused() -> None:
    with pytest.raises(FragmentPerceptionError, match="perçus et non déclarés"):
        read_fragment(L_ALANINE, _alanine_declaration(stereo_centers=()), FragmentFormat.SMILES)


def test_a_declared_stereo_center_that_is_not_perceived_is_refused() -> None:
    declaration = _aza_declaration(
        stereo_centers=(StereoCenter("CA", ("NX", "C", "HA1", "HA2"), StereoTag.CLOCKWISE),)
    )
    with pytest.raises(FragmentChemistryError, match="déclarés et non perçus"):
        read_fragment(AZA_ALANINE, declaration, FragmentFormat.SMILES)


def test_the_wrong_sense_is_refused() -> None:
    declaration = _alanine_declaration(
        stereo_centers=(StereoCenter("CA", ("N", "CB", "C", "HA"), StereoTag.COUNTERCLOCKWISE),)
    )
    with pytest.raises(FragmentChemistryError, match="déclaré counterclockwise"):
        read_fragment(L_ALANINE, declaration, FragmentFormat.SMILES)


def test_a_net_charge_that_disagrees_with_the_chain_is_refused() -> None:
    declaration = FragmentDeclaration(
        code="ACET",
        label="acétate (fragment d'essai)",
        atom_names=("CB", "C", "O", "OXT"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "CB", ()),
            TemplateAnchor(AnchorSite.C, "C", ()),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        aromaticity=AromaticityDeclaration.NONE_EXPECTED,
        added_hydrogen_names={"CB": ("HB1", "HB2", "HB3")},
    )
    with pytest.raises(FragmentChemistryError, match="charge formelle lue -1"):
        read_fragment("CC(=O)[O-]", declaration, FragmentFormat.SMILES)


def test_a_wrong_number_of_declared_names_is_refused() -> None:
    declaration = _aza_declaration(
        atom_names=("N", "NX", "CB"),
        added_hydrogen_names={"N": ("H1", "H2"), "CB": ("HB1", "HB2", "HB3")},
    )
    with pytest.raises(ConfigurationError, match="noms d'atomes déclarés pour"):
        read_fragment(AZA_ALANINE, declaration, FragmentFormat.SMILES)


def test_a_duplicate_declared_atom_name_is_refused() -> None:
    """Sans ce refus, deux atomes de même nom cassaient le nommage des hydrogènes."""
    with pytest.raises(ConfigurationError, match="nom d'atome déclaré plusieurs fois"):
        _aza_declaration(atom_names=("N", "NX", "CB", "CB", "C", "O", "OXT"))


def test_hydrogens_declared_on_an_atom_that_is_not_named_are_refused() -> None:
    with pytest.raises(ConfigurationError, match="atomes qui ne sont pas nommés"):
        _aza_declaration(
            added_hydrogen_names={
                "N": ("H1", "H2"),
                "CB": ("HB1", "HB2", "HB3"),
                "CA": ("HA1", "HA2"),
                "OXT": ("HXT",),
                "CG": ("HG1",),
            }
        )


def test_a_hydrogen_name_that_repeats_an_atom_name_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="nom d'hydrogène ajouté déjà employé"):
        _aza_declaration(
            added_hydrogen_names={
                "N": ("H1", "OXT"),
                "CB": ("HB1", "HB2", "HB3"),
                "CA": ("HA1", "HA2"),
                "OXT": ("HXT",),
            }
        )


def test_a_multi_record_mol_is_refused_like_an_sdf(tmp_path: Path) -> None:
    """Un SDF enregistré en `.mol` ne doit pas être lu comme sa première molécule."""
    path = tmp_path / "deux.mol"
    block = ALANINE_2D.read_text(encoding="utf-8")
    path.write_text(f"{block}$$$$\n{block}$$$$\n", encoding="utf-8")
    with pytest.raises(FragmentFormatError, match="2 enregistrements"):
        read_fragment_file(path, _alanine_declaration())


def test_a_pyramidal_center_with_three_substituents_is_readable() -> None:
    """Un sulfoxyde : trois substituants et un doublet, donc un centre déclarable.

    L'azote substitué d'un résidu aza est du même type (CLAUDE.md : « l'azote
    substitué est pyramidal, donc formellement stéréogène »). Sans les centres à
    trois voisins, un tel fragment était illisible : la lecture refusait un centre
    perçu que la déclaration ne pouvait pas porter.
    """
    declaration = FragmentDeclaration(
        code="MSOT",
        label="éthyl méthyl sulfoxyde (fragment d'essai)",
        atom_names=("CE", "SD", "OD", "CG", "CB"),
        anchors=(
            TemplateAnchor(AnchorSite.N, "CB", ()),
            TemplateAnchor(AnchorSite.C, "CE", ()),
        ),
        net_charge=0,
        hydrogens=HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        aromaticity=AromaticityDeclaration.NONE_EXPECTED,
        added_hydrogen_names={
            "CE": ("HE1", "HE2", "HE3"),
            "CG": ("HG1", "HG2"),
            "CB": ("HB1", "HB2", "HB3"),
        },
        stereo_centers=(StereoCenter("SD", ("CE", "OD", "CG"), StereoTag.COUNTERCLOCKWISE),),
    )
    reading = read_fragment("C[S@](=O)CC", declaration, FragmentFormat.SMILES)
    assert reading.template.stereo_centers[0].neighbors == ("CE", "OD", "CG")
    assert reading.stereo_source is StereoSource.SMILES_TAGS


def test_a_pyramidal_nitrogen_cannot_be_declared_at_reading_time() -> None:
    """Limitation de 11A, à dire à Firas : RDKit ne perçoit pas la configuration d'un azote.

    L'azote substitué d'un résidu aza est pyramidal, donc formellement stéréogène,
    mais la bibliothèque n'en perçoit pas la configuration (inversion de l'amine) —
    mesuré sur `CC[N@](C)N`, dont aucun centre n'est perçu. Déclarer ce centre est
    donc refusé, et le message renvoie à la mesure de 11D.
    """
    declaration = _aza_declaration(
        stereo_centers=(StereoCenter("NX", ("N", "CB", "CA"), StereoTag.CLOCKWISE),)
    )
    with pytest.raises(FragmentChemistryError, match="azote pyramidal"):
        read_fragment(AZA_ALANINE, declaration, FragmentFormat.SMILES)


def test_a_declaration_without_a_hydrogen_policy_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="politique d'hydrogènes"):
        _aza_declaration(hydrogens="implicite")


def test_a_declaration_without_an_aromaticity_policy_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="politique d'aromaticité"):
        _aza_declaration(aromaticity="aucune")


def test_hydrogen_names_declared_against_the_wrong_policy_are_refused() -> None:
    with pytest.raises(ConfigurationError, match="tous les hydrogènes sont dans l'entrée"):
        _aza_declaration(hydrogens=HydrogenDeclaration.EXPLICIT_IN_INPUT)


def test_an_unknown_format_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="format"):
        read_fragment(AZA_ALANINE, _aza_declaration(), "smiles")  # type: ignore[arg-type]


def test_an_unknown_extension_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "fragment.txt"
    path.write_text(AZA_ALANINE, encoding="utf-8")
    with pytest.raises(FragmentFormatError, match=r"extension \.txt non reconnue"):
        read_fragment_file(path, _aza_declaration())


def test_a_multi_record_sdf_is_refused_instead_of_keeping_the_first(tmp_path: Path) -> None:
    path = tmp_path / "deux.sdf"
    block = ALANINE_2D.read_text(encoding="utf-8")
    path.write_text(f"{block}$$$$\n{block}$$$$\n", encoding="utf-8")
    with pytest.raises(FragmentFormatError, match="2 enregistrements"):
        read_fragment_file(path, _alanine_declaration())


def test_a_missing_file_is_a_named_error_not_a_python_trace(tmp_path: Path) -> None:
    """Règle 5 : aucune trace Python ne remonte à l'interface (section 21)."""
    with pytest.raises(FragmentFormatError, match="fichier introuvable"):
        read_fragment_file(tmp_path / "absent.mol", _alanine_declaration())


def test_a_directory_given_as_a_fragment_is_a_named_error(tmp_path: Path) -> None:
    directory = tmp_path / "fragment.mol"
    directory.mkdir()
    with pytest.raises(FragmentFormatError, match="est un répertoire"):
        read_fragment_file(directory, _alanine_declaration())


def test_bytes_that_are_not_utf8_are_a_named_error(tmp_path: Path) -> None:
    """Un MOL enregistré dans un autre encodage : le motif est nommé, pas décodé de force."""
    path = tmp_path / "latin1.mol"
    path.write_bytes(ALANINE_2D.read_text(encoding="utf-8").encode("utf-8") + b"\xff\xfe")
    with pytest.raises(FragmentFormatError, match="UTF-8"):
        read_fragment_file(path, _alanine_declaration())


def test_the_rdkit_version_is_read_at_runtime_and_names_its_source() -> None:
    """La version relevée vient des métadonnées du paquet, jamais d'une constante."""
    version = library_version()
    assert version.startswith(f"{RDKIT_DISTRIBUTION} ")
    assert version.split()[1][0].isdigit()
    assert "métadonnées du paquet absentes" not in version
