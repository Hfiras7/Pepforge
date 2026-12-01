"""Étape B2 : application du bloc `structure_selection` (révision, empreinte, modèle, altlocs).

Attentes tirées de la table B0 acceptée par Firas le 1er décembre 2026 (12 h 05 UTC). Les cas
marqués « règle » dans B0 sont obtenus ici réellement ; leur comparaison complète à la table
relève de B3 (`validation/etape_b_selection.py`). Fichiers versionnés uniquement, sans réseau.
"""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
from typing import Any

import pytest

from contracts import assert_stage_contract
from pepforge.cli.main import main
from pepforge.config import REVISION_UNDECLARED as CONFIG_UNDECLARED
from pepforge.config import PrepConfig, StructureSelection
from pepforge.core.structure import REVISION_UNDECLARED, STRUCTURE_REVISION, Structure
from pepforge.exceptions import (
    ConfigurationError,
    ExtractionRefusedError,
    SelectionRefusedError,
    StructureFormatError,
)
from pepforge.io import ExtractionReport, extract_peptides, read_structure
from pepforge.io.altloc_selection import AltlocSelection, select_altlocs
from pepforge.io.junction_geometry import JunctionGeometryStatus as S
from pepforge.io.retrieval import load_local_file
from pepforge.io.structure import declared_revision
from pepforge.pipeline import StageContext, StructureInput, StructureInputStage
from pepforge.report.journal import Journal

DATA = Path(__file__).parent / "data" / "structures"
REFERENCE = DATA / "reference"
KV0_CIF = REFERENCE / "1KV0.cif.gz"
KV0_PDB = REFERENCE / "1KV0.pdb.gz"
G1Z = REFERENCE / "1G1Z.cif.gz"
WQA = REFERENCE / "6WQA.cif.gz"
DDO = REFERENCE / "7DDO.pdb.gz"
CAPPED_CIF = DATA / "capped_peptide.cif"
CAPPED_PDB = DATA / "capped_peptide.pdb"
MIX = "B:PRO9–B:HIS10"


def _sha(path: Path) -> str:
    """Empreinte du contenu décompressé : celle que le bloc contrôle (Firas, 1er décembre 2026)."""
    content = path.read_bytes()
    return hashlib.sha256(gzip.decompress(content) if path.suffix == ".gz" else content).hexdigest()


def _read(path: Path, model: int | None = None) -> Structure:
    return read_structure(path, journal=Journal(), model=model)


def _select(
    path: Path, chains: tuple[str, ...], altlocs: dict[str, str], mixed: tuple[str, ...] = ()
) -> AltlocSelection:
    return select_altlocs(_read(path), chains, altlocs, mixed, journal=Journal())


def _config(path: Path, revision: str, chains: tuple[str, ...], **kwargs: Any) -> PrepConfig:
    values: dict[str, Any] = {"sha256": _sha(path), "revision": revision, "model": 1}
    values.update(kwargs)
    return PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(chains=chains, **values),
    )


def _run(config: PrepConfig, tmp_path: Path, journal: Journal | None = None) -> StructureInput:
    context = StageContext(config=config, workdir=tmp_path, journal=journal or Journal())
    return StructureInputStage().run(None, context)


def _junction_status(report: ExtractionReport, label: str) -> S | None:
    (junction,) = [j for j in report.junctions if j.label() == label]
    return junction.geometry_status


# --- Révision déclarée -----------------------------------------------------------------------


@pytest.mark.parametrize(
    ("path", "revision"),
    [
        (KV0_CIF, "5 (1.4, 2024-10-30)"),
        (KV0_PDB, "5 (30-OCT-24)"),
        (G1Z, "4 (1.3, 2022-02-23)"),
        (DDO, "2 (16-FEB-22)"),
        (WQA, REVISION_UNDECLARED),
        (CAPPED_CIF, REVISION_UNDECLARED),
        (CAPPED_PDB, REVISION_UNDECLARED),
    ],
)
def test_the_latest_declared_revision_is_read_and_journaled(path: Path, revision: str) -> None:
    journal = Journal()
    structure = read_structure(path, journal=journal, model=1)
    assert structure.metadata[STRUCTURE_REVISION] == revision
    assert journal.entries[0].parameters["revision"] == revision
    assert declared_revision(load_local_file(path)) == revision


def test_core_and_config_write_an_undeclared_revision_the_same_way() -> None:
    assert REVISION_UNDECLARED == CONFIG_UNDECLARED == "undeclared"


def test_the_highest_revdat_wins_whatever_the_order(tmp_path: Path) -> None:
    """Le PDB écrit d'abord la plus récente ; l'ordre inverse ne change pas la révision."""
    revdat = (
        "REVDAT   1   27-NOV-26 XTST    0\n"
        "REVDAT   3   01-DEC-26 XTST    1       REMARK\n"
        "REVDAT   2   28-NOV-26 XTST    1       REMARK\n"
    )
    path = tmp_path / "revdat.pdb"
    path.write_text(CAPPED_PDB.read_text().replace("CRYST1", revdat + "CRYST1", 1))
    assert _read(path).metadata[STRUCTURE_REVISION] == "3 (01-DEC-26)"


def test_an_unreadable_revision_is_refused(tmp_path: Path) -> None:
    text = CAPPED_PDB.read_text().replace("CRYST1", "REVDAT   1   XX-NOV-26 XTST    0\nCRYST1", 1)
    path = tmp_path / "bad.pdb"
    path.write_text(text)
    with pytest.raises(StructureFormatError, match="date de révision"):
        _read(path)


# --- Choix des conformations alternatives (io/altloc_selection.py) ---------------------------


def test_1kv0_b_with_conformation_b_is_normal_and_keeps_its_provenance() -> None:
    """Cas B-2 : 33 atomes retenus, étiquette effacée, occupation 0,5 gardée."""
    chosen = _select(KV0_CIF, ("B",), {"B": "B"})
    assert len(chosen.retained) == 33
    assert {r.alt_loc for r in chosen.retained} == {"B"}
    assert {r.occupancy for r in chosen.retained} == {0.5}
    assert not any(a.alt_loc for a in chosen.structure.atoms if a.chain_id == "B")
    assert chosen.choices == {f"B:{r}": "B" for r in ("LEU8", "PRO9", "HIS10", "ASN11")}
    result = extract_peptides(chosen.structure, "B", journal=Journal())
    assert _junction_status(result.report, MIX) is S.NORMAL


@pytest.mark.parametrize("path", [KV0_CIF, KV0_PDB])
def test_1kv0_b_with_conformation_a_blocks_as_cis_non_imide(path: Path) -> None:
    """Cas B-3 et B-9b : `atypical`, bloquante ; B-9a : PDB identique au mmCIF."""
    chosen = _select(path, ("B",), {"B": "A"})
    with pytest.raises(ExtractionRefusedError) as refused:
        extract_peptides(chosen.structure, "B", journal=Journal())
    report = refused.value.report
    assert isinstance(report, ExtractionReport)
    assert _junction_status(report, MIX) is S.ATYPICAL
    other = _select(path, ("B",), {"B": "B"})
    assert (
        _junction_status(extract_peptides(other.structure, "B", journal=Journal()).report, MIX)
        is S.NORMAL
    )


def test_an_open_altloc_is_refused_with_every_residue_named() -> None:
    """Cas B-1 et B-7 : aucun défaut, ni par l'occupation ni par l'étiquette A."""
    with pytest.raises(SelectionRefusedError, match="non résolues") as refused:
        _select(KV0_CIF, ("B",), {})
    assert "B:LEU8, B:PRO9, B:HIS10, B:ASN11" in refused.value.reasons[0]
    with pytest.raises(SelectionRefusedError, match="B:LEU8, B:ASN11"):
        _select(KV0_CIF, ("B",), {"B:PRO9": "A", "B:HIS10": "A"})


def test_a_mixture_is_refused_unless_declared_then_reported() -> None:
    """Cas B-4, B-5, B-6 (précision 1 de Firas)."""
    mixed = {"B:LEU8": "A", "B:PRO9": "A", "B:HIS10": "B", "B:ASN11": "B"}
    with pytest.raises(SelectionRefusedError, match="mélange de conformations non déclaré"):
        _select(KV0_CIF, ("B",), mixed)
    declared = _select(KV0_CIF, ("B",), mixed, (MIX,))
    assert declared.mixed_conformations == (MIX,)
    with pytest.raises(ExtractionRefusedError) as refused:
        extract_peptides(declared.structure, "B", journal=Journal())
    report = refused.value.report
    assert isinstance(report, ExtractionReport)
    (junction,) = [j for j in report.junctions if j.label() == MIX]
    assert junction.geometry_status is S.BEYOND_BOND_WINDOW
    assert junction.distance is not None and round(junction.distance, 3) == 2.436
    inverse = {"B:LEU8": "B", "B:PRO9": "B", "B:HIS10": "A", "B:ASN11": "A"}
    other = _select(KV0_CIF, ("B",), inverse, (MIX,))
    with pytest.raises(ExtractionRefusedError) as refused:
        extract_peptides(other.structure, "B", journal=Journal())
    report = refused.value.report
    assert isinstance(report, ExtractionReport)
    (junction,) = [j for j in report.junctions if j.label() == MIX]
    assert junction.geometry_status is S.AMBIGUOUS_DISTANCE
    assert junction.distance is not None and round(junction.distance, 3) == 1.843


def test_a_label_absent_everywhere_is_refused_without_fallback() -> None:
    """Cas B-8 : forme par chaîne, étiquette C absente des quatre résidus."""
    with pytest.raises(SelectionRefusedError, match="aucun repli") as refused:
        _select(KV0_CIF, ("B",), {"B": "C"})
    assert len(refused.value.reasons) == 4


def test_a_single_residue_without_the_requested_label_is_refused(tmp_path: Path) -> None:
    """Précision 2 de Firas et précision 5 de B0 (cas obligatoire, fichier synthétique) :
    ALA1 a A et B, CYS2 n'a que A ; la forme par chaîne `{A: B}` est refusée en nommant
    CYS2 seul, sans repli sur A."""
    text = CAPPED_PDB.read_text().replace(
        "ATOM     14  CB  CYS A   2", "ATOM     14  CB ACYS A   2", 1
    )
    path = tmp_path / "one_residue_without_b.pdb"
    path.write_text(text)
    with pytest.raises(SelectionRefusedError) as refused:
        _select(path, ("A",), {"A": "B"})
    (reason,) = refused.value.reasons
    assert reason.startswith("conformation B absente de A:CYS2 (choix par chaîne (A))")
    assert "aucun repli" in reason
    chosen = _select(path, ("A",), {"A": "A"})
    assert chosen.choices == {"A:ALA1": "A", "A:CYS2": "A"}


def test_altlocs_of_unselected_chains_are_neither_filtered_nor_refused() -> None:
    """Cas B-10 et règle de la section 2 bis de B0."""
    structure = _read(KV0_CIF)
    chosen = select_altlocs(structure, ("A",), {}, (), journal=Journal())
    assert chosen.structure.atoms == structure.atoms
    assert chosen.choices == {} and chosen.available == {} and chosen.retained == ()


def test_decisions_without_object_are_refused() -> None:
    for altlocs, mixed in (
        ({"B": "B", "B:GLY7": "A"}, ()),
        ({"A": "A"}, ()),
        ({"B": "B"}, (MIX,)),
    ):
        chains = ("A",) if "A" in altlocs else ("B",)
        with pytest.raises(SelectionRefusedError, match="décision sans objet"):
            _select(KV0_CIF, chains, altlocs, mixed)


def test_microheterogeneity_stays_refused_even_with_a_choice(tmp_path: Path) -> None:
    text = CAPPED_PDB.read_text().replace(
        "ATOM      9  CB BALA A   1", "ATOM      9  CB BSER A   1", 1
    )
    path = tmp_path / "micro.pdb"
    path.write_text(text)
    with pytest.raises(SelectionRefusedError, match="microhétérogénéité"):
        _select(path, ("A",), {"A": "A"})


def test_a_refused_selection_filters_nothing_and_is_journaled() -> None:
    journal = Journal()
    with pytest.raises(SelectionRefusedError):
        select_altlocs(_read(KV0_CIF), ("B",), {}, (), journal=journal)
    (entry,) = journal.entries
    assert entry.action == "select_altlocs_refused"
    assert entry.parameters["available"]["B:PRO9"] == ["A", "B"]


# --- Étape StructureInputStage ---------------------------------------------------------------


def test_the_stage_honours_the_stage_contract(tmp_path: Path) -> None:
    config = _config(CAPPED_CIF, REVISION_UNDECLARED, ("A",), altlocs={"A": "A"})
    assert_stage_contract(StructureInputStage(), None, tmp_path, config)  # type: ignore[arg-type]


def test_1kv0_b_runs_from_the_configuration_alone_and_reports_the_status_before(
    tmp_path: Path,
) -> None:
    """Cas B-2 et H-1 ; critère du cadrage : le statut d'avant la sélection reste lisible."""
    config = _config(KV0_CIF, "5 (1.4, 2024-10-30)", ("B",), altlocs={"B": "B"})
    journal = Journal()
    result = _run(config, tmp_path, journal)
    assert result.before_selection == {"B": {MIX: "ambiguous_conformations"}}
    assert _junction_status(result.results["B"].report, MIX) is S.NORMAL
    actions = [e.action for e in journal.entries]
    assert actions[0] == "read_structure"
    assert "structure_selection_before" in actions and "select_altlocs" in actions
    assert actions[-1] == "structure_input"


def test_without_a_choice_the_refusal_still_shows_the_status_before(tmp_path: Path) -> None:
    """Cas B-1 par l'étape : refus « non résolu », statut d'origine au journal."""
    journal = Journal()
    config = _config(KV0_CIF, "5 (1.4, 2024-10-30)", ("B",))
    with pytest.raises(SelectionRefusedError, match="non résolues"):
        _run(config, tmp_path, journal)
    before = [e for e in journal.entries if e.action == "structure_selection_before"]
    assert before[0].parameters["junctions"] == {"B": {MIX: "ambiguous_conformations"}}


def test_capped_peptide_is_accepted_with_a_choice_and_refused_without(tmp_path: Path) -> None:
    """Cas P-1a à P-1d, et P-2 : changement de comportement assumé (Q-B7)."""
    for path in (CAPPED_CIF, CAPPED_PDB):
        for label, occupancy in (("A", 0.6), ("B", 0.4)):
            config = _config(path, REVISION_UNDECLARED, ("A",), altlocs={"A": label})
            result = _run(config, tmp_path)
            ((retained),) = result.selection.retained
            assert (retained.atom, retained.alt_loc, retained.occupancy) == (
                "A:ALA1:CB",
                label,
                occupancy,
            )
            (peptide,) = result.peptides
            assert len(peptide) == 5
        with pytest.raises(SelectionRefusedError, match="A:ALA1"):
            _run(_config(path, REVISION_UNDECLARED, ("A",)), tmp_path)
        # L'extraction directe, elle, n'est pas modifiée : elle accepte toujours la chaîne.
        assert extract_peptides(_read(path), "A", journal=Journal()).report.accepted


def test_models_are_checked_against_the_file(tmp_path: Path) -> None:
    """Cas M-2, M-3, M-6, M-7, M-8."""
    g1z = "4 (1.3, 2022-02-23)"
    for model, blocking in ((1, False), (15, True)):
        with pytest.raises(ExtractionRefusedError) as refused:
            _run(_config(G1Z, g1z, ("A",), model=model), tmp_path)
        report = refused.value.report
        assert isinstance(report, ExtractionReport)
        (junction,) = [j for j in report.junctions if j.label() == "A:ASP1–A:ASP2"]
        assert junction.geometry_blocking is blocking
        assert _junction_status(report, "A:LEU12–A:PRO13") is S.CIS_IMIDE
    with pytest.raises(StructureFormatError, match="modèle 19 absent"):
        _run(_config(G1Z, g1z, ("A",), model=19), tmp_path)
    kv0 = "5 (1.4, 2024-10-30)"
    assert _run(_config(KV0_CIF, kv0, ("B",), altlocs={"B": "B"}), tmp_path).structure.model == 1
    with pytest.raises(StructureFormatError, match="modèle 2 absent"):
        _run(_config(KV0_CIF, kv0, ("B",), model=2, altlocs={"B": "B"}), tmp_path)


def test_an_incomplete_block_is_refused_before_reading(tmp_path: Path) -> None:
    """Cas M-1 : aucun modèle par défaut."""
    config = _config(G1Z, "4 (1.3, 2022-02-23)", ("A",), model=None)
    with pytest.raises(ConfigurationError, match="modèle de la structure"):
        _run(config, tmp_path)


def _modified_copy(source: Path, tmp_path: Path, insert: tuple[str, str] | None) -> Path:
    """Copie décompressée : une ligne de révision insérée avant `insert[0]`, ou, sans
    insertion, une coordonnée changée de 0,001 Å (dernier chiffre du premier `x`)."""
    content = source.read_bytes()
    text = (gzip.decompress(content) if source.suffix == ".gz" else content).decode()
    if insert is not None:
        anchor, line = insert
        assert anchor in text
        text = text.replace(anchor, line + anchor, 1)
    else:
        text = _shift_first_coordinate(text)
    target = tmp_path / source.name.removesuffix(".gz")
    target.write_text(text)
    return target


def _shift_first_coordinate(text: str) -> str:
    lines = text.splitlines(keepends=True)
    for index, line in enumerate(lines):
        mmcif = "_atom_site." in text
        if not mmcif and line.startswith(("ATOM  ", "HETATM")):
            # PDB : colonnes 31-38 ; on change le dernier chiffre de x.
            x = line[30:38]
            lines[index] = line[:37] + ("1" if x[-1] != "1" else "2") + line[38:]
            return "".join(lines)
        if mmcif and line.startswith(("ATOM ", "HETATM ")):
            # mmCIF : position de `Cartn_x` lue dans l'en-tête de la boucle `_atom_site`.
            tags = [t.strip() for t in lines[:index] if t.startswith("_atom_site.")]
            column = tags.index("_atom_site.Cartn_x")
            fields = line.split()
            x = fields[column]
            fields[column] = x[:-1] + ("1" if x[-1] != "1" else "2")
            lines[index] = " ".join(fields) + "\n"
            return "".join(lines)
    raise AssertionError("aucune ligne d'atome")


CIF_ROW = "6 'Structure model' 1 5 2026-12-01 \n"
PDB_ROW = "REVDAT   6   01-DEC-26 1KV0    1       REMARK                                   \n"


@pytest.mark.parametrize(
    ("source", "revision", "insert", "message"),
    [
        (KV0_CIF, "5 (1.4, 2024-10-30)", None, "révision inchangée (5 (1.4, 2024-10-30))"),
        (
            KV0_CIF,
            "5 (1.4, 2024-10-30)",
            ("# \n_pdbx_audit_revision_details", CIF_ROW),
            "révision changée (configuration : 5 (1.4, 2024-10-30) ; fichier : "
            "6 (1.5, 2026-12-01))",
        ),
        (KV0_PDB, "5 (30-OCT-24)", None, "révision inchangée (5 (30-OCT-24))"),
        (
            KV0_PDB,
            "5 (30-OCT-24)",
            ("REVDAT   5", PDB_ROW),
            "révision changée (configuration : 5 (30-OCT-24) ; fichier : 6 (01-DEC-26))",
        ),
        (WQA, REVISION_UNDECLARED, None, "révision non déclarée"),
        (CAPPED_CIF, REVISION_UNDECLARED, None, "révision non déclarée"),
    ],
    ids=["H-2", "H-3", "H-4a", "H-4b", "H-5a", "H-5b"],
)
def test_a_different_file_is_refused_and_says_whether_the_revision_changed(
    tmp_path: Path,
    source: Path,
    revision: str,
    insert: tuple[str, str] | None,
    message: str,
) -> None:
    """Cas H-2 à H-5 : copies modifiées dans un répertoire temporaire, jamais versionnées."""
    original = _config(source, revision, ("A",))
    copy = _modified_copy(source, tmp_path, insert)
    config = PrepConfig(input_structure=str(copy), structure_selection=original.structure_selection)
    with pytest.raises(SelectionRefusedError, match="SHA-256 du contenu différent") as refused:
        _run(config, tmp_path)
    assert message in str(refused.value)


def test_the_block_pins_the_decompressed_content_as_in_the_readme_and_b0() -> None:
    """L'empreinte du bloc est celle du README de `reference/` et de la table B0."""
    assert _sha(KV0_CIF) == "207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd"
    retrieved = load_local_file(KV0_CIF)
    assert retrieved.content_sha256 == _sha(KV0_CIF)
    assert retrieved.sha256 == hashlib.sha256(KV0_CIF.read_bytes()).hexdigest() != _sha(KV0_CIF)


def test_recompressed_content_is_accepted_and_modified_content_refused(tmp_path: Path) -> None:
    """Demande de Firas : le même contenu, recompressé avec un autre niveau, est accepté ;
    l'empreinte du `.gz` n'est journalisée qu'à titre d'information. Un contenu modifié
    est refusé."""
    config = _config(KV0_CIF, "5 (1.4, 2024-10-30)", ("B",), altlocs={"B": "B"})
    content = gzip.decompress(KV0_CIF.read_bytes())
    recompressed = tmp_path / "1KV0.cif.gz"
    recompressed.write_bytes(gzip.compress(content, compresslevel=1, mtime=0))
    assert recompressed.read_bytes() != KV0_CIF.read_bytes()
    assert config.structure_selection is not None
    same = PrepConfig(
        input_structure=str(recompressed), structure_selection=config.structure_selection
    )
    journal = Journal()
    result = _run(same, tmp_path, journal)
    assert _junction_status(result.results["B"].report, MIX) is S.NORMAL
    provenance = journal.entries[0].parameters
    assert provenance["content_sha256"] == _sha(KV0_CIF)
    assert provenance["sha256"] == hashlib.sha256(recompressed.read_bytes()).hexdigest()
    (summary,) = [e for e in journal.entries if e.action == "structure_input"]
    assert summary.parameters["sha256"] == _sha(KV0_CIF)
    assert summary.parameters["received_sha256"] == provenance["sha256"]
    modified = tmp_path / "modified" / "1KV0.cif.gz"
    modified.parent.mkdir()
    text = content.decode()
    modified.write_bytes(gzip.compress(_shift_first_coordinate(text).encode(), compresslevel=9))
    other = PrepConfig(
        input_structure=str(modified), structure_selection=config.structure_selection
    )
    with pytest.raises(SelectionRefusedError, match="SHA-256 du contenu différent"):
        _run(other, tmp_path)


def test_a_wrong_declared_revision_with_the_same_file_is_refused(tmp_path: Path) -> None:
    config = _config(KV0_CIF, "4 (1.3, 2023-10-25)", ("B",), altlocs={"B": "B"})
    with pytest.raises(SelectionRefusedError, match="même SHA-256, mais révision déclarée"):
        _run(config, tmp_path)


def test_6wqa_and_7ddo_keep_their_module_3_refusals_after_the_choice(tmp_path: Path) -> None:
    """Cas W-1, W-2, W-3, D-1."""
    for label in ("A", "B"):
        chosen = _select(WQA, ("A",), {"A": label})
        assert len(chosen.retained) == 49
        with pytest.raises(ExtractionRefusedError) as refused:
            extract_peptides(chosen.structure, "A", journal=Journal())
        report = refused.value.report
        assert isinstance(report, ExtractionReport)
        assert _junction_status(report, "A:ALA1043–A:ASP1060") is S.BEYOND_BOND_WINDOW
    with pytest.raises(SelectionRefusedError, match=r"\(6 résidu\(s\)\)"):
        _select(WQA, ("A",), {})
    assert len(_select(DDO, ("A",), {"A": "A"}).retained) == 7


def test_the_selection_round_trips_through_yaml_to_the_same_peptide(tmp_path: Path) -> None:
    """Cas C-4 : bloc écrit puis relu, même configuration et même `Peptide`."""
    config = _config(CAPPED_CIF, REVISION_UNDECLARED, ("A",), altlocs={"A": "B"})
    path = tmp_path / "prep.yaml"
    config.to_yaml(path)
    again = PrepConfig.from_yaml(path)
    assert again == config
    assert _run(again, tmp_path).peptides == _run(config, tmp_path).peptides


# --- Ligne de commande (Q-B9) ----------------------------------------------------------------


def test_cli_write_selection_and_selection_give_the_same_report(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    block = tmp_path / "selection.yaml"
    args = [str(CAPPED_CIF), "--chain", "A", "--model", "1", "--altloc", "A=B"]
    assert main(["inspect", *args, "--write-selection", str(block)]) == 0
    first = capsys.readouterr().out
    written = PrepConfig.from_yaml(block)
    assert written.structure_selection == StructureSelection(
        sha256=_sha(CAPPED_CIF),
        revision=REVISION_UNDECLARED,
        model=1,
        chains=("A",),
        altlocs={"A": "B"},
    )
    assert main(["inspect", str(CAPPED_CIF), "--selection", str(block)]) == 0
    second = capsys.readouterr().out

    def stable(text: str) -> list[str]:
        return [line for line in text.splitlines() if "retrieved_at" not in line]

    assert stable(first) == stable(second)


def test_cli_writes_the_decompressed_fingerprint_of_a_gz(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    block = tmp_path / "selection.yaml"
    args = ["inspect", str(KV0_CIF), "--chain", "B", "--model", "1", "--altloc", "B=B"]
    assert main([*args, "--write-selection", str(block)]) == 0
    capsys.readouterr()
    written = PrepConfig.from_yaml(block).structure_selection
    assert written is not None
    assert written.sha256 == "207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd"
    assert written.revision == "5 (1.4, 2024-10-30)"


def test_cli_refuses_implicit_choices_and_mixed_sources(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert main(["inspect", str(CAPPED_CIF), "--chain", "A", "--altloc", "A=A"]) == 1
    assert "aucune chaîne ni aucun modèle" in capsys.readouterr().err
    block = tmp_path / "selection.yaml"
    _config(CAPPED_CIF, REVISION_UNDECLARED, ("A",), altlocs={"A": "A"}).to_yaml(block)
    assert main(["inspect", str(CAPPED_CIF), "--selection", str(block), "--model", "1"]) == 1
    assert "--model en plus est refusé" in capsys.readouterr().err
    args = [
        "inspect",
        str(CAPPED_CIF),
        "--selection",
        str(block),
        "--junction",
        "A:X1–A:Y2=accept_geometry",
    ]
    assert main(args) == 1
    assert "décisions d'extraction en plus est refusé" in capsys.readouterr().err
    # Sans aucune option de sélection, `inspect` garde son comportement du module 3.
    assert main(["inspect", str(CAPPED_CIF), "--chain", "A"]) == 0
