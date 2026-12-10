"""Étape 7, M7.2b : douze contrôles `inventory.*` et `script.*` jugés sur le `.psf` relu.

Arbitrage de Firas du 10 décembre 2026 (M7.2b.0, Q-M7.2b.0-1 à 9, et carte Q3 : position
d'une extrémité lue sur la ligne `REMARKS patch`). Construits sur les `.psf` **réels** de M7.0
(`tests/data/engines/m7_0/peptides/`, 12 cas, copies octet pour octet) : sans outil externe.
"""

from __future__ import annotations

import dataclasses
import re
import sys
from decimal import Decimal
from functools import cache
from pathlib import Path

import pytest

from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import CONTROLS, level_verdict
from pepforge.config import InputRoute, PrepConfig, SimulationGoal, ValidationLevel
from pepforge.core.protonation import ProtonationResult
from pepforge.core.structure import Structure
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.engines.psf import read_psf
from pepforge.engines.psf_inventory import SINGLE_SEGMENT, readback, terminal_group
from pepforge.exceptions import (
    ConfigurationError,
    ExternalRunFailedError,
    QualityCheckError,
    ReferenceDataError,
    StructureFormatError,
    TerminusPositionError,
    UnsupportedFeatureError,
)
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.base import ParameterSet
from pepforge.forcefields.charmm36m import (
    element_from_mass,
    load_charmm36m,
    residue_codes,
    terminus_patches,
)
from pepforge.forcefields.charmm_prm import WILDCARD_SOURCE, Match, PrmEntries, read_prm
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.io import parse_sequence
from pepforge.pipeline.script_expectations import NOT_EXECUTED_OPTION_DISABLED
from pepforge.pipeline.stage import StageContext, run_stage
from pepforge.pipeline.stages import ProtonationStage
from pepforge.pipeline.topology_checks import (
    CT2_NO_CMAP_NOTE,
    ERROR_DETAIL,
    SAME_DEFECT_NOTE,
    TOPOLOGY_CHECKS,
    TOPOLOGY_CONTROLS,
    DeclaredFiles,
    TopologyInput,
    TopologyStage,
    judge_topology,
    not_executed,
    terminus_positions,
)
from pepforge.report.journal import Journal

sys.path.insert(0, str(Path(__file__).parent))

PEPTIDES = Path(__file__).parent / "data" / "engines" / "m7_0" / "peptides"
DATA = Path(__file__).parents[1] / "src" / "pepforge" / "forcefields" / "data" / "charmm36m"
RTF = DATA / "top_all36_prot.rtf"
PRM = DATA / "par_all36m_prot.prm"
FREE = SimulationGoal.FREE_PEPTIDE

CASES: dict[int, tuple[str, float, dict[str, str]]] = {
    1: ("H-GGG-OH", 7.4, {}),
    2: ("Ac-GGG-NH2", 7.4, {}),
    3: ("Ac-GPG-NH2", 7.4, {}),
    4: ("Ac-KDEY-NH2", 7.4, {}),
    5: ("Ac-EEEE-NH2", 7.4, {}),
    6: ("H-GDG-OH", 2.0, {}),
    7: ("Ac-GHG-NH2", 5.0, {}),
    8: ("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}),
    9: ("H-CG-OH", 7.4, {}),
    10: ("Ac-RGDS-NH2", 7.4, {}),
    11: ("H-RGDS-OH", 7.4, {}),
    12: ("Ac-GGG-NHMe", 7.4, {}),
}
"""Les 12 cas de M7.0 et M7.1 (`validation/data/module07_psfgen_expected.yaml`)."""


def _config(case: int) -> PrepConfig:
    _, ph, imposed = CASES[case]
    return PrepConfig(ph=ph, protonation=dict(imposed), goal=FREE)


@cache
def _protonated(case: int) -> ProtonationResult:
    peptide = parse_sequence(CASES[case][0], notation="one_letter")
    context = StageContext(config=_config(case), workdir=Path("."))
    return ProtonationStage().run(peptide, context)


@cache
def _expected(case: int) -> ExpectedTopology:
    return expected_topology(Charmm36mAdapter().parametrize(_protonated(case)), read_rtf(RTF))


@cache
def _prm() -> PrmEntries:
    return read_prm(PRM)


def _psf(case: int) -> Path:
    return PEPTIDES / f"cas{case:02d}.psf"


def _judge(
    case: int, psf: Path | None = None, against: int | None = None
) -> dict[str, CheckResult]:
    expected_case = against or case
    judgement = judge_topology(
        _protonated(expected_case),
        _expected(expected_case),
        read_psf(psf or _psf(case)),
        _config(expected_case),
        _prm(),
    )
    assert tuple(r.check_id for r in judgement.results) == TOPOLOGY_CONTROLS
    return {r.check_id: r for r in judgement.results}


def _failed(results: dict[str, CheckResult]) -> set[str]:
    return {cid for cid, r in results.items() if r.status is not Status.PASS}


def _edit(case: int, tmp_path: Path, old: str, new: str, count: int = 1) -> Path:
    text = _psf(case).read_text(encoding="ascii")
    assert text.count(old) >= count, f"motif absent : {old!r}"
    target = tmp_path / f"cas{case:02d}.psf"
    target.write_text(text.replace(old, new, count), encoding="ascii")
    return target


# ------------------------------------------------------------------ les 12 cas réels


@pytest.mark.parametrize("case", sorted(CASES))
def test_the_twelve_real_m7_0_psf_pass_the_twelve_controls(case: int) -> None:
    """Table M7.2b.0 : 12 × 12 PASS sur les `.psf` réels de M7.0 (relus, jamais recopiés)."""
    results = _judge(case)
    assert _failed(results) == set(), {c: results[c].message for c in _failed(results)}


def test_omission_ct2_instead_of_ct3_fails_the_five_expected_controls() -> None:
    """Exemple FAIL de M7.2b.0 accepté par Firas : `cas02.psf` (Ac-GGG-NH2, `CT2`) jugé
    contre l'attendu du cas 12 (Ac-GGG-NHMe, `CT3`) : cinq contrôles échouent, les sept
    autres passent ; un même défaut fait échouer plusieurs contrôles (Q-M7.2b.0-1)."""
    results = _judge(2, against=12)
    assert _failed(results) == {
        "inventory.c_terminus",
        "inventory.atom_counts",
        "inventory.cmap_terms",
        "script.atom_count",
        "script.termini",
    }
    assert "n_methylamide" in results["inventory.c_terminus"].message
    assert "30, dont 16 lourds" in results["script.atom_count"].message
    assert "33 attendus" in results["script.atom_count"].message
    assert "17 lourds" in results["script.atom_count"].message
    assert "atomes C N O" in results["script.termini"].message


def test_inventory_net_charge_is_compared_to_module_2_with_tolerance() -> None:
    result = _judge(4)["inventory.net_charge"]
    assert result.status is Status.PASS
    assert result.details["attendu"] == "-1.0"
    assert "1e-03" in result.details["note"] or "0.001" in result.details["note"]


def test_terminus_read_on_the_remarks_patch_line() -> None:
    results = _judge(10)
    assert results["inventory.n_terminus"].details["note"].startswith("patch ACE")
    assert results["inventory.c_terminus"].details["note"].startswith("patch CT2")


# ------------------------------------------------------------------ script.net_charge (Q3)


def test_net_charge_per_residue_rgds() -> None:
    """RGDS : +1, 0, −1, 0 par résidu (exemple de la présentation M7.2b.0)."""
    result = _judge(10)["script.net_charge"]
    assert result.status is Status.PASS
    assert result.details["attendu_par_résidu"] == "+0 ; par résidu +1, +0, -1, +0"
    assert "par résidu +1.00, +0.00, -1.00, +0.00" in result.details["face_produite"]


def test_free_ends_are_placed_on_the_residue_named_by_the_patch_line() -> None:
    """H-RGDS-OH : NTER +1 sur ARG1 (ARG +1), CTER −1 sur SER4 ; position lue, pas supposée."""
    result = _judge(11)["script.net_charge"]
    assert result.status is Status.PASS
    assert result.details["positions_des_extrémités"] == "N=1, C=4"
    assert result.details["attendu_par_résidu"] == "+0 ; par résidu +2, +0, -1, -1"


def test_terminus_patch_on_another_residue_is_a_named_error(tmp_path: Path) -> None:
    """Carte Q3 (option A) : position différente du premier résidu = `TerminusPositionError`
    nommée dans le `FAIL`, jamais une attribution par défaut."""
    psf = _edit(11, tmp_path, "REMARKS patch NTER P:1", "REMARKS patch NTER P:2")
    results = _judge(11, psf)
    result = results["script.net_charge"]
    assert result.status is Status.FAIL
    assert result.details[ERROR_DETAIL] == "TerminusPositionError"
    assert "attendue sur le résidu 1" in result.message
    assert results["inventory.n_terminus"].status is Status.FAIL


def test_terminus_patch_line_missing_is_a_named_error(tmp_path: Path) -> None:
    psf = _edit(11, tmp_path, " REMARKS patch CTER P:4  \n", "")
    psf.write_text(psf.read_text().replace("6 !NTITLE", "5 !NTITLE"), encoding="ascii")
    back = readback(read_psf(psf), _prm(), element_from_mass)
    with pytest.raises(TerminusPositionError, match="extrémité C"):
        terminus_positions(_protonated(11), back, terminus_patches(load_charmm36m()))


def test_nneu_instead_of_nter_is_seen_by_the_charge_only(tmp_path: Path) -> None:
    """Limitation Q-M7.2b.0-4 : les atomes lourds ne distinguent pas NTER de NNEU ;
    `script.termini` passe, la charge par résidu (patch d'un autre état) échoue."""
    psf = _edit(1, tmp_path, "REMARKS patch GLYP P:1", "REMARKS patch NGNE P:1")
    results = _judge(1, psf)
    assert results["script.termini"].status is Status.PASS
    assert "NTER et NNEU" in results["script.termini"].details["note"]
    assert results["script.net_charge"].status is Status.FAIL
    assert results["script.net_charge"].details[ERROR_DETAIL] == "TerminusPositionError"


def test_charge_moved_between_residues_fails_per_residue_only(tmp_path: Path) -> None:
    """Total inchangé (+0,10 sur ARG1, −0,10 sur GLY2) : `inventory.net_charge` passe,
    `script.net_charge` échoue sur les deux résidus."""
    text = _psf(10).read_text(encoding="ascii")
    lines = text.splitlines()
    first = next(i for i, x in enumerate(lines) if x.split()[2:5] == ["1", "ARG", "CZ"])
    second = next(i for i, x in enumerate(lines) if x.split()[2:5] == ["2", "GLY", "CA"])
    for index, delta in ((first, Decimal("0.1")), (second, Decimal("-0.1"))):
        words = lines[index].split()
        charge = Decimal(words[6])
        lines[index] = lines[index].replace(f"{charge:.6f}", f"{charge + delta:.6f}", 1)
    psf = tmp_path / "cas10.psf"
    psf.write_text("\n".join(lines) + "\n", encoding="ascii")
    results = _judge(10, psf)
    assert results["inventory.net_charge"].status is Status.PASS
    result = results["script.net_charge"]
    assert result.status is Status.FAIL
    assert "résidu 1 : +1.10 relu, +1 attendu" in result.message
    assert "résidu 2 : -0.10 relu, +0 attendu" in result.message


# ------------------------------------------------------------------ script.missing_parameters


def test_an_atom_type_absent_from_the_prm_fails_missing_parameters(tmp_path: Path) -> None:
    psf = _edit(2, tmp_path, "CAY  CT3 ", "CAY  ZZZ ")
    results = _judge(2, psf)
    result = results["script.missing_parameters"]
    assert result.status is Status.FAIL
    assert "non lié ZZZ (aucune ligne NONBONDED)" in result.message
    assert "liaisons ZZZ C" in result.message or "liaisons C ZZZ" in result.message


def test_wildcard_only_is_found_never_said_resolved() -> None:
    """Q-M7.2b.0-5 : joker seulement = « trouvé » ; le mot de la résolution n'apparaît dans
    aucun résultat ni aucune note avant M7.2a ; convention citée « source à lire »."""
    judgement = judge_topology(
        _protonated(3),
        _expected(3),
        read_psf(_psf(3)),
        _config(3),
        _prm(),
    )
    texts = [r.message for r in judgement.results] + list(judgement.notes)
    texts += [v for r in judgement.results for v in r.details.values()]
    assert not any("résolu" in t for t in texts)
    assert any(WILDCARD_SOURCE in t for t in judgement.notes)
    wanted = "40 terme(s) à joker seulement, 23 type(s) distinct(s)"
    assert any(wanted in t for t in judgement.notes)


# ------------------------------------------------------------------ relevés sans verdict (Q6)


def test_notes_name_nbfix_14_types_ct2_and_the_same_defect_rule() -> None:
    judgement = judge_topology(
        _protonated(10),
        _expected(10),
        read_psf(_psf(10)),
        _config(10),
        _prm(),
    )
    notes = judgement.notes
    assert notes.count(SAME_DEFECT_NOTE) == 1
    assert any("NBFIX applicables : NC2–OC (.prm l. 3431)" in n for n in notes)
    assert any("1-4 explicites : CT1, CT2, CT2A, CT3, NH1, O" in n for n in notes)
    assert CT2_NO_CMAP_NOTE in notes
    assert all(r.status is Status.PASS for r in judgement.results), "relevés sans verdict"


def test_free_acid_has_no_ct2_note_and_no_nbfix_without_arg() -> None:
    judgement = judge_topology(
        _protonated(1),
        _expected(1),
        read_psf(_psf(1)),
        _config(1),
        _prm(),
    )
    assert CT2_NO_CMAP_NOTE not in judgement.notes
    assert any("NBFIX applicables : aucune" in n for n in judgement.notes)


# ------------------------------------------------------------------ squelette, segments


def test_a_missing_backbone_bond_fails_backbone_bonds(tmp_path: Path) -> None:
    """Retrait d'une liaison C(1)–N(2) : `inventory.backbone_bonds` échoue (l'écart de
    termes et d'extrémités est rapporté par d'autres contrôles, sans s'arrêter au premier)."""
    from test_engines_namd import _rewrite_section

    psf = read_psf(_psf(2))
    index = {psf.key(i): i for i in range(1, len(psf.atoms) + 1)}
    target = {index[(1, "C")], index[(2, "N")]}
    edited = _rewrite_section(
        _psf(2),
        tmp_path / "cas02.psf",
        "NBOND",
        2,
        lambda terms: [t for t in terms if set(t) != target],
    )
    results = _judge(2, edited)
    assert results["inventory.backbone_bonds"].status is Status.FAIL
    assert results["inventory.backbone_bonds"].details["attendu"] == "2"
    assert results["inventory.backbone_bonds"].details["produit"] == "1"


def test_a_second_segment_is_refused(tmp_path: Path) -> None:
    """Q-M7.2b.0-7 : un `.psf` à deux segments est refusé, jamais jugé en partie."""
    text = _psf(2).read_text(encoding="ascii")
    lines = text.splitlines()
    index = next(i for i, x in enumerate(lines) if x.split()[2:5] == ["3", "GLY", "C"])
    lines[index] = lines[index].replace(" P    3 ", " Q    3 ", 1)
    psf = tmp_path / "cas02.psf"
    psf.write_text("\n".join(lines) + "\n", encoding="ascii")
    with pytest.raises(UnsupportedFeatureError, match=re.escape(SINGLE_SEGMENT)):
        _judge(2, psf)


def test_complex_goal_is_refused_by_the_stage(tmp_path: Path) -> None:
    config = PrepConfig(ph=7.4, protonation={}, goal=SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX)
    context = StageContext(config=config, workdir=tmp_path)
    data = TopologyInput(_structure(10), _protonated(10), _parameters(10))
    with pytest.raises(UnsupportedFeatureError, match=re.escape(SINGLE_SEGMENT)):
        TopologyStage(NamdWriter()).run(data, context)


def test_malformed_patch_remark_is_a_named_format_error(tmp_path: Path) -> None:
    psf = _edit(2, tmp_path, "REMARKS patch ACE P:1", "REMARKS patch ACE P1")
    with pytest.raises(StructureFormatError, match="psf_format"):
        _judge(2, psf)


def test_non_consecutive_residue_numbers_are_a_named_format_error(tmp_path: Path) -> None:
    text = _psf(2).read_text(encoding="ascii")
    lines = [
        x.replace(" P    3    GLY ", " P    4    GLY ", 1) if x.split()[2:3] == ["3"] else x
        for x in text.splitlines()
    ]
    psf = tmp_path / "cas02.psf"
    psf.write_text("\n".join(lines) + "\n", encoding="ascii")
    with pytest.raises(StructureFormatError, match="consécutifs"):
        _judge(2, psf)


# ------------------------------------------------------------------ groupes terminaux


def test_terminal_group_excludes_a_ring_through_the_anchor() -> None:
    """Pro : N lié à CA et CD, CD–CG–CB–CA ferme le cycle ; avec un acétyle sur N, le groupe
    est l'acétyle seul (C C O), jamais le cycle."""
    elements = {"N": "N", "CA": "C", "CB": "C", "CG": "C", "CD": "C", "CY": "C", "OY": "O"}
    elements["CAY"] = "C"
    bonds = {
        frozenset(p)
        for p in [
            ("N", "CA"),
            ("CA", "CB"),
            ("CB", "CG"),
            ("CG", "CD"),
            ("CD", "N"),
            ("N", "CY"),
            ("CY", "OY"),
            ("CY", "CAY"),
        ]
    }
    group = terminal_group(elements, bonds, "N", "CA")
    assert group.elements == ("C", "C", "O")
    assert group.bonds == ("C–C", "C–O")
    assert group.links == ("C–N",)


# ------------------------------------------------------------------ données CHARMM


def test_prm_reader_counts_and_lookup() -> None:
    prm = read_prm(PRM)
    counts = {s: len(e) for s, e in prm.terms.items()}
    assert counts == {"BONDS": 132, "ANGLES": 370, "DIHEDRALS": 720, "IMPROPER": 35, "CMAP": 6}
    assert prm.nbfix == ((("NC2", "OC"), 3431),)
    assert prm.nonbonded["CT2"][0] and not prm.nonbonded["HA"][0]
    assert prm.lookup("BONDS", ("C", "CT3")) is Match.EXACT
    assert prm.lookup("BONDS", ("CT3", "C")) is Match.EXACT
    assert prm.lookup("IMPROPER", ("NH1", "C", "CT2", "H")) is Match.WILDCARD_ONLY
    assert prm.lookup("BONDS", ("ZZZ", "C")) is Match.ABSENT


def test_cmap_is_looked_up_in_psf_order_only_impropers_in_both() -> None:
    """Revue M7.2b : huit types CMAP lus à rebours échangent φ et ψ, ce n'est pas le même
    terme ; les impropres restent cherchés dans les deux sens (relevé : NH2 CC CT2 O)."""
    prm = read_prm(PRM)
    (entry, _), *_ = prm.terms["CMAP"]
    assert prm.lookup("CMAP", entry) is Match.EXACT
    assert entry[::-1] != entry
    assert prm.lookup("CMAP", entry[::-1]) is Match.ABSENT
    improper = ("CC", "NH2", "CT2", "O")
    assert not any(e == improper for e, _ in prm.terms["IMPROPER"])
    assert prm.lookup("IMPROPER", improper) is Match.EXACT


def test_absent_term_atoms_follow_the_reported_type_order(tmp_path: Path) -> None:
    """Revue M7.2b : un terme retourné pour le rapport l'est avec ses atomes."""
    psf = _edit(2, tmp_path, "CAY  CT3 ", "CAY  ZZZ ")
    back = readback(read_psf(psf), _prm(), element_from_mass)
    bonds = [a for a in back.coverage.absent if a.startswith("liaisons ")]
    assert bonds
    for text in bonds:
        types, atoms = text.removeprefix("liaisons ").split(" (")
        names = [a.split(":")[1] for a in atoms.rstrip(")").split()]
        position = types.split().index("ZZZ")
        assert names[position] == "CAY", text


def test_an_empty_psf_is_a_format_error_not_a_complex(tmp_path: Path) -> None:
    empty = dataclasses.replace(read_psf(_psf(2)), atoms=())
    with pytest.raises(StructureFormatError, match="aucun atome"):
        readback(empty, _prm(), element_from_mass)


def test_prm_malformed_line_is_a_named_error(tmp_path: Path) -> None:
    text = PRM.read_text(encoding="ascii")
    bad = tmp_path / "bad.prm"
    bad.write_text(text.replace("NC2    OC       -0.154919", "NC2    OC       x", 1), "ascii")
    with pytest.raises(ReferenceDataError, match="NBFIX"):
        read_prm(bad)


def test_element_from_mass_uses_the_declared_classification() -> None:
    assert element_from_mass(Decimal("1.0080")) == "H"
    assert element_from_mass(Decimal("15.9994")) == "O"
    assert element_from_mass(Decimal("32.0600")) == "S"
    with pytest.raises(ReferenceDataError, match="element_from_mass"):
        element_from_mass(Decimal("55.845"))


def test_table_translations_are_unambiguous() -> None:
    table = load_charmm36m()
    assert residue_codes(table)["HSP"] == "HIS"
    patches = terminus_patches(table)
    assert (patches["GLYP"].side, patches["GLYP"].terminus) == ("N", "free_amine")
    assert patches["NGNE"].state == "nterm_deprotonated"
    assert (patches["CT3"].side, patches["CT3"].terminus) == ("C", "n_methylamide")


# ------------------------------------------------------------------ sans .psf (Q2) et étape


@cache
def _parameters(case: int) -> ParameterSet:
    return Charmm36mAdapter().parametrize(_protonated(case))


@cache
def _structure(case: int) -> Structure:
    return (
        PeptideBuilder(
            "alpha_helix", _protonated(case), proline_puckers=None, rotamers=RotamerPolicy.rule()
        )
        .construct(parse_sequence(CASES[case][0], notation="one_letter"), Journal())
        .structure
    )


def test_not_executed_is_fail_with_firas_text_never_not_verified() -> None:
    results = not_executed(_protonated(10), _config(10), NOT_EXECUTED_OPTION_DISABLED)
    assert tuple(r.check_id for r in results) == TOPOLOGY_CONTROLS
    for result in results:
        assert result.status is Status.FAIL
        assert result.message.endswith(
            "non exécuté : option psfgen désactivée, aucun .psf produit ni déclaré"
        )


def test_stage_without_option_fails_and_level_0_is_not_reached(tmp_path: Path) -> None:
    """Q-M7.2b.0-2 (A + C) : sans option psfgen ni fichiers déclarés, l'étape s'arrête sur
    les douze `FAIL` « non exécuté », gardés dans le contexte : le niveau 0 n'est pas atteint."""
    context = StageContext(config=_config(10), workdir=tmp_path)
    data = TopologyInput(_structure(10), _protonated(10), _parameters(10))
    with pytest.raises(QualityCheckError, match="option psfgen désactivée"):
        run_stage(TopologyStage(NamdWriter()), data, context, TOPOLOGY_CHECKS)
    produced = context.check_results[TopologyStage.name]
    assert {r.check_id for r in produced} == set(TOPOLOGY_CONTROLS)
    assert all(r.status is Status.FAIL for r in produced)
    verdict = level_verdict(ValidationLevel.FILE_CONFORMITY, produced, InputRoute.SEQUENCE, FREE)
    assert not verdict.reached
    twelve = {r.check_id: r for r in verdict.results if r.check_id in TOPOLOGY_CONTROLS}
    assert all(r.status is Status.FAIL for r in twelve.values())
    assert all("option psfgen désactivée" in r.message for r in twelve.values())


def test_stage_with_declared_files_judges_them(tmp_path: Path) -> None:
    """Q-M7.2b.0-2, option C : `.psf` et `.pdb` produits hors de PepForge, déclarés, relus par
    les contrôles de M7.1 puis jugés : les douze passent."""
    context = StageContext(config=_config(10), workdir=tmp_path)
    data = TopologyInput(_structure(10), _protonated(10), _parameters(10))
    declared = DeclaredFiles(PEPTIDES / "cas10.psf", PEPTIDES / "cas10.pdb")
    output = run_stage(TopologyStage(NamdWriter(), declared), data, context, TOPOLOGY_CHECKS)
    assert all(r.status is Status.PASS for r in output.results)
    assert output.files.files["topology"] == declared.psf
    assert output.files.net_charge == 0.0
    assert SAME_DEFECT_NOTE in output.files.notes
    assert any(n.startswith("fichiers déclarés : relecture") for n in output.files.notes)


def test_declared_files_failing_the_m7_1_reread_are_refused(tmp_path: Path) -> None:
    pdb = tmp_path / "cas10.pdb"
    text = (PEPTIDES / "cas10.pdb").read_text(encoding="ascii")
    pdb.write_text(text.replace("  1.00  0.00", " -1.00  0.00", 1), encoding="ascii")
    context = StageContext(config=_config(10), workdir=tmp_path / "w")
    data = TopologyInput(_structure(10), _protonated(10), _parameters(10))
    stage = TopologyStage(NamdWriter(), DeclaredFiles(PEPTIDES / "cas10.psf", pdb))
    with pytest.raises(ExternalRunFailedError, match=re.escape("reread.occupancy")):
        stage.run(data, context)


@pytest.mark.parametrize(
    ("psf", "category"),
    [("absent.psf", "output_missing"), ("bad.psf", "psf_format")],
)
def test_declared_files_absent_or_unreadable_are_named(
    tmp_path: Path, psf: str, category: str
) -> None:
    """Revue M7.2b : mêmes catégories que la relecture de M7.1, jamais une exception Python
    non nommée."""
    (tmp_path / "bad.psf").write_bytes(b"PSF EXT\n\xff\xfe\n")
    context = StageContext(config=_config(10), workdir=tmp_path / "w")
    data = TopologyInput(_structure(10), _protonated(10), _parameters(10))
    stage = TopologyStage(NamdWriter(), DeclaredFiles(tmp_path / psf, PEPTIDES / "cas10.pdb"))
    with pytest.raises(ExternalRunFailedError) as caught:
        stage.run(data, context)
    assert caught.value.category == category
    assert "fichiers déclarés non vérifiés" in str(caught.value)


def test_declared_files_and_option_together_are_refused(tmp_path: Path) -> None:
    toolchain = NamdToolchain(platform="Linux-x86_64-multicore", psfgen=tmp_path / "psfgen")
    declared = DeclaredFiles(PEPTIDES / "cas10.psf", PEPTIDES / "cas10.pdb")
    with pytest.raises(ConfigurationError, match=re.escape("un seul .psf")):
        TopologyStage(NamdWriter(toolchain), declared)


def test_the_twelve_controls_are_available_level_0_in_the_catalogue() -> None:
    by_id = {c.control_id: c for c in CONTROLS}
    assert len(TOPOLOGY_CONTROLS) == 12
    for control_id in TOPOLOGY_CONTROLS:
        control = by_id[control_id]
        assert control.available and control.pending_step is None
        assert control.level is ValidationLevel.FILE_CONFORMITY
