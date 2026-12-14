"""Étape 7, M7.2b : douze contrôles `inventory.*` et `script.*` jugés sur le `.psf` relu.

Arbitrage de Firas du 10 décembre 2026 (M7.2b.0, Q-M7.2b.0-1 à 9, et carte Q3 : position
d'une extrémité lue sur la ligne `REMARKS patch`). Construits sur les `.psf` **réels** de M7.0
(`tests/data/engines/m7_0/peptides/`, 12 cas, copies octet pour octet) : sans outil externe.
"""

from __future__ import annotations

import dataclasses
import re
import sys
from collections.abc import Callable
from decimal import Decimal
from functools import cache
from pathlib import Path
from typing import TypeVar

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
from pepforge.residues.ccd import load_ccd_components
from pepforge.residues.structure_components import load_structure_components

sys.path.insert(0, str(Path(__file__).parent))

T = TypeVar("T")
PEPTIDES = Path(__file__).parent / "data" / "engines" / "m7_0" / "peptides"
ERRORS = PEPTIDES.parent / "erreurs"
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


def _outcome(call: Callable[[], T]) -> tuple[T | None, BaseException | None]:
    """Valeur ou exception d'un appel : un test affirme ensuite le type **exact** et le message
    de l'erreur nommée, pour qu'une autre exception échoue sur une assertion (arbitrage de
    Firas du 11 décembre 2026, règle de B03, P01 et F01)."""
    try:
        return call(), None
    except Exception as error:  # le type est jugé par l'assertion du test
        return None, error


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
    assert "par résidu +1.0000, +0.0000, -1.0000, +0.0000" in result.details["face_produite"]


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
    results, error = _outcome(lambda: _judge(11, psf))
    assert error is None, f"exception non nommée : {type(error).__name__} {error}"
    assert results is not None
    result = results["script.net_charge"]
    assert result.status is Status.FAIL
    assert result.details.get(ERROR_DETAIL) == "TerminusPositionError"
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
    assert (
        "résidu 1 : +1.1000 relu, +1.0000 attendu, écart +0.100000, tolérance 0.001"
        in result.message
    )
    assert (
        "résidu 2 : -0.1000 relu, +0.0000 attendu, écart -0.100000, tolérance 0.001"
        in result.message
    )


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
    _, error = _outcome(lambda: TopologyStage(NamdWriter()).run(data, context))
    assert type(error) is UnsupportedFeatureError, f"{type(error).__name__} {error}"
    assert f"{SINGLE_SEGMENT} : objectif" in str(error)


def test_malformed_patch_remark_is_a_named_format_error(tmp_path: Path) -> None:
    psf = _edit(2, tmp_path, "REMARKS patch ACE P:1", "REMARKS patch ACE P1")
    _, error = _outcome(lambda: _judge(2, psf))
    assert type(error) is StructureFormatError, f"{type(error).__name__} {error}"
    assert "psf_format" in str(error) and "REMARKS patch NOM SEG:NUM" in str(error)


def test_non_consecutive_residue_numbers_are_a_named_format_error(tmp_path: Path) -> None:
    text = _psf(2).read_text(encoding="ascii")
    lines = [
        x.replace(" P    3    GLY ", " P    4    GLY ", 1) if x.split()[2:3] == ["3"] else x
        for x in text.splitlines()
    ]
    psf = tmp_path / "cas02.psf"
    psf.write_text("\n".join(lines) + "\n", encoding="ascii")
    _, error = _outcome(lambda: _judge(2, psf))
    assert type(error) is StructureFormatError, f"{type(error).__name__} {error}"
    assert "psf_format" in str(error) and "consécutifs depuis 1" in str(error)


def test_a_residue_read_under_two_names_is_a_named_format_error(tmp_path: Path) -> None:
    """Défaut I14 (arbitrage du 11 décembre 2026) : un atome du résidu 2 porte un autre nom
    de résidu."""
    psf = _edit(2, tmp_path, " P    2    GLY  HN ", " P    2    ALA  HN ")
    _, error = _outcome(lambda: _judge(2, psf))
    assert type(error) is StructureFormatError, f"{type(error).__name__} {error}"
    assert "psf_format" in str(error) and "résidu 2 relu sous deux noms" in str(error)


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
    _, error = _outcome(lambda: readback(empty, _prm(), element_from_mass))
    assert type(error) is StructureFormatError, f"{type(error).__name__} {error}"
    assert "psf_format" in str(error) and "aucun atome relu" in str(error)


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
    _, error = _outcome(lambda: stage.run(data, context))
    assert type(error) is ExternalRunFailedError, f"{type(error).__name__} {error}"
    assert error.category == category
    assert "fichiers déclarés non vérifiés" in str(error)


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


# --------------------------------------------- campagne M7.2b.1 (arbitrage du 11 décembre 2026)
# Un test par survivant accepté par Firas ; le défaut tué est nommé dans la docstring.


def _prm_variant(tmp_path: Path, old: str, new: str) -> Path:
    text = PRM.read_text(encoding="ascii")
    assert text.count(old) >= 1, f"motif absent : {old!r}"
    target = tmp_path / "variante.prm"
    target.write_text(text.replace(old, new, 1), encoding="ascii")
    return target


def test_nonbonded_header_over_three_lines_keeps_the_counts(tmp_path: Path) -> None:
    """Q06 : un en-tête `NONBONDED` sur trois lignes (deux lignes de suite) n'est pas lu comme
    une entrée."""
    variant = _prm_variant(
        tmp_path,
        "cutnb 14.0 ctofnb 12.0 ctonnb 10.0",
        "cutnb 14.0 ctofnb 12.0 -\nctonnb 10.0",
    )
    prm, error = _outcome(lambda: read_prm(variant))
    assert error is None, f"{type(error).__name__} {error}"
    assert prm is not None and len(prm.nonbonded) == len(_prm().nonbonded) == 54


@pytest.mark.parametrize(
    ("defect", "old", "new", "message"),
    [
        (
            "Q07",
            "\nBONDS\n",
            "\nBONDS\nCT1  CT2\n",
            "entrée BONDS sans 2 types suivis d'une valeur",
        ),
        (
            "Q08",
            "C    NH1  CT1  C    NH1  CT1  C    NH1   24\n",
            "C    NH1  CT1  C    NH1  CT1  C    NH1   24\n0.5 abc\n",
            "entrée CMAP sans 8 types suivis de la taille de grille",
        ),
        (
            "Q09",
            "\nCMAP\n",
            "\nCMAP\nC NH1 CT1 C NH1 CT1 C 24\n",
            "entrée CMAP sans 8 types suivis de la taille de grille",
        ),
        (
            "Q11",
            "C      0.000000  -0.110000     2.000000 ",
            "C      0.000000  -0.110000     2.000000  1.0 ",
            "ligne NONBONDED sans 3 ou 6 colonnes numériques",
        ),
        ("Q13", "\nIMPROPER\n", "\nDIHEDRALS\n", "sections vides ou absentes : IMPROPER"),
    ],
)
def test_a_malformed_prm_is_a_named_error(
    tmp_path: Path, defect: str, old: str, new: str, message: str
) -> None:
    """Q07, Q08, Q09, Q11, Q13 : chaque écart de forme du `.prm` est une erreur nommée."""
    variant = _prm_variant(tmp_path, old, new)
    _, error = _outcome(lambda: read_prm(variant))
    assert type(error) is ReferenceDataError, f"{defect} : {type(error).__name__} {error}"
    assert message in str(error), defect


def test_symmetric_terms_are_reported_in_their_smaller_type_order() -> None:
    """I07 : liaisons, angles et dièdres rapportés dans le plus petit des deux ordres de types,
    quel que soit l'ordre du `.psf`."""
    back = readback(read_psf(_psf(3)), _prm(), element_from_mass)
    symmetric = [
        w for w in back.coverage.wildcard_only if w.split()[0] in ("liaisons", "angles", "dièdres")
    ]
    assert symmetric
    for text in symmetric:
        types = text.split()[1:]
        assert types <= types[::-1], text
    raw = read_psf(_psf(3))
    reversed_wildcards = {
        f"dièdres {' '.join(types[::-1])}"
        for term in raw.terms["NPHI"]
        if (types := [raw.atoms[i - 1].atom_type for i in term])[::-1] < types
    } & set(symmetric)
    assert reversed_wildcards, "aucun dièdre à joker retourné : le test ne jugerait rien"


def test_absent_bonds_and_angles_are_reported_in_their_smaller_type_order(
    tmp_path: Path,
) -> None:
    """I07 (revue) : liaisons et angles, par les termes absents d'un type `ZZZ` (trié après tous
    les types du toppar) placé sur le premier atome du `.psf`."""
    psf = _edit(2, tmp_path, "CAY  CT3 ", "CAY  ZZZ ")
    absent = readback(read_psf(psf), _prm(), element_from_mass).coverage.absent
    for label in ("liaisons", "angles"):
        entries = [a.split(" (")[0].split()[1:] for a in absent if a.startswith(f"{label} ")]
        assert entries, label
        assert all(types <= types[::-1] for types in entries), (label, entries)
        assert any(types[-1] == "ZZZ" for types in entries), (label, entries)


def test_an_inter_residue_bond_that_is_not_c_n_is_not_a_backbone_bond(tmp_path: Path) -> None:
    """I17 : des liaisons ajoutées CA(1)–CA(3) et C(1)–N(3) (résidus non voisins) ne sont ni
    des liaisons du squelette ni des ponts S–S."""
    from test_engines_namd import _rewrite_section

    psf = read_psf(_psf(2))
    index = {psf.key(i): i for i in range(1, len(psf.atoms) + 1)}
    extra = [[index[(1, "CA")], index[(3, "CA")]], [index[(1, "C")], index[(3, "N")]]]
    edited = _rewrite_section(
        _psf(2), tmp_path / "cas02.psf", "NBOND", 2, lambda terms: [*terms, *extra]
    )
    back = readback(read_psf(edited), _prm(), element_from_mass)
    assert back.backbone_bonds == 2
    assert back.disulfides == ()


def test_a_non_heavy_anchor_fails_termini_without_exception(tmp_path: Path) -> None:
    """I21 et C13 (un test pour les deux) : masse de N du résidu 1 mise à celle d'un H ;
    l'ancre n'est plus lourde, `script.termini` échoue en le disant."""
    psf = _edit(2, tmp_path, "14.0070", " 1.0080")
    results, error = _outcome(lambda: _judge(2, psf))
    assert error is None, f"exception non nommée : {type(error).__name__} {error}"
    assert results is not None
    termini = results["script.termini"]
    assert termini.status is Status.FAIL
    assert "côté N : ancre du squelette absente du .psf" in termini.message


def test_a_patch_line_on_another_segment_is_a_named_format_error(tmp_path: Path) -> None:
    """I23 : ligne `REMARKS patch` nommant un autre segment."""
    psf = _edit(2, tmp_path, "REMARKS patch ACE P:1", "REMARKS patch ACE Q:1")
    _, error = _outcome(lambda: _judge(2, psf))
    assert type(error) is StructureFormatError, f"{type(error).__name__} {error}"
    assert "segment 'Q'" in str(error)


def test_a_c_patch_on_the_first_residue_is_not_read_as_the_n_terminus(tmp_path: Path) -> None:
    """C01 : `CTER` déplacé sur le résidu 1 ; le côté N garde `GLYP`, le côté C n'a plus de
    patch."""
    psf = _edit(1, tmp_path, "REMARKS patch CTER P:3", "REMARKS patch CTER P:1")
    psf_back = readback(read_psf(psf), _prm(), element_from_mass)
    results = judge_topology(
        _protonated(1), _expected(1), read_psf(psf), _config(1), _prm()
    ).results
    by_id = {r.check_id: r for r in results}
    assert psf_back.patches == (("GLYP", 1), ("CTER", 1))
    assert by_id["inventory.n_terminus"].status is Status.PASS
    assert by_id["inventory.c_terminus"].status is Status.FAIL
    assert "aucun patch d'extrémité C relu sur le résidu 3" in by_id["inventory.c_terminus"].message


def test_two_n_patches_on_the_first_residue_are_reported(tmp_path: Path) -> None:
    """C02 : deux patches N sur le résidu 1, jamais le premier retenu."""
    psf = _edit(
        1, tmp_path, "REMARKS 2 patches were applied to the molecule.", "REMARKS patch NTER P:1"
    )
    result = _judge(1, psf)["inventory.n_terminus"]
    assert result.status is Status.FAIL
    assert "plusieurs patches d'extrémité N relus (NTER, GLYP)" in result.message


def test_a_total_charge_drift_below_the_per_residue_tolerance_fails(tmp_path: Path) -> None:
    """C06 : +0,0009 sur un atome de chaque résidu (sous la tolérance par résidu), +0,0027 au
    total : `script.net_charge` échoue sur le total."""
    psf = _edit(2, tmp_path, "HA1  HB2    0.090000", "HA1  HB2    0.090900", count=3)
    result = _judge(2, psf)["script.net_charge"]
    assert result.status is Status.FAIL
    assert "résidu" not in result.message.split(" : ", 1)[1]
    # M7.2b.1-bis (Firas, 14 décembre 2026) : message figé pour un écart de 0,0027.
    assert result.message.endswith(
        "total : +0.0027 relu, +0.0000 attendu (module 2), écart +0.002700, tolérance 0.001"
    ), result.message


def test_a_psf_with_fewer_residues_fails_net_charge_by_its_count() -> None:
    """C08 : `.psf` de 3 résidus (Ac-GGG-NH2) jugé contre Ac-KDEY-NH2 (4 résidus)."""
    result = _judge(2, _psf(2), against=4)["script.net_charge"]
    assert result.status is Status.FAIL
    assert "3 résidus relus, 4 attendus" in result.message


def test_atom_count_judges_heavy_atoms(tmp_path: Path) -> None:
    """C09 : un H rendu lourd par sa masse ; même total, un lourd de plus."""
    psf = _edit(
        2, tmp_path, "HA1  HB2    0.090000        1.0080", "HA1  HB2    0.090000       12.0110"
    )
    result = _judge(2, psf)["script.atom_count"]
    assert result.status is Status.FAIL
    heavy = int(result.details["atomes_lourds_total"])
    total = len(read_psf(_psf(2)).atoms)
    assert result.details["face_produite"] == f"{total}, dont {heavy + 1} lourds"


def test_atom_count_judges_the_total() -> None:
    """C10 : `cas08.psf` (His neutre) jugé contre le cas 7 (His protonée, pH 5) : mêmes
    atomes lourds, un H de moins."""
    result = _judge(8, _psf(8), against=7)["script.atom_count"]
    assert result.status is Status.FAIL
    heavy = result.details["atomes_lourds_total"]
    assert f"dont {heavy} lourds relus" in result.message


def test_termini_judge_the_bonds_not_only_the_elements() -> None:
    """C11 : groupe C relu aux mêmes éléments que l'attendu, liaisons internes différentes."""
    from pepforge.pipeline import topology_checks
    from pepforge.pipeline.script_expectations import TERMINI, ScriptChain, script_expectations

    back = readback(read_psf(_psf(2)), _prm(), element_from_mass)
    assert back.c_end is not None
    changed = dataclasses.replace(back.c_end, bonds=(*back.c_end.bonds, "C–N"))
    chain = ScriptChain("peptide", _protonated(2).peptide, _protonated(2))
    original = next(r for r in script_expectations([chain], _config(2)) if r.check_id == TERMINI)
    result = topology_checks._termini(
        original,
        _protonated(2),
        dataclasses.replace(back, c_end=changed),
        load_ccd_components(),
        load_structure_components(),
    )
    assert result.status is Status.FAIL
    assert "côté C : attendu" in result.message


def test_an_inconsistent_expected_face_is_kept_and_says_the_psf_was_read() -> None:
    """C16 et V06 (un test pour les deux) : configuration à un autre pH que la protonation ;
    `script.net_charge` reste « face attendue incohérente », face produite « .psf relu »."""
    config = PrepConfig(ph=2.0, protonation={}, goal=FREE)
    results = judge_topology(_protonated(10), _expected(10), read_psf(_psf(10)), config, _prm())
    net = {r.check_id: r for r in results.results}["script.net_charge"]
    assert net.status is Status.FAIL
    assert "face attendue incohérente" in net.message
    assert net.details["face_produite"] == ".psf relu"


def test_the_stage_checks_refuse_a_duplicated_result() -> None:
    """C23 : deux résultats pour un même contrôle = `FAIL`, jamais le premier retenu."""
    from pepforge.pipeline.topology_checks import TopologyOutput

    first = _judge(10)["inventory.residue_sequence"]
    output = TopologyOutput(files=None, results=(first, first))  # type: ignore[arg-type]
    result = TOPOLOGY_CHECKS[0](output)
    assert result.check_id == "inventory.residue_sequence"
    assert result.status is Status.FAIL
    assert "2 résultats produits" in result.message


def test_inventory_net_charge_compares_to_module_2() -> None:
    """C25 : `cas07.psf` (His protonée, +1) jugé contre le cas 8 (neutre)."""
    result = _judge(7, _psf(7), against=8)["inventory.net_charge"]
    assert result.status is Status.FAIL


def test_two_prm_files_in_the_parameter_set_are_refused() -> None:
    """C27 : un seul `.prm` jugé, jamais le premier de plusieurs."""
    from pepforge.pipeline.topology_checks import _prm_path

    parameters = _parameters(10)
    prm = [s for s in parameters.parameter_files if s.path and s.path.suffix == ".prm"]
    doubled = dataclasses.replace(parameters, parameter_files=[*parameters.parameter_files, *prm])
    _, error = _outcome(lambda: _prm_path(doubled))
    assert type(error) is ConfigurationError, f"{type(error).__name__} {error}"
    assert "un seul fichier .prm attendu, 2 déclarés" in str(error)


def test_a_resi_absent_from_the_toppar_fails_even_with_a_pepforge_code_name(
    tmp_path: Path,
) -> None:
    """C28 (trou réel) : `HSE` renommé `HIS`, code PepForge mais `RESI` absent du toppar :
    `inventory.residue_sequence` échoue."""
    count = _psf(8).read_text(encoding="ascii").count(" HSE ")
    assert count > 0
    psf = _edit(8, tmp_path, " HSE ", " HIS ", count=count)
    assert "HIS" not in residue_codes(load_charmm36m())
    result = _judge(8, psf)["inventory.residue_sequence"]
    assert result.status is Status.FAIL
    assert "?HIS" in result.message or "?HIS" in str(result.details)


def test_a_mass_outside_the_classification_is_a_named_error() -> None:
    """M03 : masse 13,0, à plus de la tolérance déclarée de tout élément."""
    _, error = _outcome(lambda: element_from_mass(Decimal("13.0")))
    assert type(error) is ReferenceDataError, f"{type(error).__name__} {error}"
    assert "aucun élément" in str(error)


def test_two_masses_closer_than_twice_the_tolerance(monkeypatch: pytest.MonkeyPatch) -> None:
    """M04 (équivalence refusée par Firas) : table synthétique de deux masses à moins de deux
    fois la tolérance ; une masse entre les deux est une erreur nommée, une masse proche d'une
    seule reçoit son élément."""
    from pepforge.forcefields import charmm36m

    table = ({"A": Decimal("12.000"), "B": Decimal("12.015")}, Decimal("0.01"), "synthétique")
    monkeypatch.setattr(charmm36m, "_mass_classification", lambda: table)
    _, error = _outcome(lambda: charmm36m.element_from_mass(Decimal("12.008")))
    assert type(error) is ReferenceDataError, f"{type(error).__name__} {error}"
    assert "plusieurs éléments" in str(error)
    assert charmm36m.element_from_mass(Decimal("11.995")) == "A"


def test_declared_files_with_a_default_patch_are_refused(tmp_path: Path) -> None:
    """I25 (équivalence acceptée sous condition) : fichiers **déclarés** portant une ligne
    `REMARKS defaultpatch` refusés par la relecture de M7.1 (E16) avant tout jugement. Le cas
    des fichiers produits :
    `test_engines_namd.py::test_produced_files_with_a_default_patch_are_refused`."""
    assert "defaultpatch" in (ERRORS / "out_defaut.psf").read_text(encoding="ascii")
    context = StageContext(config=_config(12), workdir=tmp_path / "w")
    data = TopologyInput(_structure(12), _protonated(12), _parameters(12))
    declared = DeclaredFiles(ERRORS / "out_defaut.psf", ERRORS / "gggnme_out.pdb")
    _, error = _outcome(lambda: TopologyStage(NamdWriter(), declared).run(data, context))
    assert type(error) is ExternalRunFailedError, f"{type(error).__name__} {error}"
    assert error.category == "reread"
    assert "reread.default_patch" in str(error)


# ------------------------------------- M7.2b.1-bis : message de script.net_charge (14/12/2026)


def test_charge_gap_writes_four_decimals_expected_signed_gap_and_tolerance() -> None:
    """Message d'écart : charge relue à 4 décimales, charge attendue, écart signé, tolérance."""
    from pepforge.pipeline.topology_checks import charge_gap

    tolerance = Decimal("0.001")
    assert (
        charge_gap("résidu 3", Decimal("-0.9973"), -1, tolerance)
        == "résidu 3 : -0.9973 relu, -1.0000 attendu, écart +0.002700, tolérance 0.001"
    )
    assert (
        charge_gap("total", Decimal("1.0"), 2, tolerance, " (module 2)")
        == "total : +1.0000 relu, +2.0000 attendu (module 2), écart -1.000000, tolérance 0.001"
    )


def test_total_charge_message_names_the_module_2_charge() -> None:
    """`cas08.psf` (His neutre, 0) jugé contre le cas 7 (His protonée, +1) : la ligne du total
    donne la charge attendue du module 2 et un écart négatif."""
    result = _judge(8, _psf(8), against=7)["script.net_charge"]
    assert result.status is Status.FAIL
    assert (
        "total : +0.0000 relu, +1.0000 attendu (module 2), écart -1.000000, tolérance 0.001"
        in result.message
    ), result.message


def test_a_gap_just_above_the_tolerance_is_written_without_rounding(tmp_path: Path) -> None:
    """Revue high de M7.2b.1-bis : un écart de 0,001003 (au-dessus de la tolérance) s'écrit
    `+0.001003`, jamais `+0.0010` arrondi à la tolérance elle-même."""
    psf = _edit(2, tmp_path, "HA1  HB2    0.090000", "HA1  HB2    0.091003")
    result = _judge(2, psf)["script.net_charge"]
    assert result.status is Status.FAIL
    assert (
        "total : +0.0010 relu, +0.0000 attendu (module 2), écart +0.001003, tolérance 0.001"
        in result.message
    ), result.message
    # le résidu modifié dépasse aussi la tolérance par résidu, avec le même écart non arrondi
    assert result.message.count("écart +0.001003, tolérance 0.001") == 2, result.message
