"""Module 4, M4.3 : face attendue des quatre contrôles de fin de script.

Conception acceptée par Firas le 3 décembre 2026 (13 h 03 UTC, Q-M43-1 à 3) : atomes lourds
depuis le CCD versionné (hydrogènes renvoyés à l'étape 6), charge du module 2 au pH lu dans la
configuration et détaillée, extrémités jugées sur leurs atomes lourds, « aucun paramètre
manquant » sans calcul, et `FAIL` « non calculable (11) » distinct du `FAIL` sans face produite.
Depuis M7.2b (Q-M7.2b.0-2 et 9), ce dernier est « non exécuté : aucun .psf produit ni déclaré »
(`NOT_EXECUTED`) : la face produite est relue dans le `.psf` par `pipeline.topology_checks`.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from types import MappingProxyType

import pytest

from pepforge.checks import CheckResult, Status, audit
from pepforge.checks.levels import CONTROLS
from pepforge.config import (
    SIMULATION_GOAL_LABELS,
    InputRoute,
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.core.peptide import Link, LinkKind, Modification, Peptide, Residue
from pepforge.exceptions import ConfigurationError, ReferenceDataError
from pepforge.io.sequence import SequenceNotation, parse_sequence
from pepforge.pipeline import StageContext
from pepforge.pipeline.script_expectations import (
    ATOM_COUNT,
    CAUSES_DETAIL,
    COMPUTED_DETAIL,
    MISSING_PARAMETERS,
    NET_CHARGE,
    NOT_COMPUTABLE_DETAIL,
    NOT_EXECUTED,
    NOT_EXECUTED_OPTION_DISABLED,
    PRODUCED_DETAIL,
    SCRIPT_CONTROLS,
    TERMINI,
    ScriptChain,
    expected_end,
    script_expectations,
)
from pepforge.pipeline.stage import run_stage
from pepforge.pipeline.stages import StructureInputStage
from pepforge.pipeline.structure_checks import STRUCTURE_INPUT_CHECKS
from pepforge.report.journal import Journal
from pepforge.residues.ccd import CcdTable, load_ccd_components
from pepforge.residues.protonation import assign_protonation, load_ionizable_groups
from pepforge.residues.structure_components import load_structure_components

SYNTHETIC = Path(__file__).parent / "data" / "structures"
CAPPED_L_SHA256 = "eea6e14e0b3e624b61c449614fa4ffa21a5f79cd96068ac25cdaca3f5e3b583a"
FREE = SimulationGoal.FREE_PEPTIDE
COMPLEX = SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX
PENDING_7 = NOT_EXECUTED
"""Ancien « pas encore implémenté (7) », remplacé en M7.2b (Q-M7.2b.0-9)."""


def _config(ph: float | None = 7.0, goal: SimulationGoal | None = FREE) -> PrepConfig:
    return PrepConfig(sequence="AG", sequence_notation="one_letter", ph=ph, goal=goal)


def _peptide(text: str) -> Peptide:
    return parse_sequence(text, notation=SequenceNotation.ONE_LETTER)


def _chain(label: str, text: str, ph: float = 7.0) -> ScriptChain:
    peptide = _peptide(text)
    return ScriptChain(label, peptide, assign_protonation(peptide, ph, load_ionizable_groups()))


def _results(
    chains: list[ScriptChain],
    ph: float | None = 7.0,
    goal: SimulationGoal | None = FREE,
) -> dict[str, CheckResult]:
    return {r.check_id: r for r in script_expectations(chains, _config(ph, goal))}


# --- Atomes lourds -------------------------------------------------------------------------


@pytest.fixture(scope="module")
def capped_l(tmp_path_factory: pytest.TempPathFactory) -> tuple[ScriptChain, int]:
    """Ac-ALA-CYS-THR-ILE-GLY-NH2 tiré de la structure, et son nombre d'atomes lourds lus."""
    path = SYNTHETIC / "capped_l_peptide.pdb"
    config = PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(
            chains=("A",), sha256=CAPPED_L_SHA256, revision="undeclared", model=1
        ),
    )
    context = StageContext(config=config, workdir=tmp_path_factory.mktemp("m43"), journal=Journal())
    output = run_stage(StructureInputStage(), None, context, STRUCTURE_INPUT_CHECKS)
    ((peptide,),) = [r.peptides for r in output.results.values()]
    heavy = sum(1 for atom in output.structure.atoms if atom.element.upper() != "H")
    result = assign_protonation(peptide, 7.0, load_ionizable_groups())
    return ScriptChain("A", peptide, result), heavy


def test_capped_l_peptide_heavy_atoms_counted_by_hand(capped_l: tuple[ScriptChain, int]) -> None:
    """Compte à la main (CCD) : ACE 3 + ALA 5 + CYS 6 + THR 7 + ILE 8 + GLY 4 + NH2 1 = 34,
    égal au nombre d'atomes lourds du fichier, qui n'a ni OXT ni hydrogène."""
    chain, heavy_in_file = capped_l
    result = _results([chain])[ATOM_COUNT]
    assert result.status is Status.FAIL
    assert result.message.endswith(PENDING_7)
    details = result.details
    assert details["chaîne A : atomes lourds"] == "34" == str(heavy_in_file)
    assert details["chaîne A : par résidu"] == "ALA1=5, CYS2=6, THR3=7, ILE4=8, GLY5=4"
    assert details["chaîne A : extrémités"] == "N acetyl +3 ; C amide +1"
    assert details["atomes_lourds_total"] == "34"
    assert "étape 6" in details["hydrogènes"]
    assert details[COMPUTED_DETAIL] == "34 atomes lourds"


def test_uncapped_peptide_counts_oxt_at_the_c_terminus_only() -> None:
    """AG libre : ALA 5 + GLY 4 + OXT 1 = 10 ; aucun OXT pour le résidu interne."""
    details = _results([_chain("P", "AG")])[ATOM_COUNT].details
    assert details["chaîne P : atomes lourds"] == "10"
    assert details["chaîne P : par résidu"] == "ALA1=5, GLY2=4"
    assert details["chaîne P : extrémités"] == "N free_amine +0 ; C free_acid +1"


def test_n_methylamide_adds_two_heavy_atoms_amide_one() -> None:
    amide = _results([_chain("P", "Ac-AG-NH2")])[ATOM_COUNT].details
    nme = _results([_chain("P", "Ac-AG-NHMe")])[ATOM_COUNT].details
    assert amide["chaîne P : atomes lourds"] == "13"  # 3 + 5 + 4 + 1
    assert nme["chaîne P : atomes lourds"] == "14"  # 3 + 5 + 4 + 2


def test_complex_atoms_are_counted_by_chain_then_in_total() -> None:
    results = _results([_chain("P", "AG"), _chain("R", "GG")], goal=COMPLEX)
    details = results[ATOM_COUNT].details
    assert (
        details["chaîne P : atomes lourds"] == "10" and details["chaîne R : atomes lourds"] == "9"
    )
    assert details["atomes_lourds_total"] == "19"


# --- Extrémités ----------------------------------------------------------------------------


def test_termini_are_described_by_heavy_atoms_and_bonds_never_by_name() -> None:
    details = _results([_chain("P", "Ac-AG-NHMe")])[TERMINI].details
    n_end, c_end = details["chaîne P : extrémité N"], details["chaîne P : extrémité C"]
    assert "C (C), O (O), CH3 (C)" in n_end and "liaison au résidu C–N" in n_end
    assert "N (N), C (C)" in c_end and "liaisons internes N–C" in c_end
    assert "liaison au résidu N–C" in c_end
    assert "NHE" not in "".join(details.values())


def test_amide_and_n_methylamide_have_distinct_atoms() -> None:
    table, components = load_ccd_components(), load_structure_components()
    amide = expected_end(_peptide("AG-NH2"), "C", table, components)
    nme = expected_end(_peptide("AG-NHMe"), "C", table, components)
    assert amide.heavy_atoms == (("N", "N"),)
    assert nme.heavy_atoms == (("N", "N"), ("C", "C"))
    assert len(amide.heavy_atoms) != len(nme.heavy_atoms)


def test_free_acid_expects_oxt_bonded_to_c_from_the_ccd() -> None:
    end = expected_end(_peptide("AG"), "C", load_ccd_components(), load_structure_components())
    assert end.heavy_atoms == (("OXT", "O"),)
    assert end.link == "OXT–C"  # atome ajouté–atome du résidu, comme N–C de l'amide
    assert "GLY" in end.source


def test_a_free_acid_whose_leaving_atoms_differ_from_the_data_is_refused() -> None:
    table = load_ccd_components()
    gly = table.get("GLY")
    assert gly is not None
    broken = dataclasses.replace(gly, leaving_heavy_atoms=MappingProxyType({}))
    components = dict(table.components)
    components["GLY"] = broken
    fake = CcdTable(MappingProxyType(components), table.source)
    with pytest.raises(ReferenceDataError, match="free_c_terminus_atoms"):
        expected_end(_peptide("AG"), "C", fake, load_structure_components())


def test_a_cap_absent_from_the_ccd_is_refused() -> None:
    table = load_ccd_components()
    components = {k: v for k, v in table.components.items() if k != "NME"}
    fake = CcdTable(MappingProxyType(components), table.source)
    with pytest.raises(ReferenceDataError, match="NME absent"):
        expected_end(_peptide("AG-NHMe"), "C", fake, load_structure_components())


# --- Charge nette --------------------------------------------------------------------------


def test_net_charge_is_detailed_group_by_group_and_end_by_end() -> None:
    """RGDS libre à pH 7 : N +1, Arg +1, Asp −1, C −1 → 0, chaque terme dans les détails."""
    result = _results([_chain("P", "RGDS")])[NET_CHARGE]
    assert result.status is Status.FAIL
    assert result.message.endswith(PENDING_7)
    details = result.details
    assert details["pH"] == "7.0"
    assert details["chaîne P : charge"] == "+0" and details["charge_totale"] == "+0"
    assert (
        "extrémité N" in details["chaîne P : détail"]
        and "extrémité C" in details["chaîne P : détail"]
    )
    assert "ARG 1" in details["chaîne P : détail"] and "ASP 3" in details["chaîne P : détail"]
    assert details["chaîne P : somme"].endswith("= +0")
    assert sorted(details["chaîne P : somme"].split(" = ")[0].split()) == ["+1", "+1", "-1", "-1"]


def test_capped_peptide_charge_has_no_terminal_group() -> None:
    details = _results([_chain("P", "Ac-RGDS-NH2")])[NET_CHARGE].details
    assert "extrémité" not in details["chaîne P : détail"]
    assert details["chaîne P : charge"] == "+0"


def test_complex_charge_is_reported_by_chain_then_in_total() -> None:
    results = _results([_chain("P", "Ac-RRG-NH2"), _chain("R", "DD")], goal=COMPLEX)
    result = results[NET_CHARGE]
    details = result.details
    assert details["chaîne P : charge"] == "+2" and details["chaîne R : charge"] == "-2"
    assert details["charge_totale"] == "+0"
    assert details[COMPUTED_DETAIL] == "P +2 ; R -2 ; total +0"
    assert details["objectif"] == SIMULATION_GOAL_LABELS[COMPLEX]


def test_ph_is_read_from_the_configuration_never_deduced() -> None:
    with pytest.raises(ConfigurationError, match="pH absent"):
        _results([_chain("P", "AG")], ph=None)
    result = _results([_chain("P", "RGDS", ph=7.0)], ph=3.0)[NET_CHARGE]
    assert result.status is Status.FAIL
    assert "pH 7.0, configuration à pH 3.0" in result.message
    assert not result.message.endswith(PENDING_7)


def test_goal_is_read_from_the_configuration_never_deduced() -> None:
    with pytest.raises(ConfigurationError, match="objectif absent"):
        _results([_chain("P", "AG")], goal=None)


def test_the_number_of_chains_must_match_the_goal() -> None:
    """Revue de code : peptide libre = une chaîne, complexe = au moins deux, pour les quatre
    contrôles (jamais une somme d'atomes sur un système incohérent avec l'objectif)."""
    with pytest.raises(ConfigurationError, match="une chaîne attendue"):
        _results([_chain("P", "AG"), _chain("R", "GG")], goal=FREE)
    with pytest.raises(ConfigurationError, match="au moins deux attendue"):
        _results([_chain("P", "AG")], goal=COMPLEX)


def test_protonation_without_the_disulfide_bridge_is_inconsistent() -> None:
    """Revue de code : un pont absent change la charge attendue (thiols), l'identité le voit."""
    bridged = dataclasses.replace(_peptide("CAAC"), links=(Link(LinkKind.DISULFIDE, 1, 4),))
    unbridged = _chain("P", "CAAC", ph=9.0).protonation
    chain = ScriptChain("P", bridged, unbridged)
    result = _results([chain], ph=9.0)[NET_CHARGE]
    assert "protonation d'un autre peptide" in result.message
    bridged_result = assign_protonation(bridged, 9.0, load_ionizable_groups())
    ok = _results([ScriptChain("P", bridged, bridged_result)], ph=9.0)[NET_CHARGE]
    assert ok.message.endswith(PENDING_7)


def test_a_terminal_cap_code_is_never_a_residue_of_the_chain() -> None:
    """Revue de code : NH2 en résidu de chaîne est non calculable, pas une erreur de données."""
    peptide = _peptide("AG")
    residues = (peptide.residues[0], Residue("NH2", standard=False))
    chain = ScriptChain("P", dataclasses.replace(peptide, residues=residues), None)
    result = _results([chain])[ATOM_COUNT]
    assert "non calculable (11)" in result.message
    assert "NH22 : groupe terminal du CCD" in result.details[CAUSES_DETAIL]


def test_a_chain_label_never_overwrites_a_total() -> None:
    results = _results([_chain("P", "AG"), _chain("total", "GG")], goal=COMPLEX)
    details = results[ATOM_COUNT].details
    assert details["chaîne total : atomes lourds"] == "9"
    assert details["atomes_lourds_total"] == "19"


def test_expected_end_refuses_an_unknown_side() -> None:
    with pytest.raises(ValueError, match="côté"):
        expected_end(_peptide("AG"), "n", load_ccd_components(), load_structure_components())


def test_missing_protonation_is_not_executed() -> None:
    chain = ScriptChain("P", _peptide("AG"), None)
    result = _results([chain])[NET_CHARGE]
    assert "protonation du module 2 non exécutée" in result.message


def test_protonation_of_another_peptide_is_inconsistent() -> None:
    other = _chain("P", "RG")
    chain = ScriptChain("P", _peptide("AG"), other.protonation)
    result = _results([chain])[NET_CHARGE]
    assert "protonation d'un autre peptide" in result.message


def test_an_imposed_state_does_not_change_the_identity_of_the_peptide() -> None:
    peptide = _peptide("HG")
    imposed = peptide.with_protonation(1, "his_protonated")
    chain = ScriptChain("P", peptide, assign_protonation(imposed, 7.0, load_ionizable_groups()))
    result = _results([chain])[NET_CHARGE]
    assert result.message.endswith(PENDING_7)
    assert "his_protonated" in result.details["chaîne P : détail"]


# --- Paramètres manquants ------------------------------------------------------------------


def test_missing_parameters_expects_none_without_computation() -> None:
    result = _results([_chain("P", "AG")])[MISSING_PARAMETERS]
    assert result.status is Status.FAIL
    assert result.message.endswith(PENDING_7)
    assert result.details[COMPUTED_DETAIL] == "aucun paramètre manquant"


# --- Non calculable (11), distinct de (7) ---------------------------------------------------


def _non_standard() -> Peptide:
    peptide = _peptide("AG")
    residues = (peptide.residues[0], Residue("AZG", standard=False))
    return dataclasses.replace(peptide, residues=residues)


@pytest.mark.parametrize(
    ("peptide", "cause"),
    [
        (_non_standard(), "AZG2 absent du CCD versionné"),
        (
            dataclasses.replace(_peptide("AGS"), modifications=(Modification("phospho", 3),)),
            "modification phospho en position 3",
        ),
        (
            dataclasses.replace(_peptide("AGS"), links=(Link(LinkKind.HEAD_TO_TAIL, 1, 3),)),
            "cyclisation tête-queue",
        ),
    ],
)
def test_not_computable_11_names_its_causes(peptide: Peptide, cause: str) -> None:
    results = _results([ScriptChain("P", peptide, None)])
    for control_id in (NET_CHARGE, ATOM_COUNT, TERMINI):
        result = results[control_id]
        assert result.status is Status.FAIL
        assert "non calculable (11)" in result.message
        assert "(7)" not in result.message
        assert result.details[NOT_COMPUTABLE_DETAIL] == "11"
        assert cause in result.details[CAUSES_DETAIL]
        assert result.details[CAUSES_DETAIL].startswith("P: ")


def test_an_unobserved_end_is_not_computable_without_a_step() -> None:
    peptide = _peptide("AG")
    unobserved = dataclasses.replace(
        peptide.c_terminus, key="unobserved", label="non observée", chemical=False
    )
    chain = ScriptChain("P", dataclasses.replace(peptide, c_terminus=unobserved), None)
    result = _results([chain])[ATOM_COUNT]
    assert "non calculable, extrémité sans état chimique" in result.message
    assert result.details[NOT_COMPUTABLE_DETAIL] == "aucune étape"
    assert "(11)" not in result.message


def test_not_computable_and_inconsistent_results_carry_the_given_reason() -> None:
    """Revue M7.2b : la face produite d'un `FAIL` « non calculable » ou « incohérent » suit la
    raison donnée (option désactivée, `.psf` relu), jamais un « non exécuté » figé."""
    chain = ScriptChain("P", _non_standard(), None)
    for reason in (NOT_EXECUTED_OPTION_DISABLED, ".psf relu"):
        results = script_expectations([chain], _config(7.0, FREE), reason=reason)
        for result in results:
            assert result.details[PRODUCED_DETAIL] == reason, result.check_id
    peptide = _peptide("AG")
    inconsistent = script_expectations(
        [ScriptChain("P", peptide, None)], _config(7.0, FREE), reason=NOT_EXECUTED_OPTION_DISABLED
    )
    net = {r.check_id: r for r in inconsistent}[NET_CHARGE]
    assert "incohérente" in net.message
    assert net.details[PRODUCED_DETAIL] == NOT_EXECUTED_OPTION_DISABLED


# --- Entrées et audit ----------------------------------------------------------------------


def test_chains_must_be_given_with_distinct_labels() -> None:
    with pytest.raises(ConfigurationError, match="aucune chaîne"):
        script_expectations([], _config())
    with pytest.raises(ConfigurationError, match="en double"):
        script_expectations([_chain("P", "AG"), _chain("P", "GG")], _config(goal=COMPLEX))


def test_the_four_results_come_in_catalogue_order_with_their_face() -> None:
    results = script_expectations([_chain("P", "AG")], _config())
    assert tuple(r.check_id for r in results) == SCRIPT_CONTROLS
    by_id = {c.control_id: c for c in CONTROLS}
    for result in results:
        assert result.details["face_attendue"] == by_id[result.check_id].expected_face
        assert result.details["face_produite"] == NOT_EXECUTED
        assert result.checklist_item == by_id[result.check_id].checklist_item


def test_audit_keeps_the_computed_face_and_stays_failed() -> None:
    produced = script_expectations([_chain("P", "AG")], _config())
    results = {
        r.check_id: r
        for r in audit(ValidationLevel.FILE_CONFORMITY, produced, InputRoute.SEQUENCE, FREE)
    }
    for control_id in SCRIPT_CONTROLS:
        assert results[control_id].status is Status.FAIL
        assert results[control_id].message.endswith(PENDING_7)
        assert COMPUTED_DETAIL in results[control_id].details


def test_catalogue_faces_name_the_m43_rules() -> None:
    by_id = {c.control_id: c for c in CONTROLS}
    assert "topologie attendue du `.rtf`" in by_id[ATOM_COUNT].expected_face
    assert "CCD versionné" in by_id[ATOM_COUNT].expected_face
    assert "pH lu dans la configuration" in by_id[NET_CHARGE].expected_face
    assert "jamais le nom" in by_id[TERMINI].expected_face
    assert "entrée du `.prm`" in by_id[MISSING_PARAMETERS].expected_face
    assert "pas jugée" in by_id[MISSING_PARAMETERS].expected_face


def test_a_bridged_cysteine_at_ph9_is_no_ionizable_thiol_and_keeps_its_heavy_atoms() -> None:
    """Condition de Firas (3 décembre 2026, 13 h 41 UTC), à pH 9 (pKa de Cys 8,6, Grimsley
    2009, tableau I : thiolate majoritaire) : une Cys engagée dans un pont
    disulfure n'entre pas dans la charge comme thiol ionisable, et le compte d'atomes lourds
    ne change pas (SG reste présent). CAAC libre à pH 9 : sans pont, N +0, deux thiolates −1
    et C −1 → −3 ; avec le pont 1–4, N +0 et C −1 seulement → −1. Atomes lourds dans les deux
    cas : CYS 6 + ALA 5 + ALA 5 + CYS 6 + OXT 1 = 23."""
    free = _peptide("CAAC")
    bridged = dataclasses.replace(free, links=(Link(LinkKind.DISULFIDE, 1, 4),))
    groups = load_ionizable_groups()
    unbridged = _results([ScriptChain("P", free, assign_protonation(free, 9.0, groups))], ph=9.0)
    linked = _results([ScriptChain("P", bridged, assign_protonation(bridged, 9.0, groups))], ph=9.0)
    assert unbridged[NET_CHARGE].details["chaîne P : charge"] == "-3"
    assert "CYS 1" in unbridged[NET_CHARGE].details["chaîne P : détail"]
    assert linked[NET_CHARGE].details["chaîne P : charge"] == "-1"
    assert "CYS" not in linked[NET_CHARGE].details["chaîne P : détail"]
    assert linked[NET_CHARGE].message.endswith(PENDING_7)
    for results in (unbridged, linked):
        details = results[ATOM_COUNT].details
        assert details["chaîne P : atomes lourds"] == "23"
        assert details["chaîne P : par résidu"] == "CYS1=6, ALA2=5, ALA3=5, CYS4=6"
