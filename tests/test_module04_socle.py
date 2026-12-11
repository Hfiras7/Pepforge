"""Module 4, étape M4.1 : socle des contrôles (état « non vérifié », catalogue, `not_assessable`).

Attentes tirées de l'arbitrage de Firas du 2 décembre 2026 (Q-M4-1 à Q-M4-3, option (a)) et
de la table attendue M4.0 acceptée le même jour (section 2, lignes `structure.junction_geometry`) :

- `Status.NOT_VERIFIED` est distinct de `WARN` et n'est jamais compté comme réussi ;
- un contrôle non exécuté reste `FAIL` (règle de `CLAUDE.md`, inchangée) ;
- une jonction sans référence publiée (HYP, MSE, N-méthylés, aza-β³) est « non vérifiée » aux
  niveaux 0 et 1, en échec à partir du niveau 2 sauf décision explicite et justifiée ;
- la décision ne change jamais le statut : elle est rapportée dans l'audit.

Fichiers versionnés uniquement, sans réseau. 1G1Z (modèle 1, chaîne A) est refusé par
l'extraction (`modified_residue`, HYP) : ses jonctions LYS5–HYP6 et HYP6–TYR7 se lisent dans
le rapport porté par le refus, seul cas réel de jonction non jugée aujourd'hui.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import pytest

from pepforge.checks import (
    UNDECIDED_DETAIL,
    CheckResult,
    Status,
    audit,
    failures,
    not_verified,
    requested,
)
from pepforge.checks.levels import CONTROLS
from pepforge.config import (
    InputRoute,
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.exceptions import ConfigurationError, ExtractionRefusedError
from pepforge.io import ExtractionReport, extract_peptides, read_structure
from pepforge.io.junction_geometry import JunctionGeometryStatus as S
from pepforge.io.peptide_extraction import ExtractionResult, Junction
from pepforge.pipeline import (
    JUNCTION_ASSESSMENT,
    STRUCTURE_INPUT_CHECKS,
    StageContext,
    StructureInput,
    StructureInputStage,
    assess_junctions,
    run_stage,
    unassessed_junctions,
)
from pepforge.report.journal import Journal
from test_structure_input import KV0_CIF, _config, _run, _select

FREE = SimulationGoal.FREE_PEPTIDE
JUNCTION_CHECKS = tuple(c for c in STRUCTURE_INPUT_CHECKS if c.check_id == JUNCTION_ASSESSMENT)
REFERENCE = Path(__file__).parent / "data" / "structures" / "reference"
G1Z = REFERENCE / "1G1Z.cif.gz"
LYS_HYP = "A:LYS5–A:HYP6"
HYP_TYR = "A:HYP6–A:TYR7"
JUSTIFICATION = "HYP sans référence publiée (Engh et Huber 2001) ; décision de test"
STRUCTURAL = ValidationLevel.STRUCTURAL_COHERENCE


@pytest.fixture(scope="module")
def g1z_report() -> ExtractionReport:
    structure = read_structure(G1Z, journal=Journal(), model=1)
    with pytest.raises(ExtractionRefusedError) as refused:
        extract_peptides(structure, "A", journal=Journal())
    report = refused.value.report
    assert isinstance(report, ExtractionReport)
    return report


def _junctions(report: ExtractionReport) -> list[Junction]:
    return list(report.junctions)


def _result(status: Status, **details: str) -> CheckResult:
    return CheckResult(JUNCTION_ASSESSMENT, status, "résultat de test", details=details)


def _weighed(level: ValidationLevel, result: CheckResult) -> CheckResult:
    (weighed,) = [
        r
        for r in audit(level, [result], InputRoute.STRUCTURE_3D, FREE)
        if r.check_id == JUNCTION_ASSESSMENT
    ]
    return weighed


# --- Status.NOT_VERIFIED ---------------------------------------------------------------------


def test_not_verified_is_a_distinct_state_never_counted_as_passed() -> None:
    values = {s.value for s in Status}
    assert values == {"pass", "warn", "fail", "not_verified", "not_applicable"}
    result = _result(Status.NOT_VERIFIED)
    assert result.status is not Status.PASS
    assert failures([result]) == []
    assert not_verified([result, _result(Status.WARN), _result(Status.PASS)]) == [result]


def test_a_not_verified_result_does_not_stop_the_stage_and_is_journaled(
    g1z_report: ExtractionReport, tmp_path: Path
) -> None:
    """`run_stage` ne lève que sur `FAIL` ; le « non vérifié » est inscrit au journal."""
    stage = _FixedStage(_structure_input(g1z_report))
    context = StageContext(config=PrepConfig(), workdir=tmp_path, journal=Journal())
    run_stage(stage, None, context, JUNCTION_CHECKS)
    (entry,) = [e for e in context.journal.entries if e.action == "stage_completed"]
    assert entry.parameters["not_verified"] == [JUNCTION_ASSESSMENT]
    assert entry.parameters["warnings"] == []
    (result,) = context.check_results["input.structure"]
    assert result.status is Status.NOT_VERIFIED


# --- Catalogue -------------------------------------------------------------------------------


def test_the_catalogue_carries_the_junction_assessment_and_the_m4_2_controls() -> None:
    by_id = {c.control_id: c for c in CONTROLS}
    assessment = by_id[JUNCTION_ASSESSMENT]
    assert assessment.available
    assert assessment.level is ValidationLevel.FILE_CONFORMITY
    assert assessment.not_verified_fails_from is STRUCTURAL
    assert assessment.checklist_item == "structure.junction_geometry"
    written = {
        "structure.altlocs_resolved",
        "structure.missing_heavy_atoms",
        "structure.terminal_caps",
        "structure.chirality",
        "structure.hydrogens",
        "structure.clashes_intrachain",
    }
    assert all(by_id[c].available and by_id[c].pending_step is None for c in written)
    assert by_id["structure.clashes_interface"].pending_step == "12"
    assert all(c.not_verified_fails_from is None for c in CONTROLS if c is not assessment)


def test_an_unexecuted_m4_2_control_fails_in_the_audit_never_silently() -> None:
    """Écrit en M4.2b : non exécuté, il reste `FAIL` « demandé mais non exécuté » (Q-M4-1)."""
    results = {
        r.check_id: r
        for r in audit(ValidationLevel.FILE_CONFORMITY, [], InputRoute.STRUCTURE_3D, FREE)
    }
    assert results["structure.chirality"].status is Status.FAIL
    assert "demandé mais non exécuté" in results["structure.chirality"].message


def test_an_unexecuted_junction_assessment_stays_a_failure() -> None:
    """Non exécuté = `FAIL` (Q-M4-1), à tous les niveaux, jamais « non vérifié »."""
    for level in ValidationLevel:
        if JUNCTION_ASSESSMENT not in requested(level):
            continue
        (missing,) = [
            r
            for r in audit(level, [], InputRoute.STRUCTURE_3D, FREE)
            if r.check_id == JUNCTION_ASSESSMENT
        ]
        assert missing.status is Status.FAIL
        assert "demandé mais non exécuté" in missing.message


# --- Poids selon le niveau (Q-M4-3) ----------------------------------------------------------


@pytest.mark.parametrize(
    "level", [ValidationLevel.FILE_CONFORMITY, ValidationLevel.NUMERIC_COHERENCE]
)
def test_levels_0_and_1_keep_not_verified_unchanged(level: ValidationLevel) -> None:
    result = _result(Status.NOT_VERIFIED, **{UNDECIDED_DETAIL: LYS_HYP})
    assert _weighed(level, result) is result


@pytest.mark.parametrize("level", [lv for lv in ValidationLevel if lv >= STRUCTURAL])
def test_from_level_2_an_undecided_junction_fails(level: ValidationLevel) -> None:
    result = _result(Status.NOT_VERIFIED, **{UNDECIDED_DETAIL: f"{LYS_HYP}; {HYP_TYR}"})
    weighed = _weighed(level, result)
    assert weighed.status is Status.FAIL
    assert "non vérifié sans décision explicite" in weighed.message
    assert LYS_HYP in weighed.message and HYP_TYR in weighed.message
    assert weighed.details["niveau_demandé"] == str(int(level))
    assert weighed.details["non_vérifié_échoue_dès"] == "2"
    assert weighed.details[UNDECIDED_DETAIL] == result.details[UNDECIDED_DETAIL]
    (control,) = [c for c in CONTROLS if c.control_id == JUNCTION_ASSESSMENT]
    assert weighed.details["face_attendue"] == control.expected_face


def test_from_level_2_decided_junctions_stay_not_verified() -> None:
    """La décision évite l'échec sans changer le statut, qui reste « non vérifié »."""
    result = _result(Status.NOT_VERIFIED, **{UNDECIDED_DETAIL: ""})
    assert _weighed(STRUCTURAL, result) is result


@pytest.mark.parametrize("status", [Status.PASS, Status.WARN, Status.FAIL])
def test_other_statuses_are_never_reweighed(status: Status) -> None:
    result = _result(status, **{UNDECIDED_DETAIL: LYS_HYP})
    assert _weighed(ValidationLevel.ENERGETIC_COHERENCE, result) is result


# --- Traduction de not_assessable (pipeline) -------------------------------------------------


def test_1g1z_hyp_junctions_are_the_unassessed_ones(g1z_report: ExtractionReport) -> None:
    junctions = _junctions(g1z_report)
    assert unassessed_junctions(junctions) == [LYS_HYP, HYP_TYR]
    statuses = {j.label(): j.geometry_status for j in junctions}
    assert statuses[LYS_HYP] is S.NOT_ASSESSABLE
    assert statuses[HYP_TYR] is S.NOT_ASSESSABLE


def test_terminal_caps_and_judged_junctions_are_not_unassessed(
    g1z_report: ExtractionReport,
) -> None:
    junctions = _junctions(g1z_report)
    caps = [j for j in junctions if j.geometry_status is S.TERMINAL_CAP]
    assert caps, "1G1Z porte un NH2 C-terminal (NH233, A5)"
    assert unassessed_junctions(caps) == []
    judged = [j for j in junctions if j.geometry_status is S.NORMAL]
    assert judged and unassessed_junctions(judged) == []


def test_without_decision_the_hyp_junctions_are_not_verified_and_undecided(
    g1z_report: ExtractionReport,
) -> None:
    result = assess_junctions(_junctions(g1z_report), {})
    assert result.status is Status.NOT_VERIFIED
    assert result.checklist_item == "structure.junction_geometry"
    assert result.details["non_jugées"] == f"{LYS_HYP}; {HYP_TYR}"
    assert result.details[UNDECIDED_DETAIL] == f"{LYS_HYP}; {HYP_TYR}"
    assert result.details["acceptées_par_décision"] == ""
    assert _weighed(ValidationLevel.NUMERIC_COHERENCE, result).status is Status.NOT_VERIFIED
    assert _weighed(STRUCTURAL, result).status is Status.FAIL


def test_a_decision_is_reported_with_its_justification_status_unchanged(
    g1z_report: ExtractionReport,
) -> None:
    result = assess_junctions(_junctions(g1z_report), {LYS_HYP: JUSTIFICATION})
    assert result.status is Status.NOT_VERIFIED
    assert result.details["acceptées_par_décision"] == LYS_HYP
    assert result.details[f"justification {LYS_HYP}"] == JUSTIFICATION
    assert result.details[UNDECIDED_DETAIL] == HYP_TYR
    weighed = _weighed(STRUCTURAL, result)
    assert weighed.status is Status.FAIL, "HYP6–TYR7 reste sans décision"
    assert HYP_TYR in weighed.message and LYS_HYP not in weighed.message.split("(")[-1]

    both = assess_junctions(_junctions(g1z_report), {LYS_HYP: JUSTIFICATION, HYP_TYR: "idem"})
    assert both.status is Status.NOT_VERIFIED
    assert _weighed(STRUCTURAL, both) is both
    assert both.details[f"justification {HYP_TYR}"] == "idem"


def test_judged_junctions_only_give_a_pass(g1z_report: ExtractionReport) -> None:
    judged = [j for j in _junctions(g1z_report) if j.geometry_status is S.NORMAL]
    result = assess_junctions(judged, {})
    assert result.status is Status.PASS
    assert _weighed(ValidationLevel.ENERGETIC_COHERENCE, result) is result


def test_the_stage_check_reads_every_chain_and_the_decisions(
    g1z_report: ExtractionReport,
) -> None:
    (check,) = JUNCTION_CHECKS
    assert check.check_id == JUNCTION_ASSESSMENT
    undecided = check(_structure_input(g1z_report))
    assert undecided.details[UNDECIDED_DETAIL] == f"{LYS_HYP}; {HYP_TYR}"
    decided = check(_structure_input(g1z_report, {LYS_HYP: JUSTIFICATION, HYP_TYR: "idem"}))
    assert decided.details[UNDECIDED_DETAIL] == ""


def test_an_accepted_real_extraction_passes_the_junction_assessment(tmp_path: Path) -> None:
    """1KV0 B avec la conformation B (B0, B-2) : toutes les jonctions sont jugées."""
    output = _run(_config(KV0_CIF, "5 (1.4, 2024-10-30)", ("B",), altlocs={"B": "B"}), tmp_path)
    (check,) = JUNCTION_CHECKS
    assert check(output).status is Status.PASS
    assert output.accepted_not_assessable == {}


# --- Décision explicite dans la configuration ------------------------------------------------


def _selection(**kwargs: Any) -> StructureSelection:
    values: dict[str, Any] = {"sha256": "0" * 64, "revision": "undeclared", "model": 1}
    values.update(kwargs)
    return StructureSelection(chains=("A",), **values)


@pytest.mark.parametrize("justification", ["", "   ", None, 3])
def test_a_decision_without_justification_is_refused(justification: object) -> None:
    with pytest.raises(ConfigurationError, match="la justification est obligatoire"):
        _selection(accept_not_assessable={LYS_HYP: justification})


@pytest.mark.parametrize("junction", ["A:LYS5-A:HYP6", "A:LYS5", "LYS5–HYP6", "A:LYS5–A:HYP6–A:X"])
def test_a_badly_written_junction_is_refused(junction: str) -> None:
    with pytest.raises(ConfigurationError, match="jonction non jugée invalide"):
        _selection(accept_not_assessable={junction: JUSTIFICATION})


def test_a_decision_on_an_unselected_chain_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="ne sont pas sélectionnées"):
        _selection(accept_not_assessable={"B:LYS5–B:HYP6": JUSTIFICATION})


def test_the_decision_round_trips_through_the_configuration() -> None:
    selection = _selection(accept_not_assessable={LYS_HYP: JUSTIFICATION})
    data = selection.to_dict()
    assert data["accept_not_assessable"] == {LYS_HYP: JUSTIFICATION}
    assert StructureSelection.from_dict(data) == selection
    assert StructureSelection.from_dict({**data, "accept_not_assessable": None}) == _selection()
    with pytest.raises(ConfigurationError, match="doit être un dictionnaire"):
        StructureSelection.from_dict({**data, "accept_not_assessable": [LYS_HYP]})


def test_a_decision_without_object_in_the_extracted_peptide_is_refused(tmp_path: Path) -> None:
    """1KV0 B n'a aucune jonction non jugée : la décision est sans objet, donc refusée."""
    decision = {"B:PRO9–B:HIS10": JUSTIFICATION}
    config = _config(
        KV0_CIF,
        "5 (1.4, 2024-10-30)",
        ("B",),
        altlocs={"B": "B"},
        accept_not_assessable=decision,
    )
    with pytest.raises(ConfigurationError, match="décision sans objet"):
        _run(config, tmp_path)


# --- Aides -----------------------------------------------------------------------------------


def _structure_input(
    report: ExtractionReport, accepted: dict[str, str] | None = None
) -> StructureInput:
    selection = _select(KV0_CIF, ("B",), {"B": "B"})
    return StructureInput(
        selection.structure,
        selection,
        {"A": ExtractionResult(report=report, peptides=())},
        {},
        accepted or {},
    )


class _FixedStage:
    """Étape qui rend une sortie donnée : isole `run_stage` de la lecture du fichier."""

    name = "input.structure"

    def __init__(self, output: StructureInput) -> None:
        self.output = output

    def run(self, data: None, context: StageContext) -> StructureInput:
        return self.output


# --- Fichiers synthétiques (décision de Firas, 2 décembre 2026, 14 h 55 UTC) ---------------

SYNTHETIC = Path(__file__).parent / "data" / "structures"
SYNTHETIC_SHA256 = {
    "capped_peptide.pdb": "9fb54606b05ed3ba04c564390d0f91234b55fa10cae1ba067c1d737535d599ed",
    "capped_peptide.cif": "76f2b7bf45f5f1fa05fd5fedf881d1677141613eb0e28f849dd04d0314f89aee",
    "capped_l_peptide.pdb": "eea6e14e0b3e624b61c449614fa4ffa21a5f79cd96068ac25cdaca3f5e3b583a",
    "capped_l_peptide.cif": "cbc74d6617e23a56d891407864973f6f31569e66480acbce92be646de9a8d11f",
}


@pytest.mark.parametrize(("name", "sha256"), sorted(SYNTHETIC_SHA256.items()))
def test_synthetic_files_match_the_readme(name: str, sha256: str) -> None:
    """`capped_peptide` reste tel quel (D involontaire, cas `FAIL`) ; `capped_l_peptide` est
    le fichier dont la chiralité a été mesurée en M4.1 (README de `tests/data/structures`)."""
    assert hashlib.sha256((SYNTHETIC / name).read_bytes()).hexdigest() == sha256
    assert name in (SYNTHETIC / "README.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("suffix", ["pdb", "cif"])
def test_capped_l_peptide_is_extracted_with_judged_junctions(suffix: str, tmp_path: Path) -> None:
    path = SYNTHETIC / f"capped_l_peptide.{suffix}"
    config = PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(
            chains=("A",), sha256=SYNTHETIC_SHA256[path.name], revision="undeclared", model=1
        ),
    )
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    output = run_stage(StructureInputStage(), None, context, STRUCTURE_INPUT_CHECKS)
    ((peptide,),) = [r.peptides for r in output.results.values()]
    assert [r.code for r in peptide.residues] == ["ALA", "CYS", "THR", "ILE", "GLY"]
    statuses = [j.geometry_status for j in output.results["A"].report.junctions]
    assert statuses == [S.TERMINAL_CAP, S.NORMAL, S.NORMAL, S.NORMAL, S.NORMAL, S.TERMINAL_CAP]
    results = {r.check_id: r for r in context.check_results["input.structure"]}
    assert results[JUNCTION_ASSESSMENT].status is Status.PASS


# --- Face attendue et contrôles de fin de script (compléments de M4.1, 3 décembre 2026) ------

SCRIPT_CONTROLS = (
    "script.net_charge",
    "script.atom_count",
    "script.missing_parameters",
    "script.termini",
)


def test_every_control_of_the_catalogue_declares_its_expected_face() -> None:
    assert all(c.expected_face.strip() for c in CONTROLS)


def test_the_four_end_of_script_controls_are_in_the_catalogue_available_since_m72b() -> None:
    by_id = {c.control_id: c for c in CONTROLS}
    for control_id in SCRIPT_CONTROLS:
        control = by_id[control_id]
        assert control.level is ValidationLevel.FILE_CONFORMITY
        assert control.available
        assert control.pending_step is None
    assert "module 2" in by_id["script.net_charge"].expected_face
    assert "par chaîne" in by_id["script.net_charge"].expected_face
    assert "M7.2a" in by_id["script.missing_parameters"].expected_face
    assert "N-méthylamide" in by_id["script.termini"].expected_face


@pytest.mark.parametrize("level", list(ValidationLevel))
def test_end_of_script_controls_without_result_fail_requested_not_executed(
    level: ValidationLevel,
) -> None:
    """Jusqu'à M7.2b, « pas encore implémenté (7) » ; depuis (Q-M7.2b.0-9), un contrôle de fin
    de script sans résultat est un `FAIL` « demandé mais non exécuté » à tout niveau, jamais un
    silence ni un « non vérifié »."""
    by_id = {c.control_id: c for c in CONTROLS}
    results = {r.check_id: r for r in audit(level, [], InputRoute.STRUCTURE_3D, FREE)}
    for control_id in SCRIPT_CONTROLS:
        result = results[control_id]
        assert result.status is Status.FAIL
        assert "demandé mais non exécuté" in result.message
        assert result.details["face_attendue"] == by_id[control_id].expected_face


def test_the_hyp_junctions_name_no_judging_step(g1z_report: ExtractionReport) -> None:
    result = assess_junctions(_junctions(g1z_report), {})
    for label in (LYS_HYP, HYP_TYR):
        step = result.details[f"jugeable par {label}"]
        assert step.startswith("aucune étape")
        assert "11D" not in step
    assert "étape capable de les juger" in result.message


def test_an_unknown_backbone_junction_names_step_11d(g1z_report: ExtractionReport) -> None:
    """Squelette `UNKNOWN` (MSE, N-méthylés, aza-β³) : 11D est nommée pour l'aza-β³."""
    from dataclasses import replace

    from pepforge.io.junction_geometry import BackboneKind

    hyp = next(j for j in _junctions(g1z_report) if j.label() == LYS_HYP)
    assert hyp.geometry is not None
    unknown = replace(
        hyp,
        geometry=replace(
            hyp.geometry, backbone=(BackboneKind.ALPHA_STANDARD, BackboneKind.UNKNOWN)
        ),
    )
    result = assess_junctions([unknown], {})
    step = result.details[f"jugeable par {LYS_HYP}"]
    assert "11D" in step and "aza-β³" in step
    assert result.status is Status.NOT_VERIFIED


def test_an_unassessed_standard_backbone_junction_names_no_step_and_never_crashes(
    g1z_report: ExtractionReport,
) -> None:
    """Revue de code du 3 décembre 2026 : une jonction X–PRO à ω tordu est non jugée entre
    deux squelettes standards (références de PRO séparées trans et cis). Le contrôle la
    rapporte avec « aucune étape », sans lever d'exception."""
    from dataclasses import replace

    from pepforge.io.junction_geometry import BackboneKind
    from pepforge.pipeline.structure_checks import STANDARD_BACKBONE_STEP

    hyp = next(j for j in _junctions(g1z_report) if j.label() == LYS_HYP)
    assert hyp.geometry is not None
    standard = (BackboneKind.ALPHA_STANDARD, BackboneKind.ALPHA_STANDARD)
    twisted = replace(hyp, geometry=replace(hyp.geometry, backbone=standard))
    result = assess_junctions([twisted], {})
    assert result.status is Status.NOT_VERIFIED
    assert result.details[f"jugeable par {LYS_HYP}"] == STANDARD_BACKBONE_STEP
    assert STANDARD_BACKBONE_STEP.startswith("aucune étape")


@pytest.mark.parametrize("level", [STRUCTURAL, ValidationLevel.ENERGETIC_COHERENCE])
def test_a_not_verified_result_without_the_undecided_key_fails_closed(
    level: ValidationLevel,
) -> None:
    """Revue de code du 3 décembre 2026 : sans la clé `non_décidées`, rien ne prouve que
    chaque élément a sa décision ; l'audit rend un échec, jamais un « non vérifié »."""
    weighed = _weighed(level, _result(Status.NOT_VERIFIED, **{"non_jugées": LYS_HYP}))
    assert weighed.status is Status.FAIL
    assert "décisions non vérifiables" in weighed.message
    below = _weighed(ValidationLevel.NUMERIC_COHERENCE, _result(Status.NOT_VERIFIED))
    assert below.status is Status.NOT_VERIFIED
