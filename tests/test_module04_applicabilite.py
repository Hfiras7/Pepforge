"""Module 4, M4.2a : applicabilité des contrôles selon la voie d'entrée.

Exigences vérifiées (conception M4.2 acceptée par Firas le 3 décembre 2026, Q-M42-1 à 5,
et ses trois précisions) :

- la voie se lit dans le champ d'entrée de `PrepConfig`, jamais devinée ; séquence et
  structure ensemble sont refusées (règle provisoire) ; la voie structure chimique est
  déclarée mais refusée avant l'étape 11A ;
- chaque contrôle du catalogue déclare ses voies (`Control.routes`, obligatoire) ;
- `Status.NOT_APPLICABLE` est distinct des quatre autres états, jamais compté réussi, et
  seul l'audit le pose, à partir de la voie : jamais déduit d'un résultat absent ;
- un résultat produit pour un contrôle non applicable est un `FAIL` « incohérent » ;
- un niveau est atteint si et seulement si chaque contrôle applicable est `PASS` ou `WARN` ;
  les non applicables ne le bloquent pas, et leur nombre est affiché ; « non atteint » se
  distingue de « bloqué » ; un `FAIL` hors catalogue figure en tête de l'audit.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from pepforge.checks import (
    ALL_GOALS,
    ALL_ROUTES,
    CONTROLS,
    OUTSIDE_CATALOGUE_DETAIL,
    OUTSIDE_CATALOGUE_NOTE,
    OUTSIDE_LEVEL_NOTE,
    STRUCTURE_3D_ONLY,
    Check,
    CheckResult,
    Control,
    Status,
    audit,
    failures,
    level_verdict,
    not_applicable,
    not_verified,
    requested,
    unavailable,
)
from pepforge.config import (
    INPUT_ROUTE_LABELS,
    ROUTE_KEY,
    InputRoute,
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.exceptions import ConfigurationError, QualityCheckError
from pepforge.pipeline import StageContext, run_stage

LEVEL0 = ValidationLevel.FILE_CONFORMITY
FREE = SimulationGoal.FREE_PEPTIDE
COMPLEX = SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX
STRUCTURE_ONLY_IDS = {"structure.junction_assessment", "structure.altlocs_resolved"}


def _selection() -> StructureSelection:
    return StructureSelection(sha256="0" * 64, model=1, chains=("A",))


def _pass(check_id: str) -> CheckResult:
    return CheckResult(check_id, Status.PASS, "contrôle satisfait")


def _all_pass(level: ValidationLevel, route: InputRoute) -> list[CheckResult]:
    """Un `PASS` produit pour chaque contrôle exigé et applicable à la voie."""
    return [_pass(c.control_id) for c in requested(level) if c.applies_to(route, FREE)]


# --- Voie d'entrée dans la configuration (Q-M42-1, Q-M42-4) ----------------------------------


def test_three_routes_each_with_a_french_label() -> None:
    assert {r.value for r in InputRoute} == {"sequence", "structure_3d", "chemical_structure"}
    assert set(INPUT_ROUTE_LABELS) == set(InputRoute)
    assert INPUT_ROUTE_LABELS[InputRoute.SEQUENCE] == "voie séquence"


def test_the_route_is_read_from_the_input_field() -> None:
    assert PrepConfig(sequence="RGD").input_route() is InputRoute.SEQUENCE
    structure = PrepConfig(input_structure="x.cif", structure_selection=_selection())
    assert structure.input_route() is InputRoute.STRUCTURE_3D
    assert PrepConfig().input_route() is None


def test_sequence_and_structure_together_are_refused() -> None:
    """Règle provisoire de M4.2a : une seule voie d'entrée par préparation."""
    with pytest.raises(ConfigurationError, match="`sequence` et `input_structure`"):
        PrepConfig(sequence="RGD", input_structure="x.cif", structure_selection=_selection())
    with pytest.raises(ConfigurationError, match="règle provisoire"):
        PrepConfig.from_dict({"sequence": "RGD", "input_structure": "x.cif"})


def test_the_route_is_written_to_the_yaml_and_read_back(tmp_path: Path) -> None:
    config = PrepConfig(sequence="RGD", sequence_notation="one_letter")
    assert config.to_dict()[ROUTE_KEY] == "sequence"
    path = tmp_path / "config.yaml"
    config.to_yaml(path)
    assert "input_route: sequence" in path.read_text(encoding="utf-8")
    assert PrepConfig.from_yaml(path).input_route() is InputRoute.SEQUENCE
    assert ROUTE_KEY not in PrepConfig().to_dict(), "jamais proposée dans le modèle vide"


def test_a_declared_route_contradicting_the_input_field_is_refused() -> None:
    with pytest.raises(ConfigurationError, match=r"incohérente.*voie structure 3D"):
        PrepConfig.from_dict({"sequence": "RGD", ROUTE_KEY: "structure_3d"})
    with pytest.raises(ConfigurationError, match="aucune entrée"):
        PrepConfig.from_dict({ROUTE_KEY: "sequence"})


def test_the_chemical_route_is_refused_until_step_11a() -> None:
    with pytest.raises(ConfigurationError, match="11A"):
        PrepConfig.from_dict({ROUTE_KEY: "chemical_structure"})


@pytest.mark.parametrize("value", ["smiles", 3, ["sequence"]])
def test_an_unknown_declared_route_is_refused(value: object) -> None:
    with pytest.raises(ConfigurationError, match="inconnue"):
        PrepConfig.from_dict({"sequence": "RGD", ROUTE_KEY: value})


def test_a_null_declared_route_is_accepted_and_the_field_decides() -> None:
    config = PrepConfig.from_dict({"sequence": "RGD", ROUTE_KEY: None})
    assert config.input_route() is InputRoute.SEQUENCE


# --- Déclaration dans le catalogue ------------------------------------------------------------


def test_routes_are_mandatory_for_every_control() -> None:
    with pytest.raises(TypeError):
        Control(  # type: ignore[call-arg]
            "x", LEVEL0, "contrôle sans voie", available=False, expected_face="face"
        )
    with pytest.raises(ValueError, match="au moins une voie"):
        Control(
            "x",
            LEVEL0,
            "voies vides",
            available=False,
            expected_face="f",
            routes=frozenset(),
            goals=ALL_GOALS,
        )
    with pytest.raises(ValueError, match="InputRoute"):
        Control(
            "x",
            LEVEL0,
            "voie en texte",
            available=False,
            expected_face="f",
            routes=frozenset({"sequence"}),  # type: ignore[arg-type]
            goals=ALL_GOALS,
        )


def test_only_junctions_and_altlocs_are_specific_to_an_imported_structure() -> None:
    """Table de la conception M4.2, section 3 (Q-M42-2 : les contrôles de structure
    s'appliquent aux trois voies)."""
    specific = {c.control_id for c in CONTROLS if c.routes != ALL_ROUTES}
    assert specific == STRUCTURE_ONLY_IDS
    assert all(
        c.routes == STRUCTURE_3D_ONLY for c in CONTROLS if c.control_id in STRUCTURE_ONLY_IDS
    )
    assert frozenset(InputRoute) == ALL_ROUTES


# --- Status.NOT_APPLICABLE --------------------------------------------------------------------


def test_not_applicable_is_a_fifth_distinct_state_never_counted_as_passed() -> None:
    result = CheckResult("structure.altlocs_resolved", Status.NOT_APPLICABLE, "non applicable")
    others = [CheckResult("c", s, "m") for s in Status if s is not Status.NOT_APPLICABLE]
    assert len(set(Status)) == 5
    assert failures([result]) == []
    assert not_verified([result]) == []
    assert not_applicable([result, *others]) == [result]


# --- Audit selon la voie ----------------------------------------------------------------------


def test_the_route_is_a_mandatory_argument_of_the_audit() -> None:
    with pytest.raises(TypeError):
        audit(LEVEL0, [])  # type: ignore[call-arg]
    with pytest.raises(TypeError, match="InputRoute"):
        audit(LEVEL0, [], "sequence", FREE)  # type: ignore[arg-type]


@pytest.mark.parametrize("route", [InputRoute.SEQUENCE, InputRoute.CHEMICAL_STRUCTURE])
def test_structure_specific_controls_are_not_applicable_outside_structure_3d(
    route: InputRoute,
) -> None:
    results = {r.check_id: r for r in audit(LEVEL0, [], route, COMPLEX)}
    assert len(results) == len(requested(LEVEL0))
    for control_id in STRUCTURE_ONLY_IDS:
        result = results[control_id]
        assert result.status is Status.NOT_APPLICABLE
        assert result.message.endswith(f"non applicable ({INPUT_ROUTE_LABELS[route]})")
        assert result.details["voie"] == route.value
        assert result.details["voies_du_contrôle"] == "structure_3d"
        assert result.details["face_attendue"]
    others = [r for cid, r in results.items() if cid not in STRUCTURE_ONLY_IDS]
    assert all(r.status is Status.FAIL for r in others)


def test_an_applicable_unexecuted_control_stays_a_failure_in_the_sequence_route() -> None:
    """Jamais déduit d'un manque : un contrôle applicable absent reste `FAIL`."""
    results = {r.check_id: r for r in audit(LEVEL0, [], InputRoute.SEQUENCE, FREE)}
    assert results["inventory.cmap_terms"].status is Status.FAIL
    assert "demandé mais non exécuté" in results["inventory.cmap_terms"].message
    assert results["inventory.cmap_terms"].details["voie"] == "sequence"
    assert results["structure.chirality"].status is Status.FAIL


def test_in_the_structure_route_the_junctions_are_required() -> None:
    results = {r.check_id: r for r in audit(LEVEL0, [], InputRoute.STRUCTURE_3D, COMPLEX)}
    assert results["structure.junction_assessment"].status is Status.FAIL
    assert not not_applicable(results.values())


def test_a_result_produced_for_a_non_applicable_control_is_an_inconsistent_failure() -> None:
    produced = [_pass("structure.junction_assessment")]
    (result,) = [
        r
        for r in audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
        if r.check_id == "structure.junction_assessment"
    ]
    assert result.status is Status.FAIL
    assert "incohérent" in result.message
    assert "ne s'applique pas à la voie séquence" in result.message
    assert result.details["statut_produit"] == "pass"


@pytest.mark.parametrize(
    ("check_id", "route"),
    [
        ("structure.junction_assessment", InputRoute.STRUCTURE_3D),
        ("inventory.net_charge", InputRoute.SEQUENCE),
        ("structure.junction_assessment", InputRoute.SEQUENCE),
    ],
)
def test_a_produced_not_applicable_is_an_inconsistent_failure(
    check_id: str, route: InputRoute
) -> None:
    """Seul l'audit pose « non applicable » : un résultat produit dans cet état est refusé."""
    produced = [CheckResult(check_id, Status.NOT_APPLICABLE, "non applicable")]
    (result,) = [r for r in audit(LEVEL0, produced, route, FREE) if r.check_id == check_id]
    assert result.status is Status.FAIL
    assert "incohérent" in result.message
    assert result.details["statut_produit"] == "not_applicable"


# --- Verdict d'un niveau (précisions de Firas du 3 décembre 2026) ---------------------------


def _with(status: Status, check_id: str = "inventory.net_charge") -> list[CheckResult]:
    """Tous les contrôles applicables de la voie séquence en `PASS`, sauf `check_id`."""
    return [
        CheckResult(r.check_id, status, "m") if r.check_id == check_id else r
        for r in _all_pass(LEVEL0, InputRoute.SEQUENCE)
    ]


def test_a_level_is_reached_when_every_applicable_control_passes_and_counts_not_applicable() -> (
    None
):
    """Les non applicables ne bloquent pas, ne sont pas comptés réussis, et leur nombre est
    affiché."""
    verdict = level_verdict(
        LEVEL0, _all_pass(LEVEL0, InputRoute.SEQUENCE), InputRoute.SEQUENCE, FREE
    )
    assert verdict.reached
    assert not verdict.blocked
    # Deux contrôles propres à la voie structure 3D, un propre au complexe (M4.2b).
    assert verdict.counts[Status.NOT_APPLICABLE] == 3
    assert verdict.counts[Status.PASS] == len(requested(LEVEL0)) - 3
    assert verdict.applicable == verdict.counts[Status.PASS]
    assert set(verdict.counts) == set(Status)
    assert verdict.message.startswith("niveau 0 atteint (voie séquence, peptide libre)")
    assert "3 non applicable(s)" in verdict.message
    assert f"{verdict.applicable} contrôle(s) applicable(s) dont " in verdict.message


def test_a_warning_alone_reaches_the_level_and_is_counted_apart() -> None:
    """Règle : niveau atteint si et seulement si chaque contrôle applicable est `PASS` ou
    `WARN`. Le message compte les avertissements à part."""
    verdict = level_verdict(LEVEL0, _with(Status.WARN), InputRoute.SEQUENCE, FREE)
    assert verdict.reached
    assert not verdict.blocked
    assert verdict.counts[Status.WARN] == 1
    assert verdict.message.startswith("niveau 0 atteint (voie séquence, peptide libre)")
    assert "1 avertissement(s), 0 non vérifié(s), 0 échec(s)" in verdict.message
    assert "3 non applicable(s)" in verdict.message


def test_a_not_verified_alone_leaves_level_0_not_reached_without_blocking(
    tmp_path: Path,
) -> None:
    """`NOT_VERIFIED` seul : niveau 0 non atteint, sans blocage de l'étape ni de l'audit."""
    check: Check[str] = Check(
        "inventory.net_charge",
        "contrôle sans référence pour juger",
        lambda _: CheckResult("inventory.net_charge", Status.NOT_VERIFIED, "non vérifié"),
    )
    context = StageContext(config=PrepConfig(), workdir=tmp_path)
    run_stage(_Identity(), "x", context, [check])  # étape non bloquée : aucune exception
    produced = [
        *[r for r in _all_pass(LEVEL0, InputRoute.SEQUENCE) if r.check_id != check.check_id],
        *context.check_results[_Identity.name],
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert not verdict.reached
    assert not verdict.blocked, "l'audit ne bloque pas : aucun échec"
    assert verdict.counts[Status.NOT_VERIFIED] == 1
    assert verdict.counts[Status.FAIL] == 0
    assert verdict.message.startswith(
        "niveau 0 non atteint, sans blocage de l'étape ni de l'audit (voie séquence, peptide libre)"
    )
    assert "0 avertissement(s), 1 non vérifié(s), 0 échec(s)" in verdict.message


def test_a_failure_leaves_the_level_not_reached_and_blocked() -> None:
    verdict = level_verdict(LEVEL0, _with(Status.FAIL), InputRoute.SEQUENCE, FREE)
    assert not verdict.reached
    assert verdict.blocked
    assert verdict.message.startswith("niveau 0 non atteint, audit bloqué par 1 échec(s)")


def test_the_same_results_in_the_structure_route_do_not_reach_the_level() -> None:
    produced = _all_pass(LEVEL0, InputRoute.SEQUENCE)
    verdict = level_verdict(LEVEL0, produced, InputRoute.STRUCTURE_3D, FREE)
    assert not verdict.reached
    assert verdict.counts[Status.NOT_APPLICABLE] == 1, "interface : complexe seul"
    assert verdict.counts[Status.FAIL] == 2
    assert verdict.message.startswith("niveau 0 non atteint, audit bloqué par 2 échec(s)")
    assert "(voie structure 3D, peptide libre)" in verdict.message
    assert "1 non applicable(s)" in verdict.message


def test_today_no_level_is_reached_without_results() -> None:
    for level in ValidationLevel:
        for route in InputRoute:
            verdict = level_verdict(level, [], route, FREE)
            assert not verdict.reached
            assert sum(verdict.counts.values()) == len(requested(level))


# --- run_stage n'émet jamais NOT_APPLICABLE ---------------------------------------------------


class _Identity:
    name = "identité"

    def run(self, data: str, context: StageContext) -> str:
        return data


def test_run_stage_refuses_a_not_applicable_from_a_stage_check(tmp_path: Path) -> None:
    check: Check[str] = Check(
        "structure.altlocs_resolved",
        "contrôle qui se déclare non applicable",
        lambda _: CheckResult("structure.altlocs_resolved", Status.NOT_APPLICABLE, "n/a"),
    )
    context = StageContext(config=PrepConfig(), workdir=tmp_path)
    with pytest.raises(QualityCheckError, match="réservé à l'audit"):
        run_stage(_Identity(), "x", context, [check])


def test_a_level_without_any_applicable_control_is_never_reached(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Garde : un niveau dont tous les contrôles sont non applicables n'est pas « atteint »
    (aucun contrôle réussi ne le porte). Catalogue réduit pour l'occasion."""
    import pepforge.checks.levels as levels

    reduced = tuple(c for c in CONTROLS if c.control_id in STRUCTURE_ONLY_IDS)
    monkeypatch.setattr(levels, "CONTROLS", reduced)
    verdict = level_verdict(LEVEL0, [], InputRoute.SEQUENCE, FREE)
    assert verdict.counts[Status.NOT_APPLICABLE] == 2
    assert verdict.applicable == 0
    assert not verdict.reached
    assert verdict.message.startswith("niveau 0 non atteint : aucun contrôle applicable")


# --- Constats de la revue de code (/code-review high, 3 décembre 2026) ------------------------


def test_both_inputs_set_after_construction_are_still_refused() -> None:
    config = PrepConfig(sequence="RGD")
    config.input_structure = "x.cif"
    with pytest.raises(ConfigurationError, match="règle provisoire"):
        config.input_route()
    with pytest.raises(ConfigurationError, match="règle provisoire"):
        config.to_dict()


def test_two_results_for_one_control_are_an_inconsistent_failure_never_the_last_one() -> None:
    produced = [
        *_all_pass(LEVEL0, InputRoute.STRUCTURE_3D),
        CheckResult("structure.junction_assessment", Status.NOT_VERIFIED, "non vérifié"),
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.STRUCTURE_3D, FREE)
    (result,) = [r for r in verdict.results if r.check_id == "structure.junction_assessment"]
    assert result.status is Status.FAIL
    assert "2 résultats produits pour ce contrôle (pass, not_verified)" in result.message
    assert not verdict.reached


def test_results_outside_the_catalogue_are_counted_but_do_not_decide() -> None:
    produced = [
        *_all_pass(LEVEL0, InputRoute.SEQUENCE),
        CheckResult("protonation.his_tautomer", Status.WARN, "à relire"),
        _pass("peptide.non_empty"),
        CheckResult("peptide.termini", Status.FAIL, "extrémité incohérente"),
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert verdict.reached
    assert not verdict.blocked
    assert verdict.stage_failures == 1
    assert [r.check_id for r in verdict.outside_catalogue] == [
        "protonation.his_tautomer",
        "peptide.non_empty",
        "peptide.termini",
    ]
    assert (
        "3 résultat(s) hors catalogue, non pris en compte, dont 1 échec(s) et 1 autre(s) "
        "non réussi(s)" in verdict.message
    )
    assert len(verdict.results) == len(requested(LEVEL0))


def test_a_failure_outside_the_catalogue_heads_the_audit_with_its_mention() -> None:
    produced = [
        _pass("inventory.net_charge"),
        CheckResult("protonation.his_tautomer", Status.WARN, "à relire"),
        CheckResult("peptide.termini", Status.FAIL, "extrémité incohérente", details={"k": "v"}),
    ]
    results = audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    head = results[0]
    assert head.check_id == "peptide.termini"
    assert head.status is Status.FAIL
    assert head.message == (
        "extrémité incohérente — hors catalogue, non pris en compte dans le verdict"
    )
    assert head.details[OUTSIDE_CATALOGUE_DETAIL] == OUTSIDE_CATALOGUE_NOTE
    assert head.details["k"] == "v"
    assert len(results) == len(requested(LEVEL0)) + 1, "seul le FAIL hors catalogue s'ajoute"
    assert "protonation.his_tautomer" not in {r.check_id for r in results}


def test_the_verdict_cannot_contradict_its_results() -> None:
    verdict = level_verdict(LEVEL0, [], InputRoute.SEQUENCE, FREE)
    with pytest.raises(TypeError):
        verdict.counts[Status.PASS] = 99  # type: ignore[index]
    assert not verdict.reached


def test_a_missing_route_is_a_configuration_error_not_a_python_trace() -> None:
    route = PrepConfig().input_route()
    with pytest.raises(ConfigurationError, match="voie d'entrée absente"):
        audit(LEVEL0, [], route, FREE)  # type: ignore[arg-type]
    with pytest.raises(ConfigurationError, match="voie d'entrée absente"):
        level_verdict(LEVEL0, [], route, FREE)  # type: ignore[arg-type]


def test_unavailable_controls_can_be_filtered_by_route() -> None:
    """Depuis M4.2b, aucun contrôle de niveau 0 propre à une voie n'est indisponible ; le
    filtre par objectif retire l'interface peptide–récepteur (étape 12) d'un peptide libre."""
    sequence = {c.control_id for c in unavailable(LEVEL0, InputRoute.SEQUENCE)}
    structure = {c.control_id for c in unavailable(LEVEL0, InputRoute.STRUCTURE_3D)}
    assert sequence == structure == {c.control_id for c in unavailable(LEVEL0)}
    free = {c.control_id for c in unavailable(LEVEL0, InputRoute.SEQUENCE, FREE)}
    complex_ = {c.control_id for c in unavailable(LEVEL0, InputRoute.SEQUENCE, COMPLEX)}
    assert complex_ - free == {"structure.clashes_interface"}
    level4 = ValidationLevel.EXPERIMENTAL_AGREEMENT
    assert "experiment.affinity" not in {c.control_id for c in unavailable(level4, goal=FREE)}
    assert "experiment.affinity" in {c.control_id for c in unavailable(level4, goal=COMPLEX)}
    with pytest.raises(TypeError):
        unavailable(LEVEL0, goal="free_peptide")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        unavailable(LEVEL0, "sequence")  # type: ignore[arg-type]


# --- Revue de code du différentiel (/code-review high, 3 décembre 2026) -----------------------


def test_a_stage_stopped_outside_the_verdict_is_never_reported_as_unblocked() -> None:
    """Un `NOT_VERIFIED` du catalogue et un `FAIL` hors catalogue (étape arrêtée) : le message
    ne dit jamais « sans blocage de l'étape »."""
    produced = [
        *_with(Status.NOT_VERIFIED),
        CheckResult("peptide.termini", Status.FAIL, "extrémité incohérente"),
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert not verdict.reached
    assert not verdict.blocked
    assert verdict.stage_failures == 1
    assert verdict.message.startswith(
        "niveau 0 non atteint, audit sans échec, mais étape arrêtée par 1 échec(s) hors verdict"
    )


def test_a_failure_of_a_control_above_the_requested_level_heads_the_audit() -> None:
    produced = [CheckResult("torsion.profile_vs_quantum", Status.FAIL, "profil divergent")]
    results = audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert results[0].check_id == "torsion.profile_vs_quantum"
    assert results[0].message == f"profil divergent — {OUTSIDE_LEVEL_NOTE}"
    assert results[0].details[OUTSIDE_CATALOGUE_DETAIL] == OUTSIDE_LEVEL_NOTE
    verdict = level_verdict(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert [r.check_id for r in verdict.outside_level] == ["torsion.profile_vs_quantum"]
    assert verdict.stage_failures == 1
    assert "1 résultat(s) d'un niveau non demandé, non pris en compte" in verdict.message
    assert len(verdict.results) == len(requested(LEVEL0))


def test_a_not_applicable_produced_outside_the_catalogue_is_an_inconsistent_heading_failure() -> (
    None
):
    produced = [CheckResult("protonation.x", Status.NOT_APPLICABLE, "n/a")]
    head = audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)[0]
    assert head.check_id == "protonation.x"
    assert head.status is Status.FAIL
    assert head.message.startswith("incohérent, « non applicable » rendu hors de l'audit")
    assert head.message.endswith(OUTSIDE_CATALOGUE_NOTE)
    assert head.details["statut_produit"] == "not_applicable"
