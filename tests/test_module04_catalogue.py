"""Module 4, M4.4 : entrée au catalogue des contrôles d'étape et attente des `inventory.*`.

Arbitrages de Firas du 3 décembre 2026 : Q-M44-1 (les quatre `peptide.*` et les six
`protonation.*` au niveau 0, toutes voies et tous objectifs, chacun avec sa face attendue) ;
carte de 13 h 47 UTC (les huit `inventory.*` restent au catalogue, « pas encore implémenté
(7) », l'étape 7 relisant les fichiers produits).
"""

from __future__ import annotations

import pytest

from pepforge.checks import CheckResult, Status, audit, level_verdict
from pepforge.checks.levels import ALL_GOALS, ALL_ROUTES, CONTROLS
from pepforge.checks.peptide_checks import PEPTIDE_CHECKS
from pepforge.checks.protonation_checks import PROTONATION_CHECKS
from pepforge.config import InputRoute, SimulationGoal, ValidationLevel

LEVEL0 = ValidationLevel.FILE_CONFORMITY
FREE = SimulationGoal.FREE_PEPTIDE
STAGE_IDS = tuple(c.check_id for c in (*PEPTIDE_CHECKS, *PROTONATION_CHECKS))
BY_ID = {c.control_id: c for c in CONTROLS}


def test_ten_stage_checks_enter_the_catalogue() -> None:
    assert len(STAGE_IDS) == 10
    assert set(STAGE_IDS) <= set(BY_ID)


@pytest.mark.parametrize("check_id", STAGE_IDS)
def test_each_stage_control_is_level_0_everywhere_with_its_face(check_id: str) -> None:
    control = BY_ID[check_id]
    assert control.level is LEVEL0
    assert control.available
    assert control.routes == ALL_ROUTES and control.goals == ALL_GOALS
    assert control.expected_face.strip()


def test_stage_checklist_items_match_the_catalogue() -> None:
    for check in (*PEPTIDE_CHECKS, *PROTONATION_CHECKS):
        if check.checklist_item is not None:
            assert BY_ID[check.check_id].checklist_item == check.checklist_item


def test_a_protonation_failure_now_decides_the_verdict() -> None:
    """Avant M4.4, ce `FAIL` était compté « hors catalogue, non pris en compte » ; il bloque
    désormais l'audit du niveau 0."""
    produced = [CheckResult("protonation.net_charge", Status.FAIL, "charge non entière")]
    verdict = level_verdict(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
    assert verdict.blocked
    assert not verdict.outside_catalogue
    (result,) = [r for r in verdict.results if r.check_id == "protonation.net_charge"]
    assert result.message == "charge non entière"


def test_an_unexecuted_stage_control_is_requested_but_not_executed() -> None:
    results = {r.check_id: r for r in audit(LEVEL0, [], InputRoute.STRUCTURE_3D, FREE)}
    for check_id in STAGE_IDS:
        assert results[check_id].status is Status.FAIL
        assert "demandé mais non exécuté" in results[check_id].message


def test_inventory_comparisons_wait_for_step_7() -> None:
    inventory = [c for c in CONTROLS if c.control_id.startswith("inventory.")]
    assert len(inventory) == 8
    results = {r.check_id: r for r in audit(LEVEL0, [], InputRoute.SEQUENCE, FREE)}
    for control in inventory:
        assert not control.available and control.pending_step == "7"
        assert results[control.control_id].message.endswith(
            "pas encore implémenté dans PepForge (7)"
        )
