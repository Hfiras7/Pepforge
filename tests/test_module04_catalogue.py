"""Module 4, M4.4 : entrée au catalogue des contrôles d'étape et attente des `inventory.*`.

Arbitrages de Firas du 3 décembre 2026 : Q-M44-1 (les quatre `peptide.*` et les six
`protonation.*` au niveau 0, toutes voies et tous objectifs, chacun avec sa face attendue) ;
carte de 13 h 47 UTC (les huit `inventory.*` restent au catalogue, « pas encore implémenté
(7) », l'étape 7 relisant les fichiers produits).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, cast

import pytest

from pepforge.checks import Check, CheckResult, Status, audit, level_verdict, run_checks
from pepforge.checks.levels import ALL_GOALS, ALL_ROUTES, CONTROLS
from pepforge.checks.peptide_checks import PEPTIDE_CHECKS
from pepforge.checks.protonation_checks import PROTONATION_CHECKS
from pepforge.config import InputRoute, PrepConfig, SimulationGoal, ValidationLevel
from pepforge.core.peptide import Peptide
from pepforge.exceptions import ConfigurationError
from pepforge.io.sequence import SequenceNotation, parse_sequence
from pepforge.pipeline import ProtonationStage, StageContext, run_stage
from pepforge.report.journal import Journal

LEVEL0 = ValidationLevel.FILE_CONFORMITY
FREE = SimulationGoal.FREE_PEPTIDE
STAGE_CHECKS: tuple[Check[Any], ...] = (*PEPTIDE_CHECKS, *PROTONATION_CHECKS)
STAGE_IDS = tuple(c.check_id for c in STAGE_CHECKS)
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
    """Chaque contrôle d'étape déclare l'item de son entrée au catalogue, jamais aucun
    (constat de la revue de code de M4.4 : `peptide.non_empty` n'en déclarait pas)."""
    for check in STAGE_CHECKS:
        assert check.checklist_item is not None, check.check_id
        assert BY_ID[check.check_id].checklist_item == check.checklist_item, check.check_id


def test_an_empty_peptide_failure_carries_its_checklist_item() -> None:
    (check,) = [c for c in PEPTIDE_CHECKS if c.check_id == "peptide.non_empty"]
    # Un `Peptide` vide ne se construit pas (`core`) : le contrôle ne lit que sa longueur.
    result = check(cast(Peptide, ()))
    assert result.status is Status.FAIL
    assert result.checklist_item == BY_ID["peptide.non_empty"].checklist_item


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


def test_inventory_comparisons_are_available_since_m72b() -> None:
    """M4.4 les laissait « pas encore implémenté (7) » ; depuis M7.2b (Q-M7.2b.0-9), ils sont
    disponibles : sans résultat produit, l'audit les rend « demandé mais non exécuté »."""
    inventory = [c for c in CONTROLS if c.control_id.startswith("inventory.")]
    assert len(inventory) == 8
    results = {r.check_id: r for r in audit(LEVEL0, [], InputRoute.SEQUENCE, FREE)}
    for control in inventory:
        assert control.available and control.pending_step is None
        assert results[control.control_id].status is Status.FAIL
        assert "demandé mais non exécuté" in results[control.control_id].message


def test_a_stage_already_run_in_the_context_is_refused_not_overwritten(tmp_path: Path) -> None:
    """Revue de code de M4.4 : la protonation d'une seconde chaîne dans le même contexte
    remplaçait en silence les résultats de la première ; elle est refusée avant de tourner."""
    config = PrepConfig(sequence="CA", sequence_notation="one_letter", ph=7.0, goal=FREE)
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    first = parse_sequence("CA", notation=SequenceNotation.ONE_LETTER)
    run_stage(ProtonationStage(), first, context, PROTONATION_CHECKS)
    kept = list(context.check_results["normalize.protonation"])
    second = parse_sequence("AG", notation=SequenceNotation.ONE_LETTER)
    with pytest.raises(ConfigurationError, match="déjà exécutée dans ce contexte"):
        run_stage(ProtonationStage(), second, context, PROTONATION_CHECKS)
    assert context.check_results["normalize.protonation"] == kept


def test_two_peptides_audited_together_fail_closed_until_step_12() -> None:
    """Limitation du bilan : deux peptides (complexe, chaîne scindée) donnent deux résultats
    pour un même contrôle d'étape ; l'audit les rend `FAIL` « incohérent » (échec fermé, jamais
    un réussi) tant que la fusion par chaîne n'est pas conçue (étape 12)."""
    peptides = [parse_sequence(s, notation=SequenceNotation.ONE_LETTER) for s in ("AG", "GA")]
    produced = [r for p in peptides for r in run_checks(PEPTIDE_CHECKS, p)]
    (result,) = [
        r
        for r in audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
        if r.check_id == "peptide.non_empty"
    ]
    assert result.status is Status.FAIL and "incohérent" in result.message
