"""Contrôles de la sortie de `StructureInputStage` (module 4, étape M4.1).

Ces contrôles vivent dans `pipeline` et non dans `checks` : ils lisent les statuts
géométriques de `pepforge.io` (`not_assessable`), que `checks` n'a pas le droit
d'importer. La matrice de dépendances reste inchangée (arbitrage Q-M4-2 de Firas,
2 décembre 2026). Le résultat produit est un `CheckResult` ordinaire, que
`pepforge.checks.levels.audit` pèse selon le niveau demandé.

Règle (arbitrage Q-M4-3) : une jonction dont une mesure n'a aucune référence publiée
(HYP, MSE, N-méthylés, aza-β³) n'est jamais déclarée réussie. Le contrôle rend
« non vérifié » ; l'audit en fait un échec à partir du niveau 2, sauf décision
explicite et justifiée dans `structure_selection.accept_not_assessable`. Les groupes
terminaux (`terminal_cap`) ne sont pas concernés : ils relèvent du contrôle des
extrémités (M4.2).
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping

from pepforge.checks.base import Check, CheckResult, Status
from pepforge.checks.levels import UNDECIDED_DETAIL
from pepforge.io.peptide_extraction import Junction
from pepforge.pipeline.stages import StructureInput, unassessed_junctions

JUNCTION_ASSESSMENT = "structure.junction_assessment"
_ITEM = "structure.junction_geometry"


def assess_junctions(junctions: Iterable[Junction], accepted: Mapping[str, str]) -> CheckResult:
    """Résultat de `structure.junction_assessment` pour des jonctions et des décisions.

    `PASS` si chaque jonction est jugée ; sinon `NOT_VERIFIED`, avec les jonctions non
    jugées, celles qui ont une décision (et sa justification) et celles qui n'en ont pas.
    """
    unassessed = unassessed_junctions(junctions)
    if not unassessed:
        return CheckResult(
            JUNCTION_ASSESSMENT,
            Status.PASS,
            "chaque jonction est jugée contre une référence publiée",
            checklist_item=_ITEM,
        )
    decided = [label for label in unassessed if label in accepted]
    undecided = [label for label in unassessed if label not in accepted]
    details = {
        "non_jugées": "; ".join(unassessed),
        "acceptées_par_décision": "; ".join(decided),
        UNDECIDED_DETAIL: "; ".join(undecided),
    }
    details.update({f"justification {label}": accepted[label] for label in decided})
    return CheckResult(
        JUNCTION_ASSESSMENT,
        Status.NOT_VERIFIED,
        f"{len(unassessed)} jonction(s) sans référence publiée, non vérifiée(s) : "
        + ", ".join(unassessed)
        + (f" ; décision explicite pour {len(decided)}" if decided else ""),
        checklist_item=_ITEM,
        details=details,
    )


def _junction_assessment(output: StructureInput) -> CheckResult:
    junctions = (j for result in output.results.values() for j in result.report.junctions)
    return assess_junctions(junctions, output.accepted_not_assessable)


STRUCTURE_INPUT_CHECKS: tuple[Check[StructureInput], ...] = (
    Check(
        JUNCTION_ASSESSMENT,
        "chaque jonction jugée contre une référence publiée (non vérifiée sinon)",
        _junction_assessment,
        checklist_item=_ITEM,
    ),
)
"""Contrôles à passer à `run_stage` avec `StructureInputStage`."""
