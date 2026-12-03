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
from pepforge.io.junction_geometry import BackboneKind
from pepforge.io.peptide_extraction import Junction
from pepforge.pipeline.stages import StructureInput, unassessed_junctions

JUNCTION_ASSESSMENT = "structure.junction_assessment"
_ITEM = "structure.junction_geometry"

JUDGING_STEPS: dict[BackboneKind, str] = {
    BackboneKind.ALPHA_DECLARED_IMIDE: (
        "aucune étape : pas de référence publiée (HYP), décision explicite seulement"
    ),
    BackboneKind.UNKNOWN: (
        "résidu non standard : 11D s'il s'agit d'un aza-β³ (dérivation quantique ; reconnu "
        "par la bibliothèque à l'étape 11), sinon aucune étape (MSE, N-méthylés, "
        "D-acides aminés, autres résidus modifiés) : décision explicite seulement"
    ),
}

STANDARD_BACKBONE_STEP = (
    "aucune étape : squelette standard sans référence publiée pour cette mesure "
    "(par exemple ω tordu devant PRO, références séparées trans et cis), "
    "décision explicite seulement"
)
"""Cas d'une jonction non jugée entre deux squelettes standards : l'étape A ne donne
aucune référence pour une mesure d'une jonction tordue quand la classe n'a que des
références séparées trans et cis (`structure_geometry.yaml`)."""
"""Étape capable de juger une jonction non jugée, selon le squelette des résidus qui la
privent de référence (arbitrage de Firas du 3 décembre 2026). Le squelette est lu dans la
bibliothèque, jamais deviné d'après le nom : tant que la bibliothèque aza-β³ n'existe pas
(étape 11), un aza-β³ n'est pas distinguable des autres résidus non standards, d'où une
seule entrée `UNKNOWN` qui nomme les deux cas."""


def judging_step(junction: Junction) -> str:
    """Étape capable de juger une jonction `not_assessable` (texte de `JUDGING_STEPS`)."""
    geometry = junction.geometry
    kinds = () if geometry is None else geometry.backbone
    steps = [JUDGING_STEPS[kind] for kind in kinds if kind in JUDGING_STEPS]
    if not steps:
        return STANDARD_BACKBONE_STEP
    return " / ".join(dict.fromkeys(steps))


def assess_junctions(junctions: Iterable[Junction], accepted: Mapping[str, str]) -> CheckResult:
    """Résultat de `structure.junction_assessment` pour des jonctions et des décisions.

    `PASS` si chaque jonction est jugée ; sinon `NOT_VERIFIED`, avec les jonctions non
    jugées, celles qui ont une décision (et sa justification) et celles qui n'en ont pas.
    """
    junctions = list(junctions)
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
    by_label = {junction.label(): junction for junction in junctions}
    details.update({f"jugeable par {label}": judging_step(by_label[label]) for label in unassessed})
    return CheckResult(
        JUNCTION_ASSESSMENT,
        Status.NOT_VERIFIED,
        f"{len(unassessed)} jonction(s) sans référence publiée, non vérifiée(s) : "
        + ", ".join(unassessed)
        + (f" ; décision explicite pour {len(decided)}" if decided else "")
        + " ; étape capable de les juger : "
        + " ; ".join(f"{label} → {details[f'jugeable par {label}']}" for label in unassessed),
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
