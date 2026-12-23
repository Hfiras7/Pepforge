"""Contrat d'une étape du pipeline et exécution contrôlée.

Chaque étape est un composant remplaçable qui transforme une entrée typée en
une sortie typée (`Stage[InT, OutT]`). `run_stage` l'exécute toujours de la
même façon :

1. exécution de l'étape ;
2. exécution de tous les contrôles déclarés pour sa sortie ;
3. conservation des résultats dans le contexte (pour le rapport) ;
4. arrêt par `QualityCheckError` si un contrôle est en échec. Un résultat « non
   vérifié » (`Status.NOT_VERIFIED`) n'arrête pas l'étape : il est journalisé, et son
   poids selon le niveau demandé relève de `pepforge.checks.levels.audit`. Un résultat
   « non applicable » (`Status.NOT_APPLICABLE`) rendu par un contrôle d'étape est refusé
   comme un échec : seul l'audit pose cet état, à partir de la voie d'entrée (M4.2a).

Garde (M7.2a.1, arbitrage de Firas du 15 décembre 2026) : une sortie qui porte ses propres
résultats (`JudgedOutput`, ainsi `TopologyOutput`) doit les voir **tous** jugés par les
contrôles passés à `run_stage`. Un résultat produit sans contrôle correspondant (par exemple
`energy.single_point` au niveau 1 avec les seuls `TOPOLOGY_CHECKS`) arrête l'étape par
`ConfigurationError`, avant tout enregistrement : l'audit rend alors les contrôles de l'étape
« demandé mais non exécuté », jamais un résultat produit puis perdu en silence.

Une étape ne connaît ni l'étape précédente ni la suivante : seuls les types
échangés les relient. C'est ce qui permet de modifier ou remplacer un module
sans toucher aux autres.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol, TypeVar, runtime_checkable

from pepforge.checks.base import Check, CheckResult, Status, failures, run_checks
from pepforge.config import PrepConfig
from pepforge.exceptions import ConfigurationError, QualityCheckError
from pepforge.report.journal import Journal

InT = TypeVar("InT", contravariant=True)
OutT = TypeVar("OutT", covariant=True)
In = TypeVar("In")
Out = TypeVar("Out")


@dataclass
class StageContext:
    """État partagé entre les étapes d'une préparation."""

    config: PrepConfig
    workdir: Path
    journal: Journal = field(default_factory=Journal)
    check_results: dict[str, list[CheckResult]] = field(default_factory=dict)
    """Nom d'étape → résultats de ses contrôles, dans l'ordre d'exécution."""


@runtime_checkable
class JudgedOutput(Protocol):
    """Sortie d'étape qui porte elle-même ses résultats de contrôle (`TopologyOutput`),
    déclarés par `stage_results` : un choix explicite, jamais déduit d'un attribut homonyme."""

    @property
    def stage_results(self) -> tuple[CheckResult, ...]: ...


RAW_VERDICT_MENTION = (
    "verdict brut de l'outil, avant toute exception versionnée : le verdict retenu est celui du "
    "contrôle {control}, dont les détails nomment l'exception appliquée, s'il y en a une "
    "(arbitrage de Firas du 23 décembre 2026, Q-M10.0-4 (a))"
)
"""Mention écrite à côté du verdict brut d'un lancement, dans le journal (Q-M10.0-4 (a)).

Le journal reste le relevé brut de ce que l'outil a dit : un `FAIL unexpected_warning` sur une
ligne de l'eau TIP3 y reste tel quel. La mention renvoie au contrôle qui juge ce lancement, et
c'est le rapport qui présente le verdict retenu après l'exception, en la nommant
(`pipeline.preparation`).
"""


def raw_verdict_mention(control: str, raw_status: str) -> dict[str, str]:
    """Paramètres de journal qui renvoient un verdict brut au contrôle qui le juge.

    `raw_status` est l'issue brute rendue par l'outil (`PASS`, `FAIL`, `SKIPPED`), écrite à part
    pour que le rapport ne la relise jamais dans le texte du verdict.
    """
    return {
        "control": control,
        "verdict_status": raw_status,
        "verdict_note": RAW_VERDICT_MENTION.format(control=control),
    }


def unjudged_results(output: object, checks: Sequence[Check[Out]]) -> list[str]:
    """Identifiants des résultats portés par la sortie et qu'aucun contrôle ne juge."""
    if not isinstance(output, JudgedOutput):
        return []
    judged = {check.check_id for check in checks}
    return [r.check_id for r in output.stage_results if r.check_id not in judged]


@runtime_checkable
class Stage(Protocol[InT, OutT]):
    """Étape du pipeline : une entrée typée, une sortie typée, aucun effet caché."""

    name: str

    def run(self, data: InT, context: StageContext) -> OutT:
        """Produit la sortie de l'étape. Toute modification de structure est journalisée."""
        ...


def run_stage(
    stage: Stage[In, Out],
    data: In,
    context: StageContext,
    checks: Sequence[Check[Out]] = (),
) -> Out:
    """Exécute une étape puis ses contrôles ; lève `QualityCheckError` en cas d'échec.

    Une étape déjà exécutée dans ce contexte est refusée (`ConfigurationError`) avant de
    tourner : ses premiers résultats seraient sinon remplacés en silence, et un avertissement
    ou un « non vérifié » d'une chaîne disparaîtrait de l'audit (revue de code de M4.4 : les
    contrôles d'étape décident désormais du verdict). Plusieurs chaînes passent chacune par
    leur propre contexte."""
    if stage.name in context.check_results:
        raise ConfigurationError(
            f"étape {stage.name!r} déjà exécutée dans ce contexte : ses résultats de contrôle "
            "seraient remplacés en silence ; une chaîne par contexte"
        )
    output = stage.run(data, context)
    unjudged = unjudged_results(output, checks)
    if unjudged:
        raise ConfigurationError(
            f"étape {stage.name!r} : résultat(s) produit(s) sans contrôle passé à run_stage "
            f"({', '.join(unjudged)}) ; aucun résultat retenu, l'audit les rendra « demandé "
            "mais non exécuté » (contrôles du niveau demandé : `stage_checks(level)` pour la "
            "topologie NAMD)"
        )
    results = run_checks(checks, output)
    context.check_results[stage.name] = results
    warnings = [r.check_id for r in results if r.status is Status.WARN]
    unverified = [r.check_id for r in results if r.status is Status.NOT_VERIFIED]
    context.journal.record(
        "stage_completed",
        "fin d'étape et contrôles associés",
        stage=stage.name,
        checks=len(results),
        warnings=warnings,
        not_verified=unverified,
    )
    failed = [f"{r.check_id} : {r.message}" for r in failures(results)]
    failed += [
        f"{r.check_id} : « non applicable » rendu par un contrôle d'étape, état réservé à "
        "l'audit des niveaux (incohérent)"
        for r in results
        if r.status is Status.NOT_APPLICABLE
    ]
    if failed:
        raise QualityCheckError(stage.name, failed)
    return output
