"""Contrôles qualité exécutés à la sortie de chaque étape du pipeline.

Un contrôle est une fonction pure : il reçoit la sortie d'une étape et retourne
un `CheckResult`. Il ne modifie rien et n'appelle aucun outil externe. La
décision de bloquer le pipeline revient à `pepforge.pipeline`, qui lève
`QualityCheckError` dès qu'un résultat est en échec (`Status.FAIL`).

Les contrôles reprennent la liste de `docs/04-checklist-qualite.md` : chaque
contrôle porte l'identifiant de l'item qu'il couvre (`checklist_item`).
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Generic, TypeVar

T_contra = TypeVar("T_contra", contravariant=True)


class Status(StrEnum):
    """Issue d'un contrôle."""

    PASS = "pass"
    """Contrôle satisfait."""

    WARN = "warn"
    """Point à relire par l'utilisateur, non bloquant (ex. extrémité par défaut)."""

    FAIL = "fail"
    """Contrôle en échec : le pipeline s'arrête."""

    NOT_VERIFIED = "not_verified"
    """Contrôle **exécuté** qui n'a rien pu juger, faute de référence publiée (jonction
    `not_assessable`, par exemple). Distinct de `WARN` et jamais compté comme réussi :
    l'interface montre trois états, réussi, échoué et non vérifié (sections 18.9 et 21).
    Il ne bloque pas l'étape à lui seul ; son poids selon le niveau demandé est appliqué
    par `pepforge.checks.levels.audit`. Un contrôle **non exécuté** reste un `FAIL`
    (règle inchangée, arbitrage Q-M4-1 de Firas, 2 décembre 2026)."""

    NOT_APPLICABLE = "not_applicable"
    """Contrôle du catalogue qui ne s'applique pas à la voie d'entrée de la préparation
    (`pepforge.config.InputRoute`), par exemple les jonctions d'une structure importée pour une
    préparation partie d'une séquence (module 4, M4.2a). Distinct des quatre autres états et
    **jamais compté comme réussi** ; il ne bloque pas le niveau, et son nombre est toujours
    affiché dans le verdict (`pepforge.checks.levels.level_verdict`). Seul
    `pepforge.checks.levels.audit` le pose, à partir de la voie lue dans la configuration et du
    champ `Control.routes` : il ne se déduit jamais de l'absence d'un résultat, et un contrôle
    d'étape qui le rendrait est refusé par `pepforge.pipeline.run_stage`."""


@dataclass(frozen=True)
class CheckResult:
    """Résultat d'un contrôle, conservé dans le rapport de préparation."""

    check_id: str
    status: Status
    message: str
    checklist_item: str | None = None
    """Référence à l'item de `docs/04-checklist-qualite.md` couvert, s'il y en a un."""

    details: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class Check(Generic[T_contra]):
    """Contrôle nommé, applicable à la sortie d'un type d'étape donné."""

    check_id: str
    description: str
    function: Callable[[T_contra], CheckResult]
    checklist_item: str | None = None

    def __call__(self, subject: T_contra) -> CheckResult:
        return self.function(subject)


def run_checks(checks: Iterable[Check[T_contra]], subject: T_contra) -> list[CheckResult]:
    """Exécute tous les contrôles, sans s'arrêter au premier échec."""
    return [check(subject) for check in checks]


def failures(results: Iterable[CheckResult]) -> list[CheckResult]:
    """Résultats en échec, dans l'ordre d'exécution."""
    return [result for result in results if result.status is Status.FAIL]


def not_verified(results: Iterable[CheckResult]) -> list[CheckResult]:
    """Résultats « non vérifié », dans l'ordre d'exécution : jamais comptés comme réussis."""
    return [result for result in results if result.status is Status.NOT_VERIFIED]


def not_applicable(results: Iterable[CheckResult]) -> list[CheckResult]:
    """Résultats « non applicable », dans l'ordre : jamais comptés comme réussis."""
    return [result for result in results if result.status is Status.NOT_APPLICABLE]
