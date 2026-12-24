"""Options de pytest propres à PepForge.

Tests `external` (outils lancés pour de vrai : psfgen, NAMD) : **exclus par défaut**
(arbitrage de Firas, 9 décembre 2026, Q-M7.0-7), rapportés « sautés » avec leur raison ;
ils ne tournent qu'avec le drapeau explicite `--run-external`.

Réécriture d'assertions de `tests/contracts.py` (décision de Firas du 24 décembre 2026,
14 h 12 UTC, point 2) : pytest ne réécrit de lui-même que les modules de test et les
`conftest.py`. Un module d'aide comme `contracts` garde des `assert` nus, que l'interpréteur
retire sous `python -O` ou `PYTHONOPTIMIZE` : ses fonctions de contrat passeraient alors sans
rien vérifier, alors que la règle 7 du projet en fait le mécanisme qui vérifie chaque
implémentation d'interface. Il est donc déclaré ici, sous son nom d'import réel (les tests
l'importent par `from contracts import …`), avant qu'aucun module de test ne l'importe.
Démonstration : `tests/test_interfaces.py`, test lancé dans un sous-processus où
`PYTHONOPTIMIZE=1` ; c'est le seul test qui le fasse. La suite n'est pas lancée sous
`-O` ni sous `PYTHONOPTIMIZE`, sauf une fois le 24 décembre 2026, pour le relevé demandé
par Firas.
"""

from __future__ import annotations

import pytest

pytest.register_assert_rewrite("contracts")

EXTERNAL_SKIP_REASON = (
    "test external exclu par défaut (outil externe lancé) : relancer avec --run-external"
)


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--run-external",
        action="store_true",
        default=False,
        help="lance aussi les tests marqués external (psfgen, NAMD)",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    if config.getoption("--run-external"):
        return
    skip = pytest.mark.skip(reason=EXTERNAL_SKIP_REASON)
    for item in items:
        if "external" in item.keywords:
            item.add_marker(skip)
