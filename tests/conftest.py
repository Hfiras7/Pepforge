"""Options de pytest propres à PepForge.

Tests `external` (outils lancés pour de vrai : psfgen, NAMD) : **exclus par défaut**
(arbitrage de Firas, 9 décembre 2026, Q-M7.0-7), rapportés « sautés » avec leur raison ;
ils ne tournent qu'avec le drapeau explicite `--run-external`.
"""

from __future__ import annotations

import pytest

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
