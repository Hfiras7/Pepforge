"""Garde commune des scripts de validation dont un verdict dépend d'une assertion.

Décision de Firas du 24 décembre 2026 (18 h 07 UTC), point 1 : sous `python -O` (ou
`PYTHONOPTIMIZE`), l'interpréteur n'exécute aucune instruction `assert`. Un script de
validation qui en porte — ou qui en importe, comme `module06_charmm36m.py` avec les fonctions
de contrat de `tests/contracts.py` — écrirait alors un verdict sans que ces vérifications aient
eu lieu, exactement le succès silencieux que l'architecture interdit (section 17).

Chaque script concerné appelle `require_assertions(__file__)` **en tête**, avant toute autre
instruction de niveau module : le lancement est refusé par une erreur nommée, sans aucun
verdict écrit. Le périmètre est fixé et vérifié par
`tests/test_validation_assertion_guard.py`, qui nomme aussi les scripts laissés dehors et
pourquoi ; un script de validation qui gagnerait une assertion sans appeler cette garde y fait
échouer un test.

Rien dans `src/pepforge` n'appelle cette garde : la décision du même jour (14 h 12 UTC) laisse
les 32 `assert` de `src/` inchangés.
"""

from __future__ import annotations

import sys
from pathlib import Path

__all__ = ["AssertionsDisabledError", "require_assertions"]


class AssertionsDisabledError(RuntimeError):
    """Script de validation lancé sans que les assertions soient exécutées."""


def require_assertions(script: str | Path) -> None:
    """Refuse le lancement quand les assertions ne sont pas exécutées.

    `script` est le chemin du script appelant (`__file__`) ou son nom : c'est lui qui déclare
    qu'un de ses verdicts dépend d'une assertion, et il est nommé dans le message pour que la
    cause soit lisible. Quand le script lancé est un autre script de validation qui importe
    celui-là, son nom est ajouté, pour que le message ne désigne pas le mauvais fichier.
    """
    if not __debug__:
        name = Path(script).name
        launched = Path(sys.argv[0]).name if sys.argv and sys.argv[0] else ""
        origin = (
            f" (importé par le lancement de {launched})"
            if launched.endswith(".py") and launched != name
            else ""
        )
        raise AssertionsDisabledError(
            f"{name}{origin} : lancé sous « python -O » ou avec PYTHONOPTIMIZE, où aucune "
            "instruction `assert` n'est exécutée, alors qu'un verdict de ce script dépend d'au "
            "moins une assertion (la sienne ou celle d'une fonction de contrat qu'il importe). "
            "Aucun verdict n'est écrit. Relancer sans « -O » et sans PYTHONOPTIMIZE."
        )
