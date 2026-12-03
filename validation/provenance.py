"""Provenance git des résultats de validation, sans dépendance tierce (testable hors réseau).

Correction de M5.1 (revue de Firas, PR #27, point 4) : `module04_checks.py` lisait
`git status --porcelain` après un `strip()` de toute la sortie, ce qui retirait l'espace de
tête de la première ligne (« ` M chemin` ») et tronquait son premier caractère de chemin.
"""

from __future__ import annotations

import subprocess
from pathlib import Path


def git_output(root: Path, *args: str) -> str | None:
    """Sortie de `git <args>` sans les fins de ligne finales, ou None hors d'un dépôt git.

    Seule la fin est nettoyée : l'espace de tête d'une ligne `--porcelain` est une colonne
    d'état, pas un blanc à retirer.
    """
    try:
        result = subprocess.run(
            ["git", *args], cwd=root, capture_output=True, text=True, check=False
        )
    except FileNotFoundError:
        return None
    return result.stdout.rstrip("\r\n") if result.returncode == 0 else None


def modified_paths(porcelain: str) -> list[str]:
    """Chemins d'une sortie `git status --porcelain` (format v1 : `XY chemin`), triés.

    Un renommage (`R  ancien -> nouveau`) donne le nouveau chemin.
    """
    paths = []
    for line in porcelain.splitlines():
        if len(line) < 4:
            continue
        path = line[3:]
        if " -> " in path:
            path = path.split(" -> ", 1)[1]
        paths.append(path)
    return sorted(paths)
