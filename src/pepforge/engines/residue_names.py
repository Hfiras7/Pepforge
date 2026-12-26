"""Longueur des noms de résidus écrits dans les fichiers du moteur (étape 11A).

La limite est **mesurée**, pas choisie : `data/residue_names.yaml` la porte avec sa
mesure (psfgen figé, M11.0 section 8). Deux usages, les deux inscrits au catalogue
des défaillances silencieuses (ARCHITECTURE, section 17.2) :

- **prévention** : `check_residue_names` refuse un nom trop long avant toute écriture
  (`engines/psfgen.py`), par `ResidueNameTooLongError` ;
- **détection** : `engines/reread.py` compare les noms de résidus du `.pdb` à ceux du
  `.psf`, ce qui attrape aussi une troncature venue d'ailleurs.

Aucune valeur numérique n'est codée dans la logique : tout vient du fichier de données,
et une clé absente lève `ReferenceDataError` (règle de code 3).
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.exceptions import ReferenceDataError, ResidueNameTooLongError

RESIDUE_NAMES_FILE = Path(__file__).parent / "data" / "residue_names.yaml"

_REQUIRED = ("max_length", "max_length_source", "pdb_columns", "toppar_names")


@dataclass(frozen=True)
class ResidueNameRule:
    """Règle de longueur, telle qu'elle est lue, avec la mesure qui la fonde."""

    max_length: int
    source: str
    pdb_columns: str
    toppar_names: str


@cache
def residue_name_rule() -> ResidueNameRule:
    """Lit `residue_names.yaml` ; toute clé absente ou invalide lève `ReferenceDataError`."""
    raw: Any = yaml.safe_load(RESIDUE_NAMES_FILE.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{RESIDUE_NAMES_FILE.name} : contenu illisible")
    missing = [key for key in _REQUIRED if not raw.get(key)]
    if missing:
        raise ReferenceDataError(
            f"{RESIDUE_NAMES_FILE.name} : clés absentes ({', '.join(missing)})"
        )
    length = raw["max_length"]
    if isinstance(length, bool) or not isinstance(length, int) or length < 1:
        raise ReferenceDataError(
            f"{RESIDUE_NAMES_FILE.name} : max_length {length!r} invalide (entier positif attendu)"
        )
    return ResidueNameRule(
        max_length=length,
        source=str(raw["max_length_source"]).strip(),
        pdb_columns=str(raw["pdb_columns"]).strip(),
        toppar_names=str(raw["toppar_names"]).strip(),
    )


def check_residue_names(names: Sequence[str], *, written_by: str) -> None:
    """Refuse l'écriture si un nom dépasse la limite mesurée (prévention).

    `written_by` nomme l'écriture en cause dans le message, pour que le refus dise
    quel fichier n'a pas été écrit.
    """
    rule = residue_name_rule()
    too_long = sorted({name for name in names if len(name) > rule.max_length})
    if too_long:
        raise ResidueNameTooLongError(
            f"{written_by} : nom de résidu de plus de {rule.max_length} caractères "
            f"({', '.join(f'{name} ({len(name)})' for name in too_long)}). "
            f"{rule.source} Rien n'a été écrit."
        )


def truncated(name: str) -> str:
    """Le nom tel que `writepdb` l'écrirait : tronqué à la limite mesurée.

    Sert au message de la détection, pour dire si l'écart observé **est** la
    troncature mesurée ou un autre écart.
    """
    return name[: residue_name_rule().max_length]


def names_within_limit(names: Iterable[str]) -> bool:
    """Vrai quand tous les noms tiennent dans la limite ; employé par les tests."""
    limit = residue_name_rule().max_length
    return all(len(name) <= limit for name in names)


__all__ = [
    "RESIDUE_NAMES_FILE",
    "ResidueNameRule",
    "check_residue_names",
    "names_within_limit",
    "residue_name_rule",
    "truncated",
]
