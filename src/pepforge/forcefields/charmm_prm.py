"""Lecture d'un fichier de paramètres CHARMM (`.prm`) et recherche d'entrée par types (M7.2b).

Sert au contrôle `script.missing_parameters` sans NAMD (arbitrage de Firas du 10 décembre
2026, Q-M7.2b.0-5) : chaque terme du `.psf` relu est cherché dans le `.prm` par les types de
ses atomes, et classé :

- `exact` : une entrée porte ces types, dans un sens ou dans l'autre (CMAP : dans l'ordre du
  `.psf` seulement, `FORWARD_ONLY`) ;
- `wildcard_only` : aucune entrée exacte, mais une entrée où `X` tient la place d'un type
  correspond. Le terme est « trouvé », sans plus : quelle entrée NAMD retient n'est pas
  jugé ici (règle à lire dans le guide de NAMD 3.0, M7.2a, Q-M7.2-9 ; Firas, Q-M7.2b.0-5 :
  le mot de la résolution n'est pas employé avant M7.2a) ;
- `absent` : aucune entrée, exacte ou à joker.

La signification de `X` est la convention des fichiers CHARMM : l'en-tête et les
commentaires du toppar versionné ne l'énoncent pas (relevé du 10 décembre 2026 : le mot
« wildcard » n'y figure qu'à la ligne 3420, à propos de `O*`), d'où `WILDCARD_SOURCE`.

Sont aussi relevés, sans verdict (Q-M7.2b.0-6) : les types dont la ligne `NONBONDED` porte
des colonnes 1-4 explicites, et les paires `NBFIX`.

Aucune valeur numérique n'est retenue : seuls les types et les numéros de ligne le sont.
Une ligne qui ne suit pas la forme attendue de sa section lève `ReferenceDataError`.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from pathlib import Path

from pepforge.exceptions import ReferenceDataError

WILDCARD = "X"
WILDCARD_SOURCE = "convention CHARMM, source à lire"
"""Texte de Firas (Q-M7.2b.0-5) : la convention du joker `X` n'est pas énoncée dans le toppar."""

TERM_SECTIONS: dict[str, int] = {"BONDS": 2, "ANGLES": 3, "DIHEDRALS": 4, "IMPROPER": 4}
"""Sections de termes liés → nombre de types par entrée."""

CMAP_TYPES = 8
NONBONDED_COLUMNS = (3, 6)
"""Nombres de colonnes numériques d'une ligne `NONBONDED` : sans, puis avec les colonnes 1-4
(en-tête du `.prm` : « atom ignored epsilon Rmin/2 ignored eps,1-4 Rmin/2,1-4 »)."""

FORWARD_ONLY = ("CMAP",)
"""Sections cherchées dans l'ordre du `.psf` seulement. Les huit types d'un CMAP lus à
rebours échangent les deux dièdres (φ et ψ) : ce n'est pas le même terme. Règle de lecture
stricte, sans source lue (revue du 10 décembre 2026) : elle ne peut que rendre un terme
absent, jamais le trouver à tort. Les liaisons, angles, dièdres et impropres sont cherchés
dans les deux sens (convention CHARMM, source à lire, M7.2a)."""

_SECTIONS = (*TERM_SECTIONS, "CMAP", "NONBONDED", "NBFIX", "HBOND", "ATOMS", "END")


class Match(Enum):
    """Issue de la recherche d'un terme dans le `.prm`."""

    EXACT = "exact"
    WILDCARD_ONLY = "joker seulement"
    ABSENT = "absent"


@dataclass(frozen=True)
class PrmEntries:
    """Types des entrées d'un `.prm`, par section, avec leur ligne."""

    path: Path
    terms: dict[str, tuple[tuple[tuple[str, ...], int], ...]]
    """Section (`BONDS`, `ANGLES`, `DIHEDRALS`, `IMPROPER`, `CMAP`) → (types, ligne)."""

    nonbonded: dict[str, tuple[bool, int]]
    """Type → (colonnes 1-4 explicites, ligne)."""

    nbfix: tuple[tuple[tuple[str, str], int], ...]

    def lookup(self, section: str, types: tuple[str, ...]) -> Match:
        """Classe un terme : entrée exacte, entrée à joker seulement, ou aucune entrée."""
        entries = self.terms[section]
        reverse = types if section in FORWARD_ONLY else tuple(reversed(types))
        if any(entry in (types, reverse) for entry, _ in entries):
            return Match.EXACT
        if any(_fits(entry, types) or _fits(entry, reverse) for entry, _ in entries):
            return Match.WILDCARD_ONLY
        return Match.ABSENT


def _fits(entry: tuple[str, ...], types: tuple[str, ...]) -> bool:
    return len(entry) == len(types) and all(
        e in (WILDCARD, t) for e, t in zip(entry, types, strict=True)
    )


def _number(word: str) -> bool:
    try:
        float(word)
    except ValueError:
        return False
    return True


def read_prm(path: Path) -> PrmEntries:
    """Lit les types de chaque entrée du `.prm` ; tout écart de forme est une erreur nommée."""
    terms: dict[str, list[tuple[tuple[str, ...], int]]] = {s: [] for s in (*TERM_SECTIONS, "CMAP")}
    nonbonded: dict[str, tuple[bool, int]] = {}
    nbfix: list[tuple[tuple[str, str], int]] = []
    section: str | None = None
    continued = False

    def error(number: int, message: str) -> ReferenceDataError:
        return ReferenceDataError(f"{path.name} : ligne {number} : {message}")

    for number, raw in enumerate(path.read_text(encoding="ascii").splitlines(), start=1):
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        if continued:
            # Ligne de suite de l'en-tête NONBONDED (options de coupure), sans entrée.
            continued = line.endswith("-")
            continue
        words = line.split()
        head = words[0].upper()
        if head in _SECTIONS:
            section = head
            continued = head == "NONBONDED" and line.endswith("-")
            continue
        if section in TERM_SECTIONS:
            size = TERM_SECTIONS[section]
            if len(words) <= size or not _number(words[size]) or _number(words[0]):
                raise error(number, f"entrée {section} sans {size} types suivis d'une valeur")
            terms[section].append((tuple(words[:size]), number))
        elif section == "CMAP":
            if all(_number(w) for w in words):
                continue  # valeurs de la grille
            if len(words) != CMAP_TYPES + 1 or not words[CMAP_TYPES].isdecimal():
                raise error(number, "entrée CMAP sans 8 types suivis de la taille de grille")
            terms["CMAP"].append((tuple(words[:CMAP_TYPES]), number))
        elif section == "NONBONDED":
            values = words[1:]
            if len(values) not in NONBONDED_COLUMNS or not all(_number(v) for v in values):
                raise error(number, "ligne NONBONDED sans 3 ou 6 colonnes numériques")
            nonbonded[words[0]] = (len(values) == NONBONDED_COLUMNS[1], number)
        elif section == "NBFIX":
            if len(words) < 3 or not _number(words[2]):
                raise error(number, "entrée NBFIX sans deux types suivis d'une valeur")
            nbfix.append(((words[0], words[1]), number))
        elif section in (None, "ATOMS", "HBOND", "END"):
            continue
    missing = [s for s, found in terms.items() if not found]
    if missing or not nonbonded:
        raise ReferenceDataError(
            f"{path.name} : sections vides ou absentes : {', '.join(missing) or 'NONBONDED'}"
        )
    return PrmEntries(
        path=path,
        terms={s: tuple(found) for s, found in terms.items()},
        nonbonded=nonbonded,
        nbfix=tuple(nbfix),
    )
