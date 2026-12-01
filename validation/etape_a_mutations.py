"""Défauts injectés de l'étape A (A1–A3), exécutés dans une copie isolée du dépôt.

    python validation/etape_a_mutations.py                # campagne (aucune avant A4.3)
    python validation/etape_a_mutations.py --check-only   # synchronisation seule
    python validation/etape_a_mutations.py --compare A.yaml B.yaml   # comparaison (A4.4)

Étape A4.1 (autorisée par Firas le 29 novembre 2026, arbitrages Q-A4-1 à Q-A4-9) :
exécuteur et contrôles. Étape A4.2 (arbitrages Q-A42-1 à Q-A42-9, 29 novembre 2026) :
catalogue constitué (`validation/data/etape_a_mutants.yaml`), un seul fichier de
données mutable (`MUTABLE_DATA`), règle de la frame la plus interne pour les
assertions levées dans `src/`. Aucune campagne avant l'étape A4.3.

Garanties, chacune vérifiée par `tests/test_etape_a_mutations.py` :

- **Isolement.** Le dépôt réel n'est jamais écrit. `src/`, `tests/` et
  `pyproject.toml` sont copiés dans un répertoire temporaire, une copie neuve par
  défaut ; seule la copie est mutée.
- **Origine du code exécuté.** L'installation editable (`pip install -e .`) place
  le vrai `src/` sur `sys.path`. Un greffon pytest, chargé dans le processus même
  qui exécute les tests, relève `pepforge.__file__` ; s'il n'est pas dans la copie,
  la campagne s'arrête (`IsolationError`), sans jamais classer le défaut.
- **Intégrité.** L'empreinte de `src/` (SHA-256 sur chemins et contenus) et
  `git status --porcelain` sont relevés avant et après ; un écart lève
  `IntegrityError`.
- **UTF-8 explicite** pour toute lecture et écriture, et pour les sous-processus.
- **Issues** (exigences de Firas) : `killed` seulement si un test désigné échoue,
  pendant son exécution, sur une assertion (`AssertionError`) ou un échec explicite
  de pytest (`pytest.fail`, `pytest.raises` sans exception ou sans correspondance) ;
  `killed_elsewhere` si seul un autre test du sous-ensemble échoue ainsi ; `crashed`
  si les seuls échecs sont d'autres exceptions, ou des assertions dont la frame la
  plus interne appartenant à la copie est dans `src/` (« arrêté par une garde du
  code », libellé distinct d'un crash ordinaire, Q-A42-3 a ; frames de pytest et
  des dépendances ignorées) ; `invalid` pour une
  erreur d'import, de syntaxe ou de collecte, ou un YAML muté illisible (jamais un
  défaut détecté) ; `timeout` au-delà du délai ; `survived` sinon. `equivalent` et
  `not_evaluable` ne sont jamais exécutés et jamais comptés comme détectés.
- **Cas paramétrés.** Les tests sont désignés au niveau de la fonction ; le rapport
  nomme l'identifiant complet de chaque cas en échec, paramètre compris (Q-A42-6 a).
"""

from __future__ import annotations

import argparse
import ast
import contextlib
import dataclasses
import errno
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import shutil
import socket
import stat
import subprocess
import sys
import tempfile
import time
import unicodedata
from collections.abc import Callable, Iterator, Mapping, Sequence
from enum import StrEnum
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, TextIO

import yaml

ENCODING = "utf-8"
REPO = Path(__file__).resolve().parents[1]
CATALOGUE = REPO / "validation" / "data" / "etape_a_mutants.yaml"
RESULTS = REPO / "validation" / "results" / "etape_a_mutations.yaml"
COPIED = ("src", "tests", "pyproject.toml")
MUTABLE_DATA = frozenset({"src/pepforge/residues/data/structure_geometry.yaml"})
"""Seul fichier de données mutable (arbitrage Q-A42-1 a de Firas, 29 novembre 2026).

Chemin exact, comparé sur le texte du catalogue avant toute résolution, puis soumis
aux mêmes contrôles d'isolement qu'un fichier `.py`. Les valeurs mutées n'existent
que dans la copie : elles ne sont jamais des paramètres et ne sont jamais reportées
comme tels (les résultats ne portent que l'identifiant du défaut et son issue).
"""
"""Ce que la copie isolée reçoit : le code, les tests et la configuration de pytest."""

PACKAGE = "pepforge"
REPORT_ENV = "ETAPE_A_REPORT"
ROOT_ENV = "ETAPE_A_COPY_ROOT"
PACKAGE_ENV = "ETAPE_A_PACKAGE"
GUARD_MODULE = "etape_a_guard"


class Stage(StrEnum):
    """Étape du catalogue : fixe ce qui est exigé (exigence 7 de Firas pour A4.1)."""

    A4_1 = "A4.1"  # exécuteur seul : catalogue obligatoirement vide, aucun résultat exigé
    A4_2 = "A4.2"  # catalogue soumis à Firas : complet, aucun résultat exigé
    A4_3 = "A4.3"  # catalogue approuvé : résultats exigés et couvrant tout le catalogue


class Outcome(StrEnum):
    KILLED = "killed"
    KILLED_ELSEWHERE = "killed_elsewhere"
    SURVIVED = "survived"
    CRASHED = "crashed"
    INVALID = "invalid"
    TIMEOUT = "timeout"
    EQUIVALENT = "equivalent"
    NOT_EVALUABLE = "not_evaluable"


DETECTED = frozenset({Outcome.KILLED})
"""Seule issue qui compte comme défaut détecté par son test désigné."""

RESOURCES = frozenset({"network"})
"""Ressources qu'un défaut peut exiger ; absentes, le défaut est `not_evaluable`."""


class CatalogueError(ValueError):
    """Catalogue mal formé ou désynchronisé du code."""


class IsolationError(RuntimeError):
    """Les tests n'ont pas exécuté le code de la copie : campagne arrêtée."""


class PathCause(StrEnum):
    """Cause exacte d'un refus de chemin (le refus ne dépend jamais du message)."""

    ABSENT = "absent"
    CASE = "casse"
    SYMLINK = "lien symbolique"
    REDIRECT = "redirection"
    OUTSIDE = "hors du périmètre"
    EXTENSION = "extension"
    NOT_A_DIRECTORY = "pas un répertoire"
    NOT_A_FILE = "pas un fichier ordinaire"
    INACCESSIBLE = "inaccessible"


class PathRefusalError(IsolationError):
    """Chemin refusé, avec sa cause : absent, casse, lien, redirection, périmètre, extension."""

    def __init__(self, cause: PathCause, message: str) -> None:
        super().__init__(f"{message} [{cause.value}]")
        self.cause = cause


class IntegrityError(RuntimeError):
    """Le dépôt réel a changé pendant l'exécution."""


@dataclasses.dataclass(frozen=True)
class Mutant:
    id: str
    family: str
    arbitration: str
    file: str
    original: str
    replacement: str
    tests: tuple[str, ...]
    equivalent: str | None = None
    requires: tuple[str, ...] = ()


@dataclasses.dataclass(frozen=True)
class Catalogue:
    stage: Stage
    subset: tuple[str, ...]
    mutants: tuple[Mutant, ...]


@dataclasses.dataclass(frozen=True)
class TestReport:
    nodeid: str
    when: str
    outcome: str
    exception: str | None
    relevant: bool
    guard: bool = False
    """`AssertionError` (ou échec pytest) levée dans `src/` de la copie : garde du code."""
    third_party: tuple[str, ...] = ()
    """Dépendances tierces (`THIRD_PARTY`) traversées par le traceback d'un échec."""


@dataclasses.dataclass(frozen=True)
class RunReport:
    returncode: int
    timed_out: bool
    origin: str | None
    collect_errors: tuple[str, ...]
    tests: tuple[TestReport, ...]

    def relevant_failures(self) -> tuple[str, ...]:
        return tuple(t.nodeid for t in self.tests if t.outcome == "failed" and t.relevant)

    def other_failures(self) -> tuple[str, ...]:
        return tuple(t.nodeid for t in self.tests if t.outcome == "failed" and not t.relevant)

    def guard_failures(self) -> tuple[str, ...]:
        return tuple(t.nodeid for t in self.tests if t.outcome == "failed" and t.guard)

    def third_party_failures(self) -> dict[str, tuple[str, ...]]:
        """Échecs (appel ou préparation) dont le traceback traverse une dépendance tierce."""
        return {
            t.nodeid: t.third_party for t in self.tests if t.outcome != "passed" and t.third_party
        }


@dataclasses.dataclass(frozen=True)
class MutantResult:
    id: str
    outcome: Outcome
    detail: str
    failing: tuple[str, ...] = ()
    seconds: float = 0.0
    guarded: tuple[str, ...] = ()
    """Tests arrêtés par une garde du code, quelle que soit l'issue (`killed` compris)."""
    third_party: tuple[tuple[str, tuple[str, ...]], ...] = ()
    """Pour chaque test en échec dont le traceback traverse gemmi ou PyYAML : ces paquets."""


# --- Chemins -------------------------------------------------------------------------

_TEST_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
_PARAMETER = re.compile(r"\[[^\x00-\x1f]*\]")


def relative_path(value: str, base: str, suffix: str, where: str) -> PurePosixPath:
    """Chemin relatif sûr sous `base/`, contrôlé sur le texte seul (avant toute résolution).

    Refusés : chemin vide, absolu (POSIX ou Windows, lecteur compris), barre oblique
    inverse, composante vide, `.` ou `..`, chemin hors de `base/`, mauvaise extension.
    Un chemin accepté ne commence donc jamais par `-` et ne peut pas être lu par
    pytest comme une option.
    """
    if not isinstance(value, str) or not value:
        raise CatalogueError(f"{where} : chemin vide")
    if "\\" in value:
        raise CatalogueError(f"{where} : barre oblique inverse interdite ({value!r})")
    if PurePosixPath(value).is_absolute() or PureWindowsPath(value).drive:
        raise CatalogueError(f"{where} : chemin absolu interdit ({value!r})")
    parts = value.split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise CatalogueError(f"{where} : composante vide, '.' ou '..' interdite ({value!r})")
    if parts[0] != base or len(parts) < 2:
        raise CatalogueError(f"{where} : chemin hors de {base}/ ({value!r})")
    if PurePosixPath(parts[-1]).suffix != suffix:
        raise CatalogueError(f"{where} : extension {suffix} attendue ({value!r})")
    return PurePosixPath(value)


def target_file(value: str, where: str) -> PurePosixPath:
    """Identifiant pytest `tests/…py[::Classe]::test[param]` ; retourne son fichier."""
    if not isinstance(value, str):
        raise CatalogueError(f"{where} : test désigné non textuel")
    path, *names = value.split("::")
    file = relative_path(path, "tests", ".py", where)
    for index, name in enumerate(names):
        bare, bracket, rest = name.partition("[")
        last = index == len(names) - 1
        if not _TEST_NAME.fullmatch(bare) or (
            bracket and (not last or not _PARAMETER.fullmatch(bracket + rest))
        ):
            raise CatalogueError(f"{where} : identifiant de test invalide ({value!r})")
    return file


def _blocked_by_a_file(path: Path) -> bool:
    """`path` est introuvable parce qu'un ancêtre, quel qu'il soit, est un fichier ordinaire.

    Les ancêtres sont remontés jusqu'au premier qui existe (lecture sans suivre de
    lien). Sous Windows, `a/b/c` avec `a` fichier donne `FileNotFoundError`, pas
    `NotADirectoryError` : regarder le seul parent (`a/b`, absent) conclurait à
    tort à une simple absence. Un premier ancêtre existant qui est un répertoire
    ou un lien ne bloque rien ici (les liens sont refusés par les appelants).
    """
    for ancestor in path.parents:
        try:
            info = os.lstat(ancestor)
        except FileNotFoundError:
            continue
        except OSError:
            return False
        return not stat.S_ISDIR(info.st_mode) and not stat.S_ISLNK(info.st_mode)
    return False


def _is_link(path: Path) -> bool:
    """Lien symbolique, jonction ou tout autre point de réanalyse Windows.

    Le contrôle lit l'entrée elle-même (`os.lstat`, sans suivre de lien) :
    `S_ISLNK` pour un lien symbolique POSIX ou Windows, et, sous Windows,
    l'attribut `FILE_ATTRIBUTE_REPARSE_POINT` de `st_file_attributes`, présent
    depuis Python 3.5. Il ne dépend donc pas de `Path.is_junction`, absent de
    Python 3.11. Tout point de réanalyse est refusé, jonction ou non : un refus
    de trop est sûr, une redirection acceptée ne l'est pas.

    Comportement voulu quand l'entrée ne peut pas être lue : jamais d'`OSError`
    brut, jamais de « pas un lien » par défaut. Une entrée absente n'est pas un
    lien (`False`) ; l'appelant la déclare absente. Si l'entrée est absente parce
    que son parent est un fichier ordinaire (`NotADirectoryError` sous POSIX,
    `FileNotFoundError` sous Windows), `PathRefusalError` de cause
    `NOT_A_DIRECTORY`. Toute autre erreur (`PermissionError`, etc.) :
    `PathRefusalError` de cause `INACCESSIBLE`, car l'absence de lien n'est pas
    démontrée.
    """
    try:
        info = os.lstat(path)
    except NotADirectoryError:
        raise PathRefusalError(
            PathCause.NOT_A_DIRECTORY, f"{path} : une composante parente n'est pas un répertoire"
        ) from None
    except FileNotFoundError:
        if _blocked_by_a_file(path):
            raise PathRefusalError(
                PathCause.NOT_A_DIRECTORY,
                f"{path} : une composante parente n'est pas un répertoire",
            ) from None
        return False
    except OSError as error:
        raise PathRefusalError(
            PathCause.INACCESSIBLE, f"{path} : entrée illisible ({error.strerror})"
        ) from None
    attributes: int = getattr(info, "st_file_attributes", 0)
    return stat.S_ISLNK(info.st_mode) or bool(attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT)


def resolve_inside(root: Path, relative: PurePosixPath, base: str) -> Path:
    """Chemin strictement dans `root/base/`, parcouru composante par composante.

    Chaque refus nomme sa cause réelle (`PathRefusalError.cause`) :

    - hors du périmètre : composante `.` ou `..`, ou chemin hors de `root/base/` ;
    - différence de casse : la composante n'existe pas telle quelle, mais une entrée
      de même nom à la casse près existe (sous Windows, elle serait sinon ouverte) ;
    - lien symbolique ou jonction sur une composante, même vers l'intérieur de la copie ;
    - redirection : le chemin résolu diffère encore du chemin lexical (dernier filet).

    Un chemin dont une composante n'existe pas, sans variante de casse, est retourné
    tel quel : l'appelant le déclare absent.
    """
    top = root.resolve()
    if any(part in {"", ".", ".."} for part in relative.parts) or relative.is_absolute():
        raise PathRefusalError(PathCause.OUTSIDE, f"{relative} : hors de la copie {root}/{base}")
    lexical = top.joinpath(*relative.parts)
    head = relative.parts[0] if relative.parts else ""
    if head != base and head.casefold() == base.casefold():
        raise PathRefusalError(
            PathCause.CASE,
            f"{relative} : différence de casse, « {head} » écrit, « {base} » attendu",
        )
    if top / base not in lexical.parents:
        raise PathRefusalError(PathCause.OUTSIDE, f"{relative} : hors de la copie {root}/{base}")
    current = top
    for part in relative.parts:
        entries = {entry.name for entry in current.iterdir()} if current.is_dir() else set()
        if part not in entries:
            variants = sorted(name for name in entries if name.casefold() == part.casefold())
            if variants:
                raise PathRefusalError(
                    PathCause.CASE,
                    f"{relative} : différence de casse, « {part} » écrit, « {variants[0]} » présent",
                )
            return lexical
        current = current / part
        if _is_link(current):
            raise PathRefusalError(
                PathCause.SYMLINK,
                f"{relative} : lien symbolique sur « {current.relative_to(top).as_posix()} »",
            )
    if lexical.resolve() != lexical:
        raise PathRefusalError(
            PathCause.REDIRECT, f"{relative} : redirection du système de fichiers ({lexical})"
        )
    return lexical


def results_path(path: Path, root: Path = REPO) -> Path:
    """Fichier de résultats autorisé : un `.yaml` directement dans `validation/results/`.

    Aucun lien symbolique ni jonction n'est admis sur la racine du dépôt, sur
    `validation/`, sur `validation/results/` ni sur le fichier ; le chemin est comparé
    lexicalement, puis après résolution. Les comparaisons portent sur le texte des
    chemins : sous Windows, l'égalité de `Path` ignore la casse et laisserait passer
    `validation/Results/` sans le signaler.
    """
    top = Path(os.path.abspath(root))
    directory = top / "validation" / "results"
    for component in (top, top / "validation", directory):
        if _is_link(component):
            raise PathRefusalError(
                PathCause.SYMLINK, f"{component} : lien symbolique refusé pour les résultats"
            )
    if not directory.is_dir():
        raise PathRefusalError(PathCause.ABSENT, f"{directory} : répertoire des résultats absent")
    candidate = Path(os.path.abspath(path))
    if str(candidate.parent) != str(directory):
        cause = (
            PathCause.CASE
            if str(candidate.parent).casefold() == str(directory).casefold()
            else PathCause.OUTSIDE
        )
        raise PathRefusalError(cause, f"{path} : résultats hors de {directory}")
    if candidate.suffix != ".yaml":
        raise PathRefusalError(PathCause.EXTENSION, f"{path} : extension .yaml attendue")
    if _is_link(candidate):
        raise PathRefusalError(
            PathCause.SYMLINK, f"{path} : lien symbolique refusé pour les résultats"
        )
    if str(candidate.resolve()) != str(directory.resolve() / candidate.name):
        raise PathRefusalError(PathCause.REDIRECT, f"{path} : redirection du système de fichiers")
    return candidate


# Ouverture par descripteurs de répertoire, sans suivre aucun lien (POSIX).
_O_NOFOLLOW: int = getattr(os, "O_NOFOLLOW", 0)
_O_DIRECTORY: int = getattr(os, "O_DIRECTORY", 0)
SECURE_DIR_FD = os.open in os.supports_dir_fd and bool(_O_NOFOLLOW) and bool(_O_DIRECTORY)


def _open_file(name: str | Path, flags: int, create: bool, dir_fd: int | None) -> tuple[int, bool]:
    """Ouvre `name` ; avec `create`, le crée d'abord en exclusif. Retourne (fd, créé)."""
    if create:
        try:
            return os.open(name, flags | os.O_CREAT | os.O_EXCL, 0o644, dir_fd=dir_fd), True
        except FileExistsError:
            pass
    return os.open(name, flags, dir_fd=dir_fd), False


def _open_by_dir_fd(top: Path, parts: Sequence[str], flags: int, create: bool) -> tuple[int, bool]:
    """Chaque composante est ouverte relativement à la précédente, avec `O_NOFOLLOW`."""
    nofollow = _O_NOFOLLOW
    directory = os.open(top, os.O_RDONLY | _O_DIRECTORY | nofollow)
    try:
        for part in parts[:-1]:
            child = os.open(part, os.O_RDONLY | _O_DIRECTORY | nofollow, dir_fd=directory)
            os.close(directory)
            directory = child
        return _open_file(parts[-1], flags | nofollow, create, directory)
    finally:
        os.close(directory)


def _verify_opened(fd: int, top: Path, parts: Sequence[str]) -> None:
    """L'objet ouvert est un fichier ordinaire, et c'est bien celui du chemin contrôlé.

    Relu après l'ouverture : aucune composante (racine comprise) n'est devenue un
    lien ou un point de réanalyse, et le descripteur désigne le même fichier que
    l'entrée lue sans suivre de lien (`os.path.samestat`).
    """
    path = top.joinpath(*parts)
    for depth in range(len(parts) + 1):
        component = top.joinpath(*parts[:depth])
        if _is_link(component):
            raise PathRefusalError(
                PathCause.SYMLINK, f"{component} : lien apparu entre le contrôle et l'ouverture"
            )
    opened = os.fstat(fd)
    if not stat.S_ISREG(opened.st_mode):
        raise PathRefusalError(PathCause.REDIRECT, f"{path} : l'objet ouvert n'est pas un fichier")
    try:
        same = os.path.samestat(opened, os.lstat(path))
    except FileNotFoundError:
        same = False
    if not same:
        raise PathRefusalError(
            PathCause.REDIRECT, f"{path} : l'objet ouvert n'est pas le fichier contrôlé"
        )


def _diagnose(top: Path, parts: Sequence[str], error: OSError) -> PathRefusalError:
    """Cause réelle d'un échec d'ouverture, relue composante par composante (`os.lstat`).

    `ENOTDIR` (ou, sous Windows, un chemin introuvable) naît aussi bien d'une
    composante devenue un lien que d'une composante devenue un fichier ordinaire :
    le code d'erreur seul ne permet pas de les distinguer, l'état relu le permet.
    Si l'état relu ne montre plus rien d'anormal (remplacement annulé entre-temps),
    la cause est `REDIRECT` : le chemin a changé pendant l'ouverture.
    """
    path = top.joinpath(*parts)
    for depth in range(len(parts) + 1):
        component = top.joinpath(*parts[:depth])
        last = depth == len(parts)
        try:
            if _is_link(component):
                return PathRefusalError(
                    PathCause.SYMLINK, f"{component} : lien apparu entre le contrôle et l'ouverture"
                )
            info = os.lstat(component)
        except PathRefusalError as refusal:
            return refusal
        except FileNotFoundError:
            return PathRefusalError(PathCause.ABSENT, f"{component} : absent à l'ouverture")
        except OSError as failure:
            return PathRefusalError(
                PathCause.INACCESSIBLE, f"{component} : entrée illisible ({failure.strerror})"
            )
        if not last and not stat.S_ISDIR(info.st_mode):
            return PathRefusalError(
                PathCause.NOT_A_DIRECTORY,
                f"{component} : devenu autre chose qu'un répertoire avant l'ouverture",
            )
        if last and not stat.S_ISREG(info.st_mode):
            return PathRefusalError(PathCause.NOT_A_FILE, f"{path} : pas un fichier ordinaire")
    return PathRefusalError(
        PathCause.REDIRECT, f"{path} : chemin modifié pendant l'ouverture ({error.strerror})"
    )


def open_confined(
    top: Path,
    parts: Sequence[str],
    flags: int,
    *,
    create: bool,
    secure_dirs: bool | None = None,
) -> int:
    """Ouvre `top/parts…` contre un remplacement survenu après le contrôle du chemin.

    POSIX (`secure_dirs`) : ouverture composante par composante par descripteurs
    de répertoire et `O_NOFOLLOW` ; un lien apparu entre-temps fait échouer
    l'ouverture, et rien n'est créé hors du répertoire réellement ouvert.
    Windows (ni `dir_fd` ni `O_NOFOLLOW`) : ouverture ordinaire, puis vérification
    de l'objet ouvert (`_verify_opened`) avant toute lecture ou écriture. Limite : si
    une composante a été remplacée par une jonction juste avant l'ouverture, un
    fichier vide peut avoir été créé à l'extérieur ; il est signalé dans le refus,
    jamais écrit ni supprimé. Le fichier n'est jamais tronqué à l'ouverture.
    """
    if secure_dirs is None:
        secure_dirs = SECURE_DIR_FD
    path = top.joinpath(*parts)
    flags |= getattr(os, "O_BINARY", 0)
    try:
        if secure_dirs:
            fd, created = _open_by_dir_fd(top, parts, flags, create)
        else:
            fd, created = _open_file(path, flags, create, None)
    except OSError as error:
        # Tout échec d'ouverture est relu sur le disque. Pour une erreur que seul un
        # changement du chemin explique (lien, composante qui n'est plus un
        # répertoire, entrée disparue), la cause relue est rapportée, `REDIRECT`
        # si le changement a été annulé entre-temps. Pour une autre erreur
        # (permission, disque plein…), la cause relue n'est retenue que si elle
        # montre une anomalie ; sinon l'erreur d'origine est propagée telle quelle.
        refusal = _diagnose(top, parts, error)
        path_change = isinstance(error, FileNotFoundError) or error.errno in {
            errno.ELOOP,
            errno.ENOTDIR,
            errno.EMLINK,
            errno.EISDIR,
        }
        if refusal.cause is PathCause.REDIRECT and not path_change:
            raise
        raise refusal from None
    try:
        _verify_opened(fd, top, parts)
    except PathRefusalError as refusal:
        os.close(fd)
        if created:
            raise PathRefusalError(
                refusal.cause,
                f"{path} : ouverture refusée ; fichier vide créé par l'ouverture, "
                f"conservé pour examen : {os.path.realpath(path)}",
            ) from None
        raise
    return fd


def write_results(document: Mapping[str, Any], path: Path, root: Path = REPO) -> Path:
    """Écrit les résultats après contrôle du chemin ; rien n'est écrit si le chemin est refusé.

    Le fichier est ouvert par `open_confined`, puis tronqué et écrit par son
    descripteur : un remplacement du chemin après le contrôle ne redirige pas
    l'écriture.
    """
    output = results_path(path, root)
    top = Path(os.path.abspath(root))
    fd = open_confined(top, ["validation", "results", output.name], os.O_WRONLY, create=True)
    with os.fdopen(fd, "wb") as handle:
        handle.truncate()
        handle.write(
            yaml.safe_dump(dict(document), allow_unicode=True, sort_keys=False).encode(ENCODING)
        )
    return output


# --- Catalogue --------------------------------------------------------------------

_MUTANT_KEYS = {
    "id",
    "family",
    "arbitration",
    "file",
    "original",
    "replacement",
    "tests",
    "equivalent",
    "requires",
}


def _text(entry: Mapping[str, Any], key: str, where: str) -> str:
    value = entry.get(key)
    if not isinstance(value, str) or not value.strip():
        raise CatalogueError(f"{where} : champ {key!r} absent ou vide")
    return value


def _mutant(entry: Any, index: int) -> Mutant:
    where = f"défaut n° {index}"
    if not isinstance(entry, dict):
        raise CatalogueError(f"{where} : une entrée doit être un dictionnaire")
    unknown = set(entry) - _MUTANT_KEYS
    if unknown:
        raise CatalogueError(f"{where} : champs inconnus {sorted(unknown)}")
    where = f"défaut {entry.get('id', index)!r}"
    tests = entry.get("tests")
    if not isinstance(tests, list) or not tests or not all(isinstance(t, str) for t in tests):
        raise CatalogueError(f"{where} : 'tests' doit désigner au moins un test")
    for nodeid in tests:
        target_file(nodeid, f"{where}, test désigné")
    requires = entry.get("requires", [])
    if not isinstance(requires, list) or set(requires) - RESOURCES:
        raise CatalogueError(f"{where} : 'requires' hors de {sorted(RESOURCES)}")
    equivalent = entry.get("equivalent")
    if equivalent is not None and (not isinstance(equivalent, str) or not equivalent.strip()):
        raise CatalogueError(f"{where} : un défaut équivalent exige une justification écrite")
    mutant = Mutant(
        id=_text(entry, "id", where),
        family=_text(entry, "family", where),
        arbitration=_text(entry, "arbitration", where),
        file=_text(entry, "file", where),
        original=_text(entry, "original", where),
        replacement=entry.get("replacement", ""),
        tests=tuple(tests),
        equivalent=equivalent,
        requires=tuple(requires),
    )
    if not isinstance(mutant.replacement, str) or mutant.replacement == mutant.original:
        raise CatalogueError(f"{where} : le remplacement doit différer du texte d'origine")
    suffix = ".yaml" if mutant.file in MUTABLE_DATA else ".py"
    try:
        relative_path(mutant.file, "src", suffix, where)
    except CatalogueError as error:
        raise CatalogueError(
            f"{error} ; seuls les fichiers .py de src/ et {sorted(MUTABLE_DATA)} sont mutables"
        ) from None
    return mutant


def parse_catalogue(data: Any) -> Catalogue:
    if not isinstance(data, dict):
        raise CatalogueError("le catalogue doit être un dictionnaire")
    unknown = set(data) - {"stage", "subset", "mutants"}
    if unknown:
        raise CatalogueError(f"champs inconnus {sorted(unknown)}")
    try:
        stage = Stage(str(data.get("stage")))
    except ValueError:
        raise CatalogueError(
            f"étape {data.get('stage')!r} hors de {[s.value for s in Stage]}"
        ) from None
    subset = data.get("subset")
    if not isinstance(subset, list) or not subset or not all(isinstance(s, str) for s in subset):
        raise CatalogueError("'subset' doit lister au moins un fichier de tests")
    for path in subset:
        relative_path(path, "tests", ".py", "sous-ensemble")
    raw = data.get("mutants")
    if not isinstance(raw, list):
        raise CatalogueError("'mutants' doit être une liste (vide en A4.1)")
    mutants = tuple(_mutant(entry, i) for i, entry in enumerate(raw, 1))
    ids = [m.id for m in mutants]
    duplicates = sorted({i for i in ids if ids.count(i) > 1})
    if duplicates:
        raise CatalogueError(f"identifiants en double : {duplicates}")
    if stage is Stage.A4_1 and mutants:
        raise CatalogueError("étape A4.1 : le catalogue doit être vide (constitué en A4.2)")
    return Catalogue(stage=stage, subset=tuple(subset), mutants=mutants)


def load_catalogue(path: Path = CATALOGUE) -> Catalogue:
    return parse_catalogue(yaml.safe_load(path.read_text(encoding=ENCODING)))


def read_source(file: Path) -> tuple[str, str]:
    """Texte d'un fichier source en fins de ligne `\\n`, et sa fin de ligne d'origine.

    Lecture en octets décodés en UTF-8 : aucune conversion implicite de fins de ligne
    (sous Windows, `read_text` puis `write_text` changerait toutes les lignes d'un
    fichier LF en CRLF). Les textes du catalogue s'écrivent avec `\\n` et se comparent
    au texte normalisé ; des fins de ligne mixtes sont refusées.
    """
    return decode_source(file.read_bytes(), file)


def decode_source(data: bytes, where: Path) -> tuple[str, str]:
    """Décodage UTF-8 et fin de ligne d'origine (voir `read_source`)."""
    file = where
    raw = data.decode(ENCODING)
    crlf = raw.count("\r\n")
    if crlf and crlf != raw.count("\n"):
        raise CatalogueError(f"{file} : fins de ligne mixtes (CRLF et LF)")
    if crlf:
        return raw.replace("\r\n", "\n"), "\r\n"
    return raw, "\n"


def _test_problem(root: Path, nodeid: str) -> str | None:
    """Motif réel pour lequel le test désigné est introuvable, ou `None` s'il existe.

    Le motif distingue chemin invalide, casse, lien symbolique, périmètre, fichier
    absent et fonction (ou classe) absente du fichier.
    """
    _, _, rest = nodeid.partition("::")
    try:
        file = resolve_inside(root, target_file(nodeid, "test désigné"), "tests")
    except (CatalogueError, IsolationError) as error:
        return str(error)
    if not file.is_file():
        return f"fichier de tests absent [{PathCause.ABSENT.value}]"
    if not rest:
        return None
    names = rest.split("[", 1)[0].split("::")
    tree = ast.parse(file.read_text(encoding=ENCODING))
    scope: list[ast.stmt] = list(tree.body)
    for name in names:
        found = next(
            (
                node
                for node in scope
                if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef)
                and node.name == name
            ),
            None,
        )
        if found is None:
            return f"« {name} » absent de {file.relative_to(root.resolve()).as_posix()}"
        scope = list(found.body) if isinstance(found, ast.ClassDef) else []
    return None


def _test_exists(root: Path, nodeid: str) -> bool:
    """Le fichier existe et définit la fonction de test (ou la classe) nommée."""
    return _test_problem(root, nodeid) is None


def check_sync(catalogue: Catalogue, root: Path = REPO) -> list[str]:
    """Écarts entre le catalogue et le code : vide si tout est synchronisé."""
    problems: list[str] = []
    for path in catalogue.subset:
        try:
            resolved = resolve_inside(root, relative_path(path, "tests", ".py", path), "tests")
        except (CatalogueError, IsolationError) as error:
            problems.append(f"sous-ensemble : {error}")
            continue
        if not resolved.is_file():
            problems.append(
                f"sous-ensemble : fichier de tests absent {path} [{PathCause.ABSENT.value}]"
            )
    for mutant in catalogue.mutants:
        try:
            file = resolve_inside(root, PurePosixPath(mutant.file), "src")
        except IsolationError as error:
            problems.append(f"{mutant.id} : {error}")
            continue
        if not file.is_file():
            problems.append(
                f"{mutant.id} : fichier absent {mutant.file} [{PathCause.ABSENT.value}]"
            )
            continue
        count = read_source(file)[0].count(mutant.original)
        if count != 1:
            problems.append(f"{mutant.id} : texte d'origine trouvé {count} fois dans {mutant.file}")
        for nodeid in mutant.tests:
            problem = _test_problem(root, nodeid)
            if problem is not None:
                problems.append(f"{mutant.id} : test désigné introuvable {nodeid} : {problem}")
    return problems


def check_coverage(catalogue: Catalogue, results: Mapping[str, Any] | None) -> list[str]:
    """Couverture des résultats : exigée seulement à partir de l'étape A4.3."""
    if catalogue.stage is not Stage.A4_3:
        return []
    if results is None:
        return ["étape A4.3 : aucun fichier de résultats"]
    seen = {entry.get("id") for entry in results.get("mutants", [])}
    expected = {m.id for m in catalogue.mutants}
    problems = [f"{i} : absent des résultats" for i in sorted(expected - seen)]
    problems += [
        f"{i} : résultat sans défaut au catalogue" for i in sorted(seen - expected, key=str)
    ]
    return problems


# --- Isolement et intégrité --------------------------------------------------------


def tree_digest(directory: Path) -> str:
    """SHA-256 des chemins relatifs et des contenus, hors caches de bytecode."""
    digest = hashlib.sha256()
    for path in sorted(directory.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix == ".pyc":
            continue
        digest.update(path.relative_to(directory).as_posix().encode(ENCODING))
        digest.update(b"\0")
        digest.update(path.read_bytes())
        digest.update(b"\0")
    return digest.hexdigest()


def git_status(root: Path) -> str | None:
    """`git status --porcelain`, ou None hors d'un dépôt git."""
    try:
        result = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=root,
            capture_output=True,
            encoding=ENCODING,
            check=False,
        )
    except FileNotFoundError:
        return None
    return result.stdout if result.returncode == 0 else None


@dataclasses.dataclass(frozen=True)
class Snapshot:
    src: str
    status: str | None


def snapshot(root: Path) -> Snapshot:
    return Snapshot(src=tree_digest(root / "src"), status=git_status(root))


@contextlib.contextmanager
def guarded(root: Path) -> Iterator[Snapshot]:
    """Relève l'état du dépôt réel avant et après, même en cas d'exception."""
    before = snapshot(root)
    try:
        yield before
    finally:
        after = snapshot(root)
        if after != before:
            raise IntegrityError(f"le dépôt {root} a changé pendant l'exécution")


def _ignore(directory: str, names: list[str]) -> set[str]:
    return {n for n in names if n == "__pycache__" or n.endswith(".pyc") or n == ".pytest_cache"}


def make_copy(root: Path, destination: Path) -> Path:
    """Copie `src/`, `tests/` et `pyproject.toml` ; retourne la racine de la copie."""
    for name in COPIED:
        source = root / name
        if source.is_dir():
            shutil.copytree(source, destination / name, ignore=_ignore)
        elif source.is_file():
            shutil.copy2(source, destination / name)
        else:
            raise CatalogueError(f"élément à copier absent : {source}")
    return destination


class UnreadableDataError(ValueError):
    """Le fichier de données muté n'est plus un YAML lisible : issue `invalid`."""


def unreadable_data(text: str) -> str | None:
    """Motif si `text` n'est pas un YAML lisible par `yaml.safe_load`, sinon `None`."""
    try:
        yaml.safe_load(text)
    except yaml.YAMLError as error:
        return " ".join(str(error).split())
    return None


def apply_mutant(copy: Path, mutant: Mutant) -> None:
    """Applique le défaut dans la copie, jamais ailleurs.

    Un fichier de données (`MUTABLE_DATA`) dont la version mutée n'est plus un YAML
    lisible lève `UnreadableDataError` : le défaut est classé `invalid` sans lancer
    pytest, et la copie n'est pas écrite.
    """
    lexical = resolve_inside(copy, PurePosixPath(mutant.file), "src")
    file = (copy / mutant.file).resolve()
    if copy.resolve() / "src" not in file.parents:
        raise IsolationError(f"{mutant.id} : {file} hors de la copie {copy}")
    # Un fichier absent est refusé à l'ouverture (`PathCause.ABSENT`).
    # Lecture et écriture par un seul descripteur, ouvert sans suivre de lien et
    # vérifié : un remplacement du fichier après le contrôle n'est jamais écrit.
    fd = open_confined(copy.resolve(), PurePosixPath(mutant.file).parts, os.O_RDWR, create=False)
    with os.fdopen(fd, "r+b") as handle:
        text, newline = decode_source(handle.read(), lexical)
        count = text.count(mutant.original)
        if count != 1:
            raise CatalogueError(
                f"{mutant.id} : texte d'origine trouvé {count} fois dans {mutant.file}"
            )
        mutated = text.replace(mutant.original, mutant.replacement)
        if mutant.file in MUTABLE_DATA:
            problem = unreadable_data(mutated)
            if problem is not None:
                raise UnreadableDataError(f"{mutant.id} : YAML muté illisible ({problem})")
        handle.seek(0)
        handle.truncate()
        handle.write(mutated.replace("\n", newline).encode(ENCODING))


# --- Greffon pytest exécuté dans le processus des tests ---------------------------

GUARD_SOURCE = '''\
"""Greffon de l'exécuteur de l'étape A : origine du code et issue de chaque test."""

import importlib
import importlib.util
import json
import os
from pathlib import Path

import pytest

_REPORT = {"origin": None, "collect_errors": [], "tests": []}

THIRD_PARTY = ("gemmi", "yaml")
"""Dépendances tierces de `src/` dont la traversée par un échec est relevée (A4.3, condition 3)."""


def _package_dirs(name):
    spec = importlib.util.find_spec(name)
    if spec is None:
        return []
    if spec.submodule_search_locations:
        return [Path(d).resolve() for d in spec.submodule_search_locations]
    return [Path(spec.origin).resolve()] if spec.origin else []


_THIRD_PARTY_DIRS = {name: _package_dirs(name) for name in THIRD_PARTY}


def _third_party(excinfo):
    """Dépendances tierces dont au moins une frame Python figure dans le traceback.

    Une extension compilée (gemmi) n'a pas de frame Python : une exception levée en C
    n'y est visible que par la frame Python appelante. Cette limite est reportée.
    """
    if excinfo is None:
        return []
    crossed = set()
    for entry in excinfo.traceback:
        try:
            path = Path(str(entry.path)).resolve()
        except (OSError, ValueError):
            continue
        for name, dirs in _THIRD_PARTY_DIRS.items():
            if any(path == d or d in path.parents for d in dirs):
                crossed.add(name)
    return sorted(crossed)


def _asserted(excinfo):
    return excinfo is not None and (
        excinfo.errisinstance(AssertionError) or excinfo.errisinstance(pytest.fail.Exception)
    )


def _raised_in_source(excinfo):
    """Frame la plus interne qui appartient à la copie : `src/` (garde) ou `tests/` (test).

    Arbitrage Q-A42-3 a : une assertion levée par le code lui-même est une garde du
    code, pas une détection par le test. Les frames hors de la copie (pytest,
    bibliothèque standard, dépendances tierces) sont ignorées : une assertion levée
    par une dépendance appelée depuis `src/` est une garde du code ; un échec de
    `pytest.raises` appelé par le test reste une détection. Aucune frame de la
    copie, ou frame illisible : `None`, jamais une détection.
    """
    root = Path(os.environ["ETAPE_A_COPY_ROOT"]).resolve()
    source, tests = root / "src", root / "tests"
    try:
        frames = [Path(str(entry.path)).resolve() for entry in excinfo.traceback]
    except (OSError, ValueError):
        return None
    for path in reversed(frames):
        if source in path.parents:
            return True
        if tests in path.parents:
            return False
    return None


def _classify(report, excinfo):
    """(pertinent, garde) : `pertinent` vaut détection, `garde` arrêt par une garde du code."""
    if not (report.when == "call" and report.failed and _asserted(excinfo)):
        return False, False
    inside = _raised_in_source(excinfo)
    if inside is None:
        return False, False
    return not inside, inside


def pytest_sessionstart(session):
    module = importlib.import_module(os.environ["ETAPE_A_PACKAGE"])
    origin = Path(module.__file__).resolve()
    _REPORT["origin"] = str(origin)
    root = Path(os.environ["ETAPE_A_COPY_ROOT"]).resolve()
    if root not in origin.parents:
        _write()
        pytest.exit(f"code importé hors de la copie : {origin}", returncode=97)


def pytest_collectreport(report):
    if report.failed:
        _REPORT["collect_errors"].append(report.nodeid or "<session>")


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    report = outcome.get_result()
    if report.when == "call" or report.failed:
        excinfo = call.excinfo
        relevant, guard = _classify(report, excinfo)
        _REPORT["tests"].append(
            {
                "nodeid": report.nodeid,
                "when": report.when,
                "outcome": report.outcome,
                "exception": None if excinfo is None else excinfo.typename,
                "relevant": relevant,
                "guard": guard,
                "third_party": _third_party(excinfo) if report.failed else [],
            }
        )


def pytest_sessionfinish(session, exitstatus):
    _write()


def _write():
    Path(os.environ["ETAPE_A_REPORT"]).write_text(json.dumps(_REPORT), encoding="utf-8")
'''


def write_guard(directory: Path) -> Path:
    path = directory / f"{GUARD_MODULE}.py"
    path.write_text(GUARD_SOURCE, encoding=ENCODING)
    return directory


def environment(copy: Path, plugins: Path, report: Path, package: str = PACKAGE) -> dict[str, str]:
    """Variables du sous-processus : la copie passe devant l'installation editable."""
    env = {k: v for k, v in os.environ.items() if k not in {"PYTHONPATH", "PYTHONHOME"}}
    env.update(
        {
            "PYTHONPATH": os.pathsep.join([str(copy / "src"), str(plugins)]),
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONUTF8": "1",
            "PYTHONIOENCODING": ENCODING,
            REPORT_ENV: str(report),
            ROOT_ENV: str(copy),
            PACKAGE_ENV: package,
        }
    )
    return env


GUARD_EXIT = 97
"""Code de sortie du greffon quand le code importé n'est pas celui de la copie."""


def verify_origin(copy: Path, origin: str | None, returncode: int) -> str:
    """Seconde garde, indépendante du greffon : l'origine relevée doit être dans la copie."""
    if origin is None or returncode == GUARD_EXIT:
        raise IsolationError(f"code importé hors de la copie {copy} : {origin}")
    if copy.resolve() not in Path(origin).resolve().parents:
        raise IsolationError(f"code importé hors de la copie {copy} : {origin}")
    return origin


def run_pytest(
    copy: Path,
    targets: Sequence[str],
    *,
    plugins: Path,
    timeout: float,
    package: str = PACKAGE,
    env_override: Mapping[str, str] | None = None,
) -> RunReport:
    """Lance pytest dans la copie et relit le rapport du greffon.

    Chaque cible est contrôlée avant le lancement : identifiant valide, fichier
    strictement dans `tests/` de la copie, sans lien symbolique (`IsolationError`).
    """
    if not targets:
        raise IsolationError("aucune cible : pytest exécuterait toute la configuration")
    for target in targets:
        try:
            relative = target_file(target, "cible pytest")
        except CatalogueError as error:
            raise IsolationError(str(error)) from None
        if not resolve_inside(copy, relative, "tests").is_file():
            raise PathRefusalError(
                PathCause.ABSENT, f"{target} : fichier de tests absent de la copie {copy}"
            )
    report = plugins / "report.json"
    report.unlink(missing_ok=True)
    env = environment(copy, plugins, report, package)
    if env_override is not None:
        env.update(env_override)
    command = [
        sys.executable,
        "-m",
        "pytest",
        "-q",
        "-p",
        GUARD_MODULE,
        "-p",
        "no:cacheprovider",
        "--rootdir",
        str(copy),
        "-c",
        str(copy / "pyproject.toml"),
        *targets,
    ]
    try:
        completed = subprocess.run(
            command,
            cwd=copy,
            env=env,
            capture_output=True,
            encoding=ENCODING,
            errors="replace",
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return RunReport(returncode=-1, timed_out=True, origin=None, collect_errors=(), tests=())
    if not report.is_file():
        return RunReport(
            returncode=completed.returncode,
            timed_out=False,
            origin=None,
            collect_errors=("<aucun rapport du greffon>",),
            tests=(),
        )
    data = json.loads(report.read_text(encoding=ENCODING))
    origin = verify_origin(copy, data["origin"], completed.returncode)
    return RunReport(
        returncode=completed.returncode,
        timed_out=False,
        origin=origin,
        collect_errors=tuple(data["collect_errors"]),
        tests=tuple(
            TestReport(**{**t, "third_party": tuple(t.get("third_party", ()))})
            for t in data["tests"]
        ),
    )


# --- Classement --------------------------------------------------------------------


def _is_invalid(report: RunReport) -> bool:
    # Code de sortie 2 (interrompu), 3 (erreur interne), 4 (usage) ou 5 (rien collecté) :
    # aucune exécution valide des tests, donc jamais un défaut détecté.
    return bool(report.collect_errors) or report.returncode in {2, 3, 4, 5}


def classify(designated: RunReport, subset: RunReport | None) -> tuple[Outcome, tuple[str, ...]]:
    """Issue d'un défaut à partir des deux exécutions (tests désignés, puis sous-ensemble)."""
    if designated.timed_out:
        return Outcome.TIMEOUT, ()
    if _is_invalid(designated):
        return Outcome.INVALID, designated.collect_errors
    if designated.relevant_failures():
        return Outcome.KILLED, designated.relevant_failures()
    if subset is None:
        return (
            (Outcome.CRASHED, designated.other_failures())
            if designated.other_failures()
            else (
                Outcome.SURVIVED,
                (),
            )
        )
    if subset.timed_out:
        return Outcome.TIMEOUT, ()
    if _is_invalid(subset):
        return Outcome.INVALID, subset.collect_errors
    if subset.relevant_failures():
        return Outcome.KILLED_ELSEWHERE, subset.relevant_failures()
    crashes = tuple(dict.fromkeys(designated.other_failures() + subset.other_failures()))
    if crashes:
        return Outcome.CRASHED, crashes
    return Outcome.SURVIVED, ()


# --- Répertoires de travail : identification et nettoyage après interruption -------

WORKSPACE_PREFIX = "pepforge_etape_a_"
WORKSPACE_MARKER = "etape_a_workspace.json"
WORKSPACE_LOCK = "etape_a_workspace.lock"
WORKSPACE_TOOL = "pepforge-etape-a-mutations"


def _lock(fd: int) -> bool:
    """Verrou exclusif non bloquant ; libéré par le système à la mort du processus."""
    os.lseek(fd, 0, os.SEEK_SET)
    try:
        if sys.platform == "win32":
            import msvcrt

            msvcrt.locking(fd, msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        return False
    return True


def _unlock(fd: int) -> None:
    os.lseek(fd, 0, os.SEEK_SET)
    if sys.platform == "win32":
        import msvcrt

        msvcrt.locking(fd, msvcrt.LK_UNLCK, 1)
    else:
        import fcntl

        fcntl.flock(fd, fcntl.LOCK_UN)


# Âge minimal d'un répertoire sans marqueur avant suppression : la création du
# marqueur suit `mkdtemp` de quelques millisecondes ; une heure exclut toute
# instance en démarrage. Valeur de fonctionnement de l'outil, non scientifique.
UNMARKED_MIN_AGE = 3600.0


@contextlib.contextmanager
def workspace(temp_root: Path | None = None) -> Iterator[Path]:
    """Répertoire de travail d'une campagne, identifiable et verrouillé tant qu'elle vit.

    Ordre : création (`mkdtemp`, préfixe `WORKSPACE_PREFIX`), verrou exclusif sur
    `WORKSPACE_LOCK`, puis seulement le marqueur `WORKSPACE_MARKER` (outil, pid,
    machine, date). Un marqueur présent prouve donc que le verrou a été pris.
    Fermeture : `_close_workspace`. Après un `SIGKILL`, le système libère le
    verrou : le répertoire reste, marqué et déverrouillé, donc reconnaissable par
    `clean_stale_workspaces`.
    """
    base = Path(tempfile.mkdtemp(prefix=WORKSPACE_PREFIX, dir=temp_root))
    lock = os.open(base / WORKSPACE_LOCK, os.O_RDWR | os.O_CREAT | getattr(os, "O_BINARY", 0))
    locked = False
    try:
        os.write(lock, b"0")
        locked = _lock(lock)
        if not locked:
            raise IsolationError(f"{base} : verrou du répertoire de travail indisponible")
        marker = {
            "tool": WORKSPACE_TOOL,
            "pid": os.getpid(),
            "host": socket.gethostname(),
            "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        }
        (base / WORKSPACE_MARKER).write_text(json.dumps(marker), encoding=ENCODING)
        yield base
    finally:
        _close_workspace(base, lock, locked)


def _ascii_escaped(message: str) -> str:
    """Message en ASCII pur, caractères non ASCII échappés (`\\xe9`, `\\u2013`…)."""
    return "".join(
        char
        if char.isascii()
        else (f"\\x{ord(char):02x}" if ord(char) < 0x100 else f"\\u{ord(char):04x}")
        if ord(char) < 0x10000
        else f"\\U{ord(char):08x}"
        for char in message
    )


def _report(message: str, stream: TextIO | None = None) -> None:
    """Signalement qui ne lève jamais : il ne doit pas remplacer l'erreur signalée.

    Une console qui n'est pas en UTF-8 (cp1252 sous Windows) ne sait pas encoder
    certains chemins : `print` lèverait alors `UnicodeEncodeError`, qui n'est pas
    une `OSError` et remplacerait l'exception de la campagne. Le message est alors
    réécrit en ASCII échappé ; si même cette écriture échoue (flux fermé…), le
    signalement est abandonné plutôt que de masquer l'erreur d'origine.
    """
    target = sys.stderr if stream is None else stream
    try:
        target.write(message + "\n")
    except UnicodeEncodeError:
        with contextlib.suppress(Exception):
            target.write(_ascii_escaped(message) + "\n")
    except Exception:  # un signalement ne masque jamais l'erreur d'origine
        return
    with contextlib.suppress(Exception):
        target.flush()


def _remove_entry(entry: Path) -> None:
    """Supprime une entrée sans jamais suivre de lien (un lien est retiré, pas sa cible)."""
    if _is_link(entry) or not entry.is_dir():
        entry.unlink()
    else:
        shutil.rmtree(entry)


def _close_workspace(base: Path, lock: int, locked: bool) -> None:
    """Ferme le répertoire de travail sans jamais lever d'`OSError`.

    Une erreur de suppression (fréquente sous Windows : fichier encore ouvert) ne
    masque donc jamais l'exception d'origine de la campagne ; elle est signalée sur
    la sortie d'erreur avec le répertoire restant. Ordre :

    1. contenu supprimé, marqueur et verrou conservés ; en cas d'échec, le
       répertoire reste marqué et sera reconnu abandonné au lancement suivant ;
    2. marqueur retiré **avant** la libération du verrou : un nettoyage concurrent
       qui obtient le verrou ne trouve donc jamais un marqueur d'instance vivante ;
    3. verrou libéré et fermé, puis verrou et répertoire supprimés ; en cas
       d'échec, il reste un répertoire sans marqueur, supprimé au lancement suivant
       après `UNMARKED_MIN_AGE`.
    """
    try:
        for entry in sorted(base.iterdir()):
            if entry.name not in {WORKSPACE_MARKER, WORKSPACE_LOCK}:
                _remove_entry(entry)
    except (OSError, PathRefusalError) as error:
        if locked:
            _unlock(lock)
        os.close(lock)
        _report(
            f"répertoire de travail conservé, marqué, supprimé au prochain lancement : "
            f"{base} ({error})"
        )
        return
    try:
        (base / WORKSPACE_MARKER).unlink(missing_ok=True)
    finally:
        if locked:
            _unlock(lock)
        os.close(lock)
    try:
        (base / WORKSPACE_LOCK).unlink(missing_ok=True)
        base.rmdir()
    except OSError as error:
        _report(
            f"répertoire de travail conservé sans marqueur, supprimé au prochain lancement "
            f"après {UNMARKED_MIN_AGE:g} s : {base} ({error})"
        )


@dataclasses.dataclass(frozen=True)
class Leftovers:
    """Répertoires laissés par une campagne interrompue : supprimés, ou conservés et motivés."""

    removed: tuple[Path, ...]
    kept: tuple[tuple[Path, str], ...]


def _lock_is_free(lock_path: Path, still_abandoned: Callable[[], str | None]) -> str | None:
    """`None` si le verrou est libre et que l'état relu, verrou tenu, reste abandonné.

    Retourne sinon le motif de conserver le répertoire. Un verrou absent est libre.
    """
    if not lock_path.exists():
        return still_abandoned()
    try:
        lock = os.open(lock_path, os.O_RDWR | getattr(os, "O_BINARY", 0))
    except OSError:
        return "verrou inaccessible"
    try:
        if not _lock(lock):
            return "instance active"
        try:
            return still_abandoned()
        finally:
            _unlock(lock)
    finally:
        os.close(lock)


def _stale_reason(entry: Path, unmarked_min_age: float) -> str | None:
    """`None` si `entry` est un répertoire abandonné supprimable, sinon le motif de le garder.

    Répertoire marqué : marqueur de cet outil, créé sur cette machine, verrou libre ;
    le marqueur est relu une fois le verrou obtenu (un propriétaire qui termine
    retire le marqueur avant de libérer son verrou).

    Répertoire sans marqueur (mort entre `mkdtemp` et le marqueur, ou fermeture
    inachevée) : supprimé seulement s'il ne contient rien d'autre que le verrou,
    s'il est plus ancien que `unmarked_min_age` et si son verrou est libre ; sinon
    conservé. Aucun répertoire n'est jamais repris par une autre instance :
    abandonné une fois, il le reste.
    """
    if _is_link(entry) or not entry.is_dir():
        return "pas un répertoire ordinaire"
    marker = entry / WORKSPACE_MARKER
    lock_path = entry / WORKSPACE_LOCK
    if _is_link(marker) or _is_link(lock_path):
        return "marqueur ou verrou remplacé par un lien"
    if not marker.exists():
        return _unmarked_reason(entry, unmarked_min_age)
    try:
        data = json.loads(marker.read_text(encoding=ENCODING))
    except (OSError, ValueError):
        return "marqueur illisible"
    if not isinstance(data, dict) or data.get("tool") != WORKSPACE_TOOL:
        return "marqueur d'un autre outil"
    if data.get("host") != socket.gethostname():
        return f"créé sur une autre machine ({data.get('host')!r}) : verrou non vérifiable"

    def still_marked() -> str | None:
        if not marker.is_file():
            return "instance en cours de fermeture"
        return None

    reason = _lock_is_free(lock_path, still_marked)
    if reason == "instance active":
        return f"instance active (pid {data.get('pid')})"
    return reason


def _unmarked_reason(entry: Path, unmarked_min_age: float) -> str | None:
    def contents_reason() -> str | None:
        names = {child.name for child in entry.iterdir()}
        if WORKSPACE_MARKER in names:
            return "marqueur apparu pendant l'examen"
        if names - {WORKSPACE_LOCK}:
            return "sans marqueur, contenu inconnu"
        return None

    unknown = contents_reason()
    if unknown is not None:
        return unknown
    age = time.time() - os.lstat(entry).st_mtime
    if age < unmarked_min_age:
        return f"sans marqueur, récent ({age:.0f} s) : instance en démarrage possible"
    return _lock_is_free(entry / WORKSPACE_LOCK, contents_reason)


def clean_stale_workspaces(
    temp_root: Path | None = None, *, unmarked_min_age: float = UNMARKED_MIN_AGE
) -> Leftovers:
    """Supprime les répertoires de travail abandonnés ; ne touche à rien d'autre.

    Seuls les répertoires `WORKSPACE_PREFIX*` directement sous `temp_root` (par
    défaut le répertoire temporaire du système) sont examinés, selon les règles de
    `_stale_reason`. Tout autre répertoire est conservé et rapporté avec son motif ;
    une entrée illisible est conservée avec la cause du refus.
    """
    top = Path(temp_root) if temp_root is not None else Path(tempfile.gettempdir())
    removed: list[Path] = []
    kept: list[tuple[Path, str]] = []
    for entry in sorted(top.glob(f"{WORKSPACE_PREFIX}*")):
        try:
            reason = _stale_reason(entry, unmarked_min_age)
        except (OSError, PathRefusalError) as error:
            reason = f"examen impossible : {error}"
        if reason is not None:
            kept.append((entry, reason))
            continue
        try:
            shutil.rmtree(entry)
        except OSError as error:
            kept.append((entry, f"suppression incomplète : {error}"))
        else:
            removed.append(entry)
    return Leftovers(tuple(removed), tuple(kept))


GUARD_DETAIL = "arrêté par une garde du code (assertion levée dans src/)"
CRASH_DETAIL = "échecs par exception hors assertion seulement"


def crash_detail(failing: Sequence[str], guards: set[str]) -> str:
    """Libellé d'un `crashed` : garde du code, crash ordinaire, ou les deux (Q-A42-3 a)."""
    stopped = [nodeid for nodeid in failing if nodeid in guards]
    if not stopped:
        return CRASH_DETAIL
    if len(stopped) == len(failing):
        return GUARD_DETAIL
    return f"{GUARD_DETAIL} pour {len(stopped)} test(s) ; {CRASH_DETAIL} pour les autres"


def run_mutant(
    mutant: Mutant,
    pristine: Path,
    subset: Sequence[str],
    *,
    plugins: Path,
    timeout: float,
    available: frozenset[str] = frozenset(),
    package: str = PACKAGE,
    scratch: Path | None = None,
) -> MutantResult:
    """Un défaut dans une copie neuve, créée sous `scratch` (le répertoire de la campagne)."""
    if mutant.equivalent is not None:
        return MutantResult(mutant.id, Outcome.EQUIVALENT, mutant.equivalent)
    missing = sorted(set(mutant.requires) - available)
    if missing:
        return MutantResult(mutant.id, Outcome.NOT_EVALUABLE, f"ressource absente : {missing}")
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=f"etape_a_{mutant.id}_", dir=scratch) as work:
        copy = Path(work)
        for name in COPIED:
            source = pristine / name
            if source.is_dir():
                shutil.copytree(source, copy / name)
            else:
                shutil.copy2(source, copy / name)
        try:
            apply_mutant(copy, mutant)
        except UnreadableDataError as error:
            seconds = round(time.monotonic() - start, 2)
            return MutantResult(mutant.id, Outcome.INVALID, str(error), (), seconds)
        designated = run_pytest(
            copy, mutant.tests, plugins=plugins, timeout=timeout, package=package
        )
        second = None
        if not (designated.timed_out or _is_invalid(designated) or designated.relevant_failures()):
            second = run_pytest(copy, subset, plugins=plugins, timeout=timeout, package=package)
    outcome, failing = classify(designated, second)
    guards = set(designated.guard_failures() + (() if second is None else second.guard_failures()))
    crossed = dict(designated.third_party_failures())
    if second is not None:
        crossed.update(second.third_party_failures())
    detail = {
        Outcome.KILLED: "test désigné en échec sur une assertion",
        Outcome.KILLED_ELSEWHERE: "seul un test non désigné échoue sur une assertion",
        Outcome.SURVIVED: "aucun test en échec",
        Outcome.CRASHED: CRASH_DETAIL,
        Outcome.INVALID: "erreur d'import, de syntaxe ou de collecte",
        Outcome.TIMEOUT: f"délai de {timeout:g} s dépassé",
    }[outcome]
    if outcome is Outcome.CRASHED:
        detail = crash_detail(failing, guards)
    seconds = round(time.monotonic() - start, 2)
    return MutantResult(
        mutant.id,
        outcome,
        detail,
        failing,
        seconds,
        tuple(sorted(guards)),
        tuple(sorted(crossed.items())),
    )


def baseline(
    pristine: Path, targets: Sequence[str], *, plugins: Path, timeout: float, package: str = PACKAGE
) -> RunReport:
    """Les tests doivent réussir sur la copie non mutée, sinon aucun échec n'est attribuable."""
    report = run_pytest(pristine, targets, plugins=plugins, timeout=timeout, package=package)
    if report.timed_out or _is_invalid(report) or report.returncode != 0:
        raise CatalogueError(
            f"référence non mutée en échec (code {report.returncode}) : "
            f"{report.relevant_failures() + report.other_failures() + report.collect_errors}"
        )
    return report


def campaign(
    catalogue: Catalogue,
    root: Path = REPO,
    *,
    timeout: float = 120.0,
    available: frozenset[str] = frozenset(),
    package: str = PACKAGE,
    temp_root: Path | None = None,
) -> list[MutantResult]:
    """Exécute tout le catalogue dans des copies isolées ; le dépôt réel est contrôlé.

    Au lancement, les répertoires laissés par une campagne interrompue sont
    supprimés s'ils sont reconnus abandonnés, et conservés sinon ; chacun est
    affiché (`clean_stale_workspaces`). Toutes les copies de la campagne vivent
    ensuite sous un seul répertoire de travail verrouillé (`workspace`).
    """
    leftovers = clean_stale_workspaces(temp_root)
    for path in leftovers.removed:
        _report(f"copie d'une campagne interrompue supprimée : {path}", sys.stdout)
    for path, reason in leftovers.kept:
        _report(f"répertoire conservé : {path} ({reason})", sys.stdout)
    results: list[MutantResult] = []
    with guarded(root), workspace(temp_root) as base:
        (base / "plugins").mkdir()
        plugins = write_guard(base / "plugins")
        pristine = make_copy(root, base / "pristine")
        if tree_digest(pristine / "src") != tree_digest(root / "src"):
            raise IntegrityError("la copie de référence diffère de src/")
        designated = sorted({t for m in catalogue.mutants for t in m.tests})
        baseline(
            pristine,
            [*catalogue.subset, *designated],
            plugins=plugins,
            timeout=timeout,
            package=package,
        )
        for mutant in catalogue.mutants:
            results.append(
                run_mutant(
                    mutant,
                    pristine,
                    catalogue.subset,
                    plugins=plugins,
                    timeout=timeout,
                    available=available,
                    package=package,
                    scratch=base,
                )
            )
    return results


THIRD_PARTY = ("gemmi", "yaml")
"""Mêmes paquets que `THIRD_PARTY` du greffon (contrôlé par les tests)."""
THIRD_PARTY_LIMIT = (
    "seules les frames Python sont visibles : une exception levée dans le code compilé "
    "de gemmi n'apparaît que par la frame Python qui l'appelle"
)
DISTRIBUTIONS = {"pytest": "pytest", "gemmi": "gemmi", "PyYAML": "PyYAML"}


def tool_versions() -> dict[str, str | None]:
    """Versions installées de Python, pytest, gemmi et PyYAML (A4.3, condition 2)."""
    versions: dict[str, str | None] = {"python": sys.version.split()[0]}
    for label, distribution in DISTRIBUTIONS.items():
        try:
            versions[label] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            versions[label] = None
    return versions


def results_document(results: Sequence[MutantResult], root: Path, seconds: float) -> dict[str, Any]:
    commit = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, encoding=ENCODING, check=False
    ).stdout.strip()
    counts = {o.value: sum(r.outcome is o for r in results) for o in Outcome}
    return {
        "commit": commit or None,
        "platform": sys.platform,
        "platform_detail": platform.platform(),
        "python": sys.version.split()[0],
        "versions": tool_versions(),
        "third_party_watched": {
            "packages": list(THIRD_PARTY),
            "limit": THIRD_PARTY_LIMIT,
        },
        "seconds": round(seconds, 1),
        "counts": counts,
        "detected": sum(r.outcome in DETECTED for r in results),
        "mutants": [
            {
                "id": r.id,
                "outcome": r.outcome.value,
                "detail": r.detail,
                "failing": list(r.failing),
                "guarded": list(r.guarded),
                "third_party": {nodeid: list(names) for nodeid, names in r.third_party},
                "seconds": r.seconds,
            }
            for r in results
        ],
    }


def detection_line(detected: int, results: Sequence[MutantResult]) -> str:
    """Bilan de la console : le dénominateur ne compte que les défauts exécutés (A4.3)."""
    equivalent = sum(r.outcome is Outcome.EQUIVALENT for r in results)
    executed = sum(r.outcome not in {Outcome.EQUIVALENT, Outcome.NOT_EVALUABLE} for r in results)
    line = f"{detected}/{executed} exécutés ({equivalent} équivalents non exécutés)"
    not_evaluable = sum(r.outcome is Outcome.NOT_EVALUABLE for r in results)
    if not_evaluable:
        line += f", {not_evaluable} non évaluables"
    return line


# --- Comparaison de deux fichiers de résultats (A4.4, arbitrages Q-A44-1 à Q-A44-10) ---

_ESCAPE = re.compile(r"\\(\\|[tnr]|x[0-9a-fA-F]{2}|u[0-9a-fA-F]{4}|U[0-9a-fA-F]{8})")
_SIMPLE_ESCAPES = {"\\": "\\", "t": "\t", "n": "\n", "r": "\r"}


def _unescape(match: re.Match[str]) -> str:
    """Une séquence de pytest (`unicode_escape`) : `\\\\` est une barre oblique littérale."""
    code = match.group(1)
    if code in _SIMPLE_ESCAPES:
        return _SIMPLE_ESCAPES[code]
    return chr(int(code[1:], 16))


_COMPARED_SETS = ("failing", "guarded")
_REPORTED_HEADER = ("commit", "platform", "platform_detail", "versions")


def normalize_nodeid(nodeid: str) -> str:
    """Identifiant de test comparable d'un système à l'autre (condition 3 de Firas).

    Le chemin (avant le premier `::`) prend le séparateur `/` ; dans la partie
    paramétrée (entre crochets), les échappements de pytest (`\\xe9`, `\\u03c9`,
    `\\U0001d70e`, `\\t`) sont décodés en une seule passe de gauche à droite, où
    `\\\\` est une barre oblique inverse littérale (remarque 1 de Firas, A4.4b) : elle
    n'ouvre jamais d'échappement. Le texte est ensuite mis en forme NFC. Un même cas
    s'écrit ainsi pareil sous Linux et sous Windows, échappé ou non.
    """
    path, sep, rest = nodeid.partition("::")
    path = path.replace("\\", "/")
    head, bracket, params = rest.partition("[")
    if bracket:
        params = _ESCAPE.sub(_unescape, params)
    return unicodedata.normalize("NFC", path + sep + head + bracket + params)


@dataclasses.dataclass(frozen=True)
class Difference:
    """Écart entre deux campagnes pour un défaut (ou pour l'en-tête)."""

    id: str
    field: str
    left: str
    right: str
    blocking: bool


def _mutants_by_id(document: Mapping[str, Any], label: str) -> dict[str, Mapping[str, Any]]:
    entries = document.get("mutants")
    if not isinstance(entries, list):
        raise CatalogueError(f"{label} : champ « mutants » absent ou mal formé")
    by_id: dict[str, Mapping[str, Any]] = {}
    for entry in entries:
        if not isinstance(entry, Mapping) or not isinstance(entry.get("id"), str):
            raise CatalogueError(f"{label} : entrée sans identifiant : {entry!r}")
        if entry["id"] in by_id:
            raise CatalogueError(f"{label} : défaut {entry['id']} présent deux fois")
        if not isinstance(entry.get("outcome"), str):
            raise CatalogueError(f"{label} : défaut {entry['id']} sans issue")
        by_id[entry["id"]] = entry
    return by_id


def _nodeids(entry: Mapping[str, Any], key: str) -> frozenset[str]:
    return frozenset(normalize_nodeid(str(n)) for n in entry.get(key) or [])


def _third_party(entry: Mapping[str, Any]) -> dict[str, tuple[str, ...]]:
    crossings = entry.get("third_party") or {}
    return {normalize_nodeid(str(k)): tuple(sorted(map(str, v))) for k, v in crossings.items()}


def _shown(values: frozenset[str]) -> str:
    return ", ".join(sorted(values)) or "—"


def compare_results(left: Mapping[str, Any], right: Mapping[str, Any]) -> list[Difference]:
    """Compare deux fichiers de résultats, défaut par défaut (A4.4, section 3.2).

    Bloquant : un défaut présent d'un seul côté, une issue différente, ou le motif
    différent d'un défaut non exécuté (`equivalent`, `not_evaluable`). Non bloquant,
    mais toujours présenté à Firas : tests en échec (`failing`, ou `killed_elsewhere`
    pour les tests du sous-ensemble), tests arrêtés par une garde (`guarded`) et
    traversées de dépendances tierces, quand l'issue est la même. Durées, commit,
    plateforme et versions ne sont jamais comparés : les versions qui diffèrent sont
    signalées sous l'identifiant `(en-tête)`, sans bloquer.
    """
    a = _mutants_by_id(left, "gauche")
    b = _mutants_by_id(right, "droite")
    differences: list[Difference] = []
    for key in _REPORTED_HEADER[3:]:
        va, vb = left.get(key) or {}, right.get(key) or {}
        for name in sorted(set(va) | set(vb)):
            if va.get(name) != vb.get(name):
                differences.append(
                    Difference(
                        "(en-tête)", f"version {name}", str(va.get(name)), str(vb.get(name)), False
                    )
                )
    for mutant_id in sorted(set(a) | set(b)):
        if mutant_id not in b or mutant_id not in a:
            differences.append(
                Difference(
                    mutant_id,
                    "présence",
                    "présent" if mutant_id in a else "absent",
                    "présent" if mutant_id in b else "absent",
                    True,
                )
            )
            continue
        ea, eb = a[mutant_id], b[mutant_id]
        if ea["outcome"] != eb["outcome"]:
            differences.append(
                Difference(mutant_id, "outcome", str(ea["outcome"]), str(eb["outcome"]), True)
            )
            continue
        if ea["outcome"] in {Outcome.EQUIVALENT.value, Outcome.NOT_EVALUABLE.value}:
            if ea.get("detail") != eb.get("detail"):
                differences.append(
                    Difference(
                        mutant_id, "detail", str(ea.get("detail")), str(eb.get("detail")), True
                    )
                )
            continue
        for key in _COMPARED_SETS:
            sa, sb = _nodeids(ea, key), _nodeids(eb, key)
            if sa != sb:
                label = (
                    "killed_elsewhere"
                    if key == "failing" and ea["outcome"] == Outcome.KILLED_ELSEWHERE.value
                    else key
                )
                differences.append(Difference(mutant_id, label, _shown(sa), _shown(sb), False))
        ta, tb = _third_party(ea), _third_party(eb)
        if ta != tb:
            differences.append(
                Difference(
                    mutant_id,
                    "third_party",
                    _shown(frozenset(f"{k} ({', '.join(v)})" for k, v in ta.items())),
                    _shown(frozenset(f"{k} ({', '.join(v)})" for k, v in tb.items())),
                    False,
                )
            )
    return differences


def load_results(path: Path) -> Mapping[str, Any]:
    """Lit un fichier de résultats en UTF-8 ; jamais d'écriture."""
    document = yaml.safe_load(path.read_text(encoding=ENCODING))
    if not isinstance(document, Mapping):
        raise CatalogueError(f"{path} : fichier de résultats mal formé")
    return document


def compare_main(left_path: Path, right_path: Path, out: TextIO | None = None) -> int:
    """`--compare A B` : 0 identiques, 1 écart bloquant, 3 écarts non bloquants seulement."""
    out = out if out is not None else sys.stdout
    try:
        left, right = load_results(left_path), load_results(right_path)
        differences = compare_results(left, right)
    except (OSError, yaml.YAMLError, CatalogueError) as error:
        print(f"comparaison impossible : {error}", file=out)
        return 2
    for key in _REPORTED_HEADER[:3]:
        print(f"{key:14s} {left.get(key)!s:44s} | {right.get(key)!s}", file=out)
    print(f"{'durée totale':14s} {left.get('seconds')!s:44s} | {right.get('seconds')!s}", file=out)
    for d in differences:
        kind = "BLOQUANT" if d.blocking else "à présenter"
        print(f"{d.id:12s} {d.field:17s} {kind:11s} {d.left} | {d.right}", file=out)
    blocking = sum(d.blocking for d in differences)
    print(
        f"{len(_mutants_by_id(left, 'gauche'))} défauts comparés : {blocking} écarts bloquants, "
        f"{len(differences) - blocking} écarts à présenter",
        file=out,
    )
    if blocking:
        return 1
    return 3 if differences else 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--catalogue", type=Path, default=CATALOGUE)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--timeout", type=float, default=120.0)
    parser.add_argument("--network", action="store_true", help="ressource réseau disponible")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument(
        "--compare",
        nargs=2,
        type=Path,
        metavar=("A", "B"),
        help="compare deux fichiers de résultats, défaut par défaut, sans rien écrire",
    )
    args = parser.parse_args(argv)
    if args.compare:
        return compare_main(*args.compare)
    try:
        output = results_path(args.results)
    except PathRefusalError as error:
        print(f"refusé : {error}")
        return 2
    catalogue = load_catalogue(args.catalogue)
    problems = check_sync(catalogue)
    if problems:
        print("catalogue désynchronisé :", *problems, sep="\n  ")
        return 1
    print(
        f"catalogue {args.catalogue.name} : étape {catalogue.stage}, {len(catalogue.mutants)} défauts"
    )
    if args.check_only:
        return 0
    if catalogue.stage is not Stage.A4_3:
        print(f"étape {catalogue.stage} : aucune campagne (catalogue non approuvé)")
        return 0
    start = time.monotonic()
    available = frozenset({"network"}) if args.network else frozenset()
    results = campaign(catalogue, timeout=args.timeout, available=available)
    document = results_document(results, REPO, time.monotonic() - start)
    write_results(document, output)
    for r in results:
        print(f"{r.id:12s} {r.outcome.value:17s} {r.detail}")
        for nodeid in r.failing:  # identifiant complet, cas paramétré compris (Q-A42-6 a)
            print(f"{'':30s} {nodeid}")
        for nodeid in r.guarded:
            print(f"{'':30s} {nodeid} (arrêté par une garde du code)")
        for nodeid, names in r.third_party:
            print(f"{'':30s} {nodeid} (traverse {', '.join(names)})")
    print(detection_line(document["detected"], results))
    print(f"durée totale : {document['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
