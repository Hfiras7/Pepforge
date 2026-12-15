"""Outils NAMD figés et prise en charge de leurs erreurs (étape 7, M7.1).

Arbitrage de Firas du 9 décembre 2026 (document M7.0, section 6) :

- le passage par psfgen (et NAMD, M7.2) est **au choix** : sans `NamdToolchain`, aucun
  outil externe n'est lancé ;
- outil absent ou SHA-256 différent de la valeur figée : `SKIPPED` nommé, jamais `PASS` ;
- code de retour non nul (139 compris), ou ligne contenant Warning, ERROR ou FATAL hors de
  la liste versionnée : `FAIL` classé (catégorie, code, ligne exacte, chemin du journal) ;
- ni correction automatique, ni relance, ni repli.

Les versions, les SHA-256 et les catégories sont lus dans `engines/data/namd_tools.yaml`,
chaque catégorie construite sur une erreur provoquée de M7.0.
"""

from __future__ import annotations

import hashlib
import os
import re
from dataclasses import dataclass, field
from enum import StrEnum
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.exceptions import ConfigurationError, ExternalToolError, ReferenceDataError
from pepforge.tools import ExternalTool

DATA_FILE = Path(__file__).parent / "data" / "namd_tools.yaml"

TOOL_CRASH = "tool_crash"
UNEXPECTED_WARNING = "unexpected_warning"
UNEXPECTED_OUTPUT = "unexpected_output"
"""Sortie sans la bannière figée de l'outil : la version lancée n'est pas prouvée."""


class RunStatus(StrEnum):
    """Issue d'un passage par un outil externe."""

    PASS = "PASS"
    FAIL = "FAIL"
    SKIPPED = "SKIPPED"


@dataclass(frozen=True)
class Category:
    category: str
    tool: str
    pattern: re.Pattern[str]
    cases: tuple[str, ...]


@dataclass(frozen=True)
class ToolsTable:
    """Contenu de `namd_tools.yaml`."""

    tools: dict[str, dict[str, Any]]
    flag_pattern: re.Pattern[str]
    accepted_flagged_lines: tuple[str, ...]
    echo_lines: dict[str, tuple[re.Pattern[str], ...]]
    """Lignes d'écho de l'environnement (dossier, machine, utilisateur), par outil : exclues
    de la recherche des lignes signalées seulement (revue high de M7.2a)."""
    categories: tuple[Category, ...]
    source: str


@cache
def load_tools_table() -> ToolsTable:
    raw = yaml.safe_load(DATA_FILE.read_text(encoding="utf-8"))
    try:
        categories = tuple(
            Category(
                category=str(item["category"]),
                tool=str(item["tool"]),
                pattern=re.compile(str(item["pattern"])),
                cases=tuple(str(c) for c in item["cases"]),
            )
            for item in raw["categories"]
        )
        table = ToolsTable(
            tools=dict(raw["tools"]),
            flag_pattern=re.compile(str(raw["flag_pattern"]), re.IGNORECASE),
            accepted_flagged_lines=tuple(str(x) for x in raw["accepted_flagged_lines"] or ()),
            echo_lines={
                str(tool): tuple(re.compile(str(p)) for p in patterns)
                for tool, patterns in (raw["echo_lines"] or {}).items()
            },
            categories=categories,
            source=str(raw["source"]),
        )
    except (KeyError, TypeError, re.error) as error:
        raise ReferenceDataError(f"{DATA_FILE.name} : entrée mal formée ({error!r})") from None
    for category in categories:
        if category.tool not in table.tools or not category.cases:
            raise ReferenceDataError(
                f"{DATA_FILE.name} : catégorie {category.category} sans outil connu ni cas M7.0"
            )
    return table


@dataclass(frozen=True)
class RunVerdict:
    """Verdict d'un passage, tel qu'il est rapporté."""

    tool: str
    status: RunStatus
    category: str | None = None
    returncode: int | None = None
    line: str | None = None
    """Ligne exacte de la sortie qui a décidé du `FAIL`, s'il y en a une."""

    log: Path | None = None
    reason: str = ""
    versions: dict[str, str] = field(default_factory=dict)

    def describe(self) -> str:
        parts = [f"{self.tool} : {self.status}"]
        if self.category:
            parts.append(f"catégorie {self.category}")
        if self.returncode is not None:
            parts.append(f"code {self.returncode}")
        if self.line:
            parts.append(f"ligne « {self.line} »")
        if self.log is not None:
            parts.append(f"journal {self.log}")
        if self.reason:
            parts.append(self.reason)
        return " ; ".join(parts)


def classify_output(tool: str, returncode: int, output: str, log: Path | None = None) -> RunVerdict:
    """Classe la sortie d'un outil selon la table versionnée (sans rien corriger)."""
    table = load_tools_table()
    if tool not in table.tools:
        raise ConfigurationError(f"outil inconnu de {DATA_FILE.name} : {tool}")
    lines = output.splitlines()
    echoes = table.echo_lines.get(tool, ())
    flagged = [
        line
        for line in lines
        if table.flag_pattern.search(line)
        and line.strip() not in table.accepted_flagged_lines
        and not any(echo.search(line) for echo in echoes)
    ]
    for category in table.categories:
        if category.tool != tool:
            continue
        for line in lines:
            if category.pattern.search(line):
                return RunVerdict(
                    tool, RunStatus.FAIL, category.category, returncode, line.strip(), log
                )
    if returncode != 0:
        last = flagged[0].strip() if flagged else (lines[-1].strip() if lines else None)
        return RunVerdict(tool, RunStatus.FAIL, TOOL_CRASH, returncode, last, log)
    if flagged:
        return RunVerdict(
            tool, RunStatus.FAIL, UNEXPECTED_WARNING, returncode, flagged[0].strip(), log
        )
    return RunVerdict(tool, RunStatus.PASS, None, returncode, None, log)


def _launchable(path: Path) -> bool:
    """Outil présent et exécutable, relu sur le disque à l'instant de l'appel."""
    return path.is_file() and os.access(path, os.X_OK)


@dataclass(frozen=True)
class NamdToolchain:
    """Option du passage par les outils NAMD : chemins des binaires et plateforme déclarée.

    Créer cette option est le seul moyen de lancer un outil externe (arbitrage M7.0) ;
    elle n'est jamais construite par défaut. La plateforme est déclarée, jamais devinée.
    """

    platform: str
    psfgen: Path | None = None
    namd3: Path | None = None
    timeout_seconds: float | None = None

    def __post_init__(self) -> None:
        table = load_tools_table()
        for tool in ("psfgen", "namd3"):
            if self.platform not in table.tools[tool]["platforms"]:
                known = ", ".join(sorted(table.tools[tool]["platforms"]))
                raise ConfigurationError(
                    f"plateforme {self.platform!r} inconnue pour {tool} (figées : {known})"
                )
        # Chemin absolu : le fichier dont on contrôle le SHA-256 est exactement celui qui est
        # lancé, quel que soit le répertoire de travail ou le PATH.
        for name in ("psfgen", "namd3"):
            path = getattr(self, name)
            if path is not None:
                object.__setattr__(self, name, Path(os.path.abspath(path)))

    def check(self, tool: str) -> RunVerdict | None:
        """`SKIPPED` nommé si l'outil est absent ou n'a pas le SHA-256 figé, sinon `None`."""
        table = load_tools_table()
        path = self.psfgen if tool == "psfgen" else self.namd3
        frozen = table.tools[tool]["platforms"][self.platform]
        if path is None or not path.is_file():
            return RunVerdict(
                tool, RunStatus.SKIPPED, reason=f"outil absent : {path if path else 'non déclaré'}"
            )
        if not os.access(path, os.X_OK):
            return RunVerdict(tool, RunStatus.SKIPPED, reason=f"outil non exécutable : {path}")
        if frozen.get("banner_read") is None:
            return RunVerdict(
                tool,
                RunStatus.SKIPPED,
                reason=(
                    f"{self.platform} : binaire jamais exécuté, bannière à relever avant usage "
                    "(Q-M7.0-1)"
                ),
            )
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != frozen["sha256"]:
            return RunVerdict(
                tool,
                RunStatus.SKIPPED,
                reason=(
                    f"SHA-256 {digest} différent de la valeur figée {frozen['sha256']} "
                    f"({table.tools[tool]['banner']}, {self.platform})"
                ),
            )
        return None

    def run(self, tool: str, args: list[str], cwd: Path, log_name: str) -> RunVerdict:
        """Lance l'outil une fois, écrit son journal, puis le classe (aucune relance)."""
        skipped = self.check(tool)
        if skipped is not None:
            return skipped
        table = load_tools_table()
        path = self.psfgen if tool == "psfgen" else self.namd3
        if path is None:  # exclu par check() ; garde nommée pour le typage
            raise ConfigurationError(f"{tool} : chemin non déclaré")
        frozen = table.tools[tool]["platforms"][self.platform]
        banner = table.tools[tool]["banner"]
        versions = {
            tool: banner,
            f"{tool}_platform": self.platform,
            f"{tool}_sha256": frozen["sha256"],
        }
        log = cwd / log_name
        # Arbitrage de Firas sur T14 (9 décembre 2026, selon Q-M7.0-7) : outil absent ou non
        # exécutable au lancement = SKIPPED nommé, sans version (rien n'a tourné) ; toute autre
        # impossibilité (délai dépassé, dossier de travail inaccessible, binaire non lançable)
        # = FAIL tool_crash. L'état de l'outil est relu au moment de l'erreur, jamais déduit
        # du type de l'exception (un outil absent fait échouer le lancement lui-même).
        try:
            result = ExternalTool(str(path)).capture(args, cwd=cwd, timeout=self.timeout_seconds)
        except (OSError, ExternalToolError) as error:
            if not _launchable(path):
                return RunVerdict(
                    tool,
                    RunStatus.SKIPPED,
                    reason=f"outil absent ou non exécutable au lancement : {path} "
                    f"({type(error).__name__} : {error})",
                )
            try:
                log.write_text(f"{type(error).__name__} : {error}\n", encoding="utf-8")
                written: Path | None = log
            except OSError:
                written = None  # dossier de travail inaccessible : la raison le dit
            return RunVerdict(
                tool,
                RunStatus.FAIL,
                TOOL_CRASH,
                None,
                None,
                written,
                reason=f"lancement impossible, outil présent et exécutable ({path}) : le "
                "lancement a échoué, ce n'est pas un plantage de l'outil : "
                f"{type(error).__name__} : {error}",
                versions=versions,
            )
        # Une ligne de stdout sans fin de ligne ne doit pas se coller à la première de stderr.
        separator = "\n" if result.stdout and not result.stdout.endswith("\n") else ""
        output = result.stdout + separator + result.stderr
        log.write_text(output, encoding="utf-8")
        verdict = classify_output(tool, result.returncode, output, log)
        read = next((line.strip() for line in output.splitlines() if banner in line), None)
        versions[f"{tool}_banner_read"] = read or "absente de la sortie"
        if verdict.status is RunStatus.PASS and read != frozen["banner_read"]:
            return RunVerdict(
                tool,
                RunStatus.FAIL,
                UNEXPECTED_OUTPUT,
                result.returncode,
                read,
                log,
                reason=f"bannière « {frozen['banner_read']} » attendue, lue : {read}",
                versions=versions,
            )
        return RunVerdict(
            verdict.tool,
            verdict.status,
            verdict.category,
            verdict.returncode,
            verdict.line,
            verdict.log,
            verdict.reason,
            versions,
        )
