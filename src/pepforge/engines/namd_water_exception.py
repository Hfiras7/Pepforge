"""Exception versionnée des deux lignes `Warning:` de NAMD 3.0.3 avec l'eau TIP3 (étape 8, M8.1).

Décision de Firas du 16 décembre 2026, 14 h 40 UTC (Q-M8.0-12) : les deux lignes exactes relevées
en R5 sont acceptées **seulement** si la sortie est celle de NAMD 3.0.3, si le toppar figé a le
SHA-256 déclaré, et si deux contrôles passent : le nombre de la première ligne égale le nombre
d'eaux TIP3 du `.psf` relu, et `BONDS` du bloc STRUCTURE SUMMARY égale les liaisons du `.psf`
moins les eaux. Sinon `FAIL` (catégorie `water_exception`). Toute autre ligne signalée reste
jugée par `namd_tools.classify_output`, sans exception.

NAMD n'est pas lancé sur le système solvaté à l'étape 8 (point unique avec PME : étape 9) ; le
classement est prêt et vérifié sur le journal du relevé R5.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.engines.namd_tools import RunStatus, RunVerdict, classify_output
from pepforge.engines.psf import PsfFile
from pepforge.exceptions import ReferenceDataError

DATA_FILE = Path(__file__).parent / "data" / "namd_water_exception.yaml"
TOPPAR_DIR = Path(__file__).parent.parent / "forcefields" / "data" / "charmm36m"
WATER_EXCEPTION = "water_exception"
SUMMARY = "Info: STRUCTURE SUMMARY:"
SUMMARY_END = "Info: *****************************"
BONDS_LINE = re.compile(r"^Info: (\d+) BONDS$")


@dataclass(frozen=True)
class WaterException:
    decision: str
    namd_banner: str
    toppar_file: str
    toppar_sha256: str
    water_residue: str
    ignored_pattern: re.Pattern[str]
    ignored_reason: str
    rigid_line: str
    rigid_reason: str


def _text(raw: Any, where: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ReferenceDataError(f"{DATA_FILE.name} : {where} absent ou vide")
    return raw.strip()


@lru_cache(maxsize=1)
def load_water_exception() -> WaterException:
    raw = yaml.safe_load(DATA_FILE.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{DATA_FILE.name} : contenu illisible")
    ignored, rigid = raw.get("ignored_bonds"), raw.get("rigid_water")
    if not isinstance(ignored, dict) or not isinstance(rigid, dict):
        raise ReferenceDataError(f"{DATA_FILE.name} : ignored_bonds ou rigid_water absent")
    return WaterException(
        decision=_text(raw.get("decision"), "decision"),
        namd_banner=_text(raw.get("namd_banner"), "namd_banner"),
        toppar_file=_text(raw.get("toppar_file"), "toppar_file"),
        toppar_sha256=_text(raw.get("toppar_sha256"), "toppar_sha256"),
        water_residue=_text(raw.get("water_residue"), "water_residue"),
        ignored_pattern=re.compile(_text(ignored.get("pattern"), "ignored_bonds.pattern")),
        ignored_reason=_text(ignored.get("reason"), "ignored_bonds.reason"),
        rigid_line=_text(rigid.get("line"), "rigid_water.line"),
        rigid_reason=_text(rigid.get("reason"), "rigid_water.reason"),
    )


@dataclass(frozen=True)
class ExceptionOutcome:
    """Lignes acceptées par l'exception, sortie restante et contrôles en échec."""

    accepted: tuple[str, ...]
    remaining: str
    problems: tuple[str, ...]
    notes: tuple[str, ...]


def _summary_bonds(lines: list[str]) -> int | None:
    starts = [i for i, line in enumerate(lines) if line.strip() == SUMMARY]
    if len(starts) != 1:
        return None
    for line in lines[starts[0] + 1 :]:
        if line.strip() == SUMMARY_END:
            return None
        found = BONDS_LINE.match(line.strip())
        if found:
            return int(found.group(1))
    return None


def apply_water_exception(
    output: str, psf: PsfFile, toppar: Path | None = None
) -> ExceptionOutcome:
    """Retire de la sortie les deux lignes exactes si les conditions et les deux contrôles de
    Q-M8.0-12 tiennent ; sinon les laisse et rend les contrôles en échec."""
    rule = load_water_exception()
    lines = output.splitlines()
    ignored = [line for line in lines if rule.ignored_pattern.match(line.strip())]
    rigid = [line for line in lines if line.strip() == rule.rigid_line]
    if not ignored and not rigid:
        return ExceptionOutcome((), output, (), ())
    problems: list[str] = []
    if not any(rule.namd_banner in line and line.startswith("Info: NAMD") for line in lines):
        problems.append(f"exception liée à {rule.namd_banner} : bannière absente de la sortie")
    path = toppar if toppar is not None else TOPPAR_DIR / rule.toppar_file
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != rule.toppar_sha256:
        problems.append(f"{rule.toppar_file} : SHA-256 {digest} ≠ {rule.toppar_sha256} déclaré")
    waters = len(
        {(a.segment, a.residue_number) for a in psf.atoms if a.residue_name == rule.water_residue}
    )
    bonds = len(psf.terms["NBOND"])
    if len(ignored) > 1 or len(rigid) > 1:
        problems.append("ligne de l'exception répétée")
    if rigid and not ignored:
        # Les deux contrôles de Q-M8.0-12 portent sur la ligne « Ignored N bonds » : sans elle,
        # la seconde ligne ne peut être rattachée à l'eau TIP3 du toppar figé.
        problems.append(
            f"« {rule.rigid_line} » sans la ligne « Ignored N bonds with zero force constants. » :"
            " contrôles de Q-M8.0-12 impossibles"
        )
    if ignored:
        found = rule.ignored_pattern.match(ignored[0].strip())
        count = int(found.group(1)) if found else -1
        if count != waters:
            problems.append(f"« {ignored[0].strip()} » : {count} ≠ {waters} eaux du .psf relu")
        summary = _summary_bonds(lines)
        if summary is None:
            problems.append("BONDS absent du bloc STRUCTURE SUMMARY")
        elif summary != bonds - waters:
            problems.append(
                f"BONDS de NAMD {summary} ≠ liaisons du .psf {bonds} − eaux {waters} = "
                f"{bonds - waters}"
            )
    if problems:
        return ExceptionOutcome((), output, tuple(problems), ())
    accepted = (*ignored, *rigid)
    remaining = "\n".join(line for line in lines if line not in accepted)
    notes = []
    if ignored:
        notes.append(f"{ignored[0].strip()} : accepté (Q-M8.0-12), {rule.ignored_reason}")
    if rigid:
        notes.append(f"{rule.rigid_line} : accepté (Q-M8.0-12), {rule.rigid_reason}")
    return ExceptionOutcome(tuple(a.strip() for a in accepted), remaining, (), tuple(notes))


def classify_namd_with_water(
    returncode: int, output: str, psf: PsfFile, log: Path | None = None
) -> tuple[RunVerdict, ExceptionOutcome]:
    """Classement de NAMD sur un système avec eau TIP3 : l'exception d'abord, puis
    `classify_output` sur la sortie restante. Contrôle de l'exception en échec : `FAIL`
    `water_exception` avec la ligne en cause."""
    outcome = apply_water_exception(output, psf)
    if outcome.problems:
        return (
            RunVerdict(
                "namd3",
                RunStatus.FAIL,
                WATER_EXCEPTION,
                returncode,
                outcome.problems[0],
                log,
            ),
            outcome,
        )
    return classify_output("namd3", returncode, outcome.remaining, log), outcome
