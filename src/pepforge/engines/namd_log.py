"""Lecture d'un journal NAMD 3.0.3 de minimisation ou de dynamique (étape 9).

Rien n'est jugé ici : la lecture rend ce que le journal imprime, lu par les motifs relevés en
M9.0 (`engines/data/namd_protocol.yaml`, `log_patterns`), jamais devinés. Lignes lues :

- `ETITLE:` et chaque ligne `ENERGY:` (une par pas pendant une minimisation, relevé M9.0) ;
- résumés de liste de paires « Info: N pairlist warnings in past M steps. » et lignes
  « Info: Pairlistdist is too small for N computes during timestep T. », comptés
  (arbitrage Q-M9-21 (c) : rapportés par phase, sans verdict) ;
- valeurs relues et comparées au protocole (Q-M9-28) : graine, température de Langevin,
  contraintes des liaisons H, pas de temps, ordre PME ;
- `Info: MARGIN` (Q-M9-23), `Info: PATCH DIMENSION` et la grille de patchs (Q-M9-22) ;
- `LINE MINIMIZER REDUCING GRADIENT FROM X TO Y`, rapporté sans verdict (Q-M9-26).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from pepforge.engines.namd_protocol import load_protocol_table
from pepforge.exceptions import StructureFormatError


@dataclass(frozen=True)
class EnergyRow:
    step: int
    values: dict[str, str]
    """Colonne (nommée par `ETITLE:`) → valeur telle qu'imprimée."""

    def number(self, column: str) -> float:
        return float(self.values[column])


@dataclass(frozen=True)
class RunLog:
    """Ce qu'un journal de minimisation ou de dynamique imprime, sans jugement."""

    etitle: tuple[str, ...]
    energies: tuple[EnergyRow, ...]
    pairlist_lines: int
    pairlist_warnings: int
    read_values: dict[str, str] = field(default_factory=dict)
    """`seed`, `langevin_temperature`, `rigid_bonds`, `timestep`, `pme_order`, `margin`,
    `patch_dimension` : valeur imprimée, quand la ligne figure dans le journal."""

    patch_grid: tuple[int, int, int] | None = None
    patch_away: tuple[int, int, int] | None = None
    reducing_gradient: tuple[tuple[str, str], ...] = ()
    bad_rows: tuple[str, ...] = ()
    """Lignes `ENERGY:` dont une colonne est illisible ou non finie, ou dont le nombre de
    colonnes diffère d'`ETITLE:` (rapportées, jamais réparées)."""

    pairlistdist_small_lines: int = 0
    """Lignes « Info: Pairlistdist is too small for N computes during timestep T. » (sans
    verdict, Q-M9-21 (c))."""


SINGLE_VALUES = (
    "seed",
    "langevin_temperature",
    "rigid_bonds",
    "timestep",
    "pme_order",
    "margin",
    "patch_dimension",
    "pme_grid_spacing",
    "pairlist_distance",
    "langevin_damping",
    "target_pressure",
    "piston_period",
    "piston_decay",
    "piston_temperature",
)


def read_run_log(text: str) -> RunLog:
    """Lit un journal ; `StructureFormatError` si `ETITLE:` manque ou est répété avec d'autres
    colonnes (aucune colonne supposée)."""
    patterns = load_protocol_table().patterns
    lines = [line.rstrip("\r") for line in text.splitlines()]
    titles = {tuple(line.split()[1:]) for line in lines if line.startswith("ETITLE:")}
    if len(titles) != 1:
        raise StructureFormatError(
            f"journal NAMD : {len(titles)} jeux de colonnes ETITLE: (un seul attendu)"
        )
    etitle = next(iter(titles))
    rows: list[EnergyRow] = []
    bad: list[str] = []
    pairlist_lines = pairlist_warnings = small_lines = 0
    values: dict[str, str] = {}
    grid: tuple[int, int, int] | None = None
    away: tuple[int, int, int] | None = None
    gradient: list[tuple[str, str]] = []
    for line in lines:
        if line.startswith("ENERGY:"):
            words = line.split()[1:]
            if len(words) != len(etitle):
                bad.append(line)
                continue
            try:
                numbers = [float(w) for w in words]
            except ValueError:
                bad.append(line)
                continue
            if not all(math.isfinite(x) for x in numbers):
                bad.append(line)
                continue
            rows.append(EnergyRow(int(numbers[0]), dict(zip(etitle, words, strict=True))))
            continue
        found = patterns["pairlist_warnings"].match(line)
        if found:
            pairlist_lines += 1
            pairlist_warnings += int(found.group(1))
            continue
        if patterns["pairlistdist_too_small"].match(line):
            small_lines += 1
            continue
        for key in SINGLE_VALUES:
            match = patterns[key].match(line)
            if match:
                if key in values and values[key] != match.group(1):
                    raise StructureFormatError(
                        f"journal NAMD : {key} imprimé deux fois avec deux valeurs "
                        f"({values[key]}, {match.group(1)})"
                    )
                values[key] = match.group(1)
        found = patterns["patch_grid"].match(line)
        if found:
            current = (int(found.group(1)), int(found.group(2)), int(found.group(3)))
            if grid is not None and grid != current:
                raise StructureFormatError("journal NAMD : deux grilles de patchs différentes")
            grid = current
        found = patterns["patch_away"].match(line)
        if found:
            current = (int(found.group(1)), int(found.group(2)), int(found.group(3)))
            if away is not None and away != current:
                raise StructureFormatError("journal NAMD : deux découpages k-AWAY différents")
            away = current
        found = patterns["reducing_gradient"].match(line)
        if found:
            gradient.append((found.group(1), found.group(2)))
    return RunLog(
        etitle,
        tuple(rows),
        pairlist_lines,
        pairlist_warnings,
        values,
        grid,
        away,
        tuple(gradient),
        tuple(bad),
        small_lines,
    )
