"""Référence et cas limites de `equilibration.box_margin` (étape 9, M9.3.1).

Arbitrage Q-M9.3-12 (b) de Firas (22 décembre 2026, 12 h 33 UTC) : le calcul exact plus rapide
entre dans `src/`, et **la fonction actuelle est gardée comme référence dans les tests** ; le
test d'égalité exacte couvre aussi des cas limites (soluté plus étendu que la moitié du côté,
image la plus proche selon une diagonale sur deux ou trois axes, soluté posé contre une face).
Décision du même jour (13 h 00 UTC) : le carré s'écrit `d * d` dans la référence comme dans la
nouvelle fonction (contrôle fait avant le code, hors dépôt `etape-09/m9.3/m9.3.1/carre-dd/` :
aucune valeur changée sur les 109 appels des tests, les 15 trames du relevé M9.1 et les 27 cas
limites).

`reference_image_distance` est la fonction `image_distance` de `main` `763626e`, recopiée telle
quelle à ce carré près. `edge_cases` reconstruit les 27 cas limites de M9.3.0 (présentation,
section 6), dans le même ordre et avec la même graine que le prototype hors dépôt
(`prototype_elagage_v3.py`), pour que les cas soient exactement ceux qu'a vus Firas.
"""

from __future__ import annotations

import math
import random
from array import array
from collections.abc import Callable, Sequence
from functools import cache
from pathlib import Path

from pepforge.engines.namd_trajectory import DcdFrame, read_dcd
from pepforge.engines.psf import read_psf

Point = tuple[float, float, float]
DATA = Path(__file__).parent / "data" / "engines"
SEED = 20261222
"""Graine des cas synthétiques de M9.3.0 (prototype hors dépôt, `random.Random`)."""


def reference_image_distance(frame: DcdFrame, solute: list[int], side: float) -> float:
    """Force brute : plus petite distance entre un atome du soluté et un atome d'une des 26
    images voisines, toutes les paires de chaque image."""
    pos = [(frame.x[i], frame.y[i], frame.z[i]) for i in solute]
    best = math.inf
    shifts = [
        (i, j, k)
        for i in (-1, 0, 1)
        for j in (-1, 0, 1)
        for k in (-1, 0, 1)
        if (i, j, k) != (0, 0, 0)
    ]
    for sx, sy, sz in shifts:
        ox, oy, oz = sx * side, sy * side, sz * side
        for ax, ay, az in pos:
            for bx, by, bz in pos:
                dx = ax - bx - ox
                dy = ay - by - oy
                dz = az - bz - oz
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < best:
                    best = d2
    return math.sqrt(best)


def frame_of(points: Sequence[Point], side: float) -> DcdFrame:
    """Trame en doubles (les cas synthétiques ne passent pas par le float32 d'un DCD)."""
    return DcdFrame(
        (side, side, side),
        array("d", [p[0] for p in points]),
        array("d", [p[1] for p in points]),
        array("d", [p[2] for p in points]),
    )


def _rod(
    direction: Point,
    length: float,
    step: float,
    jitter: float = 0.0,
    rng: random.Random | None = None,
) -> list[Point]:
    n = int(length / step) + 1
    norm = math.sqrt(sum(d * d for d in direction))
    u = [d / norm for d in direction]
    origin = (0.0, 0.0, 0.0)
    points: list[Point] = []
    for k in range(n):
        # `origin[a] +` comme dans le prototype : même signe des zéros, mêmes points.
        p = [origin[a] + k * step * u[a] for a in range(3)]
        if jitter:
            assert rng is not None
            p = [x + rng.uniform(-jitter, jitter) for x in p]
        points.append((p[0], p[1], p[2]))
    return points


def _globule(n: int, rng: random.Random, stepmax: float = 1.5) -> list[Point]:
    x = y = z = 0.0
    points: list[Point] = []
    for _ in range(n):
        x += rng.uniform(-stepmax, stepmax)
        y += rng.uniform(-stepmax, stepmax)
        z += rng.uniform(-stepmax, stepmax)
        points.append((x, y, z))
    return points


@cache
def edge_cases() -> tuple[tuple[str, tuple[Point, ...], float], ...]:
    """Les 27 cas limites de M9.3.0 : (nom, points du soluté, côté)."""
    rng = random.Random(SEED)
    _count, frames = read_dcd(DATA / "m9_1" / "npt_r1.dcd")
    psf = read_psf(DATA / "m8_1" / "systeme.psf")
    solute = [k for k, a in enumerate(psf.atoms) if a.segment == psf.atoms[0].segment]
    cases: list[tuple[str, tuple[Point, ...], float]] = []

    def add(name: str, points: Sequence[Point], side: float) -> None:
        cases.append((name, tuple(points), side))

    for k, f in enumerate(frames):
        assert f.cell is not None
        add(
            f"réel : relevé M9.1, trame {k + 1}",
            [(f.x[i], f.y[i], f.z[i]) for i in solute],
            f.cell[0],
        )
    side = 40.0
    add("étendu : bâton selon x, 0,75 L", _rod((1, 0, 0), 0.75 * side, 1.5), side)
    add("étendu : bâton selon x, 0,98 L", _rod((1, 0, 0), 0.98 * side, 1.4), side)
    add(
        "étendu : bâton bruité selon x, 0,9 L",
        _rod((1, 0, 0), 0.9 * side, 1.5, jitter=0.3, rng=rng),
        side,
    )
    add("étendu : globule de 600 atomes", _globule(600, rng, stepmax=2.0), side)
    add("diagonale 2 axes : bâton (1,1,0), 1,2 L", _rod((1, 1, 0), 1.2 * side, 1.5), side)
    add(
        "diagonale 2 axes : bâton bruité (1,-1,0), 1,25 L",
        _rod((1, -1, 0), 1.25 * side, 1.5, jitter=0.3, rng=rng),
        side,
    )
    add("diagonale 3 axes : bâton (1,1,1), 1,5 L", _rod((1, 1, 1), 1.5 * side, 1.5), side)
    add(
        "diagonale 3 axes : bâton bruité (-1,1,1), 1,6 L",
        _rod((-1, 1, 1), 1.6 * side, 1.5, jitter=0.3, rng=rng),
        side,
    )
    blob = _globule(300, rng)
    top = max(p[0] for p in blob)
    face = [(p[0] - top + side / 2, p[1], p[2]) for p in blob]
    add("face : globule de 300 atomes contre x = +L/2", face, side)
    add("face : même globule translaté de +L", [(p[0] + side, p[1], p[2]) for p in face], side)
    add(
        "face : même globule translaté de (+3L, -2L, +5L)",
        [(p[0] + 3 * side, p[1] - 2 * side, p[2] + 5 * side) for p in face],
        side,
    )
    lattice = [(1.5 * i, 1.5 * j, 1.5 * k) for i in range(6) for j in range(6) for k in range(6)]
    add("dégénéré : réseau exact 6 × 6 × 6, pas 1,5 Å, côté 12 Å", lattice, 12.0)
    add("dégénéré : un seul atome", [(1.0, 2.0, 3.0)], side)
    for size, cube in ((1600, 60.0), (1600, 45.0)):
        for repeat in range(2):
            add(
                f"taille d'étude : globule de {size} atomes, côté {cube}, n° {repeat + 1}",
                _globule(size, rng),
                cube,
            )
    return tuple(cases)


def compare(
    fast: Callable[[DcdFrame, list[int], float], float], points: Sequence[Point], side: float
) -> tuple[float, float]:
    """(calcul de `src/`, référence) sur un même soluté."""
    frame = frame_of(points, side)
    solute = list(range(len(points)))
    return fast(frame, solute, side), reference_image_distance(frame, solute, side)
