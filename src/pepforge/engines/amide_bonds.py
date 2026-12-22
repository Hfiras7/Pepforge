"""Liaisons amide d'un peptide CHARMM36m relues pour `geometry.after_minimization` (étape 9).

Données : `data/amide_bonds.yaml` (noms d'atomes relevés dans le `.rtf` versionné, arbitrage
Q-M9.3-10 (a) de Firas) ; frontière cis/trans relue dans `data/amide_cis.yaml`
(`cis_limit_degrees`, Q-M7-6), jamais recopiée. Ce module ne juge rien : il dit quels dièdres
mesurer et les mesure ; `pipeline/geometry_checks.py` compare l'entrée et la sortie.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.exceptions import ReferenceDataError

DATA_DIR = Path(__file__).parent / "data"
AMIDE_BONDS_FILE = DATA_DIR / "amide_bonds.yaml"
AMIDE_CIS_FILE = DATA_DIR / "amide_cis.yaml"

Point = tuple[float, float, float]
CIS, TRANS = "cis", "trans"


@dataclass(frozen=True)
class AmideDihedral:
    """Dièdre d'une liaison amide : quatre atomes (décalage de résidu, nom CHARMM)."""

    atoms: tuple[tuple[int, str], ...]
    source: str


@dataclass(frozen=True)
class AmideBondTable:
    """Contenu de `amide_bonds.yaml`, avec la frontière cis/trans relue dans `amide_cis.yaml`."""

    between_residues: AmideDihedral
    bond: tuple[tuple[int, str], tuple[int, str]]
    """Liaison C(i)–N(i+1) qui doit exister dans le `.psf` pour que ω soit mesuré."""

    patches: Mapping[str, AmideDihedral | None]
    """Patch → dièdre lu dans le résidu patché, `None` si le patch ne porte aucune amide."""

    patch_sources: Mapping[str, str]
    cis_limit_degrees: float
    cis_source: str
    rtf_sha256: str


def _atoms(raw: Any, where: str, count: int = 4) -> tuple[tuple[int, str], ...]:
    if not isinstance(raw, list) or len(raw) != count:
        raise ReferenceDataError(f"{AMIDE_BONDS_FILE.name} : {where} : {count} atomes attendus")
    out: list[tuple[int, str]] = []
    for item in raw:
        if isinstance(item, list) and len(item) == 2 and isinstance(item[0], int):
            out.append((item[0], str(item[1])))
        elif isinstance(item, str):
            out.append((0, item))
        else:
            raise ReferenceDataError(f"{AMIDE_BONDS_FILE.name} : {where} : atome {item!r}")
    return tuple(out)


@cache
def load_amide_bonds() -> AmideBondTable:
    """Table des liaisons amide ; toute entrée mal formée lève `ReferenceDataError`."""
    raw = yaml.safe_load(AMIDE_BONDS_FILE.read_text(encoding="utf-8"))
    cis = yaml.safe_load(AMIDE_CIS_FILE.read_text(encoding="utf-8"))
    try:
        between = raw["between_residues"]
        bond = _atoms(between["bond"], "between_residues.bond", count=2)
        patches: dict[str, AmideDihedral | None] = {}
        sources: dict[str, str] = {}
        for entry in raw["patches"]:
            name = str(entry["patch"])
            source = " ".join(str(entry["source"]).split())
            if name in patches or not source:
                raise ReferenceDataError(
                    f"{AMIDE_BONDS_FILE.name} : patch {name} répété ou sans source"
                )
            atoms = entry["atoms"]
            patches[name] = None if atoms is None else AmideDihedral(_atoms(atoms, name), source)
            sources[name] = source
        table = AmideBondTable(
            between_residues=AmideDihedral(
                _atoms(between["atoms"], "between_residues"),
                " ".join(str(between["source"]).split()),
            ),
            bond=(bond[0], bond[1]),
            patches=patches,
            patch_sources=sources,
            cis_limit_degrees=float(cis["cis_limit_degrees"]),
            cis_source=" ".join(str(cis["source"]).split()),
            rtf_sha256=str(raw["rtf_sha256"]),
        )
    except (KeyError, TypeError, ValueError) as error:
        raise ReferenceDataError(
            f"{AMIDE_BONDS_FILE.name} : entrée mal formée ({error!r})"
        ) from None
    if not 0.0 < table.cis_limit_degrees < 180.0:
        raise ReferenceDataError(
            f"{AMIDE_CIS_FILE.name} : cis_limit_degrees {table.cis_limit_degrees} hors de ]0, 180["
        )
    if any(offset not in (0, 1) for offset, _ in table.between_residues.atoms):
        raise ReferenceDataError(f"{AMIDE_BONDS_FILE.name} : décalage de résidu hors de 0 et 1")
    for name, dihedral in table.patches.items():
        if dihedral is not None and any(offset != 0 for offset, _ in dihedral.atoms):
            raise ReferenceDataError(
                f"{AMIDE_BONDS_FILE.name} : {name} : un dièdre de patch se lit dans le seul "
                "résidu patché"
            )
    return table


def dihedral_degrees(points: Sequence[Point]) -> float | None:
    """Dièdre p0–p1–p2–p3 en degrés, dans [−180, 180] (convention IUPAC : vu de p1 vers p2,
    positif si p3 est tourné dans le sens horaire par rapport à p0 ; même calcul que
    `build.rotamers.dihedral`, que `engines` ne peut pas importer) ; `None` s'il n'est pas
    défini (p1 et p2 confondus, ou p0 ou p3 sur l'axe p1–p2)."""
    p0, p1, p2, p3 = points
    b0 = _sub(p0, p1)
    axis = _sub(p2, p1)
    b2 = _sub(p3, p2)
    norm = math.sqrt(_dot(axis, axis))
    if norm == 0.0:
        return None
    u = (axis[0] / norm, axis[1] / norm, axis[2] / norm)
    v = _sub(b0, _scale(u, _dot(b0, u)))
    w = _sub(b2, _scale(u, _dot(b2, u)))
    if _dot(v, v) == 0.0 or _dot(w, w) == 0.0:
        return None
    return math.degrees(math.atan2(_dot(_cross(u, v), w), _dot(v, w)))


def amide_class(angle: float, table: AmideBondTable) -> str:
    """`cis` si |dièdre| < frontière relue dans `amide_cis.yaml`, `trans` sinon."""
    return CIS if abs(angle) < table.cis_limit_degrees else TRANS


def _cross(u: Point, v: Point) -> Point:
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _dot(u: Point, v: Point) -> float:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _sub(u: Point, v: Point) -> Point:
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def _scale(u: Point, k: float) -> Point:
    return (u[0] * k, u[1] * k, u[2] * k)
