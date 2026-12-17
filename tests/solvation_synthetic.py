"""Boîte d'eau synthétique pour les tests de l'étape 8 (M8.1), sans la boîte de CHARMM-GUI.

La boîte déclarée (CHARMM-GUI) n'est jamais versionnée (licence, décision de Firas du
16 décembre 2026) : la CI teste la solvatation sur cette boîte **construite ici**, qui n'est pas
une eau équilibrée et ne sert à rien d'autre qu'aux tests. Motif : 8 eaux aux nœuds d'un réseau
cubique de pas `SPACING`, géométrie nominale du `.str` figé (O–H 0,9572 Å, H–O–H 104,52°, lues par
`water_geometry()`), orientations fixées ; pavé `TILES` fois sur chaque axe, écrit au format
`charmm_card_ext` à 10 décimales. Le motif passe le contrôle de chevauchement de la
reconstruction (O–O et H–H sous sa période).
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path

from pepforge.core.solvent import Vector
from pepforge.forcefields.charmm_water_ions import water_geometry
from pepforge.residues.solvation_rules import WaterBoxReference, parse_water_boxes

SPACING = 3.1
TILES = 6
DECIMALS = 10
KEY = "synthetique_tests"

_ORIENTATIONS = (
    (0.0, 0.0),
    (math.pi / 2, 0.3),
    (math.pi, 0.6),
    (3 * math.pi / 2, 0.9),
    (math.pi / 4, 1.2),
    (3 * math.pi / 4, 1.5),
    (5 * math.pi / 4, 1.8),
    (7 * math.pi / 4, 2.1),
)


def _water(o: Vector, phi: float, psi: float) -> tuple[Vector, Vector, Vector]:
    geometry = water_geometry()
    r = float(geometry.oh)
    half = math.radians(float(geometry.hoh_degrees)) / 2
    # Bissectrice dans le plan (x, y) tournée de phi ; plan de la molécule tourné de psi.
    bis = (math.cos(phi), math.sin(phi), 0.0)
    perp0 = (-math.sin(phi), math.cos(phi), 0.0)
    normal = (0.0, 0.0, 1.0)
    perp = tuple(math.cos(psi) * perp0[k] + math.sin(psi) * normal[k] for k in range(3))
    h1 = tuple(o[k] + r * (math.cos(half) * bis[k] + math.sin(half) * perp[k]) for k in range(3))
    h2 = tuple(o[k] + r * (math.cos(half) * bis[k] - math.sin(half) * perp[k]) for k in range(3))
    return o, (h1[0], h1[1], h1[2]), (h2[0], h2[1], h2[2])


def motif() -> list[tuple[Vector, Vector, Vector]]:
    out = []
    for index, (i, j, k) in enumerate(
        (i, j, k) for i in range(2) for j in range(2) for k in range(2)
    ):
        o = (i * SPACING, j * SPACING, k * SPACING)
        out.append(_water(o, *_ORIENTATIONS[index]))
    return out


def box_text(tiles: int = TILES, base: list[tuple[Vector, Vector, Vector]] | None = None) -> str:
    """Boîte pavée ; `base` remplace le motif (tests d'un motif fautif)."""
    period = 2 * SPACING
    base = motif() if base is None else base
    atoms: list[tuple[str, Vector]] = []
    for a in range(tiles):
        for b in range(tiles):
            for c in range(tiles):
                t = (a * period, b * period, c * period)
                for water in base:
                    for name, p in zip(("OH2", "H1", "H2"), water, strict=True):
                        atoms.append((name, (p[0] + t[0], p[1] + t[1], p[2] + t[2])))
    lines = ["* BOITE SYNTHETIQUE DES TESTS PEPFORGE (M8.1)", "*", f"{len(atoms):10d}  EXT"]
    for n, (name, p) in enumerate(atoms, start=1):
        residue = (n - 1) // 3 + 1
        lines.append(
            f"{n:10d}{residue:10d}  TIP3      {name:<8s}"
            f"{p[0]:20.{DECIMALS}f}{p[1]:20.{DECIMALS}f}{p[2]:20.{DECIMALS}f}"
            f"  WT{residue:<8d}{residue:<10d}{0.0:20.10f}"
        )
    return "\n".join(lines) + "\n"


def write_box(
    path: Path, tiles: int = TILES, base: list[tuple[Vector, Vector, Vector]] | None = None
) -> tuple[Path, WaterBoxReference]:
    """Écrit la boîte et rend sa déclaration (SHA-256 calculé sur le fichier écrit)."""
    path.write_text(box_text(tiles, base), encoding="ascii")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    period = 2 * SPACING
    reference = parse_water_boxes(
        {
            "boxes": {
                KEY: {
                    "label": "boîte synthétique des tests",
                    "file": path.name,
                    "sha256": digest,
                    "format": "charmm_card_ext",
                    "decimals": DECIMALS,
                    "residue": "TIP3",
                    "atoms": ["OH2", "H1", "H2"],
                    "waters": 8 * tiles**3,
                    "side_angstrom": tiles * period,
                    "side_source": "construction des tests",
                    "provenance": {"program": "tests/solvation_synthetic.py"},
                    "tiling": {
                        "period_angstrom": period,
                        "period_source": "construction des tests (2 × SPACING)",
                        "motif_waters": 8,
                        "motif_waters_source": "construction des tests (réseau 2 × 2 × 2)",
                    },
                    "limitations": ["boîte de test, pas une eau équilibrée"],
                }
            }
        }
    )[KEY]
    return path, reference
