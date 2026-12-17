"""Lecture d'une boîte d'eau déclarée (étape 8, M8.1).

La boîte n'est jamais versionnée (décision de Firas du 16 décembre 2026, 14 h 40 UTC) : elle
est désignée au lancement par son chemin, et **refusée si son SHA-256 diffère** de celui
déclaré dans `residues/data/water_boxes.yaml`, comme les binaires de NAMD.

Format relevé sur `step2.1_waterbox.crd` (CHARMM-GUI v3.7, CHARMM 47a2) : titre en lignes
commençant par `*`, puis `N  EXT`, puis une ligne par atome : numéro, numéro de résidu, résidu,
nom, x, y, z, segment, numéro dans le segment, poids. Rien n'est deviné : nombre d'atomes,
résidu, ordre `OH2 H1 H2`, nombre d'eaux et nombre de décimales doivent être ceux déclarés,
sinon `WaterBoxError` nommée.
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path

from pepforge.core.solvent import Vector, WaterBox
from pepforge.exceptions import WaterBoxError
from pepforge.residues.solvation_rules import WaterBoxReference

EXT_FORMAT = "charmm_card_ext"


def read_water_box(path: Path, reference: WaterBoxReference) -> WaterBox:
    """Lit et contrôle la boîte déclarée ; tout écart lève `WaterBoxError`."""
    try:
        content = path.read_bytes()
    except OSError as error:
        raise WaterBoxError(
            f"boîte d'eau {reference.key} : {path} illisible ({type(error).__name__})"
        ) from error
    digest = hashlib.sha256(content).hexdigest()
    if digest != reference.sha256:
        raise WaterBoxError(
            f"boîte d'eau {reference.key} : SHA-256 {digest} ≠ {reference.sha256} déclaré "
            f"({path.name}) : fichier refusé"
        )
    if reference.format != EXT_FORMAT:
        raise WaterBoxError(f"boîte d'eau {reference.key} : format {reference.format} non lu")
    try:
        lines = content.decode("ascii").splitlines()
    except UnicodeDecodeError as error:
        raise WaterBoxError(f"boîte d'eau {reference.key} : fichier non ASCII") from error
    i = 0
    while i < len(lines) and lines[i].startswith("*"):
        i += 1
    words = lines[i].split() if i < len(lines) else []
    if len(words) != 2 or words[1] != "EXT" or not words[0].isdecimal():
        raise WaterBoxError(f"boîte d'eau {reference.key} : ligne « N EXT » absente")
    count = int(words[0])
    per = len(reference.atoms)
    if per != 3:
        raise WaterBoxError(f"boîte d'eau {reference.key} : {per} atomes par eau déclarés, 3 lus")
    if count != reference.waters * per or len(lines) < i + 1 + count:
        raise WaterBoxError(
            f"boîte d'eau {reference.key} : {count} atomes annoncés, "
            f"{reference.waters} × {per} déclarés"
        )
    waters: list[tuple[Vector, Vector, Vector]] = []
    current: list[Vector] = []
    for offset, raw in enumerate(lines[i + 1 : i + 1 + count]):
        number = i + 2 + offset
        fields = raw.split()
        if len(fields) < 10:
            raise WaterBoxError(f"boîte d'eau {reference.key} : ligne {number} incomplète")
        expected = reference.atoms[offset % per]
        if fields[2] != reference.residue or fields[3] != expected:
            raise WaterBoxError(
                f"boîte d'eau {reference.key} : ligne {number} : {fields[2]} {fields[3]}, "
                f"{reference.residue} {expected} attendu"
            )
        for value in fields[4:7]:
            decimals = len(value.split(".", 1)[1]) if "." in value else 0
            if decimals != reference.decimals:
                raise WaterBoxError(
                    f"boîte d'eau {reference.key} : ligne {number} : {decimals} décimales, "
                    f"{reference.decimals} déclarées"
                )
        try:
            x, y, z = (float(v) for v in fields[4:7])
        except ValueError:
            raise WaterBoxError(
                f"boîte d'eau {reference.key} : ligne {number} : coordonnée illisible"
            ) from None
        if not all(math.isfinite(v) for v in (x, y, z)):
            raise WaterBoxError(f"boîte d'eau {reference.key} : ligne {number} : non finie")
        current.append((x, y, z))
        if len(current) == per:
            waters.append((current[0], current[1], current[2]))
            current = []
    return WaterBox(
        key=reference.key, waters=tuple(waters), decimals=reference.decimals, sha256=digest
    )
