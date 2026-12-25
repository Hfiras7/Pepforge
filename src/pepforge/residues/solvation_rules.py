"""Données de la solvatation (étape 8, M8.1) : boîtes d'eau déclarées et règles de construction.

- `water_boxes.yaml` : boîtes d'eau déclarées (fichier, SHA-256, format, nombre d'eaux, côté,
  provenance, pavage avec sa période et son motif, limitations). Le fichier d'une boîte n'est
  jamais versionné (décision de Firas du 16 décembre 2026, 14 h 40 UTC) ;
- `solvation.yaml` : règles de construction (forme, centre, marge, garde, retrait des eaux,
  volume du soluté, nombre et placement des ions), chacune avec sa décision.

Le chargement vérifie la présence de chaque valeur et de chaque source : une donnée absente
lève `ReferenceDataError`, jamais une valeur par défaut.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import read_data_file

WATER_BOXES = "water_boxes.yaml"
SOLVATION = "solvation.yaml"


def _text(raw: Any, where: str, name: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ReferenceDataError(f"{name} : {where} absent ou vide")
    return " ".join(raw.split())


def _number(raw: Any, where: str, name: str) -> float:
    if isinstance(raw, bool) or not isinstance(raw, int | float) or raw <= 0:
        raise ReferenceDataError(f"{name} : {where} absent, non numérique ou non positif")
    return float(raw)


def _integer(raw: Any, where: str, name: str) -> int:
    if isinstance(raw, bool) or not isinstance(raw, int) or raw <= 0:
        raise ReferenceDataError(f"{name} : {where} doit être un entier positif")
    return raw


@dataclass(frozen=True)
class TilingDeclaration:
    """Pavage déclaré d'une boîte par son motif (Q-M8.0-15 (b)) : période et nombre d'eaux du
    motif, déclarés avec leur source, jamais codés en dur."""

    period_angstrom: float
    period_source: str
    motif_waters: int
    motif_waters_source: str


@dataclass(frozen=True)
class WaterBoxReference:
    """Boîte d'eau déclarée : ce contre quoi le fichier désigné au lancement est contrôlé."""

    key: str
    label: str
    file: str
    sha256: str
    format: str
    decimals: int
    residue: str
    atoms: tuple[str, ...]
    waters: int
    side_angstrom: float
    side_source: str
    provenance: Mapping[str, str]
    tiling: TilingDeclaration | None
    limitations: tuple[str, ...]


def parse_water_boxes(data: Mapping[str, Any]) -> dict[str, WaterBoxReference]:
    raw_boxes = data.get("boxes")
    if not isinstance(raw_boxes, dict) or not raw_boxes:
        raise ReferenceDataError(f"{WATER_BOXES} : aucune boîte déclarée")
    out: dict[str, WaterBoxReference] = {}
    for key, raw in raw_boxes.items():
        where = f"boxes.{key}"
        if not isinstance(raw, dict):
            raise ReferenceDataError(f"{WATER_BOXES} : {where} mal formé")
        atoms = raw.get("atoms")
        if not isinstance(atoms, list) or not atoms or not all(isinstance(a, str) for a in atoms):
            raise ReferenceDataError(f"{WATER_BOXES} : {where}.atoms doit être une liste de noms")
        sha = _text(raw.get("sha256"), f"{where}.sha256", WATER_BOXES)
        if len(sha) != 64 or any(c not in "0123456789abcdef" for c in sha):
            raise ReferenceDataError(f"{WATER_BOXES} : {where}.sha256 mal formé")
        provenance = raw.get("provenance")
        if not isinstance(provenance, dict) or not provenance:
            raise ReferenceDataError(f"{WATER_BOXES} : {where}.provenance absente")
        limitations = raw.get("limitations")
        if not isinstance(limitations, list) or not limitations:
            raise ReferenceDataError(f"{WATER_BOXES} : {where}.limitations absentes")
        tiling_raw = raw.get("tiling")
        tiling = None
        if tiling_raw is not None:
            if not isinstance(tiling_raw, dict):
                raise ReferenceDataError(f"{WATER_BOXES} : {where}.tiling mal formé")
            tiling = TilingDeclaration(
                period_angstrom=_number(
                    tiling_raw.get("period_angstrom"),
                    f"{where}.tiling.period_angstrom",
                    WATER_BOXES,
                ),
                period_source=_text(
                    tiling_raw.get("period_source"), f"{where}.tiling.period_source", WATER_BOXES
                ),
                motif_waters=_integer(
                    tiling_raw.get("motif_waters"), f"{where}.tiling.motif_waters", WATER_BOXES
                ),
                motif_waters_source=_text(
                    tiling_raw.get("motif_waters_source"),
                    f"{where}.tiling.motif_waters_source",
                    WATER_BOXES,
                ),
            )
        out[str(key)] = WaterBoxReference(
            key=str(key),
            label=_text(raw.get("label"), f"{where}.label", WATER_BOXES),
            file=_text(raw.get("file"), f"{where}.file", WATER_BOXES),
            sha256=sha,
            format=_text(raw.get("format"), f"{where}.format", WATER_BOXES),
            decimals=_integer(raw.get("decimals"), f"{where}.decimals", WATER_BOXES),
            residue=_text(raw.get("residue"), f"{where}.residue", WATER_BOXES),
            atoms=tuple(atoms),
            waters=_integer(raw.get("waters"), f"{where}.waters", WATER_BOXES),
            side_angstrom=_number(raw.get("side_angstrom"), f"{where}.side_angstrom", WATER_BOXES),
            side_source=_text(raw.get("side_source"), f"{where}.side_source", WATER_BOXES),
            provenance=MappingProxyType(
                {
                    str(k): _text(v, f"{where}.provenance.{k}", WATER_BOXES)
                    for k, v in provenance.items()
                }
            ),
            tiling=tiling,
            limitations=tuple(
                _text(text, f"{where}.limitations", WATER_BOXES) for text in limitations
            ),
        )
    return out


@lru_cache(maxsize=1)
def load_water_boxes() -> Mapping[str, WaterBoxReference]:
    return MappingProxyType(parse_water_boxes(read_data_file(WATER_BOXES)))


def water_box_reference(key: str) -> WaterBoxReference:
    """Boîte déclarée sous cette clé ; clé inconnue : `ReferenceDataError` nommant les clés."""
    boxes = load_water_boxes()
    found = boxes.get(key)
    if found is None:
        raise ReferenceDataError(
            f"boîte d'eau {key!r} non déclarée dans {WATER_BOXES} "
            f"(déclarées : {', '.join(sorted(boxes))})"
        )
    return found


@dataclass(frozen=True)
class SolvationRules:
    """Contenu de `solvation.yaml`, tel que lu."""

    shapes: frozenset[str]
    shape_source: str
    extent_rule: str
    center_rule: str
    margin_rule: str
    pairlist_guard_factor: float
    pairlist_guard_source: str
    removal_rule: str
    water_water_hydrogen_acceptor_judged: bool
    water_water_source: str
    water_roles_source: str
    order_decimals: int
    solute_volume_rule: str
    grid_step: float
    count_method: str
    count_rule: str
    avogadro: float
    avogadro_source: str
    litres_per_cubic_angstrom: float
    litres_source: str
    placement_rule: str
    distances_rule: str
    ions_judged_by: str
    draw_rule: str


def parse_solvation_rules(data: Mapping[str, Any]) -> SolvationRules:
    name = SOLVATION
    try:
        box, removal, volume, ions = (
            data["box"],
            data["water_removal"],
            data["solute_volume"],
            data["ions"],
        )
    except KeyError as error:
        raise ReferenceDataError(f"{name} : section {error} absente") from None
    shapes = box.get("shapes")
    if not isinstance(shapes, list) or not shapes:
        raise ReferenceDataError(f"{name} : box.shapes absent")
    judged = removal.get("water_water_hydrogen_acceptor_judged")
    if not isinstance(judged, bool):
        raise ReferenceDataError(
            f"{name} : water_removal.water_water_hydrogen_acceptor_judged doit être un booléen"
        )
    order = removal.get("order_decimals")
    if isinstance(order, bool) or not isinstance(order, int) or order < 0:
        raise ReferenceDataError(f"{name} : water_removal.order_decimals doit être un entier ≥ 0")
    return SolvationRules(
        shapes=frozenset(str(s) for s in shapes),
        shape_source=_text(box.get("shape_source"), "box.shape_source", name),
        extent_rule=_text(box.get("extent"), "box.extent", name),
        center_rule=_text(box.get("center"), "box.center", name),
        margin_rule=_text(box.get("margin_rule"), "box.margin_rule", name),
        pairlist_guard_factor=_number(
            box.get("pairlist_guard_factor"), "box.pairlist_guard_factor", name
        ),
        pairlist_guard_source=_text(
            box.get("pairlist_guard_source"), "box.pairlist_guard_source", name
        ),
        removal_rule=_text(removal.get("rule"), "water_removal.rule", name),
        water_water_hydrogen_acceptor_judged=judged,
        water_water_source=_text(
            removal.get("water_water_source"), "water_removal.water_water_source", name
        ),
        water_roles_source=_text(
            removal.get("water_roles_source"), "water_removal.water_roles_source", name
        ),
        order_decimals=order,
        solute_volume_rule=_text(volume.get("rule"), "solute_volume.rule", name),
        grid_step=_number(
            volume.get("grid_step_angstrom"), "solute_volume.grid_step_angstrom", name
        ),
        count_method=_text(ions.get("count_method"), "ions.count_method", name),
        count_rule=_text(ions.get("count_rule"), "ions.count_rule", name),
        avogadro=_number(ions.get("avogadro_per_mol"), "ions.avogadro_per_mol", name),
        avogadro_source=_text(ions.get("avogadro_source"), "ions.avogadro_source", name),
        litres_per_cubic_angstrom=_number(
            ions.get("litres_per_cubic_angstrom"), "ions.litres_per_cubic_angstrom", name
        ),
        litres_source=_text(
            ions.get("litres_per_cubic_angstrom_source"),
            "ions.litres_per_cubic_angstrom_source",
            name,
        ),
        placement_rule=_text(ions.get("placement"), "ions.placement", name),
        distances_rule=_text(ions.get("distances_rule"), "ions.distances_rule", name),
        ions_judged_by=_text(ions.get("judged_by"), "ions.judged_by", name),
        draw_rule=_text(ions.get("draw"), "ions.draw", name),
    )


@lru_cache(maxsize=1)
def load_solvation_rules() -> SolvationRules:
    return parse_solvation_rules(read_data_file(SOLVATION))


def solvation_rules_bytes() -> bytes:
    """Octets du fichier versionné `solvation.yaml`, tels quels.

    Le rapport de préparation (étape 10) reprend la décision ou la source de chaque règle
    (critère transféré de l'étape 8, décision de Firas du 21 décembre 2026) : il les lit dans
    le fichier lui-même, commentaires compris, et le désigne par son SHA-256.
    """
    return resources.files("pepforge.residues").joinpath("data", SOLVATION).read_bytes()
