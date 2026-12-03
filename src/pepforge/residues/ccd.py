"""Composants du dictionnaire des composants chimiques de la wwPDB (CCD), table dérivée.

Les CIF du CCD sont versionnés tels quels dans `data/ccd/` (SHA-256 et provenance) ;
`residues` ne les lit pas (gemmi est confiné à `io`). Il lit la table dérivée
`data/ccd_components.yaml`, produite par `validation/ccd_components.py` et recomparée aux
CIF par `tests/test_ccd_components.py` (module 4, M4.2b ; Q-M42b-9 de Firas).

Ce module ne contient aucune donnée : atomes lourds, hydrogènes, atomes partants et centres
R/S viennent tous de la table, qui ne contient que des faits des CIF.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import read_data_file

CCD_TABLE = "ccd_components.yaml"


@dataclass(frozen=True)
class StereoCenter:
    """Centre R/S d'un composant (`pdbx_stereo_config`)."""

    atom: str
    config: str
    """`R` ou `S`, recopié du CIF (information, jamais utilisé pour juger)."""

    neighbours: tuple[str, str, str]
    """Trois voisins lourds non partants, dans l'ordre des atomes du CIF."""

    ideal_volume_sign: int
    """Signe (+1 ou -1) du volume orienté `(a-c)·((b-c)×(d-c))` sur les coordonnées idéales,
    `c` le centre et `a, b, d` les voisins dans l'ordre ci-dessus."""


@dataclass(frozen=True)
class CcdComponent:
    """Atomes et centres R/S d'un composant du CCD versionné."""

    comp_id: str
    name: str
    sha256: str
    pdbx_modified_date: str
    heavy_atoms: MappingProxyType[str, str]
    """Atomes lourds non partants → élément, dans l'ordre du CIF."""

    heavy_bonds: tuple[tuple[str, str], ...]
    """Liaisons entre atomes lourds non partants (`_chem_comp_bond`), dans l'ordre du CIF."""

    hydrogens: tuple[str, ...]
    """Hydrogènes non partants."""

    leaving_atoms: tuple[str, ...]
    leaving_heavy_atoms: MappingProxyType[str, str]
    """Atomes partants lourds → élément (OXT d'un acide aminé), dans l'ordre du CIF."""

    leaving_heavy_bonds: tuple[tuple[str, str], ...]
    """Liaisons entre un atome partant lourd et un atome lourd non partant (C–OXT)."""

    stereo_centers: tuple[StereoCenter, ...]

    @property
    def heavy_elements(self) -> tuple[str, ...]:
        """Éléments des atomes lourds non partants, triés (règle d'atomes des groupes
        terminaux : NH2 → (N,), NME → (C, N), ACE → (C, C, O))."""
        return tuple(sorted(self.heavy_atoms.values()))


@dataclass(frozen=True)
class CcdTable:
    components: MappingProxyType[str, CcdComponent]
    source: str

    def get(self, comp_id: str) -> CcdComponent | None:
        """Composant versionné, ou `None` s'il n'est pas dans le CCD versionné."""
        return self.components.get(comp_id.upper())


def _component(comp_id: str, raw: dict[str, Any]) -> CcdComponent:
    return CcdComponent(
        comp_id=comp_id,
        name=str(raw["name"]),
        sha256=str(raw["sha256"]),
        pdbx_modified_date=str(raw["pdbx_modified_date"]),
        heavy_atoms=MappingProxyType({str(k): str(v) for k, v in raw["heavy_atoms"].items()}),
        heavy_bonds=tuple((str(a), str(b)) for a, b in raw["heavy_bonds"]),
        hydrogens=tuple(str(h) for h in raw["hydrogens"]),
        leaving_atoms=tuple(str(a) for a in raw["leaving_atoms"]),
        leaving_heavy_atoms=MappingProxyType(
            {str(k): str(v) for k, v in raw["leaving_heavy_atoms"].items()}
        ),
        leaving_heavy_bonds=tuple((str(a), str(b)) for a, b in raw["leaving_heavy_bonds"]),
        stereo_centers=tuple(
            StereoCenter(
                atom=str(c["atom"]),
                config=str(c["config"]),
                neighbours=(
                    str(c["neighbours"][0]),
                    str(c["neighbours"][1]),
                    str(c["neighbours"][2]),
                ),
                ideal_volume_sign=int(c["ideal_volume_sign"]),
            )
            for c in raw["stereo_centers"]
        ),
    )


@lru_cache(maxsize=1)
def load_ccd_components() -> CcdTable:
    """Table des composants du CCD versionné (lue une fois)."""
    data = read_data_file(CCD_TABLE)
    components = data.get("components")
    if not isinstance(components, dict) or not components:
        raise ReferenceDataError(f"{CCD_TABLE} : aucun composant")
    if not str(data.get("source") or "").strip():
        raise ReferenceDataError(f"{CCD_TABLE} : source absente")
    for comp_id, raw in components.items():
        for center in raw["stereo_centers"]:
            if len(center["neighbours"]) != 3 or center["ideal_volume_sign"] not in (1, -1):
                raise ReferenceDataError(
                    f"{CCD_TABLE} : centre {comp_id}:{center['atom']} invalide"
                )
    return CcdTable(
        components=MappingProxyType({k: _component(k, v) for k, v in components.items()}),
        source=str(data["source"]),
    )
