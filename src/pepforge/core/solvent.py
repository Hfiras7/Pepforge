"""Système solvaté construit par PepForge (étape 8, M8.1), indépendant de tout moteur.

Ce module décrit **ce qui a été placé** : cellule cubique, eaux retenues (O, H1, H2), ions, et
les comptes du journal. Les coordonnées viennent d'une boîte d'eau déclarée (lue par
`pepforge.io.water_box`), placées par `pepforge.build.solvation` ; l'écriture pour un moteur
relève de `pepforge.engines`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

Vector = tuple[float, float, float]


@dataclass(frozen=True)
class WaterBox:
    """Eaux d'une boîte déclarée, telles que lues dans le fichier contrôlé."""

    key: str
    waters: tuple[tuple[Vector, Vector, Vector], ...]
    """Chaque eau : (OH2, H1, H2), dans l'ordre du fichier."""

    decimals: int
    """Nombre de décimales de chaque coordonnée du fichier (tolérances déduites)."""

    sha256: str


@dataclass(frozen=True)
class SoluteAtom:
    """Atome du soluté relu sur le `.psf` et le `.pdb` de psfgen, classé pour la règle de M5.3."""

    index: int
    """Numéro de l'atome dans le `.psf` (à partir de 1)."""

    label: str
    """`résidu:nom` pour les messages."""

    radius_class: str
    """Classe de rayon de `steric_overlap.yaml` (`H_polar`, `C_aromatic`, `O`...)."""

    donor_hydrogen: bool
    acceptor: bool
    position: Vector


@dataclass(frozen=True)
class IonPlacement:
    residue: str
    """`RESI` de la topologie dérivée (`SOD`, `CLA`)."""

    position: Vector


@dataclass(frozen=True)
class SolventSystem:
    """Résultat du placement : cellule, eaux et ions, et ce que le journal doit en dire."""

    side: float
    center: Vector
    extent: float
    waters: tuple[tuple[Vector, Vector, Vector], ...]
    ions: tuple[IonPlacement, ...]
    solute_volume: float
    salt_pairs_exact: float
    salt_pairs: int
    net_charge: int
    counts: dict[str, int] = field(default_factory=dict)
    """Comptes rapportés : candidates, retirées au contact du soluté, retirées au contact d'une
    eau ou d'une image, retenues, sites d'ion admissibles."""

    tiled: bool = False
    tiles: int = 0
    """Copies du motif posées (pavage déclaré), 0 sans pavage."""

    notes: tuple[str, ...] = ()
