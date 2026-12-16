"""Placement de l'eau et des ions autour d'un peptide libre (étape 8, M8.1), en Python pur.

Arbitrages de Firas du 16 décembre 2026 (cadrage Q-M8-1 à 12 ; M8.0 Q-M8.0-1 à 15) :

- **cube**, côté = étendue maximale + 2 × marge (Q-M8-3, Q-M8-4), centré sur le centre de la
  boîte englobante du soluté, orientation du `.pdb` de psfgen gardée (Q-M8.0-14) ; garde
  nommée côté > 2 × `pairlistdist` (Q-M8.0-3) ;
- **eaux** prises dans la boîte déclarée (découpage direct), ou dans son **pavage déclaré**
  par le motif reconstruit (Q-M8.0-15 (b)) : jamais de pavage implicite ; sans pavage, un cube
  que la boîte ne contient pas est refusé (`box_not_contained`) ;
- **retrait** des eaux par la règle de M5.3 (Q-M8.0-7), lecture V2 (Q-M8.0-11) : paires H…O
  entre eaux non jugées ; soluté–eau jugées par M5.3 telle quelle ; images du cube comprises ;
- **ions** : n = c × N_A × (V_cellule − V_soluté), arrondi au plus proche, sel ajouté après
  neutralisation (Q-M8-6) ; V_soluté = union des sphères de M5.3 sur une grille déclarée
  (Q-M8.0-2) ; placement par remplacement d'eaux tirées avec la graine déclarée, aux distances
  minimales déclarées (Q-M8.0-8), sans jamais les relâcher (`not_enough_ion_sites`).

Toutes les règles et constantes sont lues dans `residues/data/solvation.yaml`,
`steric_overlap.yaml` et `water_boxes.yaml`. Aucune coordonnée n'est inventée : chaque eau est
une eau de la boîte déclarée, translatée.
"""

from __future__ import annotations

import math
import random
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from decimal import ROUND_HALF_UP, Decimal
from itertools import combinations, product

from pepforge.core.solvent import IonPlacement, SoluteAtom, SolventSystem, Vector, WaterBox
from pepforge.exceptions import ConfigurationError, SolvationRefusedError
from pepforge.residues.solvation_rules import SolvationRules, TilingDeclaration
from pepforge.residues.steric import StericOverlapRules

WATER_LABELS = ("OH2", "H1", "H2")
WATER_CLASSES = ("O", "H_polar", "H_polar")
"""Classes de rayon des atomes de l'eau : H porté par O = H polaire (`polar_hydrogen_parents`
de `steric_overlap.yaml`), O = accepteur (RESI TIP3, l. 76 à 78)."""

Water = tuple[Vector, Vector, Vector]


@dataclass(frozen=True)
class IonRequest:
    """Ions à poser et règles de placement, déjà lus dans la configuration."""

    salt_molar: float
    cation: str
    anion: str
    cation_charge: int
    anion_charge: int
    ion_solute_min: float
    ion_ion_min: float
    seed: int


@dataclass(frozen=True)
class Motif:
    """Motif reconstruit depuis la boîte : une eau par groupe d'oxygènes modulo la période,
    aux coordonnées de la boîte (première eau du groupe dans l'ordre du fichier)."""

    period: float
    waters: tuple[Water, ...]
    max_shift_deviation: float
    max_vector_deviation: float
    shift_tolerance: float
    vector_tolerance: float


# ------------------------------------------------------------------ géométrie élémentaire


def _sub(a: Vector, b: Vector) -> Vector:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Vector, b: Vector) -> Vector:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _norm(a: Vector) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def _minimum_image(d: Vector, side: float) -> Vector:
    return (
        d[0] - side * round(d[0] / side),
        d[1] - side * round(d[1] / side),
        d[2] - side * round(d[2] / side),
    )


def periodic_distance(a: Vector, b: Vector, side: float) -> float:
    """Distance dans la convention de l'image minimale pour un cube de côté `side`."""
    return _norm(_minimum_image(_sub(a, b), side))


def max_extent(positions: Sequence[Vector]) -> float:
    """Plus grande distance interatomique (Q-M8-4 : hydrogènes compris)."""
    if len(positions) < 2:
        raise ConfigurationError("soluté de moins de deux atomes : étendue non définie")
    return max(_norm(_sub(a, b)) for a, b in combinations(positions, 2))


def bounding_center(positions: Sequence[Vector]) -> Vector:
    """Milieu des minima et maxima par axe (Q-M8.0-14)."""
    return (
        (min(p[0] for p in positions) + max(p[0] for p in positions)) / 2,
        (min(p[1] for p in positions) + max(p[1] for p in positions)) / 2,
        (min(p[2] for p in positions) + max(p[2] for p in positions)) / 2,
    )


# ------------------------------------------------------------------ volume et nombre d'ions


def solute_volume(atoms: Sequence[SoluteAtom], steric: StericOverlapRules, step: float) -> float:
    """Volume de l'union des sphères de M5.3 sur une grille cubique de pas `step`, points au
    centre des cellules (Q-M8.0-2, définition déclarée, non sourcée).

    Grille : sur chaque axe, points `lo + step/2 + i × step` tant qu'ils restent sous `hi`, où
    `lo` et `hi` bornent les sphères ; un point est dans une sphère si
    (x − xa)² + (y − ya)² ≤ r² − (z − za)²."""
    radii = [steric.radius(a.radius_class) for a in atoms]
    lo = [min(a.position[k] - r for a, r in zip(atoms, radii, strict=True)) for k in range(3)]
    hi = [max(a.position[k] + r for a, r in zip(atoms, radii, strict=True)) for k in range(3)]
    starts = [lo[k] + step / 2 for k in range(3)]
    counts = [max(0, math.ceil((hi[k] - starts[k]) / step)) for k in range(3)]

    def coordinate(axis: int, index: int) -> float:
        return starts[axis] + index * step

    inside = 0
    for iz in range(counts[2]):
        z = coordinate(2, iz)
        rows: dict[int, list[tuple[int, int]]] = {}
        for atom, r in zip(atoms, radii, strict=True):
            x0, y0, z0 = atom.position
            dz = z - z0
            if abs(dz) > r:
                continue
            disc = r * r - dz * dz
            reach = math.sqrt(disc)
            iy_lo = max(0, math.floor((y0 - reach - starts[1]) / step) - 1)
            iy_hi = min(counts[1] - 1, math.ceil((y0 + reach - starts[1]) / step) + 1)
            for iy in range(iy_lo, iy_hi + 1):
                y = coordinate(1, iy)
                dy2 = (y - y0) ** 2
                if dy2 > disc:
                    continue
                half = math.sqrt(disc - dy2)
                ix_lo = max(0, math.floor((x0 - half - starts[0]) / step) - 1)
                ix_hi = min(counts[0] - 1, math.ceil((x0 + half - starts[0]) / step) + 1)
                while ix_lo <= ix_hi and (coordinate(0, ix_lo) - x0) ** 2 + dy2 > disc:
                    ix_lo += 1
                while ix_hi >= ix_lo and (coordinate(0, ix_hi) - x0) ** 2 + dy2 > disc:
                    ix_hi -= 1
                if ix_lo <= ix_hi:
                    rows.setdefault(iy, []).append((ix_lo, ix_hi))
        for intervals in rows.values():
            intervals.sort()
            start, end = intervals[0]
            for a, b in intervals[1:]:
                if a > end + 1:
                    inside += end - start + 1
                    start, end = a, b
                else:
                    end = max(end, b)
            inside += end - start + 1
    return inside * step**3


def nearest_integer(value: float) -> int:
    """Arrondi au plus proche, demi-unité vers le haut (Q-M8-6)."""
    return int(Decimal(repr(value)).quantize(Decimal(1), rounding=ROUND_HALF_UP))


def salt_pairs(
    side: float, volume: float, salt_molar: float, rules: SolvationRules
) -> tuple[float, int]:
    """(n exact, n arrondi) : n = c × N_A × (V_cellule − V_soluté) × litres par Å³."""
    exact = salt_molar * rules.avogadro * (side**3 - volume) * rules.litres_per_cubic_angstrom
    return exact, nearest_integer(exact)


# ------------------------------------------------------------------ règle de M5.3


@dataclass(frozen=True)
class OverlapAtom:
    """Atome jugé par la règle de paires de M5.3 (soluté, eau, ou relu dans un fichier)."""

    position: Vector
    radius: float
    donor_hydrogen: bool
    acceptor: bool
    owner: int
    """Molécule : −1 pour le soluté, sinon l'indice de l'eau."""

    is_hydrogen: bool


def pair_overlap_fails(
    first: OverlapAtom, second: OverlapAtom, distance: float, steric: StericOverlapRules
) -> bool:
    """Règle de M5.3 pour une paire : liaison H donneur–accepteur jugée au-delà de la limite de
    Word 1999a (p. 1715), sinon chevauchement sérieux (Word 1999a p. 1718)."""
    overlap = first.radius + second.radius - distance
    hbond = (first.donor_hydrogen and second.acceptor) or (second.donor_hydrogen and first.acceptor)
    limit, comparison = (
        (steric.hbond_limit, steric.hbond_comparison)
        if hbond
        else (steric.serious_overlap, steric.serious_comparison)
    )
    return overlap > limit if comparison == ">" else overlap >= limit


def _water_atoms(water: Water, owner: int, steric: StericOverlapRules) -> tuple[OverlapAtom, ...]:
    return tuple(
        OverlapAtom(
            position=water[k],
            radius=steric.radius(WATER_CLASSES[k]),
            donor_hydrogen=k > 0,
            acceptor=k == 0,
            owner=owner,
            is_hydrogen=k > 0,
        )
        for k in range(3)
    )


def _solute_atoms(
    atoms: Sequence[SoluteAtom], steric: StericOverlapRules
) -> tuple[OverlapAtom, ...]:
    return tuple(
        OverlapAtom(
            position=a.position,
            radius=steric.radius(a.radius_class),
            donor_hydrogen=a.donor_hydrogen,
            acceptor=a.acceptor,
            owner=-1,
            is_hydrogen=a.radius_class.startswith("H"),
        )
        for a in atoms
    )


class _CellGrid:
    """Grille périodique de cellules pour les paires eau–eau (cube de côté `side`)."""

    def __init__(self, side: float, origin: Vector, reach: float) -> None:
        self.side = side
        self.origin = origin
        self.count = max(1, int(side // reach))
        self.size = side / self.count
        self.cells: dict[tuple[int, int, int], list[OverlapAtom]] = {}

    def _cell(self, p: Vector) -> tuple[int, int, int]:
        return (
            int(((p[0] - self.origin[0]) % self.side) // self.size) % self.count,
            int(((p[1] - self.origin[1]) % self.side) // self.size) % self.count,
            int(((p[2] - self.origin[2]) % self.side) // self.size) % self.count,
        )

    def add(self, atom: OverlapAtom) -> None:
        self.cells.setdefault(self._cell(atom.position), []).append(atom)

    def near(self, p: Vector) -> Iterable[OverlapAtom]:
        cx, cy, cz = self._cell(p)
        span = range(-1, 2) if self.count >= 3 else range(self.count)
        seen: set[tuple[int, int, int]] = set()
        for dx, dy, dz in product(span, span, span):
            key = (
                (cx + dx) % self.count if self.count >= 3 else dx,
                (cy + dy) % self.count if self.count >= 3 else dy,
                (cz + dz) % self.count if self.count >= 3 else dz,
            )
            if key in seen:
                continue
            seen.add(key)
            yield from self.cells.get(key, ())


def water_water_fails(
    first: OverlapAtom,
    second: OverlapAtom,
    distance: float,
    steric: StericOverlapRules,
    rules: SolvationRules,
) -> bool:
    """Paire eau–eau : O–O et H–H jugées par M5.3 ; H…O jugée seulement si `solvation.yaml`
    le déclare (lecture V2 de Q-M8.0-11 : non jugée)."""
    if first.is_hydrogen != second.is_hydrogen and not rules.water_water_hydrogen_acceptor_judged:
        return False
    return pair_overlap_fails(first, second, distance, steric)


def _reach(steric: StericOverlapRules) -> float:
    """Distance au-delà de laquelle aucune paire ne peut échouer (plus grand rayon × 2)."""
    return 2 * max(steric.radii.values())


# ------------------------------------------------------------------ eaux candidates


def _shift_tolerances(decimals: int) -> tuple[float, float]:
    """Tolérances déduites de la précision du fichier (Q-M8.0-15, précision 1 de Firas) : une
    coordonnée écrite à `d` décimales est à ±0,5 × 10⁻ᵈ de sa valeur ; la différence de deux
    coordonnées (translation) à ±10⁻ᵈ ; la différence de deux vecteurs O→H, chacun différence
    de deux coordonnées, à ±2 × 10⁻ᵈ. Déduites, non choisies."""
    unit = 10.0**-decimals
    return unit, 2 * unit


def reconstruct_motif(
    box: WaterBox, tiling: TilingDeclaration, steric: StericOverlapRules
) -> Motif:
    """Motif reconstruit depuis la boîte, refusé s'il ne redonne pas exactement la période et le
    nombre d'eaux déclarés (`tiling_reconstruction`)."""
    period = tiling.period_angstrom
    shift_tol, vector_tol = _shift_tolerances(box.decimals)
    # Regroupement sans échelle codée en dur : une eau rejoint le premier représentant dont
    # l'oxygène, ramené modulo la période, est plus proche que la distance O–O de chevauchement
    # sérieux de M5.3 (deux eaux distinctes du motif plus proches se chevaucheraient : le
    # contrôle du motif les refuserait) ; l'écart à la translation exacte est ensuite jugé
    # contre la tolérance déduite de la précision du fichier.
    oxygen = steric.radius(WATER_CLASSES[0])
    radius = 2 * oxygen - steric.serious_overlap
    heads: list[int] = []
    members_of: list[list[int]] = []
    for index, water in enumerate(box.waters):
        o = water[0]
        for slot, head in enumerate(heads):
            if periodic_distance(o, box.waters[head][0], period) < radius:
                members_of[slot].append(index)
                break
        else:
            heads.append(index)
            members_of.append([index])
    groups = dict(enumerate(members_of))
    if len(groups) != tiling.motif_waters:
        raise SolvationRefusedError(
            f"pavage refusé : {len(groups)} groupes d'oxygènes modulo {period} Å, "
            f"{tiling.motif_waters} eaux déclarées pour le motif ({tiling.motif_waters_source})",
            "tiling_reconstruction",
        )
    max_shift = max_vector = 0.0
    representatives: list[Water] = []
    for members in groups.values():
        ref = box.waters[members[0]]
        representatives.append(ref)
        for other in members[1:]:
            water = box.waters[other]
            for k in range(3):
                d = water[0][k] - ref[0][k]
                max_shift = max(max_shift, abs(d - period * round(d / period)))
            for h in (1, 2):
                for k in range(3):
                    delta = (water[h][k] - water[0][k]) - (ref[h][k] - ref[0][k])
                    max_vector = max(max_vector, abs(delta))
    if max_shift > shift_tol or max_vector > vector_tol:
        raise SolvationRefusedError(
            f"pavage refusé : écart aux translations de {period} Å {max_shift:.3g} Å "
            f"(tolérance déduite {shift_tol:.3g}), écart des vecteurs O→H {max_vector:.3g} Å "
            f"(tolérance déduite {vector_tol:.3g})",
            "tiling_reconstruction",
        )
    motif = tuple(representatives)
    _check_motif_overlaps(motif, period, steric)
    return Motif(
        period=period,
        waters=motif,
        max_shift_deviation=max_shift,
        max_vector_deviation=max_vector,
        shift_tolerance=shift_tol,
        vector_tolerance=vector_tol,
    )


def _check_motif_overlaps(
    motif: Sequence[Water], period: float, steric: StericOverlapRules
) -> None:
    atoms = [a for i, w in enumerate(motif) for a in _water_atoms(w, i, steric)]
    for a, b in combinations(atoms, 2):
        if a.owner == b.owner or a.is_hydrogen != b.is_hydrogen:
            continue
        distance = periodic_distance(a.position, b.position, period)
        if pair_overlap_fails(a, b, distance, steric):
            raise SolvationRefusedError(
                f"pavage refusé : chevauchement {'H–H' if a.is_hydrogen else 'O–O'} à "
                f"{distance:.4f} Å dans le motif sous sa propre période de {period} Å",
                "tiling_reconstruction",
            )


def box_center(box: WaterBox) -> Vector:
    """Repère de la boîte : milieu des minima et maxima des oxygènes."""
    return bounding_center([w[0] for w in box.waters])


def _inside(p: Vector, lo: Vector, side: float) -> bool:
    return all(lo[k] <= p[k] < lo[k] + side for k in range(3))


def direct_candidates(box: WaterBox, center: Vector, side: float) -> tuple[Water, ...]:
    """Eaux de la boîte dont l'oxygène tombe dans le cube, boîte recentrée sur `center`.

    Le cube doit être contenu dans l'enveloppe des oxygènes de la boîte, sinon refus nommé
    `box_not_contained` (Q-M8.0-10) : aux faces de la boîte, des eaux manquent."""
    shift = _sub(center, box_center(box))
    oxygens = [w[0] for w in box.waters]
    lo_env = tuple(min(o[k] for o in oxygens) for k in range(3))
    hi_env = tuple(max(o[k] for o in oxygens) for k in range(3))
    usable = min(hi_env[k] - lo_env[k] for k in range(3))
    if side > usable:
        raise SolvationRefusedError(
            f"cube non contenu dans la boîte : côté {side:.4f} Å, enveloppe des oxygènes de la "
            f"boîte {box.key} {usable:.4f} Å au plus ; déclarer le pavage "
            "(`water_box_tiling: true`) ou réduire la marge",
            "box_not_contained",
        )
    lo = (center[0] - side / 2, center[1] - side / 2, center[2] - side / 2)
    out: list[Water] = []
    for water in box.waters:
        moved = (_add(water[0], shift), _add(water[1], shift), _add(water[2], shift))
        if _inside(moved[0], lo, side):
            out.append(moved)
    return tuple(out)


def tiled_candidates(
    box: WaterBox, motif: Motif, center: Vector, side: float
) -> tuple[tuple[Water, ...], int]:
    """Eaux du pavage par le motif dont l'oxygène tombe dans le cube, dans le repère de la
    boîte recentrée sur `center` ; (eaux, nombre de copies du motif touchées).

    Chaque copie est calculée dans le repère du fichier, **arrondie à la précision du fichier**
    (`box.decimals`), puis recentrée comme une eau du découpage direct : une copie qui tombe sur
    une eau de la boîte en redonne exactement les coordonnées écrites (convention de
    construction, test V de Q-M8.0-15 ; la reconstruction a vérifié que les écarts restent sous
    la tolérance déduite de cette précision)."""
    shift = _sub(center, box_center(box))
    lo = (center[0] - side / 2, center[1] - side / 2, center[2] - side / 2)
    period = motif.period
    decimals = box.decimals
    out: list[Water] = []
    tiles: set[tuple[int, int, int]] = set()

    def copy(p: Vector, t: Vector) -> Vector:
        return (
            round(p[0] + t[0], decimals) + shift[0],
            round(p[1] + t[1], decimals) + shift[1],
            round(p[2] + t[2], decimals) + shift[2],
        )

    for water in motif.waters:
        o = _add(water[0], shift)
        ranges = [
            range(
                math.floor((lo[k] - o[k]) / period) - 1,
                math.ceil((lo[k] + side - o[k]) / period) + 1,
            )
            for k in range(3)
        ]
        for n in product(*ranges):
            t = (n[0] * period, n[1] * period, n[2] * period)
            moved = (copy(water[0], t), copy(water[1], t), copy(water[2], t))
            if _inside(moved[0], lo, side):
                out.append(moved)
                tiles.add((n[0], n[1], n[2]))
    return tuple(out), len(tiles)


def canonical_order(waters: Iterable[Water], decimals: int) -> tuple[Water, ...]:
    """Oxygènes triés par z, y, x arrondis (`solvation.yaml`, `order_decimals`)."""
    return tuple(
        sorted(
            waters,
            key=lambda w: (
                round(w[0][2], decimals),
                round(w[0][1], decimals),
                round(w[0][0], decimals),
            ),
        )
    )


# ------------------------------------------------------------------ retrait des eaux


@dataclass(frozen=True)
class Retention:
    kept: tuple[Water, ...]
    removed_solute: int
    removed_water: int


def retain_waters(
    candidates: Sequence[Water],
    solute: Sequence[SoluteAtom],
    side: float,
    center: Vector,
    steric: StericOverlapRules,
    rules: SolvationRules,
) -> Retention:
    """Retrait glouton dans l'ordre donné : une eau est retirée si l'un de ses atomes échoue
    à la règle de M5.3 contre le soluté ou contre une eau déjà retenue (images comprises)."""
    solute_atoms = _solute_atoms(solute, steric)
    reach = _reach(steric)
    origin = (center[0] - side / 2, center[1] - side / 2, center[2] - side / 2)
    grid = _CellGrid(side, origin, reach)
    kept: list[Water] = []
    removed_solute = removed_water = 0
    for water in candidates:
        atoms = _water_atoms(water, len(kept), steric)
        if any(
            pair_overlap_fails(a, s, periodic_distance(a.position, s.position, side), steric)
            for a in atoms
            for s in solute_atoms
        ):
            removed_solute += 1
            continue
        clash = False
        for a in atoms:
            for other in grid.near(a.position):
                distance = periodic_distance(a.position, other.position, side)
                if distance < reach and water_water_fails(a, other, distance, steric, rules):
                    clash = True
                    break
            if clash:
                break
        if clash:
            removed_water += 1
            continue
        for a in atoms:
            grid.add(a)
        kept.append(water)
    return Retention(tuple(kept), removed_solute, removed_water)


# ------------------------------------------------------------------ ions


def place_ions(
    kept: Sequence[Water],
    solute: Sequence[SoluteAtom],
    side: float,
    cations: int,
    anions: int,
    request: IonRequest,
) -> tuple[tuple[IonPlacement, ...], tuple[Water, ...], int]:
    """Remplace des eaux retenues par des ions (cations puis anions), tirage par la graine ;
    (ions, eaux restantes, sites admissibles au départ)."""
    admissible = [
        i
        for i, water in enumerate(kept)
        if all(
            periodic_distance(water[0], s.position, side) >= request.ion_solute_min for s in solute
        )
    ]
    initial = len(admissible)
    rng = random.Random(request.seed)
    placed: list[IonPlacement] = []
    used: set[int] = set()
    plan = [request.cation] * cations + [request.anion] * anions
    for residue in plan:
        sites = [
            i
            for i in admissible
            if i not in used
            and all(
                periodic_distance(kept[i][0], ion.position, side) >= request.ion_ion_min
                for ion in placed
            )
        ]
        if not sites:
            raise SolvationRefusedError(
                f"pas assez d'eaux admissibles pour les ions : {len(placed)} posés sur "
                f"{len(plan)} demandés ({initial} sites à {request.ion_solute_min} Å du soluté, "
                f"{request.ion_ion_min} Å entre ions) ; distance jamais relâchée (Q-M8.0-8)",
                "not_enough_ion_sites",
            )
        chosen = sites[int(rng.random() * len(sites))]
        used.add(chosen)
        placed.append(IonPlacement(residue, kept[chosen][0]))
    remaining = tuple(w for i, w in enumerate(kept) if i not in used)
    return tuple(placed), remaining, initial


# ------------------------------------------------------------------ ensemble


def solvate_solute(
    solute: Sequence[SoluteAtom],
    net_charge: int,
    box: WaterBox,
    margin: float,
    pairlistdist: float,
    tiling: TilingDeclaration | None,
    request: IonRequest,
    steric: StericOverlapRules,
    rules: SolvationRules,
) -> SolventSystem:
    """Cube, eaux, ions : le système solvaté, sans écrire aucun fichier."""
    positions = [a.position for a in solute]
    extent = max_extent(positions)
    side = extent + 2 * margin
    guard = rules.pairlist_guard_factor * pairlistdist
    if not side > guard:
        raise SolvationRefusedError(
            f"cellule trop petite pour la liste de paires : côté {side:.4f} Å ≤ "
            f"{rules.pairlist_guard_factor:g} × pairlistdist = {guard:.4f} Å "
            f"({rules.pairlist_guard_source})",
            "cell_below_pairlist",
        )
    center = bounding_center(positions)
    notes: list[str] = []
    tiles = 0
    if tiling is not None:
        motif = reconstruct_motif(box, tiling, steric)
        candidates, tiles = tiled_candidates(box, motif, center, side)
        notes.append(
            f"pavage déclaré : motif de {len(motif.waters)} eaux reconstruit, période "
            f"{motif.period} Å, écart max. aux translations {motif.max_shift_deviation:.3g} Å "
            f"(tolérance déduite {motif.shift_tolerance:.3g}), écart max. des vecteurs O→H "
            f"{motif.max_vector_deviation:.3g} Å "
            f"(tolérance déduite {motif.vector_tolerance:.3g}) ; "
            f"{tiles} copies du motif touchées"
        )
    else:
        candidates = direct_candidates(box, center, side)
    ordered = canonical_order(candidates, rules.order_decimals)
    retention = retain_waters(ordered, solute, side, center, steric, rules)
    volume = solute_volume(solute, steric, rules.grid_step)
    exact, pairs = salt_pairs(side, volume, request.salt_molar, rules)
    if request.cation_charge != 1 or request.anion_charge != -1:
        raise ConfigurationError(
            f"ions de charge {request.cation_charge} et {request.anion_charge} : seul un sel 1:1 "
            "est pris en charge"
        )
    cations = pairs + max(0, -net_charge)
    anions = pairs + max(0, net_charge)
    ions, waters, sites = place_ions(retention.kept, solute, side, cations, anions, request)
    return SolventSystem(
        side=side,
        center=center,
        extent=extent,
        waters=waters,
        ions=ions,
        solute_volume=volume,
        salt_pairs_exact=exact,
        salt_pairs=pairs,
        net_charge=net_charge,
        counts={
            "candidates": len(ordered),
            "removed_overlap_solute": retention.removed_solute,
            "removed_overlap_water_or_image": retention.removed_water,
            "kept_waters": len(retention.kept),
            "ion_sites_admissible": sites,
            "cations": cations,
            "anions": anions,
            "final_waters": len(waters),
        },
        tiled=tiling is not None,
        tiles=tiles,
        notes=tuple(notes),
    )
