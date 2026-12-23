"""Lecture des sorties de trajectoire de NAMD 3.0.3, en Python pur (étape 9, M9.2 et M9.3).

- `.xst` : une ligne par pas enregistré, `step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z`
  (guide p. 82 ; lignes de commentaire « # ») ;
- `.dcd` : format binaire CHARMM écrit par NAMD (enregistrements Fortran encadrés par leur
  longueur, petit-boutiste sur les plateformes figées), avec la cellule de chaque image quand
  NAMD l'écrit (« DCD FILE WILL CONTAIN UNIT CELL DATA », relevé M9.0). VMD n'est pas utilisé
  par PepForge (cadrage, section 6) ;
- `.coor` et `.vel` : format « namdbin » du guide, section 3.1.5, p. 26 (un entier de 32 bits,
  le nombre d'atomes, puis X, Y, Z de chaque atome en doubles de 64 bits). Le boutisme se
  **déduit du nombre d'atomes** (p. 26 ; p. 28, `binaryoutput` : « the atom count record is used
  to detect wrong-endian files, which works for most atom counts »), il n'est jamais supposé :
  les deux ordres sont essayés et le fichier est refusé si aucun ou les deux conviennent.

Tout écart au format attendu lève `StructureFormatError` nommée, jamais une valeur supposée.
Une coordonnée non finie (NaN, ±inf) est **refusée** à la lecture (M9.3.0, fait 7 : sans ce
refus, une paire qui la contient est ignorée en silence par `image_distance`, et une trame
entièrement non finie passe la comparaison au cutoff).
"""

from __future__ import annotations

import math
import struct
import sys
from array import array
from dataclasses import dataclass
from pathlib import Path

from pepforge.exceptions import StructureFormatError

Vector = tuple[float, float, float]


@dataclass(frozen=True)
class XstLine:
    step: int
    a: Vector
    b: Vector
    c: Vector
    origin: Vector

    def cubic_side(self) -> float:
        """Côté d'une cellule cubique ; `StructureFormatError` si la cellule ne l'est pas."""
        side = self.a[0]
        if self.a[1:] != (0.0, 0.0) or self.b != (0.0, side, 0.0) or self.c != (0.0, 0.0, side):
            raise StructureFormatError(f".xst : cellule non cubique au pas {self.step}")
        return side


def read_xst(path: Path) -> tuple[XstLine, ...]:
    out: list[XstLine] = []
    for number, raw in enumerate(path.read_text(encoding="ascii").splitlines(), start=1):
        if not raw.strip() or raw.startswith("#"):
            continue
        words = raw.split()
        if len(words) < 13:
            raise StructureFormatError(f"{path.name} : ligne {number} incomplète")
        try:
            values = [float(w) for w in words[1:13]]
            step = int(words[0])
        except ValueError:
            raise StructureFormatError(f"{path.name} : ligne {number} illisible") from None
        out.append(
            XstLine(
                step,
                (values[0], values[1], values[2]),
                (values[3], values[4], values[5]),
                (values[6], values[7], values[8]),
                (values[9], values[10], values[11]),
            )
        )
    if not out:
        raise StructureFormatError(f"{path.name} : aucune ligne de cellule")
    return tuple(out)


@dataclass(frozen=True)
class DcdFrame:
    cell: tuple[float, float, float] | None
    """Longueurs a, b, c de la cellule de l'image (Å), si le DCD les porte."""

    x: array[float]
    y: array[float]
    z: array[float]


class _Records:
    def __init__(self, data: bytes, name: str) -> None:
        self.data, self.pos, self.name = data, 0, name

    def done(self) -> bool:
        return self.pos >= len(self.data)

    def next(self) -> bytes:
        if self.pos + 4 > len(self.data):
            raise StructureFormatError(f"{self.name} : enregistrement tronqué")
        (size,) = struct.unpack_from("<i", self.data, self.pos)
        end = self.pos + 4 + size
        if size < 0 or end + 4 > len(self.data):
            raise StructureFormatError(f"{self.name} : enregistrement tronqué")
        (closing,) = struct.unpack_from("<i", self.data, end)
        if closing != size:
            raise StructureFormatError(f"{self.name} : longueurs d'enregistrement incohérentes")
        chunk = self.data[self.pos + 4 : end]
        self.pos = end + 4
        return chunk


def first_non_finite(values: array[float]) -> int | None:
    """Indice du premier élément non fini (NaN, ±inf), `None` si tous sont finis."""
    if all(map(math.isfinite, values)):
        return None
    return next(i for i, v in enumerate(values) if not math.isfinite(v))


def _floats(chunk: bytes, count: int, name: str, where: str) -> array[float]:
    if len(chunk) != 4 * count:
        raise StructureFormatError(f"{name} : {len(chunk) // 4} coordonnées pour {count} atomes")
    values = array("f")
    values.frombytes(chunk)
    if sys.byteorder != "little":
        values.byteswap()
    bad = first_non_finite(values)
    if bad is not None:
        raise StructureFormatError(
            f"{name} : {where}, atome {bad + 1} : coordonnée non finie ({values[bad]!r}), refusée"
        )
    return values


def read_dcd(path: Path) -> tuple[int, tuple[DcdFrame, ...]]:
    """Nombre d'atomes et images d'un DCD de NAMD."""
    records = _Records(path.read_bytes(), path.name)
    header = records.next()
    if len(header) != 84 or header[:4] != b"CORD":
        raise StructureFormatError(f"{path.name} : en-tête DCD « CORD » absent")
    control = struct.unpack_from("<20i", header, 4)
    has_cell = control[10] == 1
    if control[8] != 0:
        raise StructureFormatError(f"{path.name} : atomes fixes non pris en charge")
    records.next()  # titre
    count_record = records.next()
    if len(count_record) != 4:
        raise StructureFormatError(f"{path.name} : nombre d'atomes illisible")
    (natom,) = struct.unpack("<i", count_record)
    frames: list[DcdFrame] = []
    while not records.done():
        number = len(frames) + 1
        cell = None
        if has_cell:
            raw = records.next()
            if len(raw) != 48:
                raise StructureFormatError(f"{path.name} : cellule d'image illisible")
            c = struct.unpack("<6d", raw)
            if not all(math.isfinite(v) for v in c):
                raise StructureFormatError(
                    f"{path.name} : image {number} : cellule non finie {c}, refusée"
                )
            cell = (c[0], c[2], c[5])
        x = _floats(records.next(), natom, path.name, f"image {number}, x")
        y = _floats(records.next(), natom, path.name, f"image {number}, y")
        z = _floats(records.next(), natom, path.name, f"image {number}, z")
        frames.append(DcdFrame(cell, x, y, z))
    if control[0] != len(frames):
        raise StructureFormatError(
            f"{path.name} : {len(frames)} images lues, {control[0]} annoncées par l'en-tête"
        )
    return natom, tuple(frames)


NAMDBIN_COUNT_BYTES = 4
"""Entier de 32 bits du nombre d'atomes en tête d'un fichier « namdbin » (guide p. 26)."""

NAMDBIN_ATOM_BYTES = 24
"""Trois doubles de 64 bits (X, Y, Z) par atome (guide p. 26)."""


def read_namdbin(path: Path, atoms: int) -> tuple[Vector, ...]:
    """Coordonnées d'un `.coor` (format « namdbin », guide p. 26), dans l'ordre du `.psf`.

    `atoms` : nombre d'atomes du `.psf` du système. Le boutisme est celui dont le compte lu est
    égal à `atoms` (guide p. 26 et p. 28) ; refus nommé si aucun ordre ne convient, si les deux
    conviennent (compte symétrique : boutisme indécidable), si la longueur du fichier n'est pas
    4 + 24 × `atoms` octets, ou si une coordonnée n'est pas finie."""
    data = path.read_bytes()
    expected = NAMDBIN_COUNT_BYTES + NAMDBIN_ATOM_BYTES * atoms
    if len(data) < NAMDBIN_COUNT_BYTES:
        raise StructureFormatError(f"{path.name} : {len(data)} octets, compte d'atomes absent")
    (little,) = struct.unpack_from("<i", data, 0)
    (big,) = struct.unpack_from(">i", data, 0)
    orders = [order for order, count in (("little", little), ("big", big)) if count == atoms]
    if not orders:
        raise StructureFormatError(
            f"{path.name} : compte lu {little} (petit-boutiste) ou {big} (gros-boutiste), "
            f"{atoms} atomes dans le .psf (guide p. 26)"
        )
    if little == big:
        raise StructureFormatError(
            f"{path.name} : compte {little} identique dans les deux boutismes, boutisme "
            "indécidable (guide p. 28 : « works for most atom counts »)"
        )
    if len(data) != expected:
        raise StructureFormatError(
            f"{path.name} : {len(data)} octets, {expected} attendus (4 + 24 × {atoms}, guide p. 26)"
        )
    values = array("d")
    values.frombytes(data[NAMDBIN_COUNT_BYTES:])
    if sys.byteorder != orders[0]:
        values.byteswap()
    bad = first_non_finite(values)
    if bad is not None:
        raise StructureFormatError(
            f"{path.name} : atome {bad // 3 + 1}, coordonnée {'xyz'[bad % 3]} non finie "
            f"({values[bad]!r}), refusée"
        )
    return tuple((values[3 * i], values[3 * i + 1], values[3 * i + 2]) for i in range(atoms))
