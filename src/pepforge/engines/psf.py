"""Lecture d'un `.psf` X-PLOR et du `.pdb` écrits par psfgen (étape 7, M7.1).

Format relevé en M7.0 sur psfgen 2.0 de NAMD 3.0.3 (Q-M7-5) : première ligne `PSF` (suivie
ici de `CMAP`), titre `!NTITLE` avec ses `REMARKS`, puis les sections `!NATOM`, `!NBOND`,
`!NTHETA`, `!NPHI`, `!NIMPHI`, `!NDON`, `!NACC`, `!NNB`, `!NGRP` et `!NCRTERM`. psfgen
n'écrit `!NCRTERM` (et le mot `CMAP` de la première ligne) que si le peptide porte au moins
un terme CMAP (relevé en M7.1 sur les 12 `.psf` de M7.0 : `H-CG-OH`, sans CMAP, a la
première ligne `PSF` seule et aucune section `!NCRTERM`) : la section est exigée si et
seulement si la première ligne porte `CMAP`, et lue vide sinon. Une ligne
d'atome X-PLOR porte : numéro, segment, numéro de résidu, résidu, nom, **type en lettres**,
charge, masse, puis un champ ignoré. Un type numérique est le format CHARMM, que NAMD
refuse (M7.0, E17) : `StructureFormatError` nommée `psf_format`.

Aucun champ n'est deviné : une section manquante, un compte qui ne correspond pas au
nombre de valeurs lues, ou un numéro d'atome hors de la liste lèvent
`StructureFormatError`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path

from pepforge.exceptions import StructureFormatError

PSF_SECTIONS: dict[str, int] = {
    "NBOND": 2,
    "NTHETA": 3,
    "NPHI": 4,
    "NIMPHI": 4,
    "NCRTERM": 8,
}
"""Sections de termes relues → nombre d'atomes par terme."""

REQUIRED_SECTIONS = ("NATOM", "NBOND", "NTHETA", "NPHI", "NIMPHI")
CMAP_SECTION = "NCRTERM"
"""Exigée si et seulement si la première ligne du `.psf` porte `CMAP`."""

PSF_FORMAT = "psf_format"
"""Nom du motif de refus d'un `.psf` illisible ou au format CHARMM (catégorie de M7.0)."""


@dataclass(frozen=True)
class PsfAtom:
    index: int
    segment: str
    residue_number: int
    residue_name: str
    name: str
    atom_type: str
    charge: Decimal
    mass: Decimal


@dataclass(frozen=True)
class PsfFile:
    """Contenu d'un `.psf` X-PLOR relu."""

    header: tuple[str, ...]
    remarks: tuple[str, ...]
    atoms: tuple[PsfAtom, ...]
    terms: dict[str, tuple[tuple[int, ...], ...]]
    """Section (`NBOND`…) → termes, en numéros d'atomes (à partir de 1)."""

    def key(self, index: int) -> tuple[int, str]:
        atom = self.atoms[index - 1]
        return atom.residue_number, atom.name

    def keyed(self, section: str) -> tuple[tuple[tuple[int, str], ...], ...]:
        return tuple(tuple(self.key(i) for i in term) for term in self.terms[section])

    @property
    def net_charge(self) -> Decimal:
        return sum((atom.charge for atom in self.atoms), Decimal(0))


def _error(path: Path, message: str) -> StructureFormatError:
    return StructureFormatError(f"{PSF_FORMAT} : {path.name} : {message}")


def read_psf(path: Path) -> PsfFile:
    """Lit un `.psf` X-PLOR ; tout écart au format relevé lève `StructureFormatError`."""
    lines = path.read_text(encoding="ascii").splitlines()
    if not lines or lines[0].split()[:1] != ["PSF"]:
        raise _error(path, "première ligne sans « PSF »")
    header = tuple(lines[0].split())
    remarks: list[str] = []
    atoms: list[PsfAtom] = []
    terms: dict[str, tuple[tuple[int, ...], ...]] = {}
    seen: set[str] = set()
    i = 1
    while i < len(lines):
        line = lines[i]
        if "!" not in line:
            i += 1
            continue
        count_text, label = line.split("!", 1)
        section = label.split(":", 1)[0].strip()
        try:
            count = int(count_text.split()[0])
        except (ValueError, IndexError):
            raise _error(path, f"ligne {i + 1} : compte illisible") from None
        if section == "NTITLE":
            remarks = [r.strip() for r in lines[i + 1 : i + 1 + count]]
            i += 1 + count
            continue
        if section == "NATOM":
            for number, raw in enumerate(lines[i + 1 : i + 1 + count], start=i + 2):
                words = raw.split()
                if len(words) < 8:
                    raise _error(path, f"ligne {number} : atome incomplet")
                if words[5].lstrip("-").isdecimal():
                    raise _error(
                        path,
                        f"ligne {number} : type numérique {words[5]} (format CHARMM) ; "
                        "NAMD exige le format X-PLOR (writepsf x-plor)",
                    )
                try:
                    atoms.append(
                        PsfAtom(
                            index=int(words[0]),
                            segment=words[1],
                            residue_number=int(words[2]),
                            residue_name=words[3],
                            name=words[4],
                            atom_type=words[5],
                            charge=Decimal(words[6]),
                            mass=Decimal(words[7]),
                        )
                    )
                except (ValueError, InvalidOperation):
                    raise _error(path, f"ligne {number} : champ numérique illisible") from None
            if [a.index for a in atoms] != list(range(1, count + 1)):
                raise _error(path, "numéros d'atomes non consécutifs depuis 1")
            seen.add(section)
            i += 1 + count
            continue
        per = PSF_SECTIONS.get(section)
        if per is None:
            i += 1
            continue
        values: list[int] = []
        j = i + 1
        while len(values) < count * per and j < len(lines):
            try:
                values.extend(int(x) for x in lines[j].split())
            except ValueError:
                raise _error(path, f"ligne {j + 1} : numéro d'atome illisible") from None
            j += 1
        if len(values) != count * per:
            raise _error(path, f"{section} : {count} termes annoncés, {len(values)} numéros lus")
        if any(not 1 <= v <= len(atoms) for v in values):
            raise _error(path, f"{section} : numéro d'atome hors de la liste")
        terms[section] = tuple(tuple(values[k : k + per]) for k in range(0, len(values), per))
        seen.add(section)
        i = j
    missing = [s for s in REQUIRED_SECTIONS if s not in seen]
    if "CMAP" in header and CMAP_SECTION not in seen:
        missing.append(CMAP_SECTION)
    if "CMAP" not in header:
        if CMAP_SECTION in seen:
            raise _error(path, "section NCRTERM sans le mot CMAP en première ligne")
        terms[CMAP_SECTION] = ()
    if missing:
        raise _error(path, f"sections absentes : {', '.join(missing)}")
    return PsfFile(header=header, remarks=tuple(remarks), atoms=tuple(atoms), terms=terms)


@dataclass(frozen=True)
class PdbAtom:
    """Atome d'un `.pdb` écrit par psfgen (colonnes du format PDB)."""

    serial: int
    name: str
    residue_name: str
    residue_number: int
    occupancy: str
    """Occupation telle qu'écrite (colonnes 55 à 60), sans conversion : `1.00`, `0.00`…"""

    segment: str
    x: float
    y: float
    z: float


def read_psfgen_pdb(path: Path) -> tuple[PdbAtom, ...]:
    """Lit les lignes `ATOM`/`HETATM` d'un `.pdb` écrit par psfgen."""
    atoms: list[PdbAtom] = []
    for number, line in enumerate(path.read_text(encoding="ascii").splitlines(), start=1):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 60:
            raise StructureFormatError(f"{path.name} : ligne {number} trop courte")
        try:
            atoms.append(
                PdbAtom(
                    serial=int(line[6:11]),
                    name=line[12:16].strip(),
                    residue_name=line[17:21].strip(),
                    residue_number=int(line[22:26]),
                    occupancy=line[54:60].strip(),
                    segment=line[72:76].strip(),
                    x=float(line[30:38]),
                    y=float(line[38:46]),
                    z=float(line[46:54]),
                )
            )
        except ValueError:
            raise StructureFormatError(f"{path.name} : ligne {number} illisible") from None
        if not all(math.isfinite(v) for v in (atoms[-1].x, atoms[-1].y, atoms[-1].z)):
            raise StructureFormatError(f"{path.name} : ligne {number} : coordonnée non finie")
    return tuple(atoms)
