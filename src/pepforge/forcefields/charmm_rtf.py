"""Lecture d'un `.rtf` CHARMM et topologie attendue d'un peptide (étape 7, M7.1).

La topologie attendue est la face « attendue » de la relecture du `.psf` produit par psfgen
(ARCHITECTURE, section 17.1). Elle est calculée ici depuis le seul `.rtf` versionné et le
`ParameterSet` de l'étape 6, sans psfgen. Pour chaque résidu, on part des `ATOM` du `RESI` ;
chaque `PRES` appliqué remplace ou ajoute ses `ATOM` et retire ses `DELETE ATOM`.

Les liaisons (`BOND`, `DOUBLE`), les impropres (`IMPR`) et les termes `CMAP` sont gardés
seulement si toutes leurs références se résolvent : `-X` pour le résidu précédent, `+X`
pour le suivant. Un terme qui nomme un atome supprimé ou absent est écarté, comme le fait
psfgen avec `first none` et `last none` (relevé en M7.0, lignes « Info: skipping … »).

Les angles et les dièdres ne figurent pas dans le `.rtf` : CHARMM et psfgen les génèrent
(`AUTO ANGLES DIHE`, puis `regenerate angles dihedrals`). On les déduit donc des liaisons :
toute suite de trois atomes liés forme un angle, toute suite de quatre un dièdre. Sur les
12 peptides de M7.0, cette déduction égale le `.psf` produit, cycle de Pro compris
(Q-M7.0-2, E10). Un bloc qui déclare des `ANGL` ou `DIHE` explicites est refusé
(`ReferenceDataError`) : la déduction ne les couvrirait pas.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from decimal import Decimal
from pathlib import Path

from pepforge.exceptions import ReferenceDataError, UnsupportedFeatureError
from pepforge.forcefields.base import ParameterSet

AtomKey = tuple[int, str]
"""Atome d'un peptide : (position du résidu, à partir de 1 ; nom CHARMM)."""


@dataclass(frozen=True)
class RtfBlock:
    """Un `RESI` ou un `PRES` du `.rtf`, tel que lu."""

    name: str
    kind: str
    line: int
    atoms: Mapping[str, tuple[str, Decimal]]
    """Nom → (type, charge), dans l'ordre du fichier."""

    deleted: tuple[str, ...]
    bonds: tuple[tuple[str, str], ...]
    impropers: tuple[tuple[str, str, str, str], ...]
    cmaps: tuple[tuple[str, ...], ...]
    explicit_angles_or_dihedrals: bool


def _pairs(words: list[str], where: str) -> list[tuple[str, str]]:
    if len(words) % 2:
        raise ReferenceDataError(f"{where} : nombre impair de noms dans une ligne de liaisons")
    return [(words[i], words[i + 1]) for i in range(0, len(words), 2)]


@dataclass
class _Draft:
    """Bloc en cours de lecture."""

    name: str
    kind: str
    line: int
    atoms: dict[str, tuple[str, Decimal]] = field(default_factory=dict)
    deleted: list[str] = field(default_factory=list)
    bonds: list[tuple[str, str]] = field(default_factory=list)
    impropers: list[tuple[str, str, str, str]] = field(default_factory=list)
    cmaps: list[tuple[str, ...]] = field(default_factory=list)
    explicit: bool = False

    def freeze(self) -> RtfBlock:
        return RtfBlock(
            name=self.name,
            kind=self.kind,
            line=self.line,
            atoms=dict(self.atoms),
            deleted=tuple(self.deleted),
            bonds=tuple(self.bonds),
            impropers=tuple(self.impropers),
            cmaps=tuple(self.cmaps),
            explicit_angles_or_dihedrals=self.explicit,
        )


def read_rtf(path: Path) -> dict[str, RtfBlock]:
    """Lit les blocs `RESI` et `PRES` d'un `.rtf` (commentaires `!` ignorés)."""
    blocks: dict[str, RtfBlock] = {}
    current: _Draft | None = None
    text = path.read_text(encoding="ascii")
    for number, raw in enumerate(text.splitlines(), start=1):
        words = raw.split("!", 1)[0].split()
        if not words:
            continue
        key = words[0].upper()
        where = f"{path.name}, ligne {number}"
        if key in ("RESI", "PRES"):
            if current is not None:
                blocks[current.name] = current.freeze()
            current = _Draft(name=words[1], kind=key, line=number)
        elif key == "END":
            if current is not None:
                blocks[current.name] = current.freeze()
            current = None
        elif current is None:
            continue
        elif key == "ATOM":
            current.atoms[words[1]] = (words[2], Decimal(words[3]))
        elif key.startswith("DELE") and len(words) > 2 and words[1].upper() == "ATOM":
            current.deleted.append(words[2])
        elif key in ("BOND", "DOUB", "DOUBLE", "TRIP", "TRIPLE"):
            current.bonds.extend(_pairs(words[1:], where))
        elif key in ("IMPR", "IMPH"):
            names = words[1:]
            if len(names) % 4:
                raise ReferenceDataError(f"{where} : impropre incomplet")
            current.impropers.extend(
                (names[i], names[i + 1], names[i + 2], names[i + 3])
                for i in range(0, len(names), 4)
            )
        elif key == "CMAP":
            if len(words) != 9:
                raise ReferenceDataError(f"{where} : un terme CMAP compte huit atomes")
            current.cmaps.append(tuple(words[1:]))
        elif key in ("ANGL", "THET", "DIHE", "PHI"):
            current.explicit = True
    if current is not None:
        blocks[current.name] = current.freeze()
    return blocks


@dataclass(frozen=True)
class ExpectedTopology:
    """Topologie attendue d'une chaîne, pour la relecture du `.psf`."""

    residue_names: tuple[str, ...]
    """`RESI` de chaque position, à partir de 1."""

    blocks_per_position: tuple[tuple[str, ...], ...]
    """`RESI` puis `PRES` appliqués à chaque position, dans l'ordre d'application."""

    atoms: Mapping[AtomKey, tuple[str, Decimal]]
    """Atome → (type, charge), d'après le `.rtf`."""

    bonds: frozenset[frozenset[AtomKey]]
    angles: frozenset[tuple[AtomKey, AtomKey, AtomKey]]
    """Angles normalisés (le plus petit des deux sens)."""

    dihedrals: frozenset[tuple[AtomKey, AtomKey, AtomKey, AtomKey]]
    impropers: frozenset[tuple[AtomKey, AtomKey, AtomKey, AtomKey]]
    """Impropres dans l'ordre du `.rtf` (psfgen garde cet ordre)."""

    cmaps: frozenset[tuple[AtomKey, ...]]
    net_charge: Decimal
    sources: Mapping[str, int] = field(default_factory=dict)
    """Bloc utilisé → ligne du `.rtf` où il commence."""

    def atoms_per_residue(self) -> dict[int, frozenset[str]]:
        per: dict[int, set[str]] = {}
        for position, name in self.atoms:
            per.setdefault(position, set()).add(name)
        return {position: frozenset(names) for position, names in per.items()}


def normalize_angle(angle: tuple[AtomKey, AtomKey, AtomKey]) -> tuple[AtomKey, AtomKey, AtomKey]:
    return min(angle, angle[::-1])


def normalize_dihedral(
    dihedral: tuple[AtomKey, AtomKey, AtomKey, AtomKey],
) -> tuple[AtomKey, AtomKey, AtomKey, AtomKey]:
    return min(dihedral, dihedral[::-1])


def angles_and_dihedrals_from_bonds(
    bonds: Iterable[frozenset[AtomKey]],
) -> tuple[
    frozenset[tuple[AtomKey, AtomKey, AtomKey]],
    frozenset[tuple[AtomKey, AtomKey, AtomKey, AtomKey]],
]:
    """Toutes les suites de trois et de quatre atomes liés (deux extrémités distinctes)."""
    neighbours: dict[AtomKey, set[AtomKey]] = {}
    for bond in bonds:
        a, b = tuple(bond)
        neighbours.setdefault(a, set()).add(b)
        neighbours.setdefault(b, set()).add(a)
    angles = {
        normalize_angle((i, j, k))
        for j, around in neighbours.items()
        for i in around
        for k in around
        if i != k
    }
    dihedrals = {
        normalize_dihedral((i, j, k, m))
        for j, around in neighbours.items()
        for k in around
        for i in around - {k}
        for m in neighbours[k] - {j}
        if i != m
    }
    return frozenset(angles), frozenset(dihedrals)


def _resolve(ref: str, position: int, count: int) -> tuple[int, str] | None:
    if ref.startswith("-"):
        target, name = position - 1, ref[1:]
    elif ref.startswith("+"):
        target, name = position + 1, ref[1:]
    else:
        target, name = position, ref
    if not 1 <= target <= count:
        return None
    return target, name


def expected_topology(parameters: ParameterSet, blocks: Mapping[str, RtfBlock]) -> ExpectedTopology:
    """Topologie attendue d'après le `ParameterSet` de l'étape 6 et le `.rtf` lu.

    Les patches s'appliquent dans l'ordre de `parameters.patches`. Un `RESI` ou un `PRES`
    absent du `.rtf`, ou portant des angles ou dièdres explicites, lève `ReferenceDataError`.
    """
    count = len(parameters.residue_names)
    sources: dict[str, int] = {}

    def block(name: str) -> RtfBlock:
        found = blocks.get(name)
        if found is None:
            raise ReferenceDataError(f"topologie attendue : {name} absent du .rtf")
        if found.explicit_angles_or_dihedrals:
            raise ReferenceDataError(
                f"topologie attendue : {name} (ligne {found.line}) déclare des angles ou des "
                "dièdres explicites, non couverts par la déduction depuis les liaisons"
            )
        sources[name] = found.line
        return found

    per_position: list[list[RtfBlock]] = [[block(resi)] for resi in parameters.residue_names]
    for patch in parameters.patches:
        if len(patch.positions) != 1:
            raise UnsupportedFeatureError(
                f"topologie attendue : patch {patch.name} sur plusieurs résidus non pris en charge"
            )
        for position in patch.positions:
            if not 1 <= position <= count:
                raise ReferenceDataError(
                    f"topologie attendue : patch {patch.name} sur la position {position}, "
                    f"hors de la chaîne (1 à {count})"
                )
            per_position[position - 1].append(block(patch.name))

    atoms: dict[AtomKey, tuple[str, Decimal]] = {}
    for position, applied in enumerate(per_position, start=1):
        names: dict[str, tuple[str, Decimal]] = {}
        for item in applied:
            for gone in item.deleted:
                names.pop(gone, None)
            names.update(item.atoms)
        for name, value in names.items():
            atoms[(position, name)] = value

    def resolved(refs: tuple[str, ...], position: int) -> tuple[AtomKey, ...] | None:
        keys = []
        for ref in refs:
            key = _resolve(ref, position, count)
            if key is None or key not in atoms:
                return None
            keys.append(key)
        return tuple(keys)

    bonds: set[frozenset[AtomKey]] = set()
    impropers: set[tuple[AtomKey, AtomKey, AtomKey, AtomKey]] = set()
    cmaps: set[tuple[AtomKey, ...]] = set()
    for position, applied in enumerate(per_position, start=1):
        for item in applied:
            for pair in item.bonds:
                keys = resolved(pair, position)
                if keys is not None:
                    bonds.add(frozenset(keys))
            for quad in item.impropers:
                keys = resolved(quad, position)
                if keys is not None:
                    impropers.add(keys)  # type: ignore[arg-type]
            for term in item.cmaps:
                keys = resolved(term, position)
                if keys is not None:
                    cmaps.add(keys)
    angles, dihedrals = angles_and_dihedrals_from_bonds(bonds)
    return ExpectedTopology(
        residue_names=tuple(parameters.residue_names),
        blocks_per_position=tuple(tuple(b.name for b in applied) for applied in per_position),
        atoms=atoms,
        bonds=frozenset(bonds),
        angles=angles,
        dihedrals=dihedrals,
        impropers=frozenset(impropers),
        cmaps=frozenset(cmaps),
        net_charge=sum((charge for _, charge in atoms.values()), Decimal(0)),
        sources=sources,
    )
