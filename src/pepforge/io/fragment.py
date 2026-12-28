"""Lecture d'un fragment chimique (SMILES, MOL/SDF) : seul fichier qui voit RDKit.

Ce module produit un `ResidueTemplate` (chimie seule, aucun paramètre de champ
de force) à partir d'une chaîne SMILES ou d'un bloc MOL/SDF, **sous déclaration
explicite** de l'appelant. Il est le seul endroit de PepForge où RDKit est
importé (vérifié par `tests/test_architecture.py`), sur le modèle de gemmi dans
`io/structure_formats.py` : le reste du code ne voit que `ResidueTemplate`.

Bibliothèque de lecture : RDKit (Landrum *et al.*, https://www.rdkit.org),
version bornée dans `pyproject.toml` et **relevée dans chaque lecture**
(`FragmentReading.library`), donc recopiée dans le rapport.

Ce que PepForge **accepte** de RDKit et ce qu'il **décide** lui-même est écrit
dans `ACCEPTED_FROM_RDKIT` et `DECIDED_BY_PEPFORGE`, recopiés dans chaque
lecture (condition de Firas du 26 décembre 2026, note M11.0, condition 2).

Trois perceptions ne sont **jamais acceptées en silence** :

1. **hydrogènes implicites** — la politique est déclarée (`HydrogenDeclaration`)
   et, quand les hydrogènes du format sont rendus explicites, leurs noms sont
   déclarés atome lourd par atome lourd et comparés à ce qui a été ajouté ;
2. **aromaticité perçue** — soit aucune n'est attendue et une perception refuse
   la lecture, soit elle est déclarée, le fragment est écrit sous sa forme de
   Kekulé et la perception est relevée (`FragmentReading.perceptions`) ;
3. **stéréochimie déduite d'une structure 2D** — la valeur retenue est toujours
   la **déclaration** de l'appelant ; la perception est relevée, marquée selon
   sa provenance (tags du SMILES, coordonnées 3D, dessin 2D), et un désaccord
   refuse la lecture.

Un échec de sanitisation lève `FragmentChemistryError`, avec le motif rendu par
RDKit : **aucun drapeau de sanitisation partielle n'est employé**, aucune
seconde tentative n'est faite. La lecture n'emploie `sanitize=False` que pour
obtenir le motif d'échec : la sanitisation complète est ensuite exécutée telle
quelle, et c'est elle qui décide.

Tout message écrit par RDKit pendant la lecture est relevé et **refuse** la
lecture (doctrine de la section 17 : aucune erreur silencieuse, aucune exception
non versionnée).
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import io as _io
from collections.abc import Mapping, Sequence
from contextlib import redirect_stderr
from dataclasses import dataclass, field, replace
from enum import StrEnum
from pathlib import Path
from typing import cast

from rdkit import Chem, rdBase

from pepforge.core.residue_template import (
    BondOrder,
    ResidueTemplate,
    StereoCenter,
    StereoTag,
    TemplateAnchor,
    TemplateAtom,
    TemplateBond,
)
from pepforge.exceptions import (
    ConfigurationError,
    FragmentChemistryError,
    FragmentFormatError,
    FragmentPerceptionError,
)

RDKIT_DISTRIBUTION = "rdkit"

ACCEPTED_FROM_RDKIT: tuple[str, ...] = (
    "la lecture du format : analyse de la chaîne SMILES (OpenSMILES) et du bloc MOL/SDF",
    "le modèle de valence : la sanitisation complète de RDKit décide si le fragment est "
    "chimiquement possible ; PepForge ne versionne aucune table de valences (limitation "
    "déclarée en M11A.1)",
    "le compte des hydrogènes implicites du format, quand la politique déclarée demande de "
    "les rendre explicites",
    "la perception d'aromaticité et la mise sous forme de Kekulé",
    "le sens de rotation d'un centre stéréogène (étiquettes CHI_TETRAHEDRAL_CW et CCW), "
    "exprimé ensuite dans l'ordre de voisins déclaré par PepForge",
    "la charge formelle de chaque atome, telle que le format l'écrit",
)
"""Ce que PepForge accepte de RDKit, recopié dans chaque lecture."""

DECIDED_BY_PEPFORGE: tuple[str, ...] = (
    "le nom de chaque atome, déclaré dans l'ordre des atomes lus : RDKit n'en fournit aucun",
    "les deux atomes d'ancrage et les atomes retirés au greffage, déclarés, jamais devinés",
    "la charge nette attendue, comparée à la somme des charges formelles lues",
    "les centres stéréogènes retenus : la déclaration, la perception servant de contrôle",
    "le refus de toute perception non déclarée (hydrogène implicite, aromaticité, "
    "stéréochimie d'un dessin 2D)",
    "le refus de tout message écrit par RDKit pendant la lecture",
    "l'ordre des liaisons écrit sous forme de Kekulé : le template ne porte aucun ordre "
    "« aromatique »",
)
"""Ce que PepForge décide lui-même, recopié dans chaque lecture."""


class FragmentFormat(StrEnum):
    """Format du fragment lu."""

    SMILES = "smiles"
    MOLFILE = "molfile"
    """Bloc MOL (V2000 ou V3000) ou enregistrement unique d'un fichier SDF."""


class HydrogenDeclaration(StrEnum):
    """Politique déclarée pour les hydrogènes du fragment, sans valeur par défaut."""

    EXPLICIT_IN_INPUT = "explicit_in_input"
    """Tous les hydrogènes sont des atomes de l'entrée ; un hydrogène implicite refuse."""

    IMPLICIT_FROM_FORMAT = "implicit_from_format"
    """Les hydrogènes implicites du format sont rendus explicites, et leurs noms sont
    déclarés atome lourd par atome lourd (`FragmentDeclaration.added_hydrogen_names`)."""


class AromaticityDeclaration(StrEnum):
    """Politique déclarée pour l'aromaticité perçue, sans valeur par défaut."""

    NONE_EXPECTED = "none_expected"
    """Aucun cycle aromatique attendu : une perception refuse la lecture."""

    KEKULE_DECLARED = "kekule_declared"
    """Des cycles aromatiques sont attendus : le fragment est écrit sous forme de Kekulé
    et la perception est relevée."""


class StereoSource(StrEnum):
    """D'où vient la stéréochimie **perçue** (jamais celle qui est retenue)."""

    SMILES_TAGS = "smiles_tags"
    """Étiquettes `@`/`@@` écrites dans la chaîne : une déclaration de l'auteur."""

    COORDINATES_3D = "coordinates_3d"
    """Coordonnées 3D du bloc MOL : une mesure."""

    DRAWING_2D = "drawing_2d"
    """Dessin 2D (coins de liaison) : une déduction, relevée, jamais retenue."""


@dataclass(frozen=True)
class PerceivedStereo:
    """Ce que la bibliothèque perçoit de la stéréochimie, avant toute comparaison.

    Rien ici n'est retenu dans le template : la valeur retenue est la déclaration
    de l'appelant. Ces champs servent à la comparer et à en rendre compte.
    """

    source: StereoSource | None
    tags: Mapping[str, StereoTag]
    neighbors: Mapping[str, tuple[str, ...]]
    """Voisins de chaque centre, dans l'ordre des liaisons lues : c'est l'ordre auquel
    se rapporte le sens rendu par la bibliothèque."""


@dataclass(frozen=True)
class FragmentDeclaration:
    """Ce que l'appelant déclare avant la lecture. Aucun champ n'a de valeur devinée."""

    code: str
    label: str
    atom_names: tuple[str, ...]
    """Nom de chaque atome, dans l'ordre des atomes de l'entrée (ordre du SMILES, ou du
    bloc d'atomes du MOL). Le compte doit être exactement celui des atomes lus."""

    anchors: tuple[TemplateAnchor, ...]
    net_charge: int
    hydrogens: HydrogenDeclaration
    aromaticity: AromaticityDeclaration
    added_hydrogen_names: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    """Noms des hydrogènes rendus explicites, par atome lourd porteur. Vide — et exigé
    vide — avec `EXPLICIT_IN_INPUT`."""

    stereo_centers: tuple[StereoCenter, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.hydrogens, HydrogenDeclaration):
            raise ConfigurationError(
                f"Lecture de fragment : politique d'hydrogènes {self.hydrogens!r} invalide "
                "(aucune valeur par défaut : déclarer `HydrogenDeclaration`)"
            )
        if not isinstance(self.aromaticity, AromaticityDeclaration):
            raise ConfigurationError(
                f"Lecture de fragment : politique d'aromaticité {self.aromaticity!r} invalide "
                "(aucune valeur par défaut : déclarer `AromaticityDeclaration`)"
            )
        if not self.atom_names:
            raise ConfigurationError("Lecture de fragment : aucun nom d'atome déclaré")
        names = list(self.atom_names)
        repeated = sorted({name for name in names if names.count(name) > 1})
        if repeated:
            raise ConfigurationError(
                f"Lecture de fragment {self.code} : nom d'atome déclaré plusieurs fois "
                f"({', '.join(repeated)}) — un nom par atome, dans l'ordre de l'entrée"
            )
        unknown = sorted(set(self.added_hydrogen_names) - set(names))
        if unknown:
            raise ConfigurationError(
                f"Lecture de fragment {self.code} : hydrogènes déclarés sur des atomes qui ne "
                f"sont pas nommés dans l'entrée ({', '.join(unknown)})"
            )
        added = [name for value in self.added_hydrogen_names.values() for name in value]
        clashing = sorted(set(added) & set(names))
        if clashing or len(set(added)) != len(added):
            raise ConfigurationError(
                f"Lecture de fragment {self.code} : nom d'hydrogène ajouté déjà employé "
                f"({', '.join(clashing) or 'deux fois le même nom'})"
            )
        if self.hydrogens is HydrogenDeclaration.EXPLICIT_IN_INPUT and self.added_hydrogen_names:
            raise ConfigurationError(
                "Lecture de fragment : des noms d'hydrogènes ajoutés sont déclarés alors que "
                "la politique est « tous les hydrogènes sont dans l'entrée »"
            )


@dataclass(frozen=True)
class FragmentReading:
    """Résultat d'une lecture : le template et tout ce qu'il faut pour en rendre compte."""

    template: ResidueTemplate
    fragment_format: FragmentFormat
    library: str
    """Nom et version de la bibliothèque de lecture, par exemple « rdkit 2025.09.6 »."""

    source_sha256: str
    """SHA-256 du texte lu (UTF-8), pour que le rapport désigne l'entrée sans la recopier."""

    perceptions: tuple[str, ...]
    """Perceptions relevées et déclarées : hydrogènes ajoutés, aromaticité kékulisée,
    stéréochimie et sa provenance."""

    stereo_source: StereoSource | None
    """Provenance de la stéréochimie perçue ; `None` quand aucun centre n'est perçu."""

    accepted_from_library: tuple[str, ...] = ACCEPTED_FROM_RDKIT
    decided_by_pepforge: tuple[str, ...] = DECIDED_BY_PEPFORGE
    library_messages: tuple[str, ...] = ()
    """Messages écrits par RDKit pendant la lecture. Une lecture qui réussit en a zéro :
    tout message refuse la lecture."""


def library_version() -> str:
    """Version de RDKit, relevée à l'exécution (jamais codée en dur)."""
    try:
        version = importlib.metadata.version(RDKIT_DISTRIBUTION)
    except importlib.metadata.PackageNotFoundError:  # pragma: no cover - installation anormale
        # La source de la version change : elle est nommée, jamais substituée en silence.
        return (
            f"{RDKIT_DISTRIBUTION} {rdBase.rdkitVersion} "
            "(rdBase.rdkitVersion, métadonnées du paquet absentes)"
        )
    return f"{RDKIT_DISTRIBUTION} {version}"


class _Messages:
    """Capture les messages de RDKit pendant une lecture.

    RDKit écrit ses avertissements sur son propre flux ; `LogToPythonStderr` les
    renvoie sur `sys.stderr`, que l'on détourne le temps de la lecture. Le
    détournement est rétabli dans tous les cas.
    """

    def __init__(self) -> None:
        self._buffer = _io.StringIO()
        self._redirect = redirect_stderr(self._buffer)

    def __enter__(self) -> _Messages:
        rdBase.LogToPythonStderr()
        self._redirect.__enter__()
        return self

    def __exit__(self, *exc: object) -> None:
        self._redirect.__exit__(*exc)  # type: ignore[arg-type]
        rdBase.LogToCppStreams()

    def lines(self) -> tuple[str, ...]:
        return tuple(line.strip() for line in self._buffer.getvalue().splitlines() if line.strip())


def read_fragment(
    source: str, declaration: FragmentDeclaration, fragment_format: FragmentFormat
) -> FragmentReading:
    """Lit un fragment et en tire un `ResidueTemplate`, sous la déclaration donnée.

    `source` est la chaîne SMILES, ou le texte du bloc MOL/SDF.
    """
    if not isinstance(fragment_format, FragmentFormat):
        raise ConfigurationError(
            f"Lecture de fragment : format {fragment_format!r} invalide (déclarer `FragmentFormat`)"
        )
    digest = hashlib.sha256(source.encode("utf-8")).hexdigest()
    messages = _Messages()
    # La capture couvre **toute** la lecture : la sanitisation, mais aussi la kékulisation,
    # l'ajout des hydrogènes et la lecture de la stéréochimie, qui écrivent aussi des messages.
    with messages:
        mol = _parse(source, fragment_format)
        if mol is None:
            raise FragmentFormatError(
                f"Fragment illisible dans le format {fragment_format} "
                f"({library_version()}, SHA-256 {digest}) : "
                f"{_joined(messages.lines()) or 'aucun motif rendu par la bibliothèque'}"
            )
        try:
            Chem.SanitizeMol(mol)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        except Exception as error:  # RDKit lève ses propres types
            raise FragmentChemistryError(
                f"Fragment refusé par la sanitisation de {library_version()} "
                f"(SHA-256 {digest}) : {error}"
            ) from error
        built = _build(mol, source, declaration, fragment_format, digest)
    reading = replace(built, library_messages=messages.lines())
    if reading.library_messages:
        raise FragmentChemistryError(
            f"Fragment lu avec des messages de {library_version()} (SHA-256 {digest}) : "
            f"{_joined(reading.library_messages)} — aucune exception n'est versionnée pour "
            "un message de lecture, la lecture est donc refusée"
        )
    return reading


def _read_text(path: Path) -> str:
    """Lit le fichier en UTF-8, en nommant tout échec de lecture.

    Un fichier absent ou illisible rendait une trace Python (`FileNotFoundError`,
    `UnicodeDecodeError`) : la règle 5 interdit l'erreur non nommée, et l'interface
    (section 21) n'affiche jamais de trace.
    """
    try:
        return path.read_text(encoding="utf-8")
    except FileNotFoundError as error:
        raise FragmentFormatError(f"Fragment : fichier introuvable : {path}") from error
    except (IsADirectoryError, PermissionError) as error:
        # Un répertoire lève `IsADirectoryError` sous Linux et `PermissionError` sous
        # Windows (mesuré sur notre CI, jobs Windows 3.11 et 3.13) : le cas est reconnu
        # par la question posée au système de fichiers, jamais par le type d'exception.
        if path.is_dir():
            raise FragmentFormatError(f"Fragment : {path} est un répertoire") from error
        raise FragmentFormatError(f"Fragment : {path} illisible : {error}") from error
    except OSError as error:  # pragma: no cover - dépend du système de fichiers
        raise FragmentFormatError(f"Fragment : {path} illisible : {error}") from error
    except UnicodeDecodeError as error:
        raise FragmentFormatError(
            f"Fragment : {path} n'est pas lisible en UTF-8 (octet {error.start}) ; "
            "les formats MOL, SDF et SMILES sont du texte"
        ) from error


def read_fragment_file(path: Path, declaration: FragmentDeclaration) -> FragmentReading:
    """Lit un fragment depuis un fichier `.mol`, `.sdf` ou `.smi`.

    Le fichier doit porter **un seul** enregistrement, quelle que soit son
    extension : un `.sdf` comme un `.mol` à plusieurs molécules est refusé, jamais
    réduit à la première.
    """
    suffix = path.suffix.lower()
    text = _read_text(path)
    if suffix in {".mol", ".sdf"}:
        records = [block for block in text.split("$$$$") if block.strip()]
        if len(records) > 1:
            raise FragmentFormatError(
                f"Fragment : {path.name} porte {len(records)} enregistrements ; un seul est "
                "attendu (aucun n'est choisi à la place de l'utilisateur, quelle que soit "
                "l'extension)"
            )
        return read_fragment(records[0] if records else text, declaration, FragmentFormat.MOLFILE)
    if suffix in {".smi", ".smiles"}:
        lines = [line for line in text.splitlines() if line.strip()]
        if len(lines) != 1:
            raise FragmentFormatError(
                f"Fragment : {path.name} porte {len(lines)} lignes ; une seule chaîne SMILES "
                "est attendue"
            )
        return read_fragment(lines[0].split()[0], declaration, FragmentFormat.SMILES)
    raise FragmentFormatError(
        f"Fragment : extension {suffix or '(aucune)'} non reconnue pour {path.name} "
        "(.mol, .sdf, .smi attendus)"
    )


def _parse(source: str, fragment_format: FragmentFormat) -> object | None:
    """Analyse sans sanitisation, pour obtenir le motif d'échec ; la sanitisation suit.

    Le type de retour est `object` : PepForge n'accepte aucun type de RDKit (voir
    `ACCEPTED_FROM_RDKIT`), et `cast` le dit explicitement plutôt que de laisser
    remonter un `Any`.
    """
    if fragment_format is FragmentFormat.SMILES:
        return cast("object | None", Chem.MolFromSmiles(source, sanitize=False))
    return cast("object | None", Chem.MolFromMolBlock(source, sanitize=False, removeHs=False))


def _joined(lines: Sequence[str]) -> str:
    return " | ".join(lines)


def _build(
    mol: object,
    source: str,
    declaration: FragmentDeclaration,
    fragment_format: FragmentFormat,
    digest: str,
) -> FragmentReading:
    """Construit la lecture ; les messages de la bibliothèque sont ajoutés par l'appelant."""
    perceptions: list[str] = []
    read_atoms = int(mol.GetNumAtoms())  # type: ignore[attr-defined]
    if len(declaration.atom_names) != read_atoms:
        raise ConfigurationError(
            f"Lecture de fragment {declaration.code} : {len(declaration.atom_names)} noms "
            f"d'atomes déclarés pour {read_atoms} atomes lus (un nom par atome, dans l'ordre "
            "de l'entrée)"
        )
    _check_aromaticity(mol, declaration, perceptions)
    mol, names = _names(mol, declaration, perceptions)
    stereo = _perceived_stereo(mol, fragment_format, names, perceptions)
    _compare_stereo(declaration, stereo)
    atoms = tuple(
        TemplateAtom(
            name=names[int(atom.GetIdx())],
            element=str(atom.GetSymbol()),
            formal_charge=int(atom.GetFormalCharge()),
        )
        for atom in mol.GetAtoms()  # type: ignore[attr-defined]
    )
    bonds = tuple(
        TemplateBond(
            first=names[int(bond.GetBeginAtomIdx())],
            second=names[int(bond.GetEndAtomIdx())],
            order=_order(bond, declaration),
        )
        for bond in mol.GetBonds()  # type: ignore[attr-defined]
    )
    formal = int(Chem.GetFormalCharge(mol))
    if formal != declaration.net_charge:
        raise FragmentChemistryError(
            f"Fragment {declaration.code} : charge nette déclarée {declaration.net_charge:+d}, "
            f"charge formelle lue {formal:+d} ({library_version()}, SHA-256 {digest})"
        )
    template = ResidueTemplate(
        code=declaration.code,
        label=declaration.label,
        atoms=atoms,
        bonds=bonds,
        anchors=declaration.anchors,
        net_charge=declaration.net_charge,
        stereo_centers=declaration.stereo_centers,
        provenance={
            "format": str(fragment_format),
            "bibliothèque": library_version(),
            "sha256": digest,
            "entrée": source if fragment_format is FragmentFormat.SMILES else "(bloc MOL/SDF)",
            "hydrogènes": str(declaration.hydrogens),
            "aromaticité": str(declaration.aromaticity),
        },
    )
    return FragmentReading(
        template=template,
        fragment_format=fragment_format,
        library=library_version(),
        source_sha256=digest,
        perceptions=tuple(perceptions),
        stereo_source=stereo.source,
    )


def _check_aromaticity(
    mol: object, declaration: FragmentDeclaration, perceptions: list[str]
) -> None:
    aromatic = [
        f"{int(bond.GetBeginAtomIdx())}–{int(bond.GetEndAtomIdx())}"
        for bond in mol.GetBonds()  # type: ignore[attr-defined]
        if bool(bond.GetIsAromatic())
    ]
    if declaration.aromaticity is AromaticityDeclaration.NONE_EXPECTED:
        if aromatic:
            raise FragmentPerceptionError(
                f"Fragment {declaration.code} : {len(aromatic)} liaisons perçues aromatiques "
                f"par {library_version()} ({_joined(aromatic)}, indices de l'entrée) alors "
                "qu'aucune n'est déclarée attendue"
            )
        return
    if not aromatic:
        raise FragmentPerceptionError(
            f"Fragment {declaration.code} : aromaticité déclarée attendue, mais "
            f"{library_version()} n'en perçoit aucune — la déclaration et la lecture doivent "
            "s'accorder"
        )
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception as error:  # RDKit lève ses propres types
        raise FragmentChemistryError(
            f"Fragment {declaration.code} : aromaticité perçue non kékulisable par "
            f"{library_version()} : {error}"
        ) from error
    perceptions.append(
        f"{len(aromatic)} liaisons perçues aromatiques par {library_version()}, écrites sous "
        "forme de Kekulé ; le template ne porte aucun ordre « aromatique »"
    )


def _names(
    mol: object, declaration: FragmentDeclaration, perceptions: list[str]
) -> tuple[object, dict[int, str]]:
    """Fragment à employer ensuite, et nom de chaque atome.

    Avec la politique « hydrogènes implicites du format », `Chem.AddHs` rend une
    **copie** : c'est elle qui est renvoyée, pour que les atomes, les liaisons et
    la charge soient lus sur le fragment réellement nommé.
    """
    names = {index: name for index, name in enumerate(declaration.atom_names)}
    implicit = {
        int(atom.GetIdx()): int(atom.GetTotalNumHs())
        for atom in mol.GetAtoms()  # type: ignore[attr-defined]
    }
    carriers = {index: count for index, count in implicit.items() if count}
    if declaration.hydrogens is HydrogenDeclaration.EXPLICIT_IN_INPUT:
        if carriers:
            listed = ", ".join(f"{names[index]} ({count})" for index, count in carriers.items())
            raise FragmentPerceptionError(
                f"Fragment {declaration.code} : {sum(carriers.values())} hydrogènes implicites "
                f"sur {listed} alors que la politique déclarée les veut tous dans l'entrée"
            )
        return mol, names
    if not carriers:
        raise FragmentPerceptionError(
            f"Fragment {declaration.code} : la politique déclarée veut rendre explicites les "
            "hydrogènes implicites du format, mais l'entrée n'en porte aucun"
        )
    before = int(mol.GetNumAtoms())  # type: ignore[attr-defined]
    expanded: object = Chem.AddHs(mol)
    added = [
        (int(atom.GetIdx()), int(next(iter(atom.GetNeighbors())).GetIdx()))
        for atom in expanded.GetAtoms()  # type: ignore[attr-defined]
        if int(atom.GetIdx()) >= before
    ]
    expected = {names[index]: count for index, count in carriers.items()}
    declared = {key: tuple(value) for key, value in declaration.added_hydrogen_names.items()}
    if {key: len(value) for key, value in declared.items()} != expected:
        raise ConfigurationError(
            f"Fragment {declaration.code} : noms d'hydrogènes ajoutés déclarés "
            f"{ {key: len(value) for key, value in declared.items()} }, hydrogènes implicites "
            f"lus {expected} (un nom par hydrogène, par atome porteur)"
        )
    queues = {key: list(value) for key, value in declared.items()}
    for index, parent in added:
        carrier = names[parent]
        names[index] = queues[carrier].pop(0)
    perceptions.append(
        f"{len(added)} hydrogènes implicites du format rendus explicites par "
        f"{library_version()}, nommés par déclaration : "
        + ", ".join(f"{key} → {', '.join(value)}" for key, value in sorted(declared.items()))
    )
    return expanded, names


def _order(bond: object, declaration: FragmentDeclaration) -> BondOrder:
    kinds = {
        Chem.BondType.SINGLE: BondOrder.SINGLE,
        Chem.BondType.DOUBLE: BondOrder.DOUBLE,
        Chem.BondType.TRIPLE: BondOrder.TRIPLE,
    }
    kind = bond.GetBondType()  # type: ignore[attr-defined]
    order = kinds.get(kind)
    if order is None:
        raise FragmentChemistryError(
            f"Fragment {declaration.code} : liaison d'ordre {kind} non représentable dans un "
            "template (simple, double et triple seulement, sous forme de Kekulé)"
        )
    return order


def _perceived_stereo(
    mol: object,
    fragment_format: FragmentFormat,
    names: Mapping[int, str],
    perceptions: list[str],
) -> PerceivedStereo:
    """Centres stéréogènes **perçus**, leurs voisins dans l'ordre lu, et la provenance."""
    tags = {
        Chem.ChiralType.CHI_TETRAHEDRAL_CW: StereoTag.CLOCKWISE,
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW: StereoTag.COUNTERCLOCKWISE,
    }
    perceived: dict[str, StereoTag] = {}
    neighbors: dict[str, tuple[str, ...]] = {}
    for atom in mol.GetAtoms():  # type: ignore[attr-defined]
        tag = tags.get(atom.GetChiralTag())
        if tag is None:
            continue
        name = names[int(atom.GetIdx())]
        perceived[name] = tag
        neighbors[name] = tuple(names[int(neighbor.GetIdx())] for neighbor in atom.GetNeighbors())
    if not perceived:
        return PerceivedStereo(source=None, tags={}, neighbors={})
    source = _stereo_source(mol, fragment_format)
    centers = ", ".join(f"{name} {tag}" for name, tag in sorted(perceived.items()))
    orders = ", ".join(f"{name} [{', '.join(value)}]" for name, value in sorted(neighbors.items()))
    note = (
        " — déduite d'un dessin 2D, relevée, jamais retenue : la valeur retenue est la déclaration"
        if source is StereoSource.DRAWING_2D
        else ""
    )
    perceptions.append(
        f"{len(perceived)} centres stéréogènes perçus par {library_version()} ({centers} ; "
        f"voisins dans l'ordre de l'entrée : {orders}) ; provenance : {source}{note}"
    )
    return PerceivedStereo(source=source, tags=perceived, neighbors=neighbors)


def _stereo_source(mol: object, fragment_format: FragmentFormat) -> StereoSource:
    if fragment_format is FragmentFormat.SMILES:
        return StereoSource.SMILES_TAGS
    conformers = list(mol.GetConformers())  # type: ignore[attr-defined]
    if conformers and bool(conformers[0].Is3D()):
        return StereoSource.COORDINATES_3D
    return StereoSource.DRAWING_2D


def _compare_stereo(declaration: FragmentDeclaration, perceived: PerceivedStereo) -> None:
    """Compare la déclaration à la perception ; un désaccord refuse la lecture."""
    declared = {center.atom: center for center in declaration.stereo_centers}
    missing = sorted(set(perceived.tags) - set(declared))
    if missing:
        raise FragmentPerceptionError(
            f"Fragment {declaration.code} : centres stéréogènes perçus et non déclarés "
            f"({', '.join(missing)}, provenance {perceived.source}) — un centre perçu n'est "
            "jamais accepté en silence"
        )
    extra = sorted(set(declared) - set(perceived.tags))
    if extra:
        raise FragmentChemistryError(
            f"Fragment {declaration.code} : centres stéréogènes déclarés et non perçus "
            f"({', '.join(extra)}) — {library_version()} ne perçoit pas la configuration d'un "
            "azote pyramidal (inversion de l'amine), alors qu'un soufre de sulfoxyde l'est. "
            "Pour un azote de résidu aza, la configuration est une mesure (barrière "
            "d'inversion, étape 11D), pas une déclaration que cette lecture puisse confirmer"
        )
    for name, tag in perceived.tags.items():
        center = declared[name]
        order = perceived.neighbors[name]
        expected = _reordered(tag, order, center.neighbors, declaration.code, name)
        if expected is not center.tag:
            raise FragmentChemistryError(
                f"Fragment {declaration.code} : centre stéréogène {name} déclaré "
                f"{center.tag} dans l'ordre {', '.join(center.neighbors)}, perçu {expected} "
                f"({tag} dans l'ordre de l'entrée {', '.join(order)})"
            )


def _reordered(
    tag: StereoTag, read_order: Sequence[str], declared_order: Sequence[str], code: str, atom: str
) -> StereoTag:
    """Exprime un sens lu dans l'ordre de voisins déclaré.

    Le sens de RDKit se rapporte à l'ordre de ses propres liaisons. Une
    permutation impaire entre cet ordre et l'ordre déclaré inverse le sens ;
    une permutation paire le laisse.
    """
    if sorted(read_order) != sorted(declared_order):
        raise FragmentChemistryError(
            f"Fragment {code} : voisins déclarés du centre {atom} "
            f"({', '.join(declared_order)}) différents de ses liaisons lues "
            f"({', '.join(read_order)})"
        )
    positions = [list(read_order).index(name) for name in declared_order]
    swaps = 0
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            if positions[i] > positions[j]:
                swaps += 1
    if swaps % 2 == 0:
        return tag
    return StereoTag.COUNTERCLOCKWISE if tag is StereoTag.CLOCKWISE else StereoTag.CLOCKWISE


__all__ = [
    "ACCEPTED_FROM_RDKIT",
    "DECIDED_BY_PEPFORGE",
    "AromaticityDeclaration",
    "FragmentDeclaration",
    "FragmentFormat",
    "FragmentReading",
    "HydrogenDeclaration",
    "StereoSource",
    "library_version",
    "read_fragment",
    "read_fragment_file",
]
