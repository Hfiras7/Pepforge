"""Bibliothèque de rotamères Top8000 (étape 5R, M5R.1) : `data/rotamers.yaml` et
`data/rotamers_top8000/`.

Décisions de Firas (7 et 8 décembre 2026) : Top8000 seul (Hintze et al. 2016, Q-M5R-2),
copie octet pour octet du commit 7b0c33d du dépôt des auteurs, licence CC BY 4.0 ; valeur
centrale lue dans la colonne `chiN_mean` du CSV (Q-M5R.0-8), jamais ajustée (Q-M5R.0-5) ;
atomes de χ de cctbx (`sidechain_angles.props`). Le chargement recalcule le SHA-256 de chaque
fichier : un fichier absent, modifié ou en trop, une colonne manquante ou un χ illisible lève
`ReferenceDataError`, jamais une valeur par défaut.
"""

from __future__ import annotations

import csv
import hashlib
import io
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from types import MappingProxyType
from typing import Any

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.library import read_data_file

ROTAMERS = "rotamers.yaml"
ROTAMER_DIRECTORY = "rotamers_top8000"
UNUSED_FILES = frozenset({"PRO.csv", "LICENSE"})
"""Fichiers versionnés et contrôlés mais jamais lus comme rotamères : Pro suit Ho et al. 2005
(pucker déclaré), LICENSE est le texte de la licence."""


@dataclass(frozen=True)
class Rotamer:
    """Un rotamère nommé de Top8000, tel que publié."""

    name: str
    count: int
    """Colonne `n` : effectif du rotamère, qui ordonne la bibliothèque."""

    frequency_percent: float
    chi: tuple[float, ...]
    """Valeurs centrales (colonnes `chiN_mean`), en degrés, dans l'ordre χ1, χ2…"""


@dataclass(frozen=True)
class ResidueRotamers:
    comp_id: str
    chi_atoms: tuple[tuple[str, str, str, str], ...]
    rotamers: tuple[Rotamer, ...]
    """Par effectif décroissant, puis par nom (départage sans source, écrit dans le YAML)."""

    def get(self, name: str) -> Rotamer | None:
        for rotamer in self.rotamers:
            if rotamer.name == name:
                return rotamer
        return None


@dataclass(frozen=True)
class RotamerLibrary:
    residues: Mapping[str, ResidueRotamers]
    citation: str
    commit: str
    license: str
    value_column: str
    order: str
    chi_atoms_source: str

    def get(self, comp_id: str) -> ResidueRotamers | None:
        """Rotamères d'un composant, ou `None` s'il n'a pas de χ (Gly, Ala) ou est Pro."""
        return self.residues.get(comp_id.upper())

    def describe(self) -> str:
        return f"Top8000 (commit {self.commit[:7]}), {self.citation}"


def _text(raw: Any, where: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ReferenceDataError(f"{ROTAMERS} : {where} absent ou vide")
    return " ".join(raw.split())


def _read_bytes(name: str) -> bytes:
    path = resources.files("pepforge.residues").joinpath("data", ROTAMER_DIRECTORY, name)
    try:
        return path.read_bytes()
    except OSError as error:
        raise ReferenceDataError(
            f"{ROTAMER_DIRECTORY}/{name} illisible : {type(error).__name__} {error}"
        ) from error


def _listed_files() -> set[str]:
    directory = resources.files("pepforge.residues").joinpath("data", ROTAMER_DIRECTORY)
    return {entry.name for entry in directory.iterdir() if entry.is_file()}


def _float(raw: str | None, where: str) -> float:
    try:
        return float(raw if raw is not None else "")
    except ValueError as error:
        raise ReferenceDataError(f"{where} : valeur {raw!r} illisible") from error


def _residue(comp_id: str, content: bytes, chi_atoms: Any) -> ResidueRotamers:
    where = f"{ROTAMER_DIRECTORY}/{comp_id}.csv"
    if not isinstance(chi_atoms, list) or not chi_atoms:
        raise ReferenceDataError(f"{ROTAMERS} : chi_atoms.{comp_id} absent ou vide")
    quads: list[tuple[str, str, str, str]] = []
    for quad in chi_atoms:
        if (
            not isinstance(quad, list)
            or len(quad) != 4
            or not all(isinstance(a, str) for a in quad)
        ):
            raise ReferenceDataError(f"{ROTAMERS} : chi_atoms.{comp_id} : {quad!r} invalide")
        quads.append((quad[0], quad[1], quad[2], quad[3]))
    reader = csv.DictReader(io.StringIO(content.decode("ascii")))
    columns = ["res_type", "rotamer", "n", "frequency%"] + [
        f"chi{k + 1}_mean" for k in range(len(quads))
    ]
    missing = [c for c in columns if c not in (reader.fieldnames or ())]
    if missing:
        raise ReferenceDataError(f"{where} : colonne(s) absente(s) : {', '.join(missing)}")
    extra = f"chi{len(quads) + 1}_mean"
    if extra in (reader.fieldnames or ()):
        raise ReferenceDataError(
            f"{where} : colonne {extra} présente, {len(quads)} χ déclarés dans {ROTAMERS}"
        )
    rotamers: list[Rotamer] = []
    for row in reader:
        name = row["rotamer"]
        if row["res_type"] != comp_id or not name:
            raise ReferenceDataError(f"{where} : ligne {row!r} hors de {comp_id}")
        count = row["n"]
        if not (count and count.isascii() and count.isdecimal()):
            raise ReferenceDataError(f"{where} : {name} : effectif {count!r} illisible")
        rotamers.append(
            Rotamer(
                name=name,
                count=int(count),
                frequency_percent=_float(row["frequency%"], f"{where} : {name} frequency%"),
                chi=tuple(
                    _float(row[f"chi{k + 1}_mean"], f"{where} : {name} chi{k + 1}_mean")
                    for k in range(len(quads))
                ),
            )
        )
    if not rotamers:
        raise ReferenceDataError(f"{where} : aucun rotamère")
    names = [r.name for r in rotamers]
    if len(set(names)) != len(names):
        raise ReferenceDataError(f"{where} : nom de rotamère en double")
    rotamers.sort(key=lambda r: (-r.count, r.name))
    return ResidueRotamers(comp_id, tuple(quads), tuple(rotamers))


@lru_cache(maxsize=1)
def load_rotamer_library() -> RotamerLibrary:
    """Bibliothèque versionnée, SHA-256 de chaque fichier vérifiés (lue une fois)."""
    data = read_data_file(ROTAMERS)
    source = data.get("source")
    files = data.get("files")
    chi_atoms = data.get("chi_atoms")
    if not isinstance(source, dict):
        raise ReferenceDataError(f"{ROTAMERS} : source absente")
    if not isinstance(files, dict) or not files:
        raise ReferenceDataError(f"{ROTAMERS} : files absent ou vide")
    if not isinstance(chi_atoms, dict) or not chi_atoms:
        raise ReferenceDataError(f"{ROTAMERS} : chi_atoms absent ou vide")
    present = _listed_files()
    declared = {str(name) for name in files}
    if present != declared:
        raise ReferenceDataError(
            f"{ROTAMER_DIRECTORY} : fichiers présents et déclarés différents (en trop : "
            f"{sorted(present - declared) or 'aucun'} ; absents : "
            f"{sorted(declared - present) or 'aucun'})"
        )
    contents: dict[str, bytes] = {}
    for name, expected in files.items():
        content = _read_bytes(str(name))
        digest = hashlib.sha256(content).hexdigest()
        if digest != expected:
            raise ReferenceDataError(
                f"{ROTAMER_DIRECTORY}/{name} : SHA-256 {digest}, déclaré {expected} "
                "(copie octet pour octet du commit déclaré, jamais modifiée)"
            )
        contents[str(name)] = content
    residues: dict[str, ResidueRotamers] = {}
    for comp_id, quads in chi_atoms.items():
        csv_name = f"{comp_id}.csv"
        if csv_name not in contents or csv_name in UNUSED_FILES:
            raise ReferenceDataError(f"{ROTAMERS} : chi_atoms.{comp_id} sans fichier {csv_name}")
        residues[str(comp_id)] = _residue(str(comp_id), contents[csv_name], quads)
    unread = set(contents) - UNUSED_FILES - {f"{c}.csv" for c in residues}
    if unread:
        raise ReferenceDataError(
            f"{ROTAMERS} : fichier(s) sans chi_atoms : {', '.join(sorted(unread))}"
        )
    return RotamerLibrary(
        residues=MappingProxyType(residues),
        citation=_text(source.get("citation"), "source.citation"),
        commit=_text(source.get("commit"), "source.commit"),
        license=_text(source.get("license"), "source.license"),
        value_column=_text(source.get("value_column"), "source.value_column"),
        order=_text(source.get("order"), "source.order"),
        chi_atoms_source=_text(data.get("chi_atoms_source"), "chi_atoms_source"),
    )
