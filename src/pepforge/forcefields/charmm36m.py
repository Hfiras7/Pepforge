"""Adaptateur CHARMM36m (étape 6) : tables de correspondance lues dans le toppar versionné.

L'adaptateur ne contient aucune donnée. Il lit :

- `data/charmm36m.yaml`, les déclarations écrites à la main et sourcées (quelle entrée du
  toppar pour quelle clé de PepForge) ;
- `data/charmm36m_names.yaml`, la table **dérivée** du toppar par
  `validation/charmm_toppar.py` (atomes, types, charges et lignes de chaque `RESI` et `PRES`
  utilisé ; correspondance des noms d'atomes CCD → CHARMM), recomparée par un test ;
- les trois fichiers du toppar (`data/charmm36m/`), dont il contrôle les SHA-256.

Ce qu'il produit (cadrage de l'étape 6, décisions de Firas du 5 décembre 2026) :

- le `RESI` de chaque résidu selon l'état du module 2, lu dans le `ProtonationResult`
  (Q-M6-4), jamais choisi ;
- les patches, **toujours nommés** (`NTER`, `CT2`, `ASPP`…), jamais le défaut
  `DEFA FIRS NTER LAST CTER` du toppar (Q-M6.0-8) ;
- la correspondance des noms d'atomes par site ; ACE, NH2 et NME, résidus distincts dans
  PepForge, sont rattachés aux atomes du patch du résidu voisin : la fusion se fait à
  l'étape 7 (Q-M6.0-7) ;
- la charge nette recalculée depuis les charges du `.rtf`, comparée à celle du module 2.

Ordre des patches : par position, le patch d'état puis le patch terminal. Il est sans effet,
parce que `validation/charmm_toppar.py` vérifie qu'un patch d'état et un patch terminal ne
touchent jamais un même atome (sinon la table n'est pas produite).

Refus nommés : un résidu, un état ou une extrémité absents de la table lèvent
`MissingParameterError` (Q-M6-5, aucun repli) ; pont disulfure (`DISU` relevé, Q-M6-7),
cyclisation, modification, extrémité non chimique et peptide d'un seul résidu lèvent
`UnsupportedFeatureError`. Psfgen, NAMD et la complétude des termes viennent à l'étape 7.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from importlib import resources
from pathlib import Path
from types import MappingProxyType
from typing import Any

import yaml

from pepforge.config import Engine
from pepforge.core.peptide import LinkKind
from pepforge.core.protonation import C_TERMINUS_SITE, N_TERMINUS_SITE, ProtonationResult
from pepforge.exceptions import (
    ChemistryError,
    ConfigurationError,
    MissingParameterError,
    ReferenceDataError,
    UnsupportedFeatureError,
)
from pepforge.forcefields.base import AppliedPatch, ParameterSet, ParameterSource

DECLARATIONS = "charmm36m.yaml"
NAMES_TABLE = "charmm36m_names.yaml"
TOPOLOGY_FILE = "top_all36_prot.rtf"


def _data_path(relative: str) -> Path:
    return Path(str(resources.files("pepforge.forcefields").joinpath("data", relative)))


def _read_yaml(name: str) -> dict[str, Any]:
    try:
        data = yaml.safe_load(_data_path(name).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as error:
        raise ReferenceDataError(f"{name} illisible : {type(error).__name__} {error}") from error
    if not isinstance(data, dict):
        raise ReferenceDataError(f"{name} : dictionnaire attendu")
    return data


@dataclass(frozen=True)
class WaterModel:
    """Modèle d'eau inscrit dans la table (seul le TIP3P modifié de CHARMM, Q-M6-8)."""

    key: str
    resi: str
    line: int
    sources: tuple[str, ...]
    provenance: str


@dataclass(frozen=True)
class _ResidueRow:
    code: str
    state: str | None
    resi: str
    """Vide pour une case vide (`missing` renseigné)."""
    patches: tuple[str, ...]
    names: Mapping[str, str]
    missing: str | None


@dataclass(frozen=True)
class _TerminusRow:
    terminus: str
    state: str | None
    residues: frozenset[str]
    patch: str
    """Vide pour une case vide (`missing` renseigné)."""
    cap: str | None
    removes: tuple[str, ...]
    site_names: Mapping[str, str]
    cap_names: Mapping[str, str]
    missing: str | None


@dataclass(frozen=True)
class Charmm36mTable:
    """Déclarations et table dérivée, chargées et contrôlées."""

    version: str
    archive_sha256: str
    files: Mapping[str, Path]
    file_sources: Mapping[str, tuple[str, ...]]
    """Références que chaque fichier du toppar cite lui-même, par rôle."""
    entries: Mapping[str, Any]
    residues: tuple[_ResidueRow, ...]
    n_terminus: tuple[_TerminusRow, ...]
    c_terminus: tuple[_TerminusRow, ...]
    water: Mapping[str, WaterModel]
    sources: Mapping[str, str]
    disulfide_refusal: str


def _require_entry(raw: Mapping[str, Any], key: str) -> str:
    """Nom d'entrée obligatoire hors case vide ; une case vide n'en porte aucun."""
    value = raw.get(key)
    if ("missing" in raw) == (value is not None):
        raise ReferenceDataError(
            f"{NAMES_TABLE} : ligne {dict(raw)!r} : `{key}` et `missing` s'excluent, l'un "
            "des deux est obligatoire"
        )
    return str(value or "")


def _residue_row(raw: Mapping[str, Any]) -> _ResidueRow:
    return _ResidueRow(
        code=raw["code"],
        state=raw["state"],
        resi=_require_entry(raw, "resi"),
        patches=tuple(raw.get("patches", ())),
        names=MappingProxyType(dict(raw.get("names", {}))),
        missing=raw.get("missing"),
    )


def _terminus_row(raw: Mapping[str, Any]) -> _TerminusRow:
    return _TerminusRow(
        terminus=raw["terminus"],
        state=raw["state"],
        residues=frozenset(raw["residues"]),
        patch=_require_entry(raw, "patch"),
        cap=raw.get("cap"),
        removes=tuple(raw.get("removes", ())),
        site_names=MappingProxyType(dict(raw.get("site_names", {}))),
        cap_names=MappingProxyType(dict(raw.get("cap_names", {}))),
        missing=raw.get("missing"),
    )


def frozen_file_sha256(role: str) -> str:
    """SHA-256 figé d'un fichier du toppar (`topology`, `parameters`, `water_ions`), lu dans
    les déclarations : la valeur contre laquelle une copie se contrôle (M7.2a, Q-M7.2-5)."""
    decl = _read_yaml(DECLARATIONS)
    try:
        return str(decl["toppar"]["files"][role]["sha256"])
    except (KeyError, TypeError):
        raise ReferenceDataError(
            f"{DECLARATIONS} : fichier du toppar {role!r} non déclaré"
        ) from None


@lru_cache(maxsize=1)
def load_charmm36m() -> Charmm36mTable:
    """Charge les déclarations et la table dérivée ; `ReferenceDataError` au moindre écart.

    Les SHA-256 des trois fichiers du toppar sont recalculés et comparés aux déclarations,
    et la table dérivée doit nommer la même version et les mêmes empreintes.
    """
    decl = _read_yaml(DECLARATIONS)
    table = _read_yaml(NAMES_TABLE)
    try:
        toppar = decl["toppar"]
        files: dict[str, Path] = {}
        file_sources: dict[str, tuple[str, ...]] = {}
        for role, spec in toppar["files"].items():
            path = _data_path(spec["path"])
            try:
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
            except OSError as error:
                raise ReferenceDataError(
                    f"{spec['path']} illisible : {type(error).__name__} {error}"
                ) from error
            if digest != spec["sha256"]:
                raise ReferenceDataError(
                    f"{spec['path']} : SHA-256 {digest}, déclaré {spec['sha256']} "
                    f"(version figée {toppar['version']})"
                )
            if table["files"].get(role) != digest:
                raise ReferenceDataError(
                    f"{NAMES_TABLE} : empreinte de {spec['path']} différente du fichier ; "
                    "régénérer avec validation/charmm_toppar.py"
                )
            files[role] = path
            file_sources[role] = tuple(spec["sources"])
        if table["toppar"] != toppar["version"]:
            raise ReferenceDataError(f"{NAMES_TABLE} : version {table['toppar']!r} différente")
        sources = {
            key: f"{value['citation'].strip()} [{value['read']}]"
            for key, value in decl["sources"].items()
        }
        water = {
            w["key"]: WaterModel(
                key=w["key"],
                resi=w["resi"],
                line=int(w["line"]),
                sources=tuple(w["sources"]),
                provenance=str(w["provenance"]).strip(),
            )
            for w in decl["water"]
        }
        derived_water = {w["key"]: w for w in table["water"]}
        if set(derived_water) != set(water):
            raise ReferenceDataError(f"{NAMES_TABLE} : modèles d'eau différents des déclarations")
        return Charmm36mTable(
            version=toppar["version"],
            archive_sha256=toppar["archive_sha256"],
            files=MappingProxyType(files),
            file_sources=MappingProxyType(file_sources),
            entries=MappingProxyType(dict(table["entries"])),
            residues=tuple(_residue_row(r) for r in table["residues"]),
            n_terminus=tuple(_terminus_row(r) for r in table["n_terminus"]),
            c_terminus=tuple(_terminus_row(r) for r in table["c_terminus"]),
            water=MappingProxyType(water),
            sources=MappingProxyType(sources),
            disulfide_refusal=str(decl["disulfide"]["refused"]).strip(),
        )
    except (KeyError, TypeError, AttributeError) as error:
        raise ReferenceDataError(
            f"{DECLARATIONS} ou {NAMES_TABLE} mal formé : {type(error).__name__} {error}"
        ) from error


# --------------------------------------------------------------- relecture d'un .psf (M7.2b)


@dataclass(frozen=True)
class TerminusPatch:
    """Ce qu'un patch terminal de la table dit de l'extrémité qu'il pose."""

    side: str
    """`N` ou `C`."""

    terminus: str
    """Clé PepForge de l'extrémité (`acetyl`, `free_amine`…)."""

    state: str | None
    """État du module 2 (`nterm_protonated`…), `None` pour un groupe terminal non ionisable."""


def terminus_patches(table: Charmm36mTable) -> dict[str, TerminusPatch]:
    """Patch terminal de la table → extrémité qu'il pose (traduction inverse de l'étape 6).

    Un même patch déclaré pour deux extrémités différentes rendrait la relecture ambiguë :
    `ReferenceDataError`, jamais un choix.
    """
    found: dict[str, TerminusPatch] = {}
    for side, rows in (("N", table.n_terminus), ("C", table.c_terminus)):
        for row in rows:
            if not row.patch:
                continue
            entry = TerminusPatch(side, row.terminus, row.state)
            if found.setdefault(row.patch, entry) != entry:
                raise ReferenceDataError(
                    f"{NAMES_TABLE} : patch {row.patch} déclaré pour deux extrémités "
                    f"({found[row.patch]} et {entry}) : relecture ambiguë"
                )
    return found


def residue_codes(table: Charmm36mTable) -> dict[str, str]:
    """`RESI` de la table → code PepForge du résidu (`HSP` → `HIS`), sans ambiguïté."""
    found: dict[str, str] = {}
    for row in table.residues:
        if not row.resi:
            continue
        if found.setdefault(row.resi, row.code) != row.code:
            raise ReferenceDataError(
                f"{NAMES_TABLE} : RESI {row.resi} déclaré pour {found[row.resi]} et {row.code} : "
                "relecture ambiguë"
            )
    return found


@lru_cache(maxsize=1)
def _mass_classification() -> tuple[dict[str, Decimal], Decimal, str]:
    raw: Any = _read_yaml(DECLARATIONS).get("element_from_mass")
    try:
        masses = {str(e): Decimal(str(m)) for e, m in raw["masses"].items()}
        tolerance = Decimal(str(raw["tolerance"]))
        source = str(raw["source"])
    except (KeyError, TypeError, AttributeError, InvalidOperation) as error:
        raise ReferenceDataError(
            f"{DECLARATIONS} : `element_from_mass` mal formé : {type(error).__name__} {error}"
        ) from error
    return masses, tolerance, source


def element_from_mass(mass: Decimal) -> str:
    """Élément d'un atome du toppar d'après sa masse (classement déclaré dans
    `charmm36m.yaml`, `element_from_mass`) ; masse hors classement : `ReferenceDataError`."""
    masses, tolerance, source = _mass_classification()
    found = [element for element, value in masses.items() if abs(value - mass) <= tolerance]
    if len(found) != 1:
        raise ReferenceDataError(
            f"masse {mass} : {'aucun élément' if not found else 'plusieurs éléments'} dans le "
            f"classement `element_from_mass` de {DECLARATIONS} ({source})"
        )
    return found[0]


class Charmm36mAdapter:
    """CHARMM36m pour NAMD, lu dans le toppar `toppar_c36_feb26` versionné."""

    name = "charmm36m"
    supported_engines = frozenset({Engine.NAMD})

    def __init__(self, table: Charmm36mTable | None = None) -> None:
        self.table = table if table is not None else load_charmm36m()
        self.compatible_water_models = frozenset(self.table.water)

    # ------------------------------------------------------------------ eau

    def water_model(self, key: str) -> WaterModel:
        """Modèle d'eau inscrit ; `ConfigurationError` pour tout autre (variantes non inscrites)."""
        try:
            return self.table.water[key]
        except KeyError:
            raise ConfigurationError(
                f"Modèle d'eau {key!r} absent de la table CHARMM36m (inscrits : "
                f"{', '.join(sorted(self.table.water))}) ; les variantes relevées dans le "
                "toppar et dans Huang 2017 ne sont pas inscrites (Q-M6-8)"
            ) from None

    # ------------------------------------------------------------------ lecture des états

    def _states(self, protonation: ProtonationResult) -> dict[str, str]:
        """État de chaque site, lu dans le `ProtonationResult` et recoupé avec son peptide."""
        if not isinstance(protonation, ProtonationResult):
            raise ConfigurationError(
                "parametrize attend le ProtonationResult du module 2 (Q-M6-4), reçu "
                f"{type(protonation).__name__}"
            )
        peptide = protonation.peptide
        states: dict[str, str] = {}
        for assignment in protonation.assignments:
            if assignment.site in states:
                raise ChemistryError(
                    f"ProtonationResult : site {assignment.site} affecté deux fois"
                )
            states[assignment.site] = assignment.state
        declared: dict[str, str | None] = {
            N_TERMINUS_SITE: peptide.n_terminus.protonation,
            C_TERMINUS_SITE: peptide.c_terminus.protonation,
        }
        for position, residue in enumerate(peptide.residues, start=1):
            declared[str(position)] = residue.protonation
        for site in states:
            if site not in declared:
                raise ChemistryError(f"ProtonationResult : site {site} hors du peptide")
        for site, value in declared.items():
            if value != states.get(site):
                raise ChemistryError(
                    f"ProtonationResult incohérent au site {site} : peptide {value!r}, "
                    f"affectation {states.get(site)!r}"
                )
        return states

    # ------------------------------------------------------------------ recherche

    def _residue(self, code: str, state: str | None, position: int) -> _ResidueRow | str:
        rows = [r for r in self.table.residues if r.code == code]
        where = f"résidu {code} {position}"
        if not rows:
            return (
                f"{where} : aucun RESI relevé dans {TOPOLOGY_FILE} ({self.table.version}) ; "
                "hors du périmètre de l'étape 6 (Q-M6-3)"
            )
        for row in rows:
            if row.state == state:
                if row.missing is not None:
                    return f"{where}, état {state} : {row.missing} ({self.table.version})"
                return row
        return (
            f"{where} : état {state!r} absent de la table CHARMM36m "
            f"(lue dans {TOPOLOGY_FILE}, {self.table.version})"
        )

    def _terminus(
        self, rows: tuple[_TerminusRow, ...], side: str, key: str, state: str | None, code: str
    ) -> _TerminusRow | str:
        where = f"extrémité {side} {key} ({state or 'sans état'}) sur {code}"
        for row in rows:
            if row.terminus == key and row.state == state and code in row.residues:
                if row.missing is not None:
                    return f"{where} : {row.missing} ({self.table.version})"
                return row
        return (
            f"{where} : aucun patch dans la table CHARMM36m "
            f"(lue dans {TOPOLOGY_FILE}, {self.table.version})"
        )

    # ------------------------------------------------------------------ refus de structure

    def _refuse_features(self, protonation: ProtonationResult) -> None:
        peptide = protonation.peptide
        if len(peptide) < 2:
            raise UnsupportedFeatureError(
                "CHARMM36m : peptide d'un seul résidu refusé ; ACE et ACP portent « do NOT "
                "use to create dipeptides, see ACED » (ACPD), patches non relevés en M6.0"
            )
        for link in peptide.links:
            if link.kind is LinkKind.DISULFIDE:
                raise UnsupportedFeatureError(
                    f"CHARMM36m : {self.table.disulfide_refusal} ; positions {link.positions}"
                )
            raise UnsupportedFeatureError(
                f"CHARMM36m : liaison {link.kind.value} {link.positions} refusée (Q-M6-3)"
            )
        if peptide.modifications:
            names = ", ".join(f"{m.key} {m.position}" for m in peptide.modifications)
            raise UnsupportedFeatureError(f"CHARMM36m : modifications refusées (Q-M6-3) : {names}")
        for side, terminus in (("N", peptide.n_terminus), ("C", peptide.c_terminus)):
            if not terminus.chemical:
                raise UnsupportedFeatureError(
                    f"CHARMM36m : extrémité {side} non chimique ({terminus.key}) refusée"
                )

    # ------------------------------------------------------------------ paramétrisation

    def missing(self, protonation: ProtonationResult) -> list[str]:
        """Chaque résidu, état ou extrémité du peptide absent de la table, nommé."""
        return self._resolve(protonation)[3]

    def _resolve(
        self, protonation: ProtonationResult
    ) -> tuple[list[_ResidueRow], _TerminusRow | str, _TerminusRow | str, list[str]]:
        states = self._states(protonation)
        self._refuse_features(protonation)
        peptide = protonation.peptide
        missing: list[str] = []
        rows: list[_ResidueRow] = []
        for position, residue in enumerate(peptide.residues, start=1):
            found = self._residue(residue.code, states.get(str(position)), position)
            if isinstance(found, str):
                missing.append(found)
            else:
                rows.append(found)
        first, last = peptide.residues[0].code, peptide.residues[-1].code
        n_row = self._terminus(
            self.table.n_terminus, "N", peptide.n_terminus.key, states.get(N_TERMINUS_SITE), first
        )
        c_row = self._terminus(
            self.table.c_terminus, "C", peptide.c_terminus.key, states.get(C_TERMINUS_SITE), last
        )
        for found_row in (n_row, c_row):
            if isinstance(found_row, str):
                missing.append(found_row)
        return rows, n_row, c_row, missing

    def _charge(self, atoms: dict[str, Decimal], entry_name: str) -> None:
        entry = self.table.entries[entry_name]
        for deleted in entry["deletes"]:
            atoms.pop(deleted, None)
        for atom, spec in entry["atoms"].items():
            try:
                atoms[atom] = Decimal(spec["charge"])
            except (InvalidOperation, TypeError) as error:
                raise ReferenceDataError(
                    f"{NAMES_TABLE} : charge illisible de {entry_name}:{atom}"
                ) from error

    def parametrize(self, protonation: ProtonationResult) -> ParameterSet:
        """Noms, patches et charge nette CHARMM36m du peptide protoné.

        `MissingParameterError` nomme d'un coup chaque résidu, état ou extrémité introuvable,
        avec le fichier lu ; `ChemistryError` si la charge recalculée depuis le `.rtf` n'est
        pas celle du module 2.
        """
        rows, n_row, c_row, missing = self._resolve(protonation)
        if missing or isinstance(n_row, str) or isinstance(c_row, str):
            raise MissingParameterError("CHARMM36m : " + " ; ".join(missing))
        peptide = protonation.peptide
        last = len(peptide)
        patches: list[AppliedPatch] = []
        atom_names: dict[str, dict[str, str]] = {}
        total = Decimal(0)
        for position, row in enumerate(rows, start=1):
            names = dict(row.names)
            charges: dict[str, Decimal] = {}
            entries = [row.resi, *row.patches]
            for patch in row.patches:
                patches.append(AppliedPatch(patch, (position,), row.state or row.code))
            for terminal, at in ((n_row, 1), (c_row, last)):
                if position != at:
                    continue
                for removed in terminal.removes:
                    if names.pop(removed, None) is None:
                        raise ReferenceDataError(
                            f"{NAMES_TABLE} : {terminal.patch} retire {removed}, absent de "
                            f"{row.resi} ; régénérer la table"
                        )
                names.update(terminal.site_names)
                entries.append(terminal.patch)
                site = N_TERMINUS_SITE if terminal is n_row else C_TERMINUS_SITE
                patches.append(
                    AppliedPatch(terminal.patch, (position,), terminal.state or terminal.terminus)
                )
                if terminal.cap is not None:
                    atom_names[site] = dict(terminal.cap_names)
            for entry in entries:
                self._charge(charges, entry)
            expected_atoms = [*names.values(), *self._cap_atoms(position, n_row, c_row, last)]
            if sorted(charges) != sorted(expected_atoms):
                raise ReferenceDataError(
                    f"CHARMM36m : atomes du résidu {row.code} {position} ({' + '.join(entries)}) "
                    "différents de la correspondance des noms ; régénérer la table"
                )
            atom_names[str(position)] = names
            total += sum(charges.values(), Decimal(0))
        if total != protonation.net_charge:
            raise ChemistryError(
                f"CHARMM36m : charge nette {total} recalculée depuis {TOPOLOGY_FILE}, "
                f"{protonation.net_charge:+d} attendue par le module 2"
            )
        return ParameterSet(
            forcefield=self.name,
            residue_names=[row.resi for row in rows],
            sources={
                "toppar": (
                    f"CHARMM36m, archive {self.table.version} (SHA-256 "
                    f"{self.table.archive_sha256}), version figée (Q-M6-2)"
                ),
                **self.table.sources,
            },
            parameter_files=[
                ParameterSource(
                    name=path.name,
                    citation=" ; ".join(
                        self.table.sources[key] for key in self.table.file_sources[role]
                    ),
                    path=path,
                    version=self.table.version,
                )
                for role, path in self.table.files.items()
            ],
            net_charge=float(total),
            missing=[],
            patches=patches,
            atom_names=atom_names,
        )

    @staticmethod
    def _cap_atoms(position: int, n_row: _TerminusRow, c_row: _TerminusRow, last: int) -> list[str]:
        """Atomes CHARMM d'un groupe terminal fusionné dans le résidu de `position`."""
        atoms: list[str] = []
        if position == 1 and n_row.cap is not None:
            atoms.extend(n_row.cap_names.values())
        if position == last and c_row.cap is not None:
            atoms.extend(c_row.cap_names.values())
        return atoms
