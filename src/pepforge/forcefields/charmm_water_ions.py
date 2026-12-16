"""Eau et ions de CHARMM36m pour psfgen et NAMD : fichiers dérivés du `.str` figé (étape 8).

Arbitrage de Firas du 16 décembre 2026, 13 h 43 UTC (M8.0, section 6) :

- **Q-M8.0-4 (b)** : psfgen ne lit jamais `toppar_water_ions.str` (relevé R3 : 12 lignes
  `ERROR! FAILED TO RECOGNIZE` avec un code 0). Il lit une topologie **extraite ligne à ligne**
  du `.str` versionné, avec ses numéros de ligne et son SHA-256 ; aucune exception versionnée,
  aucune ligne `ERROR!` tolérée ;
- **Q-M8.0-5 (b)** : NAMD ne lit jamais le `.str` tel quel (relevé R2 : `FATAL ERROR`), ni le
  bloc 1 seul (relevé R4 : le `NBFIX` `SOD–OC` disparaît sans aucune ligne). Il lit le bloc 1
  suivi des entrées `NBFIX` du bloc 2 dont **les deux types** ont une ligne `NONBONDED` dans
  les paramètres chargés (`par_all36m_prot.prm` et bloc 1). Ce partage est **calculé** sur ces
  fichiers, jamais figé comme une liste définitive ; les entrées écartées restent listées avec
  leur raison. Sur le système produit, chaque `NBFIX` du bloc 2 dont les deux types sont dans
  le `.psf` relu doit être actif dans les paramètres chargés, sinon `FAIL`
  (`pipeline.solvation_checks`).

Les deux fichiers dérivés sont versionnés dans `data/charmm36m_derived/` avec leur manifeste
(`water_ions_derived.yaml` : lignes, SHA-256 de la source et des dérivés, entrées gardées et
écartées). `validation/charmm_water_ions.py` les régénère depuis le `.str` versionné et échoue
si l'un des fichiers change ; `tests/test_charmm_water_ions.py` refait la même comparaison.
Au chargement, les SHA-256 sont recalculés : un écart lève `ReferenceDataError`.
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.exceptions import ReferenceDataError

DATA_DIR = Path(__file__).parent / "data"
DERIVED_DIR = DATA_DIR / "charmm36m_derived"
MANIFEST = "water_ions_derived.yaml"

_TERM_HEADS = ("BONDS", "ANGLES", "DIHEDRALS", "IMPROPER", "IMPROPERS", "CMAP", "HBOND")
_ALL_HEADS = (*_TERM_HEADS, "ATOMS", "NONBONDED", "NBFIX", "END")


@dataclass(frozen=True)
class NbfixEntry:
    """Une entrée `NBFIX` (deux types, Emin, Rmin) et sa ligne dans son fichier."""

    types: tuple[str, str]
    emin: Decimal
    rmin: Decimal
    line: int

    def pair(self) -> frozenset[str]:
        return frozenset(self.types)

    def same_values(self, other: NbfixEntry) -> bool:
        return self.pair() == other.pair() and (self.emin, self.rmin) == (other.emin, other.rmin)

    def describe(self) -> str:
        return f"{self.types[0]}–{self.types[1]} (l. {self.line})"


@dataclass(frozen=True)
class ExcludedNbfix:
    entry: NbfixEntry
    reason: str


@dataclass(frozen=True)
class DerivedWaterIons:
    """Textes des deux fichiers dérivés et partage des `NBFIX` du bloc 2."""

    topology: str
    parameters: str
    kept: tuple[NbfixEntry, ...]
    excluded: tuple[ExcludedNbfix, ...]


@dataclass(frozen=True)
class WaterIonsManifest:
    """Contenu de `water_ions_derived.yaml`."""

    source_path: Path
    source_sha256: str
    protein_parameters_path: Path
    protein_parameters_sha256: str
    topology_file: Path
    topology_sha256: str
    topology_lines: tuple[int, ...]
    parameters_file: Path
    parameters_sha256: str
    block1: tuple[int, int]
    block2: tuple[int, int]
    kept: tuple[tuple[int, str, str], ...]
    excluded: tuple[tuple[int, str, str, str], ...]
    decision: str
    ions: Mapping[str, tuple[str, int]]
    """Clé PepForge de l'ion (`sodium`, `chloride`) → (`RESI`, ligne du `.str`)."""


@dataclass(frozen=True)
class WaterGeometry:
    """Géométrie nominale de l'eau TIP3 lue dans le fichier de paramètres dérivé, avec la
    ligne du `.str` d'où chaque valeur vient (`HT OT`, `HT HT`, `HT OT HT`)."""

    oh: Decimal
    hh: Decimal
    hoh_degrees: Decimal
    oh_line: int
    hh_line: int
    hoh_line: int


@dataclass(frozen=True)
class IonResidue:
    """`RESI` d'un ion de la topologie dérivée : nom, charge, type et masse lus."""

    name: str
    charge: Decimal
    atom_type: str
    mass: Decimal


@dataclass(frozen=True)
class WaterIonsFiles:
    """Fichiers dérivés contrôlés, prêts à être copiés pour psfgen et NAMD."""

    topology: Path
    parameters: Path
    topology_sha256: str
    parameters_sha256: str
    manifest: WaterIonsManifest


def _sha256(path: Path) -> str:
    try:
        return hashlib.sha256(path.read_bytes()).hexdigest()
    except OSError as error:
        raise ReferenceDataError(
            f"{path.name} illisible : {type(error).__name__} {error}"
        ) from error


def _int_pair(raw: Any, where: str) -> tuple[int, int]:
    if (
        not isinstance(raw, list)
        or len(raw) != 2
        or not all(isinstance(v, int) and not isinstance(v, bool) for v in raw)
        or raw[0] > raw[1]
    ):
        raise ReferenceDataError(f"{MANIFEST} : {where} doit être [première, dernière] ligne")
    return int(raw[0]), int(raw[1])


def parse_manifest(raw: Mapping[str, Any], base: Path = DATA_DIR) -> WaterIonsManifest:
    """Vérifie et convertit le manifeste ; toute clé absente lève `ReferenceDataError`."""
    try:
        source = raw["source"]
        protein = raw["protein_parameters"]
        topo = raw["topology"]
        para = raw["parameters"]
        lines = tuple(int(v) for v in topo["lines"])
        kept = tuple((int(k["line"]), str(k["types"][0]), str(k["types"][1])) for k in para["kept"])
        excluded = tuple(
            (int(e["line"]), str(e["types"][0]), str(e["types"][1]), str(e["reason"]))
            for e in para["excluded"]
        )
        manifest = WaterIonsManifest(
            source_path=base / str(source["path"]),
            source_sha256=str(source["sha256"]),
            protein_parameters_path=base / str(protein["path"]),
            protein_parameters_sha256=str(protein["sha256"]),
            topology_file=base / str(topo["file"]),
            topology_sha256=str(topo["sha256"]),
            topology_lines=lines,
            parameters_file=base / str(para["file"]),
            parameters_sha256=str(para["sha256"]),
            block1=_int_pair(para["block1"], "parameters.block1"),
            block2=_int_pair(para["block2_nbfix"], "parameters.block2_nbfix"),
            kept=kept,
            excluded=excluded,
            decision=str(raw["decision"]).strip(),
            ions={str(k): (str(v["resi"]), int(v["line"])) for k, v in dict(raw["ions"]).items()},
        )
    except (KeyError, TypeError, ValueError, IndexError) as error:
        raise ReferenceDataError(
            f"{MANIFEST} : entrée mal formée ({type(error).__name__} {error})"
        ) from None
    if not lines or list(lines) != sorted(set(lines)):
        raise ReferenceDataError(f"{MANIFEST} : topology.lines vide ou non croissante")
    if not manifest.decision:
        raise ReferenceDataError(f"{MANIFEST} : decision absente")
    return manifest


def read_manifest() -> WaterIonsManifest:
    path = DERIVED_DIR / MANIFEST
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as error:
        raise ReferenceDataError(f"{MANIFEST} illisible : {error}") from error
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{MANIFEST} : contenu illisible")
    return parse_manifest(raw)


def _section_lines(lines: Sequence[str], first: int, last: int) -> list[tuple[int, str]]:
    if last > len(lines):
        raise ReferenceDataError(f"lignes {first} à {last} hors du fichier ({len(lines)} lignes)")
    return [(n, lines[n - 1]) for n in range(first, last + 1)]


def nbfix_entries(text: str, first: int = 1, last: int | None = None) -> tuple[NbfixEntry, ...]:
    """Entrées `NBFIX` (non commentées) d'un fichier de paramètres CHARMM, entre deux lignes.

    Une section `NBFIX` commence au mot `NBFIX` et s'arrête au premier mot-clé de section
    suivant (`END` compris)."""
    lines = text.splitlines()
    stop = len(lines) if last is None else last
    found: list[NbfixEntry] = []
    inside = False
    for number, raw in _section_lines(lines, first, stop):
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        words = line.split()
        head = words[0].upper()
        if head in _ALL_HEADS:
            inside = head == "NBFIX"
            continue
        if not inside:
            continue
        if len(words) < 4:
            raise ReferenceDataError(
                f"ligne {number} : entrée NBFIX sans deux types et deux valeurs"
            )
        try:
            emin, rmin = Decimal(words[2]), Decimal(words[3])
        except InvalidOperation:
            raise ReferenceDataError(f"ligne {number} : valeur NBFIX illisible") from None
        found.append(NbfixEntry((words[0], words[1]), emin, rmin, number))
    return tuple(found)


def nonbonded_types(text: str) -> frozenset[str]:
    """Types qui ont une ligne dans une section `NONBONDED` d'un fichier de paramètres."""
    types: set[str] = set()
    inside = continued = False
    for raw in text.splitlines():
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        if continued:
            continued = line.endswith("-")
            continue
        head = line.split()[0].upper()
        if head in _ALL_HEADS:
            inside = head == "NONBONDED"
            continued = inside and line.endswith("-")
            continue
        if inside:
            types.add(line.split()[0])
    return frozenset(types)


def derive(
    source_text: str, protein_prm_text: str, manifest: WaterIonsManifest
) -> DerivedWaterIons:
    """Fichiers dérivés depuis le `.str` et le `.prm` protéique, selon le manifeste.

    Topologie : les lignes `topology.lines` du `.str`, recopiées telles quelles. Paramètres : le
    bloc 1 recopié, puis `NBFIX`, les entrées gardées du bloc 2 recopiées telles quelles, `END`.
    """
    lines = source_text.splitlines()
    if manifest.topology_lines[-1] > len(lines):
        raise ReferenceDataError("topology.lines hors du .str")
    topology = "".join(lines[n - 1] + "\n" for n in manifest.topology_lines)
    first, last = manifest.block1
    block1 = [text for _, text in _section_lines(lines, first, last)]
    loaded = nonbonded_types(protein_prm_text) | nonbonded_types("\n".join(block1))
    kept: list[NbfixEntry] = []
    excluded: list[ExcludedNbfix] = []
    for entry in nbfix_entries(source_text, *manifest.block2):
        missing = [t for t in entry.types if t not in loaded]
        if missing:
            excluded.append(
                ExcludedNbfix(
                    entry,
                    f"type(s) {', '.join(missing)} sans ligne NONBONDED dans par_all36m_prot.prm "
                    "ni dans le bloc 1 (NAMD : FATAL ERROR DIDN'T FIND vdW PARAMETER, relevé R2)",
                )
            )
        else:
            kept.append(entry)
    parameters = "".join(
        line + "\n" for line in (*block1, "NBFIX", *(lines[e.line - 1] for e in kept), "END")
    )
    return DerivedWaterIons(topology, parameters, tuple(kept), tuple(excluded))


def compare_manifest(derived: DerivedWaterIons, manifest: WaterIonsManifest) -> list[str]:
    """Écarts entre une dérivation et le manifeste versionné (vide : identiques)."""
    gaps: list[str] = []
    topo_sha = hashlib.sha256(derived.topology.encode("utf-8")).hexdigest()
    para_sha = hashlib.sha256(derived.parameters.encode("utf-8")).hexdigest()
    if topo_sha != manifest.topology_sha256:
        gaps.append(
            f"topologie dérivée : SHA-256 {topo_sha} ≠ manifeste {manifest.topology_sha256}"
        )
    if para_sha != manifest.parameters_sha256:
        gaps.append(
            f"paramètres dérivés : SHA-256 {para_sha} ≠ manifeste {manifest.parameters_sha256}"
        )
    kept = tuple((e.line, *e.types) for e in derived.kept)
    if kept != manifest.kept:
        gaps.append(f"NBFIX gardés : {kept} ≠ manifeste {manifest.kept}")
    excluded = tuple((x.entry.line, *x.entry.types, x.reason) for x in derived.excluded)
    if excluded != manifest.excluded:
        gaps.append("NBFIX écartés : liste ou raisons différentes du manifeste")
    return gaps


@lru_cache(maxsize=1)
def load_water_ions() -> WaterIonsFiles:
    """Fichiers dérivés contrôlés : SHA-256 de la source, du `.prm` protéique et des dérivés
    recalculés et comparés au manifeste ; tout écart lève `ReferenceDataError`."""
    manifest = read_manifest()
    checks = (
        (manifest.source_path, manifest.source_sha256),
        (manifest.protein_parameters_path, manifest.protein_parameters_sha256),
        (manifest.topology_file, manifest.topology_sha256),
        (manifest.parameters_file, manifest.parameters_sha256),
    )
    for path, expected in checks:
        found = _sha256(path)
        if found != expected:
            raise ReferenceDataError(
                f"{path.name} : SHA-256 {found} ≠ {expected} déclaré dans {MANIFEST}"
            )
    return WaterIonsFiles(
        topology=manifest.topology_file,
        parameters=manifest.parameters_file,
        topology_sha256=manifest.topology_sha256,
        parameters_sha256=manifest.parameters_sha256,
        manifest=manifest,
    )


def block2_nbfix() -> tuple[NbfixEntry, ...]:
    """Toutes les entrées `NBFIX` du bloc 2 du `.str` figé (gardées ou non), avec leur ligne."""
    files = load_water_ions()
    text = files.manifest.source_path.read_text(encoding="utf-8")
    return nbfix_entries(text, *files.manifest.block2)


def _source_line(source: Sequence[str], words: Sequence[str]) -> int:
    def is_number(word: str) -> bool:
        try:
            Decimal(word)
        except InvalidOperation:
            return False
        return True

    found = []
    for n, raw in enumerate(source, start=1):
        fields = raw.split("!", 1)[0].split()
        if (
            fields[: len(words)] == list(words)
            and len(fields) > len(words)
            and is_number(fields[len(words)])
        ):
            found.append(n)
    if len(found) != 1:
        raise ReferenceDataError(
            f"{' '.join(words)} : {len(found)} lignes dans le .str, une attendue"
        )
    return found[0]


def water_geometry() -> WaterGeometry:
    """O–H, H–H et H–O–H nominaux de TIP3, lus dans les paramètres dérivés (bloc 1)."""
    files = load_water_ions()
    source = files.manifest.source_path.read_text(encoding="utf-8").splitlines()

    def value(words: Sequence[str], column: int) -> tuple[Decimal, int]:
        line = _source_line(source, words)
        fields = source[line - 1].split("!", 1)[0].split()
        return Decimal(fields[column]), line

    hh, hh_line = value(("HT", "HT"), 3)
    oh, oh_line = value(("HT", "OT"), 3)
    hoh, hoh_line = value(("HT", "OT", "HT"), 4)
    derived = files.parameters.read_text(encoding="utf-8")
    for line in (hh_line, oh_line, hoh_line):
        if source[line - 1] + "\n" not in derived:
            raise ReferenceDataError(f"ligne {line} du .str absente des paramètres dérivés")
    return WaterGeometry(
        oh=oh, hh=hh, hoh_degrees=hoh, oh_line=oh_line, hh_line=hh_line, hoh_line=hoh_line
    )


def ion_residues() -> Mapping[str, IonResidue]:
    """`RESI` à un atome de la topologie dérivée (ions), avec charge, type et masse lus."""
    files = load_water_ions()
    text = files.topology.read_text(encoding="utf-8").splitlines()
    masses: dict[str, Decimal] = {}
    residues: dict[str, IonResidue] = {}
    current: str | None = None
    atoms: list[tuple[str, str, Decimal]] = []

    def close() -> None:
        if current is not None and len(atoms) == 1:
            _name, atom_type, charge = atoms[0]
            residues[current] = IonResidue(current, charge, atom_type, masses[atom_type])

    for raw in text:
        words = raw.split("!", 1)[0].split()
        if not words:
            continue
        head = words[0].upper()
        if head == "MASS":
            masses[words[2]] = Decimal(words[3])
        elif head in ("RESI", "PRES", "END"):
            close()
            current = words[1] if head == "RESI" else None
            atoms = []
        elif head == "ATOM" and current is not None:
            atoms.append((words[1], words[2], Decimal(words[3])))
    return residues


def water_residue() -> tuple[tuple[str, str, Decimal], ...]:
    """Atomes du `RESI TIP3` dérivé, dans l'ordre : (nom, type, charge)."""
    files = load_water_ions()
    out: list[tuple[str, str, Decimal]] = []
    inside = False
    for raw in files.topology.read_text(encoding="utf-8").splitlines():
        words = raw.split("!", 1)[0].split()
        if not words:
            continue
        head = words[0].upper()
        if head == "RESI":
            inside = words[1] == "TIP3"
        elif head in ("PRES", "END"):
            inside = False
        elif inside and head == "ATOM":
            out.append((words[1], words[2], Decimal(words[3])))
    if not out:
        raise ReferenceDataError("RESI TIP3 absent de la topologie dérivée")
    return tuple(out)


def ion_resi(key: str) -> IonResidue:
    """`RESI` de l'ion déclaré pour une clé de `SolvationSpec` ; clé inconnue ou `RESI` absent
    de la topologie dérivée : `ReferenceDataError`, jamais un repli."""
    files = load_water_ions()
    declared = files.manifest.ions.get(key)
    if declared is None:
        known = ", ".join(sorted(files.manifest.ions))
        raise ReferenceDataError(f"ion {key!r} non déclaré dans {MANIFEST} (déclarés : {known})")
    found = ion_residues().get(declared[0])
    if found is None:
        raise ReferenceDataError(f"RESI {declared[0]} absent de la topologie dérivée")
    return found


def masses() -> Mapping[str, Decimal]:
    """Lignes `MASS` de la topologie dérivée : type → masse."""
    files = load_water_ions()
    out: dict[str, Decimal] = {}
    for raw in files.topology.read_text(encoding="utf-8").splitlines():
        words = raw.split("!", 1)[0].split()
        if words and words[0].upper() == "MASS":
            out[words[2]] = Decimal(words[3])
    return out


def active_nbfix(
    psf_types: Iterable[str], loaded: Iterable[NbfixEntry]
) -> tuple[list[NbfixEntry], list[NbfixEntry]]:
    """`NBFIX` du bloc 2 dont les deux types sont dans le `.psf` : (actifs, inactifs).

    Actif = une entrée des paramètres chargés porte la même paire et les mêmes valeurs."""
    present = set(psf_types)
    loaded_entries = tuple(loaded)
    active: list[NbfixEntry] = []
    inactive: list[NbfixEntry] = []
    for entry in block2_nbfix():
        if not entry.pair() <= present:
            continue
        if any(entry.same_values(other) for other in loaded_entries):
            active.append(entry)
        else:
            inactive.append(entry)
    return active, inactive
