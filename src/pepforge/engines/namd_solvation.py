"""Écriture NAMD du peptide libre solvaté : entrées de psfgen, cellule, assemblage (étape 8, M8.1).

Le système est **placé** par `pepforge.build.solvation` (Python pur, `SolventSystem`) ; ce module
l'écrit pour psfgen et NAMD, sans rien recalculer :

- copies du `.psf` et du `.pdb` du soluté relus conformes (étape X1), lus par
  `readpsf … pdb …` : psfgen les reprend tels quels (relevé R5 de M8.0 : section du soluté du
  `.psf` assemblé identique à celle de `peptide.psf`) ;
- copie de la **topologie dérivée** de l'eau et des ions (`forcefields/data/charmm36m_derived/`,
  Q-M8.0-4 (b)) : psfgen ne lit jamais `toppar_water_ions.str` ;
- copie des **paramètres dérivés** (bloc 1 et `NBFIX` gardés, Q-M8.0-5 (b)) pour les étapes
  suivantes, SHA-256 contrôlés ;
- un `.pdb` par segment d'eau, **au plus 9 999 eaux par segment**, numérotation redémarrée à 1
  dans chaque segment (Q-M8.0-9 : `PSF EXT` refusé) ; un segment par espèce d'ion ;
- `solvate.pgn` : `segment … { auto none; first NONE; last NONE; pdb … }` puis `coordpdb`, aux
  commandes relevées en R5, `writepsf x-plor` ;
- `cellule.namd` : `cellBasisVector1` à `3` et `cellOrigin` (guide NAMD 3.0, p. 82), seules
  lignes écrites pour la cellule ; aucune option de calcul (point unique avec PME : étape 9).

Sans `NamdToolchain`, rien n'est lancé (option désactivée, arbitrage M7.0). Avec elle, psfgen est
lancé une fois, son verdict classé (`namd_tools.classify_output`) ; un `.psf` dont la première
ligne porte `EXT` est refusé (Q-M8.0-9). Le jugement du système produit relève de
`pipeline.solvation_checks`.
"""

from __future__ import annotations

import hashlib
import shutil
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.core.solvent import SolventSystem, Vector
from pepforge.exceptions import ConfigurationError, ReferenceDataError

DATA_FILE = Path(__file__).parent / "data" / "namd_solvation.yaml"

SOLVATED_DIR = "solvatation"
SOLUTE_PSF = "peptide.psf"
SOLUTE_PDB = "peptide.pdb"
TOPOLOGY_NAME = "eau_ions_topologie.rtf"
PARAMETERS_NAME = "eau_ions_parametres.prm"
SCRIPT_NAME = "solvate.pgn"
OUTPUT_PSF = "systeme.psf"
OUTPUT_PDB = "systeme.pdb"
CELL_NAME = "cellule.namd"
PSFGEN_LOG = "solvatation.log"
WATER_RESIDUE = "TIP3"
WATER_ATOMS = ("OH2", "H1", "H2")
EXT_WORD = "EXT"


@dataclass(frozen=True)
class SegmentLimits:
    """Bornes de numérotation lues dans `solvation.yaml` (`segments`)."""

    max_waters: int
    prefix: str
    digits: int
    max_atoms: int
    source: str
    max_atoms_source: str


def _positive(raw: Any, where: str) -> int:
    if isinstance(raw, bool) or not isinstance(raw, int) or raw < 1:
        raise ReferenceDataError(f"{DATA_FILE.name} : {where} doit être un entier ≥ 1")
    return raw


def parse_segment_limits(data: Any) -> SegmentLimits:
    """Section `segments` de `namd_solvation.yaml` ; valeur ou source absente :
    `ReferenceDataError`, jamais une valeur par défaut."""
    segments = data.get("segments") if isinstance(data, dict) else None
    if not isinstance(segments, dict):
        raise ReferenceDataError(f"{DATA_FILE.name} : section segments absente")
    texts = {}
    for key in ("water_prefix", "source", "max_atoms_source", "ion_segment_rule"):
        value = segments.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ReferenceDataError(f"{DATA_FILE.name} : segments.{key} absent ou vide")
        texts[key] = value.strip()
    digits = _positive(segments.get("water_digits"), "segments.water_digits")
    if len(texts["water_prefix"]) + digits > 4:
        raise ReferenceDataError(f"{DATA_FILE.name} : nom de segment de plus de 4 caractères")
    return SegmentLimits(
        max_waters=_positive(segments.get("max_waters"), "segments.max_waters"),
        prefix=texts["water_prefix"],
        digits=digits,
        max_atoms=_positive(segments.get("max_atoms"), "segments.max_atoms"),
        source=texts["source"],
        max_atoms_source=texts["max_atoms_source"],
    )


@lru_cache(maxsize=1)
def load_segment_limits() -> SegmentLimits:
    return parse_segment_limits(yaml.safe_load(DATA_FILE.read_text(encoding="utf-8")))


@dataclass(frozen=True)
class SolvatedInputs:
    """Fichiers d'entrée écrits pour l'assemblage par psfgen."""

    workdir: Path
    script: Path
    cell: Path
    topology: Path
    parameters: Path
    water_segments: tuple[str, ...]
    ion_segments: tuple[str, ...]
    files: dict[str, Path]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _pdb_line(serial: int, atom: str, residue: str, number: int, xyz: Vector, segment: str) -> str:
    """Ligne `ATOM` au format relevé en R5 (colonnes du format PDB, occupation 1.00)."""
    return (
        f"ATOM  {serial % 100000:5d} {atom:<4s} {residue:<4s} {number:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00      {segment:<4s}"
    )


def water_segment_names(count: int, limits: SegmentLimits) -> tuple[str, ...]:
    """Noms des segments d'eau (`W001`…), au plus `max_waters` eaux chacun."""
    if count == 0:
        return ()
    needed = -(-count // limits.max_waters)
    if needed >= 10**limits.digits:
        raise ConfigurationError(
            f"{count} eaux : {needed} segments, plus que les {10**limits.digits - 1} noms "
            f"{limits.prefix}{'0' * limits.digits} déclarés dans `solvation.yaml`"
        )
    return tuple(f"{limits.prefix}{k:0{limits.digits}d}" for k in range(1, needed + 1))


def write_solvated_inputs(
    solute_psf: Path,
    solute_pdb: Path,
    system: SolventSystem,
    ion_segments: dict[str, str],
    topology: Path,
    topology_sha256: str,
    parameters: Path,
    parameters_sha256: str,
    limits: SegmentLimits,
    outdir: Path,
) -> SolvatedInputs:
    """Écrit les entrées de psfgen et la cellule ; ne lance rien.

    `ion_segments` : `RESI` de l'ion → nom de son segment ; un `RESI` posé sans segment déclaré
    est refusé (`ConfigurationError`), jamais nommé par défaut."""
    solute_atoms = sum(
        1
        for line in solute_pdb.read_text(encoding="ascii").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    )
    total = solute_atoms + 3 * len(system.waters) + len(system.ions)
    if total > limits.max_atoms:
        raise ConfigurationError(
            f"{total} atomes : plus que les {limits.max_atoms} numéros du format PDB déclarés dans "
            "`solvation.yaml` (Q-M8.0-9 : PSF EXT refusé)"
        )
    outdir.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {}
    for source, name, role in (
        (solute_psf, SOLUTE_PSF, "solute_psf"),
        (solute_pdb, SOLUTE_PDB, "solute_pdb"),
    ):
        target = outdir / name
        if source.resolve() != target.resolve():
            shutil.copyfile(source, target)
        files[role] = target
    for source, name, role, digest in (
        (topology, TOPOLOGY_NAME, "water_ions_rtf", topology_sha256),
        (parameters, PARAMETERS_NAME, "water_ions_prm", parameters_sha256),
    ):
        target = outdir / name
        shutil.copyfile(source, target)
        found = _sha256(target)
        if found != digest:
            raise ConfigurationError(f"copie de {source.name} : SHA-256 {found} ≠ {digest}")
        files[role] = target

    serial = solute_atoms
    segments = water_segment_names(len(system.waters), limits)
    for k, segment in enumerate(segments):
        chunk = system.waters[k * limits.max_waters : (k + 1) * limits.max_waters]
        lines = [f"REMARK eaux du segment {segment}"]
        for number, water in enumerate(chunk, start=1):
            for atom, xyz in zip(WATER_ATOMS, water, strict=True):
                serial += 1
                lines.append(_pdb_line(serial, atom, WATER_RESIDUE, number, xyz, segment))
        lines.append("END")
        path = outdir / f"{segment}.pdb"
        path.write_text("\n".join(lines) + "\n", encoding="ascii")
        files[f"water_segment_{segment}"] = path
    by_residue: dict[str, list[Vector]] = {}
    for ion in system.ions:
        by_residue.setdefault(ion.residue, []).append(ion.position)
    ion_names: list[str] = []
    for residue, positions in by_residue.items():
        declared = ion_segments.get(residue)
        if declared is None:
            raise ConfigurationError(f"ion {residue} : aucun segment déclaré")
        segment = declared
        if len(positions) > limits.max_waters:
            raise ConfigurationError(
                f"{len(positions)} ions {residue} : plus que {limits.max_waters} par segment"
            )
        lines = [f"REMARK ions {residue} du segment {segment}"]
        for number, xyz in enumerate(positions, start=1):
            serial += 1
            lines.append(_pdb_line(serial, residue, residue, number, xyz, segment))
        lines.append("END")
        path = outdir / f"{segment}.pdb"
        path.write_text("\n".join(lines) + "\n", encoding="ascii")
        files[f"ion_segment_{segment}"] = path
        ion_names.append(segment)

    script = [
        "# Assemblage du peptide libre solvate (PepForge, etape 8, M8.1).",
        "# Topologie eau et ions : extrait ligne a ligne du .str fige (Q-M8.0-4 (b)).",
        f"topology {TOPOLOGY_NAME}",
        f"readpsf {SOLUTE_PSF} pdb {SOLUTE_PDB}",
    ]
    for segment in (*segments, *ion_names):
        script.append(
            f"segment {segment} {{ auto none; first NONE; last NONE; pdb {segment}.pdb }}"
        )
        script.append(f"coordpdb {segment}.pdb {segment}")
    script += [f"writepsf x-plor {OUTPUT_PSF}", f"writepdb {OUTPUT_PDB}"]
    script_path = outdir / SCRIPT_NAME
    script_path.write_text("\n".join(script) + "\n", encoding="ascii")
    files["solvation_script"] = script_path
    cell_path = write_cell(system.side, system.center, outdir)
    files["cell"] = cell_path
    return SolvatedInputs(
        workdir=outdir,
        script=script_path,
        cell=cell_path,
        topology=files["water_ions_rtf"],
        parameters=files["water_ions_prm"],
        water_segments=segments,
        ion_segments=tuple(ion_names),
        files=files,
    )


def write_cell(side: float, center: Vector, outdir: Path) -> Path:
    """Cellule cubique pour NAMD (guide NAMD 3.0, p. 82) ; côté et centre à 4 décimales,
    commentaires en ASCII (fichier lu par NAMD)."""
    lines = [
        "# Cellule periodique cubique (PepForge, etape 8, M8.1) : cote = etendue + 2 x marge,",
        "# centre = centre de la boite englobante du solute (Q-M8-3, Q-M8.0-14).",
        f"cellBasisVector1 {side:.4f} 0.0 0.0",
        f"cellBasisVector2 0.0 {side:.4f} 0.0",
        f"cellBasisVector3 0.0 0.0 {side:.4f}",
        f"cellOrigin {center[0]:.4f} {center[1]:.4f} {center[2]:.4f}",
    ]
    path = outdir / CELL_NAME
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


@dataclass(frozen=True)
class Cell:
    vectors: tuple[Vector, Vector, Vector]
    origin: Vector


def read_cell(path: Path) -> Cell:
    """Relit `cellule.namd` : trois vecteurs et l'origine, chaque mot-clé une seule fois."""
    found: dict[str, Vector] = {}
    for number, raw in enumerate(path.read_text(encoding="ascii").splitlines(), start=1):
        words = raw.split("#", 1)[0].split()
        if not words:
            continue
        key = words[0]
        if key not in ("cellBasisVector1", "cellBasisVector2", "cellBasisVector3", "cellOrigin"):
            raise ConfigurationError(f"{path.name} : ligne {number} : mot-clé inattendu {key}")
        if key in found or len(words) != 4:
            raise ConfigurationError(f"{path.name} : ligne {number} : {key} répété ou incomplet")
        try:
            found[key] = (float(words[1]), float(words[2]), float(words[3]))
        except ValueError:
            raise ConfigurationError(f"{path.name} : ligne {number} illisible") from None
    missing = [
        k
        for k in ("cellBasisVector1", "cellBasisVector2", "cellBasisVector3", "cellOrigin")
        if k not in found
    ]
    if missing:
        raise ConfigurationError(f"{path.name} : {', '.join(missing)} absent")
    return Cell(
        (found["cellBasisVector1"], found["cellBasisVector2"], found["cellBasisVector3"]),
        found["cellOrigin"],
    )


def psf_is_extended(psf: Path) -> bool:
    """`True` si la première ligne du `.psf` porte le mot `EXT` (Q-M8.0-9 : refusé)."""
    with psf.open(encoding="ascii") as handle:
        first = handle.readline()
    return EXT_WORD in first.split()
