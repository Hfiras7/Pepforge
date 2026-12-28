"""Entrées de psfgen pour un peptide libre, dans le vide (étape 7, M7.1).

Écrit trois fichiers dans le répertoire de travail, sans lancer aucun outil :

- `input.pdb` : les atomes de la structure du module 5, aux noms CHARMM de l'étape 6, les
  groupes ACE, NH2 et NME fusionnés dans le résidu voisin (site `N`/`C` de
  `ParameterSet.atom_names`), occupation `1.00` partout (Q-M7.0-2, E3 et E19) ;
- une copie du `.rtf` versionné, nommée par un chemin relatif dans le script : le `.psf`
  ne porte alors aucun chemin absolu (Q-M7.0-6) ;
- `build.pgn` : script psfgen aux commandes relevées en M7.0, `first none` et `last none`
  (aucun patch par défaut, Q-M7.0-3), patches **toujours nommés**, `regenerate angles
  dihedrals` toujours écrit (E10), **jamais** `guesscoord`, écriture `writepsf x-plor`
  (NAMD refuse le format CHARMM, E17) puis `writepdb`.
"""

from __future__ import annotations

import hashlib
import shutil
from dataclasses import dataclass
from pathlib import Path

from pepforge.core.structure import Structure
from pepforge.engines.residue_names import check_residue_names
from pepforge.exceptions import ConfigurationError, StructureError, UnsupportedFeatureError
from pepforge.forcefields.base import ParameterSet

SEGMENT = "P"
"""Nom du segment de l'unique chaîne peptidique (étiquette, pas un paramètre)."""

TOPOLOGY_NAME = "top_all36_prot.rtf"
SCRIPT_NAME = "build.pgn"
INPUT_PDB = "input.pdb"
OUTPUT_PSF = "peptide.psf"
OUTPUT_PDB = "peptide.pdb"
PSFGEN_LOG = "psfgen.log"
N_SITE = "N"
C_SITE = "C"


@dataclass(frozen=True)
class PsfgenInputs:
    """Fichiers d'entrée écrits pour psfgen."""

    workdir: Path
    script: Path
    input_pdb: Path
    topology: Path
    topology_sha256: str
    atom_count: int
    atom_keys: tuple[tuple[int, str], ...]
    """(position, nom CHARMM) de chaque atome écrit dans `input.pdb`, dans l'ordre."""


def topology_source(parameters: ParameterSet) -> Path:
    """Le `.rtf` du `ParameterSet` (un seul, nommé `top_all36_prot.rtf`)."""
    found = [
        source.path
        for source in parameters.parameter_files
        if source.path is not None and source.path.name == TOPOLOGY_NAME
    ]
    if len(found) != 1:
        raise ConfigurationError(
            f"psfgen : {len(found)} fichier(s) {TOPOLOGY_NAME} dans le ParameterSet, un attendu"
        )
    return found[0]


def parameter_source(parameters: ParameterSet) -> Path:
    """Le `.prm` du `ParameterSet` (un seul), copié pour NAMD (M7.2a)."""
    found = [
        source.path
        for source in parameters.parameter_files
        if source.path is not None and source.path.suffix == ".prm"
    ]
    if len(found) != 1:
        raise ConfigurationError(
            f"NAMD : {len(found)} fichier(s) .prm dans le ParameterSet, un attendu"
        )
    return found[0]


def _charmm_name(
    structure_atom_residue: int, name: str, parameters: ParameterSet, first: int, last: int
) -> tuple[int, str]:
    names = parameters.atom_names
    if str(structure_atom_residue) in names:
        site, position = str(structure_atom_residue), structure_atom_residue
    elif structure_atom_residue < first and N_SITE in names:
        site, position = N_SITE, first
    elif structure_atom_residue > last and C_SITE in names:
        site, position = C_SITE, last
    else:
        raise StructureError(
            f"psfgen : résidu {structure_atom_residue} sans correspondance de noms CHARMM"
        )
    charmm = names[site].get(name)
    if charmm is None:
        raise StructureError(
            f"psfgen : atome {structure_atom_residue}:{name} absent de la correspondance des "
            f"noms CHARMM (site {site})"
        )
    return position, charmm


def write_psfgen_inputs(
    structure: Structure, parameters: ParameterSet, workdir: Path
) -> PsfgenInputs:
    """Écrit `input.pdb`, la copie du `.rtf` et `build.pgn` ; ne lance rien."""
    count = len(parameters.residue_names)
    if count == 0:
        raise ConfigurationError("psfgen : ParameterSet sans résidu")
    # Refus jugés avant toute écriture : un refus ne laisse jamais un input.pdb neuf à côté
    # d'un build.pgn d'une préparation précédente.
    multi = [p.name for p in parameters.patches if len(p.positions) != 1]
    if multi:
        raise UnsupportedFeatureError(
            f"psfgen : patch sur plusieurs résidus non pris en charge ({', '.join(multi)})"
        )
    outside = [
        f"{p.name} {p.positions[0]}" for p in parameters.patches if not 1 <= p.positions[0] <= count
    ]
    if outside:
        raise ConfigurationError(
            f"psfgen : patch hors de la chaîne (1 à {count}) : {', '.join(outside)}"
        )
    # Prévention de la cinquième défaillance silencieuse mesurée sur psfgen (M11.0,
    # section 8) : `writepdb` tronque un nom de résidu à quatre caractères sans un mot.
    # La limite est lue dans `engines/data/residue_names.yaml`, jamais codée ici.
    check_residue_names(parameters.residue_names, written_by=f"psfgen ({INPUT_PDB})")
    source = topology_source(parameters)
    first, last = 1, count
    workdir.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    keys: list[tuple[int, str]] = []
    seen: set[tuple[int, str]] = set()
    for serial, atom in enumerate(structure.atoms, start=1):
        position, name = _charmm_name(atom.residue_number, atom.name, parameters, first, last)
        if (position, name) in seen:
            raise StructureError(f"psfgen : atome {position}:{name} écrit deux fois")
        seen.add((position, name))
        keys.append((position, name))
        resname = parameters.residue_names[position - 1]
        field = name if len(name) == 4 else f" {name}"
        lines.append(
            f"ATOM  {serial:5d} {field:<4s} {resname:<4s} {position:4d}    "
            f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}  1.00  0.00      "
            f"{SEGMENT:<4s}{atom.element:>2s}"
        )
    input_pdb = workdir / INPUT_PDB
    input_pdb.write_text("\n".join(lines) + "\nEND\n", encoding="ascii")

    topology = workdir / TOPOLOGY_NAME
    shutil.copyfile(source, topology)
    digest = hashlib.sha256(topology.read_bytes()).hexdigest()

    patches = [f"patch {patch.name} {SEGMENT}:{patch.positions[0]}" for patch in parameters.patches]
    script = "\n".join(
        [
            "# Script psfgen ecrit par PepForge (etape 7, M7.1) : patches nommes, aucun",
            "# patch par defaut, jamais guesscoord ; .psf X-PLOR exige par NAMD (ASCII).",
            f"topology {TOPOLOGY_NAME}",
            f"segment {SEGMENT} {{",
            "  first none",
            "  last none",
            f"  pdb {INPUT_PDB}",
            "}",
            *patches,
            "regenerate angles dihedrals",
            f"coordpdb {INPUT_PDB} {SEGMENT}",
            f"writepsf x-plor {OUTPUT_PSF}",
            f"writepdb {OUTPUT_PDB}",
        ]
    )
    script_path = workdir / SCRIPT_NAME
    script_path.write_text(script + "\n", encoding="ascii")
    return PsfgenInputs(
        workdir=workdir,
        script=script_path,
        input_pdb=input_pdb,
        topology=topology,
        topology_sha256=digest,
        atom_count=len(lines),
        atom_keys=tuple(keys),
    )
