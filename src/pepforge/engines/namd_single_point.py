"""Énergie en point unique de NAMD, peptide libre dans le vide (étape X1, M7.2a).

Deux parties, sans aucun jugement (le verdict de `energy.single_point` est porté par
`pipeline.topology_checks`) :

- `write_namd_config` : configuration NAMD écrite **même sans l'option** (Q-M7.2-5), chemins
  relatifs, `.psf`/`.pdb` écrits par psfgen (jamais le `.pdb` d'entrée, E16), copie du `.prm`
  dont le SHA-256 est contrôlé, réglages lus dans `engines/data/namd_single_point.yaml` avec
  leur source, sorties de NAMD dans un sous-dossier nommé (Q-M7.2a-6), `run 0` ;
- `run_single_point` : un lancement de `namd3 +p1` (option `NamdToolchain` seulement), son
  verdict classé (`namd_tools.classify_output`), puis le journal lu ;
- `read_namd_log` : lecture du journal de NAMD. Les comptes ne se lisent que dans le bloc
  « STRUCTURE SUMMARY » : le bloc « SUMMARY OF PARAMETERS », imprimé avant, porte des lignes
  de même forme (« Info: 132 BONDS ») qui comptent les entrées du `.prm` (relevé M7.2a.0,
  accepté par Firas le 15 décembre 2026). La ligne `ENERGY:` est celle du pas 0, ses colonnes
  nommées par `ETITLE:`.
"""

from __future__ import annotations

import hashlib
import math
import re
import shutil
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import yaml

from pepforge.engines.namd_tools import NamdToolchain, RunStatus, RunVerdict
from pepforge.exceptions import ReferenceDataError, StructureFormatError

DATA_FILE = Path(__file__).parent / "data" / "namd_single_point.yaml"

CONFIG_NAME = "point_unique.namd"
PRM_NAME = "par_all36m_prot.prm"
NAMD_LOG = "namd.log"
OUTPUT_DIR = "namd_point_unique"
"""Sous-dossier des sorties de NAMD (`.coor`, `.vel`, `.xsc`) : contrôle, pas une structure
à simuler (Q-M7.2a-6)."""

OUTPUT_PREFIX = f"{OUTPUT_DIR}/point_unique"
OUTPUTS_NOTE = "sorties de NAMD : contrôle, pas une structure à simuler"

STRUCTURE_SUMMARY = "Info: STRUCTURE SUMMARY:"
TOTAL_CHARGE = re.compile(r"^Info: TOTAL CHARGE = (\S+) e$")
COUNT_LINE = re.compile(r"^Info: (\d+) ([A-Z][A-Z ]*[A-Z])$")
SUMMARY_END = "Info: *****************************"


PARATYPE = "paratypecharmm"
"""Réglage après lequel la ligne `parameters` est écrite ; exigé dans la table."""


def _clear_previous(workdir: Path) -> None:
    """Retire la configuration et la copie du `.prm` d'un passage précédent, puis son journal
    et ses sorties de NAMD."""
    for name in (CONFIG_NAME, PRM_NAME):
        (workdir / name).unlink(missing_ok=True)
    _clear_outputs(workdir)


def _clear_outputs(workdir: Path) -> None:
    """Retire le journal et les sorties de NAMD d'un passage précédent."""
    (workdir / NAMD_LOG).unlink(missing_ok=True)
    folder = workdir / OUTPUT_DIR
    if folder.is_dir():
        for old in folder.iterdir():
            if old.is_file():
                old.unlink()


@dataclass(frozen=True)
class Setting:
    keyword: str
    value: str
    source: str


@dataclass(frozen=True)
class SinglePointTable:
    """Contenu de `namd_single_point.yaml`."""

    settings: tuple[Setting, ...]
    header: tuple[str, ...]
    limitations: tuple[str, ...]
    judged_counts: tuple[str, ...]
    dihed_note: str


@cache
def load_single_point_table() -> SinglePointTable:
    raw = yaml.safe_load(DATA_FILE.read_text(encoding="utf-8"))
    try:
        table = SinglePointTable(
            settings=tuple(
                Setting(str(s["keyword"]), str(s["value"]), str(s["source"]))
                for s in raw["settings"]
            ),
            header=tuple(str(x) for x in raw["header"]),
            limitations=tuple(str(x).strip() for x in raw["limitations"]),
            judged_counts=tuple(str(x) for x in raw["judged_counts"]),
            dihed_note=str(raw["dihed_note"]),
        )
    except (KeyError, TypeError) as error:
        raise ReferenceDataError(f"{DATA_FILE.name} : entrée mal formée ({error!r})") from None
    keywords = [s.keyword.lower() for s in table.settings]
    if len(set(keywords)) != len(keywords):
        raise ReferenceDataError(f"{DATA_FILE.name} : mot-clé en double")
    if "1-4scaling" in keywords:
        raise ReferenceDataError(f"{DATA_FILE.name} : 1-4scaling n'est jamais écrit (E18)")
    if PARATYPE not in keywords:
        raise ReferenceDataError(f"{DATA_FILE.name} : paraTypeCharmm absent (ligne parameters)")
    if any(not s.source.strip() for s in table.settings):
        raise ReferenceDataError(f"{DATA_FILE.name} : réglage sans source")
    return table


@dataclass(frozen=True)
class NamdConfig:
    """Configuration écrite et copie contrôlée du `.prm`."""

    config: Path
    parameters: Path
    parameters_sha256: str


def write_namd_config(
    workdir: Path, psf_name: str, pdb_name: str, prm_source: Path, prm_sha256: str
) -> NamdConfig:
    """Écrit `point_unique.namd` et la copie du `.prm` dans `workdir`.

    Le SHA-256 du `.prm` source est comparé à la valeur figée du toppar avant toute copie :
    un autre fichier lève `ReferenceDataError` sans rien écrire, jamais un lancement sur un
    autre fichier.
    """
    table = load_single_point_table()
    workdir.mkdir(parents=True, exist_ok=True)
    prm = workdir / PRM_NAME
    # Configuration, copie et sorties d'un passage précédent retirées d'abord : jamais
    # laissées à côté des nouveaux fichiers ni lancées par erreur (revue high de M7.2a).
    _clear_previous(workdir)
    source_digest = hashlib.sha256(prm_source.read_bytes()).hexdigest()
    if source_digest != prm_sha256:
        raise ReferenceDataError(
            f"{prm_source.name} : SHA-256 {source_digest} différent de la valeur figée "
            f"{prm_sha256} ; aucune copie écrite"
        )
    shutil.copyfile(prm_source, prm)
    lines = [f"# {line}" for line in table.header]
    lines += [f"# limitation : {' '.join(text.split())}" for text in table.limitations]
    lines += [
        f"structure          {psf_name}",
        f"coordinates        {pdb_name}",
    ]
    for setting in table.settings:
        source = " ".join(setting.source.split())
        lines.append(f"# {setting.keyword} : {source}")
        lines.append(f"{setting.keyword:<18} {setting.value}")
        if setting.keyword.lower() == PARATYPE:
            lines.append(f"parameters         {PRM_NAME}")
    lines += [f"outputName         {OUTPUT_PREFIX}", "run                0", ""]
    config = workdir / CONFIG_NAME
    config.write_text("\n".join(lines), encoding="utf-8")
    (workdir / OUTPUT_DIR).mkdir(exist_ok=True)
    return NamdConfig(config, prm, source_digest)


@dataclass(frozen=True)
class NamdLog:
    """Ce que le journal de NAMD dit d'une énergie en point unique."""

    counts: dict[str, int]
    """Lignes de compte du bloc STRUCTURE SUMMARY seul (`ATOMS`, `BONDS`…)."""

    total_charge: str
    """Valeur de `TOTAL CHARGE` telle qu'imprimée."""

    summary_lines: tuple[str, ...]
    """Toutes les lignes du bloc, telles qu'imprimées (rapportées sans être jugées)."""

    etitle: tuple[str, ...]
    energy: tuple[str, ...]
    """Colonnes de la ligne `ENERGY:` du pas 0, telles qu'imprimées."""

    etitle_line: str
    energy_line: str

    def energy_columns(self) -> dict[str, str]:
        return dict(zip(self.etitle, self.energy, strict=True))


def read_namd_log(text: str) -> NamdLog:
    """Lit le bloc STRUCTURE SUMMARY et la ligne `ENERGY:` du pas 0 ; `StructureFormatError`
    nommée si l'un manque ou est mal formé (aucune valeur supposée)."""
    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines) if line.strip() == STRUCTURE_SUMMARY]
    if len(starts) != 1:
        raise StructureFormatError(
            f"journal NAMD : {len(starts)} blocs « STRUCTURE SUMMARY » (un seul attendu)"
        )
    block: list[str] = []
    for line in lines[starts[0] + 1 :]:
        if line.strip() == SUMMARY_END:
            break
        block.append(line.strip())
    else:
        raise StructureFormatError("journal NAMD : bloc « STRUCTURE SUMMARY » sans fin")
    counts: dict[str, int] = {}
    charge: str | None = None
    for line in block:
        found = COUNT_LINE.match(line)
        if found:
            if found.group(2) in counts:
                raise StructureFormatError(f"journal NAMD : compte {found.group(2)} en double")
            counts[found.group(2)] = int(found.group(1))
        found_charge = TOTAL_CHARGE.match(line)
        if found_charge:
            charge = found_charge.group(1)
    if charge is None:
        raise StructureFormatError("journal NAMD : « TOTAL CHARGE » absent du résumé")
    titles = [line for line in lines if line.startswith("ETITLE:")]
    energies = [line for line in lines if line.startswith("ENERGY:")]
    if not titles or not energies:
        raise StructureFormatError("journal NAMD : ligne ETITLE: ou ENERGY: absente")
    if len(titles) != 1:
        # Garde de la campagne M7.2a.1 (C08, arbitrage de Firas du 15 décembre 2026) : `run 0`
        # n'imprime qu'une ligne ETITLE: ; deux titres ne sont jamais départagés en silence.
        raise StructureFormatError(
            f"journal NAMD : {len(titles)} lignes ETITLE: (une seule attendue pour run 0)"
        )
    etitle = tuple(titles[0].split()[1:])
    first = energies[0].split()[1:]
    if not first or first[0] != "0":
        raise StructureFormatError(
            f"journal NAMD : première ligne ENERGY: hors du pas 0 : « {energies[0]} »"
        )
    if len(energies) != 1:
        raise StructureFormatError(
            f"journal NAMD : {len(energies)} lignes ENERGY: (une seule attendue pour run 0)"
        )
    return NamdLog(
        counts=counts,
        total_charge=charge,
        summary_lines=tuple(block),
        etitle=etitle,
        energy=tuple(first),
        etitle_line=titles[0],
        energy_line=energies[0],
    )


def non_finite_columns(log: NamdLog) -> list[str]:
    """Colonnes de `ENERGY:` illisibles ou non finies (`nan`, `inf`), nommées par `ETITLE:`.

    Un nombre de colonnes différent de `ETITLE:` est lui-même rapporté. Comment NAMD 3.0.3
    imprime une énergie non finie n'a pas été relevé (limitation de M7.2a.0, Q-M7.2a-5) :
    aucun motif n'est construit d'avance, la lecture refuse seulement ce qui n'est pas fini.
    """
    if len(log.etitle) != len(log.energy):
        return [f"{len(log.energy)} colonnes pour {len(log.etitle)} titres"]
    bad: list[str] = []
    for title, value in zip(log.etitle, log.energy, strict=True):
        try:
            number = float(value)
        except ValueError:
            bad.append(f"{title}={value}")
            continue
        if not math.isfinite(number):
            bad.append(f"{title}={value}")
    return bad


def output_files(workdir: Path) -> dict[str, str]:
    """Sorties de NAMD du sous-dossier dédié → SHA-256 (rapportées, Q-M7.2a-6)."""
    folder = workdir / OUTPUT_DIR
    if not folder.is_dir():
        return {}
    return {
        f"{OUTPUT_DIR}/{path.name}": hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(folder.iterdir())
        if path.is_file()
    }


@dataclass(frozen=True)
class SinglePointRun:
    """Issue d'un lancement de NAMD en point unique, sans jugement."""

    verdict: RunVerdict
    log: NamdLog | None = None
    """Journal lu, seulement si le verdict est `PASS` et la lecture réussie."""

    read_error: str | None = None
    """Lecture impossible d'un journal `PASS` (bloc ou ligne absents) : rapportée telle quelle."""

    outputs: dict[str, str] | None = None
    """Sorties du sous-dossier dédié → SHA-256."""


def run_single_point(toolchain: NamdToolchain, workdir: Path) -> SinglePointRun:
    """Lance `namd3 +p1 point_unique.namd` une fois dans `workdir` (aucune relance).

    Le journal et les sorties d'un passage précédent sont retirés avant : jamais relus à la
    place des nouveaux. Un journal `PASS` illisible n'est jamais réparé : `read_error`.
    """
    _clear_outputs(workdir)
    verdict = toolchain.run("namd3", ["+p1", CONFIG_NAME], workdir, NAMD_LOG)
    outputs = output_files(workdir)
    if verdict.status is not RunStatus.PASS or verdict.log is None:
        return SinglePointRun(verdict, outputs=outputs)
    try:
        log = read_namd_log(verdict.log.read_text(encoding="utf-8"))
    except (StructureFormatError, OSError, UnicodeDecodeError) as error:
        reason = f"{type(error).__name__} : {error}"
        return SinglePointRun(verdict, read_error=reason, outputs=outputs)
    return SinglePointRun(verdict, log=log, outputs=outputs)
