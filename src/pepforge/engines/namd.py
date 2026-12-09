"""Écrivain NAMD : topologie du peptide libre dans le vide par psfgen (étape 7, M7.1).

`NamdWriter(toolchain=None)` écrit les entrées de psfgen et ne lance **aucun** outil :
l'option est désactivée par défaut (arbitrage M7.0 de Firas, Q-M7.0-7). Avec une
`NamdToolchain`, psfgen est lancé une fois ; son verdict est classé
(`namd_tools.classify_output`), puis le `.psf` et le `.pdb` produits sont relus contre la
topologie attendue du `.rtf` (`engines.reread`). Les contrôles de relecture sont toujours
exécutés sur des fichiers produits ; `verify_psfgen_outputs` les applique aussi à des
fichiers produits hors de PepForge.

Issue d'un passage :

- option désactivée : fichiers d'entrée seuls, note « psfgen non lancé (option
  désactivée) », charge et nombre d'atomes inconnus (`None`) ;
- `SKIPPED` (outil absent, SHA-256 différent) : idem, avec la raison nommée ;
- `FAIL` classé ou relecture en écart : `ExternalRunFailedError` (une `QualityCheckError`)
  avec catégorie, code, ligne exacte et journal ; fichiers conservés, non vérifiés ;
- tout conforme : `EngineFiles` dont la charge et le nombre d'atomes sont **relus** dans le
  `.psf`, versions et SHA-256 dans `tool_versions`.

NAMD lui-même (énergie en point unique, minimisation) est l'objet de M7.2.
"""

from __future__ import annotations

from pathlib import Path
from typing import NoReturn

from pepforge.config import Engine, SolvationSpec
from pepforge.core.structure import Structure
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd_tools import NamdToolchain, RunStatus
from pepforge.engines.psf import PSF_FORMAT, read_psf, read_psfgen_pdb
from pepforge.engines.psfgen import (
    INPUT_PDB,
    OUTPUT_PDB,
    OUTPUT_PSF,
    PSFGEN_LOG,
    SCRIPT_NAME,
    PsfgenInputs,
    write_psfgen_inputs,
)
from pepforge.engines.reread import Finding, reread
from pepforge.exceptions import (
    ExternalRunFailedError,
    MissingParameterError,
    StructureError,
    StructureFormatError,
    UnsupportedFeatureError,
)
from pepforge.forcefields.base import ParameterSet
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.report.journal import Journal

STAGE = "topologie NAMD (psfgen)"
OPTION_DISABLED = "psfgen non lancé (option désactivée) : fichiers non vérifiés"
NOT_VERIFIED = "fichiers conservés, non vérifiés par psfgen ni NAMD"
OUTPUT_MISSING = "output_missing"
"""psfgen rend PASS mais le `.psf` ou le `.pdb` attendu est absent ou illisible."""


def _keys(keys: set[tuple[int, str]]) -> str:
    return ", ".join(f"{p}:{n}" for p, n in sorted(keys)) or "aucun"


def verify_psfgen_outputs(
    expected: ExpectedTopology, psf_path: Path, pdb_path: Path
) -> list[Finding]:
    """Contrôles de relecture sur un `.psf` X-PLOR et son `.pdb` (toujours actifs)."""
    return reread(expected, read_psf(psf_path), read_psfgen_pdb(pdb_path), psf_path, pdb_path)


class NamdWriter:
    """`EngineWriter` NAMD ; `toolchain=None` : aucun outil externe n'est lancé."""

    engine = Engine.NAMD

    def __init__(self, toolchain: NamdToolchain | None = None) -> None:
        self.toolchain = toolchain

    def write_topology(
        self, structure: Structure, parameters: ParameterSet, outdir: Path
    ) -> EngineFiles:
        if parameters.missing:
            raise MissingParameterError(
                "NAMD : paramètres manquants, aucun fichier écrit : "
                + ", ".join(parameters.missing)
            )
        inputs = write_psfgen_inputs(structure, parameters, outdir)
        expected = expected_topology(parameters, read_rtf(inputs.topology))
        # Inventaire attendu contre fichier produit, dès input.pdb et option désactivée
        # comprise : un atome attendu absent de la structure serait posé à 0 par psfgen (E3).
        written, wanted = set(inputs.atom_keys), set(expected.atoms)
        if written != wanted:
            raise StructureError(
                f"NAMD : {INPUT_PDB} ne porte pas les atomes de la topologie attendue (.rtf) : "
                f"manquants {_keys(wanted - written)}, en trop {_keys(written - wanted)}"
            )
        files = {
            "psfgen_script": inputs.script,
            "psfgen_input_pdb": inputs.input_pdb,
            "topology_rtf": inputs.topology,
        }
        versions = {"top_all36_prot.rtf_sha256": inputs.topology_sha256}
        if self.toolchain is None:
            return EngineFiles(
                engine=self.engine, files=files, tool_versions=versions, notes=(OPTION_DISABLED,)
            )
        # Sorties d'un passage précédent retirées : jamais relues à la place des nouvelles.
        for name in (OUTPUT_PSF, OUTPUT_PDB, PSFGEN_LOG):
            (outdir / name).unlink(missing_ok=True)
        verdict = self.toolchain.run("psfgen", [SCRIPT_NAME], outdir, PSFGEN_LOG)
        versions.update(verdict.versions)
        if verdict.status is RunStatus.SKIPPED:
            return EngineFiles(
                engine=self.engine,
                files=files,
                tool_versions=versions,
                notes=(f"{verdict.describe()} : fichiers non vérifiés",),
            )
        if verdict.log is not None:
            files["psfgen_log"] = verdict.log
        if verdict.status is RunStatus.FAIL:
            self._fail(
                [verdict.describe()],
                verdict.category,
                verdict.returncode,
                verdict.line,
                verdict.log,
                files,
            )
        return self._reread(inputs, expected, files, versions, verdict.log)

    def _reread(
        self,
        inputs: PsfgenInputs,
        expected: ExpectedTopology,
        files: dict[str, Path],
        versions: dict[str, str],
        log: Path | None,
    ) -> EngineFiles:
        psf_path = inputs.workdir / OUTPUT_PSF
        pdb_path = inputs.workdir / OUTPUT_PDB
        files["topology"] = psf_path
        files["coordinates"] = pdb_path
        try:
            findings = verify_psfgen_outputs(expected, psf_path, pdb_path)
            psf = read_psf(psf_path)
        except (StructureFormatError, UnicodeDecodeError) as error:
            self._fail([f"relecture impossible : {error}"], PSF_FORMAT, 0, None, log, files)
        except OSError as error:
            self._fail([f"fichier produit absent : {error}"], OUTPUT_MISSING, 0, None, log, files)
        failed = [f"{f.check} : {f.message}" for f in findings if not f.passed]
        if failed:
            self._fail(failed, "reread", 0, None, log, files)
        return EngineFiles(
            engine=self.engine,
            files=files,
            net_charge=float(psf.net_charge),
            atom_count=len(psf.atoms),
            tool_versions=versions,
            notes=(f"relecture : {len(findings)} contrôles conformes",),
        )

    @staticmethod
    def _fail(
        failures: list[str],
        category: str | None,
        returncode: int | None,
        line: str | None,
        log: Path | None,
        files: dict[str, Path],
    ) -> NoReturn:
        raise ExternalRunFailedError(
            STAGE,
            [*failures, NOT_VERIFIED],
            category=category,
            returncode=returncode,
            line=line,
            log=log,
            files=dict(files),
        )

    def solvate(
        self, files: EngineFiles, spec: SolvationSpec, outdir: Path, journal: Journal
    ) -> EngineFiles:
        raise UnsupportedFeatureError("NAMD : solvatation non implémentée (étape 8)")
