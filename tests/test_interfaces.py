"""Vérifie que les interfaces restent implémentables et que les contrats sont testables.

Les implémentations factices ci-dessous sont minimales : elles montrent la
forme attendue d'un adaptateur, d'un générateur moteur et d'un constructeur.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from contracts import (
    assert_builder_contract,
    assert_engine_writer_contract,
    assert_forcefield_contract,
    assert_stage_contract,
)
from pepforge.config import Engine, PrepConfig, SolvationSpec
from pepforge.core import Atom, Peptide, Structure
from pepforge.core.protonation import ProtonationResult
from pepforge.core.solvent import SolventSystem
from pepforge.engines import EngineFiles
from pepforge.exceptions import MissingParameterError
from pepforge.forcefields import ParameterSet
from pepforge.io import SequenceNotation, parse_sequence
from pepforge.pipeline import ProtonationStage, SequenceInputStage
from pepforge.report import Journal
from pepforge.residues.protonation import assign_protonation


class _DummyForceField:
    name = "dummy"
    supported_engines = frozenset({Engine.AMBER})
    compatible_water_models = frozenset({"dummy-water"})

    def parametrize(self, protonation: ProtonationResult) -> ParameterSet:
        return ParameterSet(
            forcefield=self.name,
            residue_names=[r.code for r in protonation.peptide.residues],
            sources={"dummy": "jeu factice pour les tests"},
            net_charge=float(protonation.net_charge),
        )


class _ProtonationBlindForceField(_DummyForceField):
    """Adaptateur fautif : charge nette fixe, sans lire la protonation."""

    def parametrize(self, protonation: ProtonationResult) -> ParameterSet:
        params = super().parametrize(protonation)
        params.net_charge = 0.0
        return params


class _DummyWriter:
    engine = Engine.AMBER

    def write_topology(
        self, structure: Structure, parameters: ParameterSet, outdir: Path
    ) -> EngineFiles:
        if parameters.missing:
            raise MissingParameterError(", ".join(parameters.missing))
        return EngineFiles(engine=self.engine, files={}, atom_count=len(structure))

    def solvate(
        self,
        files: EngineFiles,
        spec: SolvationSpec,
        system: SolventSystem,
        outdir: Path,
        journal: Journal,
    ) -> EngineFiles:
        journal.record("solvate", "test", box_shape=spec.box_shape)
        return EngineFiles(engine=self.engine, files=files.files, solvated=True)


class _DummyBuilder:
    name = "dummy-builder"

    def build(self, peptide: Peptide, journal: Journal) -> Structure:
        atoms = tuple(
            Atom(i + 1, "CA", "C", r.code, i + 1, "A", float(i), 0.0, 0.0)
            for i, r in enumerate(peptide.residues)
        )
        journal.record("build", "test", builder=self.name)
        return Structure(atoms=atoms, peptide=peptide, source=self.name)


def test_forcefield_contract() -> None:
    peptide = parse_sequence("Ac-RGDS-NH2", notation="one_letter")
    assert_forcefield_contract(_DummyForceField(), [assign_protonation(peptide, 7.0)])


def test_forcefield_contract_fails_when_protonation_is_ignored() -> None:
    """Q-M6-4 : D protonée (pH 2) et déprotonée (pH 7) n'ont pas la même charge."""
    peptide = parse_sequence("Ac-RGDS-NH2", notation="one_letter")
    both = [assign_protonation(peptide, 2.0), assign_protonation(peptide, 7.0)]
    assert {p.net_charge for p in both} == {0, 1}
    with pytest.raises(AssertionError, match="protonation ignorée"):
        assert_forcefield_contract(_ProtonationBlindForceField(), both)


# Lancé par `test_a_faulty_adapter_still_fails_its_contract_under_pythonoptimize` dans un
# sous-processus : l'interpréteur imprime d'abord son niveau d'optimisation, puis pytest (et
# donc sa réécriture d'assertions, déclarée dans `tests/conftest.py`) lance le nœud donné.
# `-o addopts=` annule les options du `pyproject.toml` : le sous-processus ne doit dépendre que
# de la déclaration de réécriture (revue de code n° 17 de M10.1).
_OPTIMIZED_RUN = (
    "import sys\n"
    "import pytest\n"
    "print(f'optimize={sys.flags.optimize}', flush=True)\n"
    "sys.exit(pytest.main(['-q', '-p', 'no:cacheprovider', '-o', 'addopts=', sys.argv[1]]))\n"
)

# Variables que pytest lit dans l'environnement : retirées du sous-processus pour la même raison
# (`PYTEST_ADDOPTS` pourrait désélectionner le nœud ou transformer en échec l'avertissement que
# ce lancement optimisé émet toujours).
_PYTEST_ENV_IGNORED = ("PYTEST_ADDOPTS", "PYTEST_PLUGINS", "PYTEST_DISABLE_PLUGIN_AUTOLOAD")


def test_a_faulty_adapter_still_fails_its_contract_under_pythonoptimize() -> None:
    """Décision de Firas du 24 décembre 2026 (14 h 12 UTC), point 2.

    Dans un sous-processus où `PYTHONOPTIMIZE=1`, l'interpréteur retire tout `assert` que pytest
    n'a pas réécrit. L'adaptateur qui ignore la protonation (`_ProtonationBlindForceField`) doit
    encore faire échouer `assert_forcefield_contract` : le test qui l'exige
    (`test_forcefield_contract_fails_when_protonation_is_ignored`) y réussit seulement si les
    `assert` de `tests/contracts.py` sont réécrits, donc déclarés dans `tests/conftest.py`. La
    première ligne du sous-processus prouve qu'il a tourné optimisé.
    """
    root = Path(__file__).resolve().parent.parent
    node = "tests/test_interfaces.py::test_forcefield_contract_fails_when_protonation_is_ignored"
    env = {
        **{k: v for k, v in os.environ.items() if k not in _PYTEST_ENV_IGNORED},
        "PYTHONOPTIMIZE": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
        "PYTHONIOENCODING": "utf-8",
    }
    done = subprocess.run(
        [sys.executable, "-c", _OPTIMIZED_RUN, node],
        cwd=root,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=600,
        check=False,
    )
    output = done.stdout + done.stderr
    assert done.stdout.splitlines()[:1] == ["optimize=1"], output
    assert done.returncode == 0, output
    assert "1 passed" in done.stdout, output


def test_engine_writer_contract(tmp_path: Path) -> None:
    structure = _DummyBuilder().build(
        parse_sequence("Ac-RGDS-NH2", notation="one_letter"), Journal()
    )
    assert_engine_writer_contract(_DummyWriter(), structure, tmp_path)


def test_builder_contract() -> None:
    assert_builder_contract(_DummyBuilder(), parse_sequence("Ac-RGDS-NH2", notation="one_letter"))


def test_sequence_stage_contract(tmp_path: Path) -> None:
    assert_stage_contract(SequenceInputStage(SequenceNotation.ONE_LETTER), "Ac-RGDS-NH2", tmp_path)


def test_protonation_stage_contract(tmp_path: Path) -> None:
    assert_stage_contract(
        ProtonationStage(),
        parse_sequence("Ac-KDEY-NH2", notation="one_letter"),
        tmp_path,
        PrepConfig(ph=7.4),
    )
