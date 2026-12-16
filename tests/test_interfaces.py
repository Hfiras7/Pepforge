"""Vérifie que les interfaces restent implémentables et que les contrats sont testables.

Les implémentations factices ci-dessous sont minimales : elles montrent la
forme attendue d'un adaptateur, d'un générateur moteur et d'un constructeur.
"""

from __future__ import annotations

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
