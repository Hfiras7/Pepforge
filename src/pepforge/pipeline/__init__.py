"""Enchaînement des étapes de préparation.

Les outils externes sont dans `pepforge.tools` (module feuille, utilisable par
les adaptateurs et générateurs sans dépendance circulaire).
"""

from pepforge.pipeline.stage import Stage, StageContext, run_stage
from pepforge.pipeline.stages import (
    HydrogenInput,
    HydrogenOutput,
    HydrogenStage,
    ProtonationStage,
    SequenceInputStage,
    StructureInput,
    StructureInputStage,
    hydrogen_sites,
    retrieve_input_structure,
    unassessed_junctions,
)
from pepforge.pipeline.structure_checks import (
    HYDROGEN_CHECKS,
    JUNCTION_ASSESSMENT,
    STRUCTURE_INPUT_CHECKS,
    STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS,
    assess_junctions,
)

__all__ = [
    "HYDROGEN_CHECKS",
    "JUNCTION_ASSESSMENT",
    "STRUCTURE_INPUT_CHECKS",
    "STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS",
    "HydrogenInput",
    "HydrogenOutput",
    "HydrogenStage",
    "ProtonationStage",
    "SequenceInputStage",
    "Stage",
    "StageContext",
    "StructureInput",
    "StructureInputStage",
    "assess_junctions",
    "hydrogen_sites",
    "retrieve_input_structure",
    "run_stage",
    "unassessed_junctions",
]
