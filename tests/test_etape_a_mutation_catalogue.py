"""Synchronisation du catalogue des défauts injectés de l'étape A avec le code (A4.1).

Test rapide de la CI ordinaire : tout texte d'origine disparu du code, tout test
désigné introuvable ou tout fichier du sous-ensemble absent le fait échouer, ce qui
évite qu'un catalogue se périme sans alerte (cas du défaut 39 du module 3).
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import ModuleType

import yaml

REPO = Path(__file__).resolve().parents[1]


def _load() -> ModuleType:
    path = REPO / "validation" / "etape_a_mutations.py"
    spec = importlib.util.spec_from_file_location("etape_a_mutations", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["etape_a_mutations"] = module
    spec.loader.exec_module(module)
    return module


em = _load()


def test_the_catalogue_is_well_formed() -> None:
    catalogue = em.load_catalogue()
    assert catalogue.stage in set(em.Stage)


def test_the_catalogue_is_synchronised_with_the_code() -> None:
    assert em.check_sync(em.load_catalogue()) == []


def test_results_cover_the_catalogue_when_required() -> None:
    catalogue = em.load_catalogue()
    results = (
        yaml.safe_load(em.RESULTS.read_text(encoding="utf-8")) if em.RESULTS.is_file() else None
    )
    assert em.check_coverage(catalogue, results) == []


def test_stage_a4_1_has_an_empty_catalogue_and_no_campaign() -> None:
    """Étape A4.1 : aucun défaut écrit ni exécuté avant l'approbation du catalogue (A4.2)."""
    catalogue = em.load_catalogue()
    if catalogue.stage is em.Stage.A4_1:
        assert catalogue.mutants == ()
        assert not em.RESULTS.exists()


def test_the_subset_covers_the_tests_of_step_a() -> None:
    subset = set(em.load_catalogue().subset)
    assert {
        "tests/test_peptide_geometry_criteria.py",
        "tests/test_junction_geometry.py",
        "tests/test_extraction_geometry.py",
    } <= subset
