"""Synchronisation du catalogue des défauts injectés de l'étape A avec le code (A4.1, A4.2).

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


# --- Étape A4.2 (arbitrages de Firas du 29 novembre 2026, Q-A42-1 à Q-A42-9) --------

FAMILIES = {"F1", "F2", "F3", "F4", "F5", "F6"}
EQUIVALENTS = {"EQ-01", "EQ-03", "EQ-04"}


def test_stage_a4_2_has_108_run_defects_and_3_equivalents() -> None:
    """Q-A42-2 a et Q-A42-4 : 107 défauts, EQ-02 exécuté (F2-35), EQ-01, 03, 04 équivalents."""
    catalogue = em.load_catalogue()
    if catalogue.stage is not em.Stage.A4_2:
        return
    run = [m for m in catalogue.mutants if m.equivalent is None]
    equivalent = {m.id for m in catalogue.mutants if m.equivalent is not None}
    assert len(run) == 108
    assert equivalent == EQUIVALENTS
    assert "EQ-02" not in {m.id for m in catalogue.mutants}
    (f2_35,) = [m for m in catalogue.mutants if m.id == "F2-35"]
    assert f2_35.equivalent is None  # ex-EQ-02 : équivalence refusée


def test_every_family_is_present() -> None:
    catalogue = em.load_catalogue()
    if catalogue.stage is em.Stage.A4_1:
        return
    assert {m.family for m in catalogue.mutants} == FAMILIES
    assert {m.family for m in catalogue.mutants if m.equivalent is None} == FAMILIES


def test_kept_survivors_stay_in_the_catalogue() -> None:
    """Q-A42-5 a : F2-34 et F5-03, survies probables, sont gardés et exécutés."""
    catalogue = em.load_catalogue()
    if catalogue.stage is em.Stage.A4_1:
        return
    kept = {m.id: m for m in catalogue.mutants if m.id in {"F2-34", "F5-03"}}
    assert set(kept) == {"F2-34", "F5-03"}
    assert all(m.equivalent is None for m in kept.values())


def test_only_the_approved_data_file_is_mutated() -> None:
    """Q-A42-1 a : en dehors des `.py` de src/, seul `structure_geometry.yaml` est muté."""
    for mutant in em.load_catalogue().mutants:
        assert mutant.file.endswith(".py") or mutant.file in em.MUTABLE_DATA, mutant.id


def test_stage_a4_2_has_no_campaign_and_no_results() -> None:
    """Q-A42-9 : aucune campagne en A4.2, donc aucun fichier de résultats."""
    catalogue = em.load_catalogue()
    if catalogue.stage is em.Stage.A4_2:
        assert not em.RESULTS.exists()
        assert not list(em.RESULTS.parent.glob("etape_a*"))


def test_eq_03_stays_equivalent_only_while_the_library_is_standard() -> None:
    """Condition de Firas pour l'équivalence de EQ-03 (Q-A42-4).

    EQ-03 retire le contrôle `parent.standard` de `backbone_kind` ; il n'est équivalent
    que si tout résidu de la bibliothèque est standard. Ce test échoue dès qu'un résidu
    non standard (aza-β³ par exemple) y entre : EQ-03 doit alors être exécuté.
    """
    from pepforge.io.junction_geometry import load_geometry_context

    catalogue = em.load_catalogue()
    if "EQ-03" not in {m.id for m in catalogue.mutants if m.equivalent is not None}:
        return
    library = load_geometry_context().library
    non_standard = sorted(code for code, r in library.residues.items() if not r.standard)
    assert not non_standard, (
        f"résidus non standards dans la bibliothèque {non_standard} : le défaut EQ-03 "
        "(validation/data/etape_a_mutants.yaml) n'est plus équivalent ; le rendre "
        "exécutable et le présenter à Firas"
    )
