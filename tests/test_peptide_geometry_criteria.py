"""Tests de l'étape A, section A1 : références de la géométrie d'une jonction C(i)–N(i+1).

A1 ne mesure rien : elle charge des références sourcées et des seuils. Les
tests vérifient donc deux choses.

- Scientifique : chaque valeur chargée est celle du Tableau 18.3.2.3 d'Engh et
  Huber 2001 (International Tables for Crystallography Vol. F, ch. 18.3,
  éd. 2006, p. 384), relu en texte intégral à l'étape A0 ; aucune valeur n'est
  donnée pour l'hydroxyproline ni pour C–N–CD (arbitrage A0 de Firas, 28/11/2026).
- Technique : toute donnée manquante, sans source, incohérente ou hors des
  conventions décidées lève `ReferenceDataError`, sans valeur supposée ; la
  garde `référence < seuil ≤ borne covalente C–N` est testée à ses bornes exactes.

Les valeurs ci-dessous sont recopiées du tableau pour servir de témoin
indépendant du fichier YAML : un changement du fichier doit faire échouer ce test.
"""

from __future__ import annotations

import copy
from dataclasses import replace
from typing import Any

import pytest

from pepforge.exceptions import ReferenceDataError
from pepforge.residues import structure_components
from pepforge.residues.library import read_data_file
from pepforge.residues.structure_components import (
    GEOMETRY_FILE,
    load_covalent_criteria,
    load_peptide_bond_criterion,
    load_peptide_geometry,
)

# Engh et Huber 2001, Tableau 18.3.2.3 : [valeur, écart type] (Å ou degrés).
TABLE_18_3_2_3 = {
    "general": {"c_n": (1.336, 0.023), "ca_c_n": (117.2, 2.2), "o_c_n": (122.7, 1.6),
                "c_n_ca": (121.7, 2.5)},
    "glycine": {"c_n": (1.326, 0.018), "ca_c_n": (116.2, 2.0), "o_c_n": (123.2, 1.7),
                "c_n_ca": (122.3, 2.1)},
    "proline": {"c_n": (1.338, 0.019), "ca_c_n": (117.1, 2.8), "o_c_n": (121.1, 1.9),
                "c_n_ca_trans": (119.3, 1.5), "c_n_ca_cis": (127.0, 2.4)},
}  # fmt: skip


def _patched(monkeypatch: pytest.MonkeyPatch, edit: Any) -> None:
    """Remplace `structure_geometry.yaml` par une copie modifiée par `edit(data)`."""
    original = read_data_file(GEOMETRY_FILE)

    def fake(name: str) -> dict[str, Any]:
        if name != GEOMETRY_FILE:
            return read_data_file(name)
        data = copy.deepcopy(original)
        edit(data)
        return data

    monkeypatch.setattr(structure_components, "read_data_file", fake)


def _geometry(data: dict[str, Any]) -> dict[str, Any]:
    section: dict[str, Any] = data["peptide_geometry"]
    return section


# --- Valeurs scientifiques ----------------------------------------------------------------


def test_references_are_those_of_engh_and_huber_2001_table_18_3_2_3() -> None:
    criteria = load_peptide_geometry()
    assert set(criteria.classes) == set(TABLE_18_3_2_3)
    for name, measures in TABLE_18_3_2_3.items():
        assert set(criteria.classes[name]) == set(measures)
        for measure, (value, sigma) in measures.items():
            reference = criteria.reference(name, measure)
            assert reference is not None
            assert (reference.value, reference.sigma) == (value, sigma), (name, measure)
            assert "18.3.2.3" in reference.source


def test_peptide_bond_reference_is_the_2001_peptide_column() -> None:
    """Régression déclarée : 1,329 Å (1991) → 1,336 Å, σ 0,023 Å (2001, colonne Peptide)."""
    criterion = load_peptide_bond_criterion()
    general = load_peptide_geometry().reference("general", "c_n")
    assert general is not None
    assert (criterion.reference_length, criterion.reference_sigma) == (1.336, 0.023)
    assert (criterion.reference_length, criterion.reference_sigma) == (general.value, general.sigma)
    assert "Peptide" in criterion.reference_source and "18.3.2.3" in criterion.reference_source
    assert "1,329" in criterion.reference_source  # l'ancienne valeur reste tracée


def test_proline_c_n_ca_is_split_trans_cis_and_never_pooled() -> None:
    criteria = load_peptide_geometry()
    assert criteria.reference("proline", "c_n_ca") is None
    assert criteria.reference("proline", "c_n_ca_trans") is not None
    assert criteria.reference("proline", "c_n_ca_cis") is not None


def test_no_reference_for_hydroxyproline_nor_for_c_n_cd() -> None:
    """Arbitrage A0 : aucune extrapolation de X–Pro à X–Hyp ; C–N–CD exclu de A1."""
    criteria = load_peptide_geometry()
    assert "HYP" not in criteria.residue_classes
    assert "HYP" in criteria.imide_residues and "PRO" in criteria.imide_residues
    for refs in criteria.classes.values():
        assert not any(m.startswith("c_n_cd") for m in refs)
    assert criteria.reference("hydroxyproline", "c_n") is None


def test_imides_are_declared_with_their_standard_parent() -> None:
    """PRO est son propre parent ; HYP, composant non standard, dérive de PRO sans classe."""
    criteria = load_peptide_geometry()
    assert criteria.imide_parents == {"PRO": "PRO", "HYP": "PRO"}
    assert criteria.imide_residues == frozenset({"PRO", "HYP"})
    assert criteria.describe()["imide_parents"] == {"PRO": "PRO", "HYP": "PRO"}
    assert {c for c, p in criteria.imide_parents.items() if c == p} <= set(criteria.residue_classes)


def test_residue_classes_and_conventions() -> None:
    criteria = load_peptide_geometry()
    assert criteria.residue_classes == {"GLY": "glycine", "PRO": "proline"}
    assert criteria.outlier_sigma == 4.0
    assert (criteria.omega.cis_max_abs, criteria.omega.trans_min_abs) == (30.0, 150.0)
    described = criteria.describe()
    assert described["outlier_rule"] == "strictly_greater"
    assert described["omega"] == {
        "cis_max_abs": 30.0,
        "trans_min_abs": 150.0,
        "bounds": "inclusive",
        "source": criteria.omega.source,
    }
    assert "MolProbity" in criteria.outlier_source and "MolProbity" in criteria.omega.source


# --- Garde du seuil C–N ---------------------------------------------------------------


def test_threshold_bound_is_computed_from_step_c_criteria() -> None:
    bound = load_covalent_criteria().max_distance("C", "N")
    # Défaut F1-14 (A4.3) : la borne incluse est une assertion, pas une exception.
    assert round(bound, 2) == 1.92, "borne covalente C–N attendue : 1,92 Å"
    try:
        criterion = load_peptide_bond_criterion(bound)
    except ReferenceDataError as error:
        pytest.fail(
            f"borne incluse : un seuil C–N égal à la borne ({bound} Å) est refusé : {error}"
        )
    assert criterion.max_c_n_distance == bound, "borne incluse : le seuil chargé doit être la borne"
    assert load_peptide_bond_criterion(bound).max_c_n_distance == bound  # borne incluse
    with pytest.raises(ReferenceDataError, match="borne covalente"):
        load_peptide_bond_criterion(bound + 1e-9)


def test_threshold_equal_to_or_below_the_reference_is_refused() -> None:
    with pytest.raises(ReferenceDataError, match="inférieur ou égal"):
        load_peptide_bond_criterion(1.336)
    # Entre 1,329 et 1,336 Å : accepté avant A1, refusé depuis (régression déclarée).
    with pytest.raises(ReferenceDataError, match="inférieur ou égal"):
        load_peptide_bond_criterion(1.333)
    assert load_peptide_bond_criterion(1.337).max_c_n_distance == 1.337


def test_default_threshold_is_refused_if_the_covalent_bound_falls_below_it() -> None:
    narrow = replace(load_covalent_criteria(), tolerance=0.30)  # 0,76 + 0,71 + 0,30 = 1,77 Å
    with pytest.raises(ReferenceDataError, match="borne covalente"):
        load_peptide_bond_criterion(covalent=narrow)


def test_file_threshold_above_the_covalent_bound_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _patched(monkeypatch, lambda d: d["peptide_bond"].update(max_c_n_distance=2.0))
    with pytest.raises(ReferenceDataError, match="borne covalente"):
        load_peptide_bond_criterion()


@pytest.mark.parametrize("key", ["reference_sigma", "reference_source", "reference_length"])
def test_missing_reference_key_is_refused(monkeypatch: pytest.MonkeyPatch, key: str) -> None:
    _patched(monkeypatch, lambda d: d["peptide_bond"].pop(key))
    with pytest.raises(ReferenceDataError, match=key):
        load_peptide_bond_criterion()


def test_non_positive_reference_sigma_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    _patched(monkeypatch, lambda d: d["peptide_bond"].update(reference_sigma=0))
    with pytest.raises(ReferenceDataError, match="reference_sigma"):
        load_peptide_bond_criterion()


# --- Données invalides de peptide_geometry --------------------------------------------


def _drop(path: tuple[str, ...]) -> Any:
    def edit(data: dict[str, Any]) -> None:
        target = _geometry(data)
        for key in path[:-1]:
            target = target[key]
        target.pop(path[-1])

    return edit


def _set(path: tuple[str, ...], value: object) -> Any:
    def edit(data: dict[str, Any]) -> None:
        target = _geometry(data)
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value

    return edit


def _imides(*entries: tuple[object, object]) -> Any:
    """Remplace `imide_residues` par les entrées `(code, parent)` données."""
    return _set(("imide_residues",), [{"code": c, "parent": p} for c, p in entries])


INVALID = {
    "section absente": (lambda d: d.pop("peptide_geometry"), "peptide_geometry"),
    "seuil sans source": (_drop(("outlier_source",)), "outlier_source"),
    # Défaut F5-03 (A4.3) : une source présente mais vide est refusée comme une absente.
    "seuil source vide": (_set(("outlier_source",), ""), "outlier_source » absent ou vide"),
    "seuil source en espaces": (
        _set(("outlier_source",), "   "),
        "outlier_source » absent ou vide",
    ),
    "seuil nul": (_set(("outlier_sigma",), 0), "outlier_sigma"),
    "seuil booléen": (_set(("outlier_sigma",), True), "outlier_sigma"),
    "comparaison autre": (_set(("outlier_rule",), "greater_or_equal"), "outlier_rule"),
    "classe par résidu i": (_set(("class_residue",), "preceding"), "class_residue"),
    "classe sans source": (_drop(("class_residue_source",)), "class_residue_source"),
    "ω sans source": (_drop(("omega", "source")), "omega.source"),
    "ω bornes strictes": (_set(("omega", "bounds"), "exclusive"), "bounds"),
    "ω cis ≥ trans": (_set(("omega", "cis_max_abs"), 150.0), "incohérentes"),
    "ω cis nul": (_set(("omega", "cis_max_abs"), 0.0), "incohérentes"),
    "ω trans > 180": (_set(("omega", "trans_min_abs"), 181.0), "incohérentes"),
    "ω absent": (_drop(("omega", "trans_min_abs")), "trans_min_abs"),
    "classe générale absente": (_drop(("classes", "general")), "general"),
    "classe Gly sans source": (_drop(("classes", "glycine", "source")), "glycine.source"),
    "mesure absente": (_drop(("classes", "general", "o_c_n")), "o_c_n"),
    "cis Pro absent": (_drop(("classes", "proline", "c_n_ca_cis")), "c_n_ca"),
    "Pro groupé et séparé": (_set(("classes", "proline", "c_n_ca"), [122.0, 4.2]), "groupé"),
    "C–N–CD ajouté": (_set(("classes", "proline", "c_n_cd"), [125.0, 4.1]), "inconnue"),
    "écart type nul": (_set(("classes", "general", "c_n"), [1.336, 0.0]), "écart type"),
    "écart type négatif": (_set(("classes", "glycine", "ca_c_n"), [116.2, -2.0]), "écart type"),
    "longueur négative": (_set(("classes", "general", "c_n"), [-1.336, 0.023]), "longueur"),
    "angle hors domaine": (_set(("classes", "general", "c_n_ca"), [181.0, 2.5]), "angle"),
    "valeur seule": (_set(("classes", "general", "c_n"), [1.336]), "écart type"),
    "valeur texte": (_set(("classes", "general", "c_n"), ["1.336", 0.023]), "nombre"),
    "Hyp classé comme Pro": (_set(("residue_classes", "HYP"), "proline"), "non standard"),
    "classe inconnue": (_set(("residue_classes", "GLY"), "glycyl"), "inconnue"),
    "imides absents": (_drop(("imide_residues",)), "imide_residues"),
    "imides vides": (_set(("imide_residues",), []), "absent ou vide"),
    "imides en table": (_set(("imide_residues",), {"PRO": "PRO"}), "absent ou vide"),
    "imide en texte seul": (_set(("imide_residues",), ["PRO"]), "mal formée"),
    "imide sans parent": (_set(("imide_residues",), [{"code": "PRO"}]), "mal formée"),
    "imide à clé en trop": (
        _set(("imide_residues",), [{"code": "PRO", "parent": "PRO", "ring": 5}]),
        "mal formée",
    ),
    "imide en minuscules": (_imides(("pro", "PRO"), ("HYP", "PRO")), "'pro' non conforme"),
    "imide trop long": (_imides(("PRO", "PRO"), ("HYPX", "PRO")), "'HYPX' non conforme"),
    "imide vide": (_imides(("PRO", "PRO"), ("", "PRO")), "'' non conforme"),
    "imide à espace": (_imides(("PRO", "PRO"), (" HYP", "PRO")), "non conforme"),
    "imide numérique": (_imides(("PRO", "PRO"), (5, "PRO")), "5 non conforme"),
    "parent minuscule": (_imides(("PRO", "PRO"), ("HYP", "pro")), "'pro' non conforme"),
    "imide en double": (_imides(("PRO", "PRO"), ("HYP", "PRO"), ("HYP", "PRO")), "deux fois"),
    "parent inconnu": (_imides(("PRO", "PRO"), ("HYP", "XYZ")), "parent inconnu XYZ"),
    "parent non standard": (_imides(("PRO", "PRO"), ("HYP", "HYP")), "parent inconnu HYP"),
    "parent non déclaré": (
        _imides(
            ("HYP", "PRO"),
        ),
        "parent PRO de HYP n'est pas",
    ),
    "parent non imide": (_imides(("PRO", "PRO"), ("HYP", "ALA")), "parent ALA de HYP"),
    "standard dérivé": (_imides(("PRO", "PRO"), ("GLY", "PRO")), "standard GLY ne peut"),
    "imide standard sans classe": (
        _imides(("PRO", "PRO"), ("ALA", "ALA"), ("HYP", "PRO")),
        "ALA n'a pas de classe",
    ),
    "imide sans trans/cis": (
        _imides(("PRO", "PRO"), ("GLY", "GLY"), ("HYP", "PRO")),
        "glycine de l'imide GLY",
    ),
    "classe proline non déclarée imide": (
        _set(("residue_classes", "GLY"), "proline"),
        "GLY a la classe proline",
    ),
    "imides sans source": (_drop(("imide_residues_source",)), "imide_residues_source"),
    "classes de résidus sans source": (
        _drop(("residue_classes_source",)),
        "residue_classes_source",
    ),
}


@pytest.mark.parametrize("case", sorted(INVALID))
def test_invalid_geometry_data_is_refused(monkeypatch: pytest.MonkeyPatch, case: str) -> None:
    edit, message = INVALID[case]
    _patched(monkeypatch, edit)
    with pytest.raises(ReferenceDataError, match=message):
        load_peptide_geometry()


def test_every_loaded_value_has_a_non_empty_source() -> None:
    criteria = load_peptide_geometry()
    sources = [
        criteria.outlier_source,
        criteria.omega.source,
        criteria.class_residue_source,
        criteria.residue_classes_source,
        criteria.imide_residues_source,
    ]
    sources += [r.source for refs in criteria.classes.values() for r in refs.values()]
    assert all(s.strip() for s in sources)
