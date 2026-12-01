"""Étape B1 : bloc `structure_selection` de `PrepConfig` (forme et validation, sans lecture).

Cadrage de l'étape B accepté par Firas le 1er décembre 2026 (Q-B1 à Q-B11, trois précisions)
et table attendue B0 (cas C-1 à C-4 et règle des chaînes sélectionnées). L'application des
choix sur un fichier (SHA-256, révision, modèle, altlocs, mélanges) relève de B2.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from pepforge.config import REVISION_UNDECLARED, PrepConfig, StructureSelection
from pepforge.exceptions import ConfigurationError
from pepforge.io.peptide_extraction import ChainDecisions

SHA = "207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd"  # 1KV0.cif


def _selection(**kwargs: Any) -> StructureSelection:
    values: dict[str, Any] = {
        "sha256": SHA,
        "revision": "5 (1.4, 2024-10-30)",
        "model": 1,
        "chains": ("B",),
    }
    values.update(kwargs)
    return StructureSelection(**values)


def test_a_structure_without_selection_is_an_open_decision() -> None:
    """Cas C-1 de B0."""
    missing = PrepConfig(input_structure="1KV0.cif").missing_decisions()
    assert "sélection dans la structure (bloc structure_selection)" in missing


def test_an_empty_selection_lists_each_missing_decision() -> None:
    """Cas C-2 de B0, et aucun défaut pour le modèle ni pour la révision (Q-B2, Q-B3)."""
    config = PrepConfig(input_structure="1KV0.cif", structure_selection=StructureSelection())
    missing = config.missing_decisions()
    for item in (
        "empreinte SHA-256 de la structure",
        "révision de la structure (ou « undeclared »)",
        "modèle de la structure",
        "chaîne(s) du peptide",
    ):
        assert item in missing
    assert _selection().missing_decisions() == []


def test_no_selection_is_asked_without_a_structure() -> None:
    assert not any("sélection" in m for m in PrepConfig(sequence="RGDS").missing_decisions())


def test_a_selection_without_a_structure_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="sélection sans structure"):
        PrepConfig(structure_selection=_selection())
    with pytest.raises(ConfigurationError, match="sélection sans structure"):
        PrepConfig.from_dict({"structure_selection": _selection().to_dict()})


def test_the_selection_survives_a_yaml_round_trip(tmp_path: Path) -> None:
    """Cas C-4 de B0, pour la forme du bloc (le même `Peptide` relève de B2 et B3)."""
    selection = _selection(
        chains=("A", "B"),
        decisions={"A": {"breaks": "split"}},
        altlocs={"B:LEU8": "A", "B:PRO9": "A", "B:HIS10": "B", "B:ASN11": "B"},
        mixed_conformations=("B:PRO9–B:HIS10",),
    )
    config = PrepConfig(input_structure="1KV0.cif", structure_selection=selection)
    path = tmp_path / "prep.yaml"
    config.to_yaml(path)
    again = PrepConfig.from_yaml(path)
    assert again == config
    assert again.structure_selection == selection
    assert again.to_dict()["structure_selection"]["mixed_conformations"] == ["B:PRO9–B:HIS10"]


def test_an_undeclared_revision_is_written_explicitly() -> None:
    selection = _selection(revision=REVISION_UNDECLARED)
    assert selection.to_dict()["revision"] == "undeclared"
    assert selection.missing_decisions() == []
    for empty in ("", "   "):
        with pytest.raises(ConfigurationError, match="révision invalide"):
            _selection(revision=empty)


@pytest.mark.parametrize(
    ("data", "message"),
    [
        ({"chain": ["A"]}, "Clés inconnues dans `structure_selection`"),
        ({"altlocs": {"B": 1}}, "étiquette d'altloc invalide"),
        ({"altlocs": {"B": "AB"}}, "étiquette d'altloc invalide"),
        ({"altlocs": {"B": " "}}, "étiquette d'altloc invalide"),
        ({"chains": "B"}, "doit être une liste"),
        ({"altlocs": ["B"]}, "doit être un dictionnaire"),
        ({"sha256": SHA.upper()}, "SHA-256 invalide"),
        ({"sha256": SHA[:-1]}, "SHA-256 invalide"),
        ({"model": 0}, "modèle invalide"),
        ({"model": True}, "modèle invalide"),
        ({"model": "1"}, "modèle invalide"),
        ({"chains": ["B", "B"]}, "en double"),
        ({"chains": ["B:1"]}, "identifiant de chaîne invalide"),
    ],
)
def test_invalid_blocks_are_refused(data: dict[str, Any], message: str) -> None:
    """Cas C-3 de B0 : clé inconnue ou étiquette non textuelle, et autres formes invalides."""
    values = {**_selection().to_dict(), **data}
    with pytest.raises(ConfigurationError, match=message):
        StructureSelection.from_dict(values)


def test_altlocs_of_an_unselected_chain_are_not_a_decision() -> None:
    """Règle de B0 (section 2 bis) : seuls les altlocs des chaînes sélectionnées se choisissent."""
    with pytest.raises(ConfigurationError, match="n'est pas sélectionnée"):
        _selection(chains=("A",), altlocs={"B": "A"})
    with pytest.raises(ConfigurationError, match="n'est pas sélectionnée"):
        _selection(chains=("A",), altlocs={"B:PRO9": "A"})
    # Chaîne A sélectionnée sans aucun choix (cas B-10) : rien n'est demandé pour B.
    assert _selection(chains=("A",)).missing_decisions() == []


def test_residue_keys_accept_insertion_codes_and_refuse_other_shapes() -> None:
    assert _selection(chains=("A",), altlocs={"A:GLY3A": "B"}).altlocs == {"A:GLY3A": "B"}
    for key in ("B:", ":PRO9", "B:PRO", "B PRO9", "B:PRO9:CA"):
        with pytest.raises(ConfigurationError, match="clé d'altloc invalide"):
            _selection(altlocs={key: "A"})


def test_a_chain_cannot_be_chosen_both_by_chain_and_by_residue() -> None:
    with pytest.raises(ConfigurationError, match="une seule forme par chaîne"):
        _selection(altlocs={"B": "A", "B:PRO9": "B"})


def test_decisions_target_selected_chains_and_keep_the_extraction_form() -> None:
    with pytest.raises(ConfigurationError, match="décision sans objet"):
        _selection(decisions={"A": {"breaks": "split"}})
    with pytest.raises(ConfigurationError, match="doivent être un dictionnaire"):
        _selection(decisions={"B": "split"})
    decisions = {"B": {"breaks": "split", "junctions": {"B:PRO9–B:HIS10": "accept_geometry"}}}
    selection = _selection(decisions=decisions)
    # `config` ne dépend que d'`exceptions` : le contenu est la forme YAML de `ChainDecisions`,
    # que `io` relit sans perte.
    parsed = ChainDecisions.from_dict(selection.to_dict()["decisions"])
    assert parsed == ChainDecisions.from_dict(decisions)
    assert parsed.to_dict()["B"]["junctions"] == decisions["B"]["junctions"]


def test_a_declared_mixture_needs_two_residue_choices_with_different_labels() -> None:
    """Précision 1 de Firas : un mélange n'est accepté que déclaré, et seulement s'il existe."""
    mixed = {"B:PRO9": "A", "B:HIS10": "B"}
    assert _selection(altlocs=mixed, mixed_conformations=("B:PRO9–B:HIS10",)).altlocs == mixed
    for altlocs in ({"B:PRO9": "A", "B:HIS10": "A"}, {"B:PRO9": "A"}, {"B": "A"}):
        with pytest.raises(ConfigurationError, match="décision sans objet"):
            _selection(altlocs=altlocs, mixed_conformations=("B:PRO9–B:HIS10",))
    for junction in ("B:PRO9-B:HIS10", "B:PRO9–", "B:PRO9–B:HIS10–B:ASN11"):
        with pytest.raises(ConfigurationError, match="jonction de mélange invalide"):
            _selection(altlocs=mixed, mixed_conformations=(junction,))
    with pytest.raises(ConfigurationError, match="en double"):
        _selection(altlocs=mixed, mixed_conformations=("B:PRO9–B:HIS10", "B:PRO9–B:HIS10"))
