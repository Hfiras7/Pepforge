"""Tests du template de résidu (étape 11A) : invariants structurels et absence de paramètres.

Deux familles de tests, demandées par le plan :

- **U** : un fragment correct passe, un fragment défectueux lève `PeptideModelError` en
  nommant ce qui ne va pas (ancrage absent, atome partant détaché, charge nette fausse...) ;
- **K** (contrat) : le template ne porte **aucun** paramètre de champ de force, ni dans ses
  champs, ni dans son texte, et ses charges sont des entiers.
"""

from __future__ import annotations

import re
from dataclasses import fields
from pathlib import Path

import pytest

from pepforge.core.residue_template import (
    AnchorSite,
    BondOrder,
    ResidueTemplate,
    StereoCenter,
    StereoTag,
    TemplateAnchor,
    TemplateAtom,
    TemplateBond,
)
from pepforge.exceptions import PeptideModelError

MODULE = Path(__file__).resolve().parents[1] / "src" / "pepforge" / "core" / "residue_template.py"

# Mots d'un paramètre de champ de force : aucun n'a sa place dans un template.
FORCE_FIELD_PARAMETERS = (
    "atom_type",
    "partial_charge",
    "epsilon",
    "sigma",
    "rmin",
    "kcal",
    "force_constant",
    "cmap",
    "nbfix",
    "lennard",
)
_FORBIDDEN = re.compile(r"\b(" + "|".join(FORCE_FIELD_PARAMETERS) + r")\b", re.IGNORECASE)


def _glycine_like() -> ResidueTemplate:
    """H-Gly-OH écrit à la main : squelette minimal, les deux ancrages, atomes partants."""
    return ResidueTemplate(
        code="GLYT",
        label="glycine (fragment d'essai)",
        atoms=(
            TemplateAtom("N", "N"),
            TemplateAtom("H1", "H"),
            TemplateAtom("H2", "H"),
            TemplateAtom("CA", "C"),
            TemplateAtom("HA1", "H"),
            TemplateAtom("HA2", "H"),
            TemplateAtom("C", "C"),
            TemplateAtom("O", "O"),
            TemplateAtom("OXT", "O"),
            TemplateAtom("HXT", "H"),
        ),
        bonds=(
            TemplateBond("N", "H1", BondOrder.SINGLE),
            TemplateBond("N", "H2", BondOrder.SINGLE),
            TemplateBond("N", "CA", BondOrder.SINGLE),
            TemplateBond("CA", "HA1", BondOrder.SINGLE),
            TemplateBond("CA", "HA2", BondOrder.SINGLE),
            TemplateBond("CA", "C", BondOrder.SINGLE),
            TemplateBond("C", "O", BondOrder.DOUBLE),
            TemplateBond("C", "OXT", BondOrder.SINGLE),
            TemplateBond("OXT", "HXT", BondOrder.SINGLE),
        ),
        anchors=(
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ("OXT", "HXT")),
        ),
        net_charge=0,
    )


# --- U : fragment correct ----------------------------------------------------


def test_a_correct_fragment_exposes_its_anchors_and_grafted_atoms() -> None:
    template = _glycine_like()
    assert template.anchor(AnchorSite.N).atom == "N"
    assert template.anchor(AnchorSite.C).atom == "C"
    assert template.leaving_atoms == frozenset({"H2", "OXT", "HXT"})
    assert [atom.name for atom in template.grafted_atoms()] == [
        "N",
        "H1",
        "CA",
        "HA1",
        "HA2",
        "C",
        "O",
    ]
    assert template.grafted_charge == 0
    assert template.neighbors_of("C") == ("CA", "O", "OXT")


def test_a_charged_fragment_reports_its_charge_before_and_after_grafting() -> None:
    """Le `OXT` d'un acide déprotoné part au greffage : la charge restante change."""
    template = ResidueTemplate(
        code="GLYD",
        label="glycine déprotonée (fragment d'essai)",
        atoms=(
            TemplateAtom("N", "N"),
            TemplateAtom("H1", "H"),
            TemplateAtom("H2", "H"),
            TemplateAtom("CA", "C"),
            TemplateAtom("HA1", "H"),
            TemplateAtom("HA2", "H"),
            TemplateAtom("C", "C"),
            TemplateAtom("O", "O"),
            TemplateAtom("OXT", "O", formal_charge=-1),
        ),
        bonds=(
            TemplateBond("N", "H1", BondOrder.SINGLE),
            TemplateBond("N", "H2", BondOrder.SINGLE),
            TemplateBond("N", "CA", BondOrder.SINGLE),
            TemplateBond("CA", "HA1", BondOrder.SINGLE),
            TemplateBond("CA", "HA2", BondOrder.SINGLE),
            TemplateBond("CA", "C", BondOrder.SINGLE),
            TemplateBond("C", "O", BondOrder.DOUBLE),
            TemplateBond("C", "OXT", BondOrder.SINGLE),
        ),
        anchors=(
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ("OXT",)),
        ),
        net_charge=-1,
    )
    assert template.net_charge == -1
    assert template.grafted_charge == 0


def test_a_declared_stereo_center_keeps_its_neighbour_order() -> None:
    template = _glycine_like()
    center = StereoCenter("CA", ("N", "HA1", "HA2", "C"), StereoTag.CLOCKWISE)
    with_center = ResidueTemplate(
        code=template.code,
        label=template.label,
        atoms=template.atoms,
        bonds=template.bonds,
        anchors=template.anchors,
        net_charge=template.net_charge,
        stereo_centers=(center,),
    )
    assert with_center.stereo_centers[0].neighbors == ("N", "HA1", "HA2", "C")
    assert with_center.stereo_centers[0].tag is StereoTag.CLOCKWISE


# --- U : fragments défectueux ------------------------------------------------


def _replace(**changes: object) -> ResidueTemplate:
    template = _glycine_like()
    values = {
        "code": template.code,
        "label": template.label,
        "atoms": template.atoms,
        "bonds": template.bonds,
        "anchors": template.anchors,
        "net_charge": template.net_charge,
        "stereo_centers": template.stereo_centers,
        "provenance": dict(template.provenance),
    }
    values.update(changes)
    return ResidueTemplate(**values)  # type: ignore[arg-type]


def test_a_single_anchor_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="les deux ancrages"):
        _replace(anchors=(TemplateAnchor(AnchorSite.N, "N", ("H2",)),))


def test_two_anchors_on_the_same_atom_are_refused() -> None:
    with pytest.raises(PeptideModelError, match="le même atome"):
        _replace(
            anchors=(
                TemplateAnchor(AnchorSite.N, "N", ("H2",)),
                TemplateAnchor(AnchorSite.C, "N", ()),
            )
        )


def test_an_unknown_anchor_atom_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="atome d'ancrage inconnu NZ"):
        _replace(
            anchors=(
                TemplateAnchor(AnchorSite.N, "NZ", ()),
                TemplateAnchor(AnchorSite.C, "C", ("OXT", "HXT")),
            )
        )


def test_a_leaving_atom_that_takes_the_core_away_is_refused() -> None:
    """`OXT` déclaré partant sans son hydrogène : `HXT` resterait détaché."""
    with pytest.raises(PeptideModelError, match="coupe le fragment"):
        _replace(
            anchors=(
                TemplateAnchor(AnchorSite.N, "N", ("H2",)),
                TemplateAnchor(AnchorSite.C, "C", ("OXT",)),
            )
        )


def test_a_leaving_atom_detached_from_its_anchor_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="non relié à l'ancrage"):
        _replace(
            anchors=(
                TemplateAnchor(AnchorSite.N, "N", ("H2", "HXT")),
                TemplateAnchor(AnchorSite.C, "C", ("OXT",)),
            )
        )


def test_an_anchor_atom_declared_leaving_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="atome d'ancrage déclaré partant"):
        _replace(
            anchors=(
                TemplateAnchor(AnchorSite.N, "N", ("CA",)),
                TemplateAnchor(AnchorSite.C, "CA", ()),
            )
        )


def test_a_net_charge_that_does_not_match_the_formal_charges_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="différente de la somme des charges"):
        _replace(net_charge=1)


def test_a_disconnected_fragment_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="n'est pas connexe"):
        _replace(bonds=tuple(b for b in _glycine_like().bonds if b.pair != frozenset({"N", "CA"})))


def test_a_duplicate_bond_is_refused() -> None:
    bonds = (*_glycine_like().bonds, TemplateBond("CA", "N", BondOrder.SINGLE))
    with pytest.raises(PeptideModelError, match="déclarée deux fois"):
        _replace(bonds=bonds)


def test_a_duplicate_atom_name_is_refused() -> None:
    atoms = (*_glycine_like().atoms, TemplateAtom("CA", "C"))
    with pytest.raises(PeptideModelError, match="nom d'atome en double"):
        _replace(atoms=atoms)


def test_a_bond_to_an_unknown_atom_is_refused() -> None:
    bonds = (*_glycine_like().bonds, TemplateBond("CA", "CB", BondOrder.SINGLE))
    with pytest.raises(PeptideModelError, match="atome inconnu CB"):
        _replace(bonds=bonds)


def test_a_stereo_center_whose_neighbours_are_not_its_bonds_is_refused() -> None:
    center = StereoCenter("CA", ("N", "HA1", "HA2", "O"), StereoTag.CLOCKWISE)
    with pytest.raises(PeptideModelError, match="ne sont pas ses liaisons"):
        _replace(stereo_centers=(center,))


def test_a_stereo_center_needs_three_or_four_neighbours() -> None:
    """Trois pour un centre pyramidal à doublet (azote aza, soufre de sulfoxyde), quatre sinon."""
    assert len(StereoCenter("NX", ("N", "CB", "CA"), StereoTag.CLOCKWISE).neighbors) == 3
    with pytest.raises(PeptideModelError, match="2 voisins déclarés"):
        StereoCenter("CA", ("N", "HA1"), StereoTag.CLOCKWISE)
    with pytest.raises(PeptideModelError, match="5 voisins déclarés"):
        StereoCenter("CA", ("N", "HA1", "HA2", "C", "O"), StereoTag.CLOCKWISE)


def test_a_pyramidal_center_of_three_bonds_is_accepted_by_the_template() -> None:
    """Le template porte un centre à trois voisins quand l'atome a trois liaisons."""
    template = _glycine_like()
    with_center = _replace(
        stereo_centers=(StereoCenter("N", ("H1", "H2", "CA"), StereoTag.COUNTERCLOCKWISE),)
    )
    assert with_center.stereo_centers[0].neighbors == ("H1", "H2", "CA")
    assert template.neighbors_of("N") == ("H1", "H2", "CA")


def test_a_malformed_atom_name_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="nom d'atome mal formé"):
        TemplateAtom("carbone alpha", "C")


def test_a_malformed_element_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="élément mal formé"):
        TemplateAtom("CA", "carbone")


def test_a_bond_of_an_atom_on_itself_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="sur lui-même"):
        TemplateBond("CA", "CA", BondOrder.SINGLE)


def test_a_non_integer_formal_charge_is_refused() -> None:
    with pytest.raises(PeptideModelError, match="charge formelle"):
        TemplateAtom("CA", "C", formal_charge=0.5)  # type: ignore[arg-type]


# --- K : contrat « aucun paramètre de champ de force » ------------------------


def test_the_template_carries_no_force_field_parameter_field() -> None:
    """Aucun champ de type flottant, aucune charge partielle : charges entières seulement."""
    annotations = {
        f"{kind.__name__}.{item.name}": str(item.type)
        for kind in (TemplateAtom, TemplateBond, TemplateAnchor, StereoCenter, ResidueTemplate)
        for item in fields(kind)
    }
    floats = {name: kind for name, kind in annotations.items() if "float" in kind}
    assert not floats, f"Champs flottants dans le template : {floats}"
    charges = {name: kind for name, kind in annotations.items() if "charge" in name}
    assert charges == {
        "TemplateAtom.formal_charge": "int",
        "ResidueTemplate.net_charge": "int",
    }, charges


def test_the_template_module_names_no_force_field_parameter() -> None:
    offenders = _FORBIDDEN.findall(MODULE.read_text(encoding="utf-8"))
    assert not offenders, f"Paramètres de champ de force nommés dans le template : {offenders}"


def test_the_bond_order_has_no_aromatic_value() -> None:
    """L'aromaticité est une perception : elle n'entre jamais dans un template."""
    assert [str(order) for order in BondOrder] == ["single", "double", "triple"]


def test_the_provenance_is_read_only_and_outside_equality() -> None:
    """Le rapport lit la provenance : rien ne doit pouvoir la réécrire après coup."""
    first = _replace(provenance={"format": "smiles", "sha256": "a" * 64})
    second = _replace(provenance={"format": "molfile", "sha256": "b" * 64})
    assert first == second  # même chimie, deux lectures : des templates égaux
    assert hash(first) == hash(second)
    with pytest.raises(TypeError):
        first.provenance["sha256"] = "c" * 64  # type: ignore[index]
    assert first.provenance["sha256"] == "a" * 64
