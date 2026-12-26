"""Validation de l'étape 11A (M11A.2) : sa base de comparaison et sa règle d'équivalence.

Le script `validation/etape_11a_fragments.py` lit les vingt acides aminés standards comme
fragments et les compare aux composants du CCD versionnés, sur la topologie seule. Ces tests
figent ce dont son verdict dépend, parce qu'un critère de comparaison qui se relâche en
silence rendrait le verdict muet :

- la déclaration porte bien les vingt standards, et ses SMILES décrivent le bon nombre
  d'atomes lourds (la base est déclarée avant la comparaison, pas ajustée après) ;
- la lecture d'un composant du CCD rend les atomes, les charges et les atomes partants tels
  quels ;
- un ordre de liaison qui diffère **hors** d'un cycle aromatique est un écart ;
- la règle d'équivalence de Kekulé accepte l'échange de doubles d'un même cycle (le cas réel
  du TRP) et refuse un cycle auquel il manque une double (le défaut D6 de la campagne).
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT / "validation"
CCD = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd"

sys.path.insert(0, str(VALIDATION))

import etape_11a_fragments  # noqa: E402

from pepforge.core.residue_template import (  # noqa: E402
    AnchorSite,
    BondOrder,
    ResidueTemplate,
    TemplateAnchor,
    TemplateAtom,
    TemplateBond,
)

STANDARD = [
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
]


@pytest.fixture(scope="module")
def declaration() -> dict[str, object]:
    path = VALIDATION / "data" / "etape_11a_fragments_declaration.yaml"
    return dict(yaml.safe_load(path.read_text(encoding="utf-8")))


def test_the_declaration_covers_the_twenty_standards(declaration: dict[str, object]) -> None:
    residues = declaration["residues"]
    assert isinstance(residues, dict)
    assert sorted(residues) == STANDARD


def test_each_declared_smiles_matches_its_atom_names(declaration: dict[str, object]) -> None:
    """Le SMILES et les noms déclarés décrivent le même nombre d'atomes lourds."""
    from rdkit import Chem

    residues = declaration["residues"]
    assert isinstance(residues, dict)
    for code, entry in sorted(residues.items()):
        molecule = Chem.MolFromSmiles(str(entry["smiles"]))
        assert molecule is not None, code
        assert molecule.GetNumAtoms() == len(entry["atom_names"]), code


def test_every_residue_declares_its_anchors(declaration: dict[str, object]) -> None:
    """Les atomes partants sont déclarés résidu par résidu, jamais lus dans la référence.

    Les lire dans le CCD rendrait circulaire la comparaison des atomes partants : la
    déclaration suivrait la référence au lieu de l'éprouver.
    """
    residues = declaration["residues"]
    assert isinstance(residues, dict)
    for code, entry in sorted(residues.items()):
        anchors = entry["anchors"]
        assert list(anchors) == ["N", "C"], code
        assert anchors["C"] == ["OXT", "HXT"], code
        # L'azote de la proline ne porte qu'un hydrogène, nommé `H` et non `H2`.
        assert anchors["N"] == (["H"] if code == "PRO" else ["H2"]), code


def test_a_ccd_component_is_read_as_it_stands() -> None:
    """ALA : treize atomes, aucune charge, et les trois atomes marqués partants."""
    component = etape_11a_fragments.CcdComponent(CCD / "ALA.cif")
    assert len(component.elements) == 13
    assert len(component.heavy) == 6
    assert set(component.charges.values()) == {0}
    assert component.leaving == {"OXT", "HXT", "H2"}
    assert component.bonds[frozenset(("C", "O"))] is BondOrder.DOUBLE
    assert component.aromatic == set()


def test_a_charged_ccd_component_keeps_its_charge() -> None:
    """HIS : le CCD déclare l'imidazolium, la charge est lue et jamais choisie."""
    component = etape_11a_fragments.CcdComponent(CCD / "HIS.cif")
    assert component.charges["ND1"] == 1
    assert sum(component.charges.values()) == 1


def _template(order: BondOrder) -> ResidueTemplate:
    """Fragment minimal, pour éprouver la comparaison sans lire de SMILES."""
    atoms = (
        TemplateAtom("N", "N"),
        TemplateAtom("CA", "C"),
        TemplateAtom("C", "C"),
        TemplateAtom("O", "O"),
    )
    bonds = (
        TemplateBond("N", "CA", BondOrder.SINGLE),
        TemplateBond("CA", "C", BondOrder.SINGLE),
        TemplateBond("C", "O", order),
    )
    return ResidueTemplate(
        code="XXX",
        label="fragment d'essai",
        atoms=atoms,
        bonds=bonds,
        anchors=(
            TemplateAnchor(AnchorSite.N, "N", ()),
            TemplateAnchor(AnchorSite.C, "C", ()),
        ),
        net_charge=0,
    )


def test_an_order_outside_an_aromatic_ring_is_a_gap() -> None:
    component = SimpleNamespace(
        elements={"N": "N", "CA": "C", "C": "C", "O": "O"},
        charges={"N": 0, "CA": 0, "C": 0, "O": 0},
        leaving=set(),
        bonds={
            frozenset(("N", "CA")): BondOrder.SINGLE,
            frozenset(("CA", "C")): BondOrder.SINGLE,
            frozenset(("C", "O")): BondOrder.DOUBLE,
        },
        aromatic=set(),
        ring_bonds=list,
    )
    identical = etape_11a_fragments._compare("XXX", _template(BondOrder.DOUBLE), component)
    assert identical["écarts"] == []
    differing = etape_11a_fragments._compare("XXX", _template(BondOrder.SINGLE), component)
    assert differing["écarts"] == ["C–O : ordre single lu, double au CCD (hors cycle aromatique)"]
    assert differing["équivalences_de_kekulé"] == []


def test_kekule_equivalence_accepts_the_tryptophan_case_and_refuses_a_missing_double() -> None:
    """La règle déclarée : même squelette, même nombre de doubles, une par atome au plus."""
    component = etape_11a_fragments.CcdComponent(CCD / "TRP.cif")
    rings = component.ring_bonds()
    indole = next(ring for ring in rings if frozenset(("CZ3", "CH2")) in ring)
    swapped = {
        frozenset(("CD2", "CE2")): BondOrder.SINGLE,
        frozenset(("CE2", "CZ2")): BondOrder.DOUBLE,
        frozenset(("CZ2", "CH2")): BondOrder.SINGLE,
        frozenset(("CH2", "CZ3")): BondOrder.DOUBLE,
        frozenset(("CZ3", "CE3")): BondOrder.SINGLE,
        frozenset(("CE3", "CD2")): BondOrder.DOUBLE,
    }
    read = dict(component.bonds)
    read.update(swapped)
    assert etape_11a_fragments._kekule_equivalent(_FakeTemplate(read), component, indole)
    missing = dict(read)
    missing[frozenset(("CE3", "CD2"))] = BondOrder.SINGLE
    assert not etape_11a_fragments._kekule_equivalent(_FakeTemplate(missing), component, indole)


def test_kekule_equivalence_refuses_a_reference_that_is_not_a_kekule_structure() -> None:
    """La règle vaut **des deux côtés** : une référence abîmée est un écart, pas une équivalence.

    Deux doubles sur un même atome de cycle ne sont pas une structure de Kekulé. Si la règle
    n'était appliquée qu'à la face lue, un tel cycle de référence serait absorbé comme une
    équivalence, puisque le nombre de doubles, lui, n'aurait pas changé.
    """
    component = etape_11a_fragments.CcdComponent(CCD / "TRP.cif")
    indole = next(ring for ring in component.ring_bonds() if frozenset(("CZ3", "CH2")) in ring)
    read = dict(component.bonds)
    # Référence abîmée : CD2 et CE3 portent chacun deux doubles, mais le cycle en compte
    # toujours trois. La face lue, elle, reste la structure alternée du CCD d'origine.
    component.bonds[frozenset(("CD2", "CE3"))] = BondOrder.DOUBLE
    component.bonds[frozenset(("CZ2", "CH2"))] = BondOrder.SINGLE
    doubles = [pair for pair in indole if component.bonds[pair] is BondOrder.DOUBLE]
    assert len(doubles) == len([pair for pair in indole if read[pair] is BondOrder.DOUBLE]) == 4
    assert not etape_11a_fragments._kekule_equivalent(_FakeTemplate(read), component, indole)


class _FakeTemplate:
    """Porte les seules liaisons lues, ce que `_kekule_equivalent` consulte."""

    def __init__(self, bonds: dict[frozenset[str], BondOrder]) -> None:
        self.bonds = tuple(TemplateBond(*sorted(pair), order) for pair, order in bonds.items())
