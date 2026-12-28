"""Validation de l'étape 11A (M11A.2) : sa base de comparaison et sa règle d'équivalence.

Le script `validation/etape_11a_fragments.py` lit les vingt acides aminés standards comme
fragments et les compare aux composants du CCD versionnés, sur la topologie et les étiquettes
CIP. Ces tests
figent ce dont son verdict dépend, parce qu'un critère de comparaison qui se relâche en
silence rendrait le verdict muet :

- la déclaration porte bien les vingt standards, et ses SMILES décrivent le bon nombre
  d'atomes lourds (la base est déclarée avant la comparaison, pas ajustée après) ;
- la lecture d'un composant du CCD rend les atomes, les charges et les atomes partants tels
  quels ;
- un ordre de liaison qui diffère **hors** d'un cycle aromatique est un écart ;
- la règle d'équivalence de Kekulé accepte l'échange de doubles d'un même cycle (le cas réel
  du TRP), refuse un cycle auquel il manque une double (le défaut D6 de la campagne), refuse
  une référence qui n'est plus une structure de Kekulé, et refuse un appariement de même
  taille qui laisse un **autre** atome non couvert ;
- le **compte** des appariements que l'indole admet est mesuré ici, et non supposé : onze, dont
  deux seulement décrivent le tryptophane (instruction du 28 décembre 2026) ;
- la comparaison des étiquettes CIP **porte verdict** : accord, désaccord nommé, cas de la
  glycine, et prémisse de constitution identique (arbitrage du 27 décembre 2026).
"""

from __future__ import annotations

import itertools
import sys
from collections import Counter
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


def test_a_leaving_atom_mark_is_a_gap_but_not_a_gap_of_constitution() -> None:
    """La prémisse du verdict CIP ne compte que les écarts qui changent les priorités.

    Une marque d'atome partant qui diffère est un écart réel, mais elle ne change ni les
    atomes, ni les liaisons, ni les charges : la constitution reste la même, donc les
    priorités aussi, et dire « la constitution diffère » serait une cause fausse
    (revue n° 29, constat 2).
    """
    component = SimpleNamespace(
        elements={"N": "N", "CA": "C", "C": "C", "O": "O"},
        charges={"N": 0, "CA": 0, "C": 0, "O": 0},
        leaving={"O"},
        bonds={
            frozenset(("N", "CA")): BondOrder.SINGLE,
            frozenset(("CA", "C")): BondOrder.SINGLE,
            frozenset(("C", "O")): BondOrder.DOUBLE,
        },
        aromatic=set(),
        ring_bonds=list,
    )
    outcome = etape_11a_fragments._compare("XXX", _template(BondOrder.DOUBLE), component)
    assert outcome["écarts"] == ["atomes partants déclarés [], marqués partants au CCD ['O']"]
    assert outcome["écarts_de_constitution"] == []
    differing = etape_11a_fragments._compare("XXX", _template(BondOrder.SINGLE), component)
    assert len(differing["écarts"]) == 2
    assert differing["écarts_de_constitution"] == [
        "C–O : ordre single lu, double au CCD (hors cycle aromatique)"
    ]


def test_an_unreadable_declared_smiles_is_a_named_failure() -> None:
    """Jamais de dictionnaire vide, qui se lirait « aucun centre » et ferait passer GLY."""
    with pytest.raises(ValueError, match="SMILES déclaré illisible"):
        etape_11a_fragments._cip_labels("N[C@@H](C)C(=O)O)", ("N", "CA", "CB", "C", "O", "OXT"))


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


def test_kekule_equivalence_refuses_another_uncovered_atom() -> None:
    """Même nombre de doubles, une par atome au plus, mais l'atome découvert change.

    L'indole porte neuf atomes : aucun appariement ne les couvre tous, et il en reste toujours
    un sans double. Le CCD et RDKit laissent tous deux `NE1`. Un appariement de même taille
    qui laisserait `CE2` à la place décrirait une autre molécule, pas une autre écriture de la
    même : sans la condition des atomes non couverts, la règle l'absorberait en silence.
    """
    component = etape_11a_fragments.CcdComponent(CCD / "TRP.cif")
    indole = next(ring for ring in component.ring_bonds() if frozenset(("CZ3", "CH2")) in ring)
    read = dict(component.bonds)
    for pair in indole:
        read[pair] = BondOrder.SINGLE
    for first, second in (("CD1", "NE1"), ("CD2", "CG"), ("CE3", "CZ3"), ("CH2", "CZ2")):
        read[frozenset((first, second))] = BondOrder.DOUBLE
    doubles = [pair for pair in indole if read[pair] is BondOrder.DOUBLE]
    reference = [pair for pair in indole if component.bonds[pair] is BondOrder.DOUBLE]
    assert len(doubles) == len(reference) == 4
    covered = {name for pair in doubles for name in pair}
    assert {name for pair in indole for name in pair} - covered == {"CE2"}
    assert not etape_11a_fragments._kekule_equivalent(_FakeTemplate(read), component, indole)


def test_the_indole_admits_eleven_pairings_and_only_two_are_tryptophan(
    declaration: dict[str, object],
) -> None:
    """Combien d'écritures l'ancienne règle admettait-elle ? Le compte est **mesuré** ici.

    Sur le système aromatique du TRP lu dans le CCD — neuf atomes, dix liaisons —, on énumère
    tous les appariements de quatre doubles sans atome commun. Il y en a **onze**, et l'atome
    découvert tombe sur **les neuf atomes** : `CG` et `NE1` deux fois chacun, les sept autres
    une fois. Seuls les **deux** qui laissent `NE1` décrivent le tryptophane, et ce sont
    exactement les deux faces comparées, celle du CCD et celle de RDKit. Sans la condition des
    atomes non couverts, la règle admettait les onze ; ce test fige la mesure écrite au bilan,
    au plan et dans `ARCHITECTURE.md` (instruction du 28 décembre 2026).
    """
    from pepforge.io.fragment import FragmentFormat, read_fragment

    component = etape_11a_fragments.CcdComponent(CCD / "TRP.cif")
    indole = next(ring for ring in component.ring_bonds() if frozenset(("CZ3", "CH2")) in ring)
    atoms = {name for pair in indole for name in pair}
    assert (len(atoms), len(indole)) == (9, 10)

    def uncovered_atom(combo: tuple[frozenset[str], ...]) -> str:
        """Un appariement de quatre doubles couvre huit atomes : il en reste exactement un."""
        rest = atoms - {name for pair in combo for name in pair}
        assert len(rest) == 1, rest
        return next(iter(rest))

    pairings = [
        combo
        for combo in itertools.combinations(sorted(indole, key=sorted), 4)
        if len({name for pair in combo for name in pair}) == 8
    ]
    assert len(pairings) == 11
    assert Counter(uncovered_atom(combo) for combo in pairings) == Counter(
        {"CG": 2, "NE1": 2, "CD1": 1, "CD2": 1, "CE2": 1, "CE3": 1, "CH2": 1, "CZ2": 1, "CZ3": 1}
    )

    # Les deux faces réellement comparées sont deux des onze, et ce sont celles qui laissent
    # `NE1` : elles ne partagent que la double `CD1=CG` et placent autrement les trois doubles
    # du cycle à six atomes, dont les six liaisons échangent donc toutes leur ordre.
    residues = declaration["residues"]
    assert isinstance(residues, dict)
    reading = read_fragment(
        str(residues["TRP"]["smiles"]),
        etape_11a_fragments._declaration("TRP", residues["TRP"], component),
        FragmentFormat.SMILES,
    )
    read = {bond.pair: bond.order for bond in reading.template.bonds}
    faces = {
        frozenset(pair for pair in indole if component.bonds[pair] is BondOrder.DOUBLE),
        frozenset(pair for pair in indole if read.get(pair) is BondOrder.DOUBLE),
    }
    leaving_ne1 = {frozenset(combo) for combo in pairings if uncovered_atom(combo) == "NE1"}
    assert len(leaving_ne1) == 2
    # Que les deux faces soient distinctes tient à la kékulisation que RDKit choisit pour le
    # SMILES déclaré (cycle écrit en minuscules), donc à sa version. C'est le fait qu'énonce le
    # bilan — « un seul résidu diffère par sa structure de Kekulé » —, et il est figé ici avec
    # son message : une version de la plage qui choisirait la structure du CCD ferait échouer ce
    # test en le disant, alors que la validation rendrait toujours 60/60 (revue n° 30).
    assert len(faces) == 2, (
        "RDKit a choisi la structure de Kekulé du CCD : le TRP ne diffère plus de la "
        "référence, le bilan et le résultat sont à relire — aucun verdict de la validation "
        "ne bouge pour autant"
    )
    assert faces == leaving_ne1
    # Les neuf autres placent toutes une double sur `NE1`, l'azote qui porte `HE1` au CCD.
    assert component.hydrogens_by_carrier()["NE1"] == ("HE1",)
    assert all(
        any("NE1" in pair for pair in combo)
        for combo in pairings
        if frozenset(combo) not in leaving_ne1
    )


def test_the_declared_basis_names_the_cip_labels() -> None:
    """La clé `basis` du résultat dit ce qui est réellement comparé.

    C'est la base de comparaison déclarée avant toute mesure, et c'était le seul critère du
    script qu'aucun test ne figeait : la clause « topologie seule » y a survécu à l'arbitrage
    qui a fait des étiquettes CIP un verdict, si bien qu'un lecteur du seul résultat lisait
    « topologie seule » à côté de soixante contrôles (instruction du 28 décembre 2026, revue
    n° 30, constat 3). La comparaison avec le résultat versionné est l'essentiel : changer la
    base sans relancer la validation fait échouer ce test.
    """
    basis = etape_11a_fragments.BASIS
    assert "topologie seule" not in basis
    assert "étiquettes CIP" in basis
    assert "pdbx_stereo_config" in basis
    result = yaml.safe_load(
        (VALIDATION / "results" / "etape_11a_fragments.yaml").read_text(encoding="utf-8")
    )
    assert result["basis"] == basis


def _ccd_with_stereo(stereo: dict[str, str]) -> SimpleNamespace:
    return SimpleNamespace(stereo_config=stereo)


def test_the_cip_comparison_carries_a_verdict() -> None:
    """Une étiquette qui diffère du CCD est un échec nommé, pas une note."""
    verdict = etape_11a_fragments._cip_verdict({"CA": "R"}, _ccd_with_stereo({"CA": "S"}), True)
    assert verdict["ok"] is False
    assert verdict["écarts"] == ["CA : R sur le SMILES déclaré, S au CCD"]
    agreed = etape_11a_fragments._cip_verdict({"CA": "S"}, _ccd_with_stereo({"CA": "S"}), True)
    assert agreed["ok"] is True
    assert agreed["observé"] == "accord sur CA S"


def test_a_centre_on_one_side_only_is_a_named_gap() -> None:
    absent = etape_11a_fragments._cip_verdict({}, _ccd_with_stereo({"CB": "R"}), True)
    assert absent["ok"] is False
    assert absent["écarts"] == ["CB : aucun centre sur le SMILES déclaré, R au CCD"]
    extra = etape_11a_fragments._cip_verdict({"CB": "R"}, _ccd_with_stereo({}), True)
    assert extra["ok"] is False
    assert extra["écarts"] == ["CB : R sur le SMILES déclaré, aucun centre au CCD"]


def test_glycine_is_judged_by_the_absence_of_a_centre_on_both_faces() -> None:
    """Le contrôle de la glycine : aucune des deux faces ne déclare de centre."""
    verdict = etape_11a_fragments._cip_verdict({}, _ccd_with_stereo({}), True)
    assert verdict["ok"] is True
    assert verdict["observé"] == "aucun centre sur le SMILES déclaré, aucun au CCD"


def test_the_cip_verdict_refuses_to_conclude_without_its_premise() -> None:
    """Constitution différente : les priorités ne sont plus les mêmes, donc aucune conclusion.

    Le contrôle échoue alors **sur sa prémisse** et le dit ; il ne rend jamais un accord qui
    ne voudrait rien dire (borne (b) de la docstring du script).
    """
    verdict = etape_11a_fragments._cip_verdict({"CA": "S"}, _ccd_with_stereo({"CA": "S"}), False)
    assert verdict["ok"] is False
    assert verdict["écarts"] == []
    assert "prémisse non établie" in str(verdict["observé"])


def test_a_disagreement_is_only_claimed_when_its_premise_holds() -> None:
    """Liste affichée : un résidu de constitution différente n'y figure pas (borne (b))."""
    judged = {
        "code": "ALA",
        "étiquettes_cip": etape_11a_fragments._cip_verdict(
            {"CA": "R"}, _ccd_with_stereo({"CA": "S"}), True
        ),
    }
    unjudged = {
        "code": "SER",
        "étiquettes_cip": etape_11a_fragments._cip_verdict(
            {"CA": "R"}, _ccd_with_stereo({"CA": "S"}), False
        ),
    }
    assert etape_11a_fragments._cip_disagreements([judged, unjudged]) == ["ALA"]
    assert unjudged["étiquettes_cip"]["ok"] is False


class _FakeTemplate:
    """Porte les seules liaisons lues, ce que `_kekule_equivalent` consulte."""

    def __init__(self, bonds: dict[frozenset[str], BondOrder]) -> None:
        self.bonds = tuple(TemplateBond(*sorted(pair), order) for pair, order in bonds.items())
