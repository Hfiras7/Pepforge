"""Chevauchements intrachaîne (module 5, M5.3) : `structure.clashes_intrachain`.

La table attendue (`validation/data/module05_overlaps_expected.yaml`) vient d'un calcul
indépendant du code de `src/` (hors construction). Chaque peptide de référence y est comparé
terme à terme : compte, paires, valeurs à 0,01 Å, séparation, pire paire. Règles arrêtées par
Firas le 4 décembre 2026 (Q-M5.3-1 à 8).
"""

from __future__ import annotations

import itertools
import pickle
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest
import yaml

from pepforge.build import PeptideBuilder, ResidueSite, peptide_builder
from pepforge.build.overlaps import OverlapPair, _Topology, steric_overlaps
from pepforge.build.rotamers import RotamerPolicy
from pepforge.checks import Status
from pepforge.config import PrepConfig
from pepforge.core import Link, LinkKind
from pepforge.core.structure import Atom
from pepforge.exceptions import BuildRefusedError, ReferenceDataError
from pepforge.io.sequence import parse_sequence
from pepforge.pipeline import HydrogenOutput, ProtonationStage, StageContext
from pepforge.pipeline.structure_checks import CLASHES_INTRACHAIN, clashes_intrachain
from pepforge.report.journal import Journal
from pepforge.residues.hydrogens import load_ccd_geometry, load_hydrogen_rules, residue_roles
from pepforge.residues.library import read_data_file
from pepforge.residues.steric import (
    STERIC_OVERLAP,
    load_steric_overlap,
    parse_steric_overlap,
)

EXPECTED_FILE = (
    Path(__file__).parent.parent / "validation" / "data" / "module05_overlaps_expected.yaml"
)
EXPECTED: dict[str, dict[str, Any]] = {
    case["case"]: case
    for case in yaml.safe_load(EXPECTED_FILE.read_text(encoding="utf-8"))["cases"]
}

# (séquence, pH, états imposés) : peptides de référence de validation/module05_builder.py.
REFERENCE = [
    ("H-GGG-OH", 7.4, {}),
    ("Ac-GGG-NH2", 7.4, {}),
    ("Ac-GGG-NHMe", 7.4, {}),
    ("Ac-KDEY-NH2", 7.4, {}),
    ("Ac-EEEE-NH2", 7.4, {}),
    ("H-GDG-OH", 2.0, {}),
    ("Ac-GHG-NH2", 5.0, {}),
    ("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}),
    ("H-CG-OH", 7.4, {}),
    ("H-CGC-OH", 7.4, {}),
    ("Ac-RGDS-NH2", 7.4, {}),
    ("H-RGDS-OH", 7.4, {}),
    ("Ac-ACTIG-NH2", 7.4, {}),
]
CONFORMATIONS = ("extended", "alpha_helix")
GPG_PUCKERS = ("UP", "DOWN")

ROTAMER_CAUSE = "χ du CCD idéal sans rotamère"
PROLINE_CAUSE = "MacArthur et Thornton 1991, J. Mol. Biol. 218, 397-412, p. 401, fig. 5"


RULE_WORDING_5R = (
    "règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), "
    "tolérance d'Open Babel (O'Boyle 2011)"
)
"""Libellé de la garde décidé par Firas (Q-M5R.0-6), recopié mot pour mot."""


def _slug(sequence: str, ph: float, protonation: dict[str, str], conformation: str) -> str:
    states = "_".join(protonation.values())
    return f"{sequence}_pH{ph}{'_' + states if states else ''}_{conformation}"


def _cases() -> Iterator[tuple[str, str, float, dict[str, str], str, dict[str, str] | None]]:
    for sequence, ph, protonation in REFERENCE:
        for conformation in CONFORMATIONS:
            yield (
                _slug(sequence, ph, protonation, conformation),
                sequence,
                ph,
                protonation,
                conformation,
                None,
            )
    for pucker in GPG_PUCKERS:
        yield (
            _slug("Ac-GPG-NH2", 7.4, {}, "alpha_helix") + f"_{pucker}",
            "Ac-GPG-NH2",
            7.4,
            {},
            "alpha_helix",
            {"PRO2": pucker},
        )


CASES = list(_cases())


def _build(
    sequence: str,
    ph: float,
    protonation: dict[str, str],
    conformation: str,
    puckers: dict[str, str] | None,
    journal: Journal | None = None,
) -> Any:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(
        config=PrepConfig(ph=ph, protonation=dict(protonation)), workdir=Path(".")
    )
    protonated = ProtonationStage().run(peptide, context)
    return PeptideBuilder(
        conformation, protonated, proline_puckers=puckers, rotamers=RotamerPolicy.ccd_ideal()
    ).construct(peptide, journal or Journal())


REFUSED_SINCE_5R = frozenset({"Ac-EEEE-NH2_pH7.4_extended"})
"""Cas construits en M5.3, refusés depuis 5R par la garde étendue aux H (Q-M5R.0-7)."""


def _build_without_guard(
    monkeypatch: pytest.MonkeyPatch, *args: Any
) -> tuple[Any, BuildRefusedError | None]:
    """Construit ; si la garde provisoire refuse, reconstruit sans elle (Q-M5.3-6)."""
    try:
        return _build(*args), None
    except BuildRefusedError as error:
        if error.refusal != "covalent_contact_possible":
            raise
        with monkeypatch.context() as patch:
            patch.setattr(peptide_builder, "contact_pairs", lambda *a, **k: [])
            patch.setattr(peptide_builder, "hydrogen_contact_pairs", lambda *a, **k: [])
            return _build(*args), error


def _key(pair: OverlapPair) -> tuple[frozenset[str], float, float, object, object]:
    bonds = "> 4" if pair.bonds is None else pair.bonds
    return (
        frozenset((pair.first, pair.second)),
        round(pair.overlap, 2),
        round(pair.distance, 2),
        bonds,
        pair.hydrogen_bond_limit,
    )


def _expected_key(entry: dict[str, Any]) -> tuple[frozenset[str], float, float, object, object]:
    return (
        frozenset(entry["pair"]),
        entry["overlap"],
        entry["distance"],
        entry["bonds"],
        entry["hydrogen_bond_limit"],
    )


# --- Table complète -------------------------------------------------------------------------


def test_the_table_covers_every_reference_case() -> None:
    assert sorted(EXPECTED) == sorted(case[0] for case in CASES)
    assert len(EXPECTED) == 28


@pytest.mark.parametrize(
    ("case", "sequence", "ph", "protonation", "conformation", "puckers"),
    CASES,
    ids=[c[0] for c in CASES],
)
def test_overlaps_match_the_independent_table(
    monkeypatch: pytest.MonkeyPatch,
    case: str,
    sequence: str,
    ph: float,
    protonation: dict[str, str],
    conformation: str,
    puckers: dict[str, str] | None,
) -> None:
    expected = EXPECTED[case]
    built, refusal = _build_without_guard(
        monkeypatch, sequence, ph, protonation, conformation, puckers
    )
    refused = expected["refused_today"] == "covalent_contact_possible"
    if case in REFUSED_SINCE_5R:
        # Q-M5R-5 et Q-M5R.0-7 : seul changement de 5R sur cette table, la garde étendue aux H
        # refuse ce cas (O–HG3 1,31 Å ≤ 1,42 Å) ; ses chevauchements restent ceux de la table.
        assert not refused
        refused = True
    assert (refusal is not None) == refused
    report = steric_overlaps(built.structure.atoms, built.sites, built.protonation)
    assert report.problems == ()
    assert len(report.serious) == expected["count"]
    assert sorted(map(_key, report.serious), key=repr) == sorted(
        map(_expected_key, expected["serious"]), key=repr
    )
    assert report.worst is not None
    assert _key(report.worst) == _expected_key(expected["worst"])
    assert all(p.overlap >= q.overlap for p, q in itertools.pairwise(report.serious))


@pytest.mark.parametrize(
    ("case", "sequence", "ph", "protonation", "conformation", "puckers"),
    CASES,
    ids=[c[0] for c in CASES],
)
def test_the_check_verdict_matches_the_table(
    monkeypatch: pytest.MonkeyPatch,
    case: str,
    sequence: str,
    ph: float,
    protonation: dict[str, str],
    conformation: str,
    puckers: dict[str, str] | None,
) -> None:
    expected = EXPECTED[case]
    built, _ = _build_without_guard(monkeypatch, sequence, ph, protonation, conformation, puckers)
    output = HydrogenOutput(built.structure, built.sites, built.placement, built.protonation)
    result = clashes_intrachain(output)
    assert result.check_id == CLASHES_INTRACHAIN
    assert result.status is (Status.FAIL if expected["status"] == "fail" else Status.PASS)
    assert result.details["chevauchements"] == str(expected["count"])
    if expected["status"] == "fail":
        cause = PROLINE_CAUSE if "GPG" in case else ROTAMER_CAUSE
        assert cause in expected["cause"]
        assert "étape 5R" in expected["cause"]
    else:
        assert "cause" not in expected


def test_no_reference_verdict_changes_between_the_two_readings_of_the_bound(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Q-M5.3-1 : ≥ 0,4 (Word p. 1718, Williams p. 6) contre > 0,4 (Chen p. 14, Williams
    p. 14). Les cas qui changeraient de verdict sont nommés ; aucun ne change."""
    changed = []
    for case, *args in CASES:
        built, _ = _build_without_guard(monkeypatch, *args)
        atoms, sites, protonation = built.structure.atoms, built.sites, built.protonation
        at_least = steric_overlaps(atoms, sites, protonation, comparison=">=")
        above = steric_overlaps(atoms, sites, protonation, comparison=">")
        assert len(above.serious) == EXPECTED[case]["count_strict"]
        if bool(at_least.serious) != bool(above.serious):
            changed.append(case)
    assert changed == [], f"verdict changé entre ≥ et > : {changed}"


def test_the_two_readings_differ_on_an_overlap_of_exactly_the_bound() -> None:
    rules = load_steric_overlap()
    built = _build("H-GGG-OH", 7.4, {}, "extended", None)
    atoms = built.structure.atoms
    worst = max(
        (
            p
            for p in _all_pairs(atoms, built.sites, built.protonation, rules)
            if p.hydrogen_bond_limit is None
        ),
        key=lambda p: p.overlap,
    )
    # Borne posée égale au chevauchement de la pire paire hors liaison H, limites des
    # liaisons H hors d'atteinte : seule la lecture « ≥ » compte cette paire.
    exact = dict(rules.__dict__)
    exact["serious_overlap"] = worst.overlap
    exact["hbond_limit"] = 9.0
    exact["salt_link_limit"] = 9.0
    exact_rules = type(rules)(**exact)
    at_least = steric_overlaps(
        atoms, built.sites, built.protonation, comparison=">=", rules=exact_rules
    )
    above = steric_overlaps(
        atoms, built.sites, built.protonation, comparison=">", rules=exact_rules
    )
    assert len(at_least.serious) == len(above.serious) + 1


# --- Règles particulières ------------------------------------------------------------------


def test_a_pair_four_bonds_apart_is_judged() -> None:
    """Q-M5.3-3 : « > 3 liaisons » uniforme ; GLY1:N–PRO2:CD (4 liaisons) est jugée."""
    built = _build("Ac-GPG-NH2", 7.4, {}, "alpha_helix", {"PRO2": "UP"})
    report = steric_overlaps(built.structure.atoms, built.sites, built.protonation)
    (pair,) = report.serious
    assert (pair.first, pair.second) == ("A:GLY1:N", "A:PRO2:CD")
    assert pair.bonds == 4
    assert round(pair.overlap, 2) == 0.49


def test_pairs_three_bonds_apart_are_never_judged() -> None:
    built = _build("Ac-GPG-NH2", 7.4, {}, "alpha_helix", {"PRO2": "UP"})
    atoms = built.structure.atoms
    rules = load_steric_overlap()
    topology = _Topology(
        atoms,
        built.sites,
        built.protonation,
        rules,
        load_hydrogen_rules(),
        load_ccd_geometry(),
    )
    names = [f"{a.residue_id.label()}:{a.name}" for a in atoms]
    ca = names.index("A:GLY1:CA")
    near = topology.separation(ca, 3)
    assert near[names.index("A:PRO2:CD")] == 3  # CA–C–N–CD
    labels = {
        frozenset((p.first, p.second))
        for p in _all_pairs(atoms, built.sites, built.protonation, rules)
    }
    assert frozenset(("A:GLY1:CA", "A:PRO2:CD")) not in labels


def _all_pairs(atoms: Any, sites: Any, protonation: Any, rules: Any) -> list[OverlapPair]:
    """Toutes les paires jugées, en abaissant la borne au plus bas (chevauchement > −100)."""
    low = dict(rules.__dict__)
    low["serious_overlap"] = -100.0
    low["hbond_limit"] = -100.0
    low["salt_link_limit"] = -100.0
    return list(steric_overlaps(atoms, sites, protonation, rules=type(rules)(**low)).serious)


def _limit(built: Any, first: str, second: str) -> float | None:
    atoms = built.structure.atoms
    topology = _Topology(
        atoms,
        built.sites,
        built.protonation,
        load_steric_overlap(),
        load_hydrogen_rules(),
        load_ccd_geometry(),
    )
    names = [f"{a.residue_id.label()}:{a.name}" for a in atoms]
    return topology.hydrogen_bond_limit(names.index(first), names.index(second))


def test_salt_link_and_other_hydrogen_bond_limits_follow_the_module_2_charges() -> None:
    """Q-M5.3-4 : 0,8 Å entre un H d'un groupe chargé + et un accepteur chargé −, 0,6 Å
    sinon ; jamais pour un H non polaire ni entre deux atomes lourds."""
    built = _build("Ac-KDEY-NH2", 7.4, {}, "alpha_helix", None)
    assert _limit(built, "A:LYS1:HZ1", "A:ASP2:OD1") == 0.8
    assert _limit(built, "A:ASP2:OD2", "A:LYS1:HZ2") == 0.8
    assert _limit(built, "A:LYS1:HZ1", "A:TYR4:OH") == 0.6
    assert _limit(built, "A:TYR4:HH", "A:ASP2:OD1") == 0.6
    assert _limit(built, "A:LYS1:H", "A:GLU3:OE1") == 0.6
    assert _limit(built, "A:LYS1:HA", "A:ASP2:OD1") is None  # CH non donneur (Word p. 1717)
    assert _limit(built, "A:LYS1:NZ", "A:ASP2:OD1") is None  # paire lourde : contact ordinaire
    neutral = _build("Ac-KDEY-NH2", 7.4, {"1": "lys_deprotonated"}, "alpha_helix", None)
    assert _limit(neutral, "A:LYS1:HZ1", "A:ASP2:OD1") == 0.6


def test_histidine_acceptors_follow_the_protonation_state() -> None:
    epsilon = _build("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}, "extended", None)
    assert _limit(epsilon, "A:GLY3:H", "A:HIS2:ND1") == 0.6
    assert _limit(epsilon, "A:GLY3:H", "A:HIS2:NE2") is None
    delta = _build("Ac-GHG-NH2", 7.4, {"2": "his_delta"}, "extended", None)
    assert _limit(delta, "A:GLY3:H", "A:HIS2:ND1") is None
    assert _limit(delta, "A:GLY3:H", "A:HIS2:NE2") == 0.6
    charged = _build("Ac-GHG-NH2", 5.0, {}, "extended", None)
    assert _limit(charged, "A:GLY3:H", "A:HIS2:ND1") is None


def test_radius_classes_follow_the_data() -> None:
    built = _build("Ac-KDEY-NH2", 7.4, {}, "alpha_helix", None)
    atoms = built.structure.atoms
    topology = _Topology(
        atoms,
        built.sites,
        built.protonation,
        load_steric_overlap(),
        load_hydrogen_rules(),
        load_ccd_geometry(),
    )
    classes = {
        f"{a.residue_id.label()}:{a.name}": topology.radius_class[i] for i, a in enumerate(atoms)
    }
    assert classes["A:TYR4:CD1"] == "C_aromatic"
    assert classes["A:TYR4:HD1"] == "H_aromatic"
    assert classes["A:TYR4:HH"] == "H_polar"
    assert classes["A:LYS1:H"] == "H_polar"
    assert classes["A:LYS1:HA"] == "H"
    assert classes["A:LYS1:C"] == "C"  # carbonyle : rayon « C » (Williams p. 60)
    assert classes["A:LYS1:CA"] == "C"
    cys = _build("H-CG-OH", 7.4, {}, "extended", None)
    cys_atoms = cys.structure.atoms
    topology = _Topology(
        cys_atoms,
        cys.sites,
        cys.protonation,
        load_steric_overlap(),
        load_hydrogen_rules(),
        load_ccd_geometry(),
    )
    index = [f"{a.residue_id.label()}:{a.name}" for a in cys_atoms].index("A:CYS1:HG")
    assert topology.radius_class[index] == "H_polar"  # code de reduce, StdResH.cpp l. 408


# --- Topologie incomplète et données ------------------------------------------------------


def _output(built: Any, atoms: list[Atom]) -> HydrogenOutput:
    structure = built.structure.__class__(
        atoms=atoms, peptide=built.structure.peptide, source="test"
    )
    return HydrogenOutput(structure, built.sites, built.placement, built.protonation)


def test_an_unknown_atom_fails_the_check_and_is_named() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "CA")
    atoms.append(type(base)(**{**base.__dict__, "name": "CB", "serial": 999}))
    result = clashes_intrachain(_output(built, atoms))
    assert result.status is Status.FAIL
    assert "A:GLY2:CB : atome hors du CCD versionné" in result.message


def test_a_hydrogen_without_its_parent_fails_the_check() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = [
        a for a in built.structure.atoms if not (a.residue_id.label() == "A:GLY2" and a.name == "N")
    ]
    result = clashes_intrachain(_output(built, atoms))
    assert result.status is Status.FAIL
    assert "A:GLY2:H : porteur absent" in result.message
    assert "A:GLY1–A:GLY2 : liaison peptidique sans C ou sans N" in result.message


def test_an_unexpected_hydrogen_fails_the_check() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "HA2")
    atoms.append(type(base)(**{**base.__dict__, "name": "HX", "serial": 998}))
    result = clashes_intrachain(_output(built, atoms))
    assert result.status is Status.FAIL
    assert "A:GLY2:HX : hydrogène non attendu" in result.message


def test_atoms_outside_the_peptide_are_reported_and_not_judged() -> None:
    """Revue de code (M5.3) : eau, ions, ligands et autres chaînes ne sont pas des atomes
    de la chaîne ; ils sont nommés dans le résultat, jamais jugés ici ni ignorés en silence.
    Un ion sans rayon ne fait donc pas échouer le calcul."""
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "CA")
    water = type(base)(
        **{
            **base.__dict__,
            "chain_id": "W",
            "residue_name": "HOH",
            "residue_number": 101,
            "name": "O",
            "element": "O",
            "serial": 997,
        }
    )
    ion = type(base)(
        **{
            **base.__dict__,
            "residue_name": "ZN",
            "residue_number": 50,
            "name": "ZN",
            "element": "ZN",
            "serial": 996,
        }
    )
    reference = clashes_intrachain(_output(built, list(atoms)))
    result = clashes_intrachain(_output(built, [*atoms, water, ion]))
    assert result.status is reference.status is Status.PASS
    assert result.details["paires_jugées"] == reference.details["paires_jugées"]
    assert result.details["hors_du_peptide"].startswith("2 atome(s) hors du peptide")
    assert "A:ZN50, W:HOH101" in result.details["hors_du_peptide"]
    assert "A:ZN50, W:HOH101" in result.message
    assert reference.details["hors_du_peptide"] == "aucun"


def test_a_residue_outside_the_sites_is_a_topology_problem_of_the_computation() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "CA")
    atoms.append(type(base)(**{**base.__dict__, "residue_number": 50, "serial": 995}))
    report = steric_overlaps(atoms, built.sites, built.protonation)
    assert "A:GLY50 : résidu hors des sites du peptide" in report.problems


def test_the_pass_message_names_the_worst_pair_and_the_limitation() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    output = HydrogenOutput(built.structure, built.sites, built.placement, built.protonation)
    result = clashes_intrachain(output)
    assert result.status is Status.PASS
    assert "pire paire A:ACE0:O–A:GLY1:C : 0.08 Å" in result.message
    assert "OneDotEach" in result.message
    assert "OneDotEach" in result.details["limitation"]
    assert "faces des cycles aromatiques" in result.details["limitation"]
    assert "Williams et al. 2018" in result.details["rayons"]
    assert result.details["borne"].startswith(">= 0.4 Å ; Word 1999a p. 1718")
    assert "Chen 2010 p. 14" in result.details["incohérence_des_sources"]
    assert "Word 1999a, tableau 1" in result.details["écarts_des_rayons"]
    assert "manuscrit p. 22" in result.details["écarts_des_rayons"]


def _assert_refused(data: dict[str, Any], expected: str) -> None:
    """Refus nommé attendu : toute autre issue (aucune erreur, exception Python non nommée)
    est un échec d'assertion."""
    try:
        parse_steric_overlap(data)
    except ReferenceDataError as error:
        assert expected in str(error), str(error)
    except Exception as error:  # une exception non nommée est le défaut visé
        raise AssertionError(f"exception non nommée {type(error).__name__} : {error}") from None
    else:
        raise AssertionError(f"données acceptées sans {expected}")


def test_missing_or_invalid_data_are_refused_by_name() -> None:
    data = read_data_file(STERIC_OVERLAP)
    parse_steric_overlap(data)
    for key in ("radii_source", "overlap_rule", "aromatic_rule", "polar_hydrogen_source"):
        _assert_refused({k: v for k, v in data.items() if k != key}, key)
    radii = {k: v for k, v in data["radii"].items() if k != "C_aromatic"}
    _assert_refused({**data, "radii": radii}, "C_aromatic")
    _assert_refused(
        {**data, "serious_overlap": {**data["serious_overlap"], "comparison": "=="}},
        "comparison",
    )
    _assert_refused({**data, "excluded_bond_separation": "3"}, "excluded_bond_separation")
    _assert_refused({**data, "radii": {**data["radii"], "O": 0}}, "nul ou négatif")
    hbond = {k: v for k, v in data["hydrogen_bond"].items() if k != "charged_group_atoms"}
    _assert_refused({**data, "hydrogen_bond": hbond}, "charged_group_atoms")
    _assert_refused({**data, "serious_overlap": 0.4}, "serious_overlap absent ou mal formé")
    _assert_refused({**data, "hydrogen_bond": [0.6]}, "hydrogen_bond absent ou mal formé")
    _assert_refused(
        {**data, "hydrogen_bond": {**data["hydrogen_bond"], "salt_link_limit": 0.5}},
        "salt_link_limit (0.5) inférieure à limit (0.6)",
    )


def test_the_data_carry_the_values_read() -> None:
    rules = load_steric_overlap()
    assert dict(rules.radii) == {
        "H": 1.17,
        "H_aromatic": 1.00,
        "H_polar": 1.00,
        "C": 1.70,
        "C_aromatic": 1.75,
        "N": 1.55,
        "O": 1.40,
        "P": 1.80,
        "S": 1.80,
        "SE": 1.90,
    }
    assert (rules.serious_overlap, rules.serious_comparison) == (0.4, ">=")
    assert rules.excluded_bond_separation == 3
    assert (rules.hbond_limit, rules.salt_link_limit, rules.hbond_comparison) == (0.6, 0.8, ">")
    assert rules.carbonyl_carbon == "C"
    assert "79e2c2a69be8fb9461f117a46485bd0b195c0a5c4e6b44d80fab43156d3b1719" in rules.radii_source


def test_an_unknown_comparison_is_refused() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    with pytest.raises(ReferenceDataError, match="comparaison"):
        steric_overlaps(built.structure.atoms, built.sites, built.protonation, comparison="==")


def test_a_failed_computation_is_a_named_fail_of_the_check(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    output = HydrogenOutput(built.structure, built.sites, built.placement, built.protonation)
    rules = load_steric_overlap()
    broken = dict(rules.__dict__)
    broken["radii"] = {k: v for k, v in rules.radii.items() if k != "N"}
    monkeypatch.setattr(
        "pepforge.build.overlaps.load_steric_overlap", lambda: type(rules)(**broken)
    )
    try:
        result = clashes_intrachain(output)
    except Exception as error:  # une erreur qui s’échappe est le défaut visé
        raise AssertionError(f"le contrôle laisse échapper {type(error).__name__}") from None
    assert result.status is Status.FAIL
    assert result.message.startswith("chevauchements non calculés : ReferenceDataError")


# --- Refus de la garde provisoire (Q-M5.3-6) -------------------------------------------------


REFUSED = [case for case in CASES if EXPECTED[case[0]]["refused_today"]]


def test_six_extended_peptides_are_refused_by_the_guard() -> None:
    assert len(REFUSED) == 6
    assert all(case[4] == "extended" for case in REFUSED)


@pytest.mark.parametrize(
    ("case", "sequence", "ph", "protonation", "conformation", "puckers"),
    REFUSED,
    ids=[c[0] for c in REFUSED],
)
def test_each_refusal_reports_the_overlaps_found_without_the_guard(
    case: str,
    sequence: str,
    ph: float,
    protonation: dict[str, str],
    conformation: str,
    puckers: dict[str, str] | None,
) -> None:
    expected = EXPECTED[case]
    journal = Journal()
    with pytest.raises(BuildRefusedError) as raised:
        _build(sequence, ph, protonation, conformation, puckers, journal)
    error = raised.value
    assert error.refusal == "covalent_contact_possible"
    assert len(error.overlaps) == expected["count"] > 0
    message = str(error)
    assert RULE_WORDING_5R in message
    assert (
        f"{expected['count']} chevauchement(s) que structure.clashes_intrachain aurait "
        "trouvé(s) sans la garde" in message
    )
    worst = expected["serious"][0]
    assert message.count(f"{worst['pair'][0]}–{worst['pair'][1]} : {worst['overlap']:.2f} Å") == 1
    entry = next(e for e in journal.entries if e.action == "build_refused")
    assert entry.parameters["overlaps_without_guard"] == list(error.overlaps)
    restored = pickle.loads(pickle.dumps(error))
    assert (restored.refusal, restored.overlaps) == (error.refusal, error.overlaps)


def test_a_failure_of_the_overlap_report_is_written_in_the_refusal(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def broken(*args: Any, **kwargs: Any) -> Any:
        raise ReferenceDataError("données absentes")

    monkeypatch.setattr(peptide_builder, "steric_overlaps", broken)
    with pytest.raises(BuildRefusedError) as raised:
        _build("H-GDG-OH", 2.0, {}, "extended", None)
    assert "chevauchements non calculés (ReferenceDataError : données absentes)" in str(
        raised.value
    )
    assert raised.value.overlaps == ()


def test_an_unnamed_failure_of_the_diagnostic_keeps_the_named_refusal(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Revue de code (M5.3) : le calcul sans garde n'est qu'un diagnostic ; même une
    exception Python non nommée laisse le refus nommé covalent_contact_possible."""

    def broken(*args: Any, **kwargs: Any) -> Any:
        raise IndexError("indice hors limites")

    monkeypatch.setattr(peptide_builder, "steric_overlaps", broken)
    journal = Journal()
    try:
        _build("H-GDG-OH", 2.0, {}, "extended", None, journal)
    except BuildRefusedError as error:
        assert error.refusal == "covalent_contact_possible"
        assert "chevauchements non calculés (IndexError : indice hors limites)" in str(error)
    except Exception as error:  # l'exception non nommée qui s'échappe est le défaut visé
        raise AssertionError(f"exception non nommée {type(error).__name__}") from None
    else:
        raise AssertionError("construit malgré le contact")
    assert any(e.action == "build_refused" for e in journal.entries)


def test_a_duplicated_atom_fails_the_check() -> None:
    built = _build("Ac-GGG-NH2", 7.4, {}, "alpha_helix", None)
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "CA")
    atoms.append(type(base)(**{**base.__dict__, "serial": 996}))
    result = clashes_intrachain(_output(built, atoms))
    assert result.status is Status.FAIL
    assert "A:GLY2:CA : atome en double" in result.message


def test_a_disulfide_bridge_is_a_bond_of_the_topology() -> None:
    """Pont déclaré (le constructeur le refuse, un fichier peut le porter) : SG–SG est une
    liaison, les paires à trois liaisons ou moins autour du pont sont exclues."""
    built = _build("H-CGC-OH", 7.4, {}, "alpha_helix", None)
    peptide = parse_sequence("H-CGC-OH", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 1, 3)
    )
    context = StageContext(config=PrepConfig(ph=7.4), workdir=Path("."))
    bridged = ProtonationStage().run(peptide, context)
    roles = residue_roles(bridged)
    sites = tuple(
        ResidueSite(site.label, role, site.previous)
        for site, role in zip(built.sites, roles, strict=True)
    )
    atoms = [a for a in built.structure.atoms if a.name != "HG"]
    topology = _Topology(
        atoms, sites, bridged, load_steric_overlap(), load_hydrogen_rules(), load_ccd_geometry()
    )
    assert topology.problems == []
    names = [f"{a.residue_id.label()}:{a.name}" for a in atoms]
    sg1, sg3 = names.index("A:CYS1:SG"), names.index("A:CYS3:SG")
    assert topology.separation(sg1, 3).get(sg3) == 1
    assert topology.separation(names.index("A:CYS1:CB"), 3).get(sg3) == 2


def test_carbonyl_carbons_get_the_class_named_by_the_data() -> None:
    """Le C carbonyle prend la classe de `carbonyl_carbon` (« C » dans les données) : un C
    lié à un O sans H dont il est le seul voisin ; jamais un C lié à un hydroxyle."""
    rules = load_steric_overlap()
    changed = type(rules)(**{**rules.__dict__, "carbonyl_carbon": "C_aromatic"})
    built = _build("Ac-RGDS-NH2", 7.4, {}, "alpha_helix", None)
    atoms = built.structure.atoms
    topology = _Topology(
        atoms, built.sites, built.protonation, changed, load_hydrogen_rules(), load_ccd_geometry()
    )
    classes = {
        f"{a.residue_id.label()}:{a.name}": topology.radius_class[i] for i, a in enumerate(atoms)
    }
    assert classes["A:GLY2:C"] == "C_aromatic"
    assert classes["A:ASP3:CG"] == "C_aromatic"  # carboxylate
    assert classes["A:SER4:CB"] == "C"  # lié à OG, qui porte HG
    assert classes["A:ACE0:CH3"] == "C"


def test_the_salt_link_limit_needs_a_negative_acceptor_and_a_positive_donor() -> None:
    built = _build("Ac-KDEY-NH2", 7.4, {}, "alpha_helix", None)
    atoms = built.structure.atoms
    topology = _Topology(
        atoms,
        built.sites,
        built.protonation,
        load_steric_overlap(),
        load_hydrogen_rules(),
        load_ccd_geometry(),
    )
    names = [f"{a.residue_id.label()}:{a.name}" for a in atoms]
    hz1, od1 = names.index("A:LYS1:HZ1"), names.index("A:ASP2:OD1")
    assert topology.hydrogen_bond_limit(hz1, od1) == 0.8
    topology.charge[od1] = 1  # accepteur chargé + : pas un pont salin
    assert topology.hydrogen_bond_limit(hz1, od1) == 0.6
    topology.charge[od1] = -1
    topology.charge[names.index("A:LYS1:NZ")] = -1  # donneur chargé − : pas un pont salin
    assert topology.hydrogen_bond_limit(hz1, od1) == 0.6
