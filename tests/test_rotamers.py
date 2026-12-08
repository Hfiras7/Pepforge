"""Étape 5R, M5R.1 : bibliothèque Top8000, politique de rotamères et garde étendue aux H.

Décisions de Firas : cadrage 5R (7 décembre 2026, Q-M5R-1 à 10), M5R.0 (8 décembre 2026,
Q-M5R.0-1 à 8) et Q-M5R.0-5 (8 décembre 2026, 1 h 33 UTC : refus d'ILE4 mt accepté avec
χ1 = −63° tel que publié, sans ajustement, sans repli, sans tolérance ajoutée).
"""

from __future__ import annotations

import dataclasses
import json
import math
import re
from pathlib import Path
from typing import Any

import pytest
import yaml

from pepforge.build import PeptideBuilder, peptide_builder
from pepforge.build.overlaps import OverlapJudge, load_steric_overlap, steric_overlaps
from pepforge.build.rotamers import (
    NO_ROTAMER_REFUSAL,
    ROTAMER_LIMITATION,
    ROTATABLE_GROUPS_LIMITATION,
    RotamerPolicy,
    SideChainRotor,
    dihedral,
)
from pepforge.config import PrepConfig
from pepforge.exceptions import (
    BuildRefusedError,
    ConfigurationError,
    ReferenceDataError,
    StructureError,
)
from pepforge.io.sequence import parse_sequence
from pepforge.pipeline import ProtonationStage, StageContext
from pepforge.report.journal import Journal
from pepforge.residues import rotamers as residue_rotamers
from pepforge.residues.rotamers import RotamerLibrary, load_rotamer_library

HELIX = "alpha_helix"
EXTENDED = "extended"
ACTIG_HELIX = {"CYS2": "m", "THR3": "m", "ILE4": "mt"}

# Q-M5R.0-5 : tableau χ1 → chevauchement ILE4 C–HG23 donné à Firas le 8 décembre 2026
# (χ2 = 169° publié inchangé ; seul χ1 varie, pour ce test seulement), en valeurs non
# arrondies. À −63,5°, 0,408455 Å, soit 0,408 au millième : le « 0,409 » du message à Firas
# est une erreur d'arrondi, signalée au bilan.
ILE4_CHI1_SCAN = [
    (-64.0, 0.414028),
    (-63.5, 0.408455),
    (-63.0, 0.402812),
    (-62.75, 0.399965),
    (-62.5, 0.397101),
    (-62.0, 0.391321),
]
ILE4_MT_OVERLAP = 0.40281
"""Valeur non arrondie remise à Firas (0,40281 Å), figée ici : un changement de rayons, de
seuil ou de géométrie la fait échouer."""

# Forme `rule` : les six refus attendus par la table de M5R.0 (Q-M5R.0-4 : cinq en forme
# étendue, attendus ; ACTIG hélice : Q-M5R.0-5), avec le résidu nommé par le refus.
RULE_REFUSED = {
    ("Ac-KDEY-NH2", EXTENDED): "ASP2",
    ("H-GDG-OH", EXTENDED): "ASP2",
    ("Ac-RGDS-NH2", EXTENDED): "ASP3",
    ("H-RGDS-OH", EXTENDED): "ASP3",
    ("Ac-ACTIG-NH2", EXTENDED): "THR3",
    ("Ac-ACTIG-NH2", HELIX): "ILE4",
}
RULE_PH = {"H-GDG-OH": 2.0}


def _protonate(sequence: str, ph: float = 7.4) -> tuple[Any, Any]:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(config=PrepConfig(ph=ph, protonation={}), workdir=Path("."))
    return peptide, ProtonationStage().run(peptide, context)


def _construct(
    sequence: str,
    conformation: str,
    policy: RotamerPolicy,
    *,
    ph: float = 7.4,
    library: RotamerLibrary | None = None,
    journal: Journal | None = None,
) -> Any:
    peptide, protonation = _protonate(sequence, ph)
    builder = PeptideBuilder(conformation, protonation, rotamers=policy, rotamer_library=library)
    return builder.construct(peptide, journal if journal is not None else Journal())


def _with_chi(library: RotamerLibrary, comp_id: str, name: str, chi: tuple[float, ...]) -> Any:
    """Copie de la bibliothèque où un rotamère porte d'autres χ (tests seulement)."""
    entry = library.get(comp_id)
    assert entry is not None
    rotamers = tuple(
        dataclasses.replace(r, chi=chi) if r.name == name else r for r in entry.rotamers
    )
    residues = dict(library.residues)
    residues[comp_id] = dataclasses.replace(entry, rotamers=rotamers)
    return dataclasses.replace(library, residues=residues)


def _index(atoms: Any) -> dict[tuple[int, str], int]:
    return {(a.residue_number, a.name): i for i, a in enumerate(atoms)}


# --- Bibliothèque ---------------------------------------------------------------------------


def test_the_library_is_top8000_at_the_declared_commit() -> None:
    library = load_rotamer_library()
    assert library.commit == "7b0c33dd2885380f44c49ede639d84d5e87abad9"
    assert "Hintze" in library.citation and "Proteins 84" in library.citation
    assert library.license.startswith("CC BY 4.0")
    assert "chiN_mean" in library.value_column
    assert "347159c" in library.chi_atoms_source
    without_chi = {"GLY", "ALA", "PRO"}
    assert library.get("PRO") is None and library.get("GLY") is None
    assert len(library.residues) == 20 - len(without_chi)


def test_chi_values_are_those_published_in_the_csv() -> None:
    """Q-M5R.0-5 et Q-M5R.0-8 : valeur centrale, colonne chiN_mean, jamais ajustée."""
    library = load_rotamer_library()
    ile = library.get("ILE")
    assert ile is not None
    mt = ile.get("mt")
    assert mt is not None and mt.chi == (-63.0, 169.0)
    assert ile.chi_atoms == (("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1"))
    assert ile.get("absent") is None


def test_rotamers_are_ordered_by_count_then_name() -> None:
    """Q-M5R-4 : fréquence décroissante (colonne n) ; départage des égalités par le nom."""
    library = load_rotamer_library()
    ties = 0
    for entry in library.residues.values():
        keys = [(-r.count, r.name) for r in entry.rotamers]
        assert keys == sorted(keys)
        ties += sum(
            1
            for a, b in zip(entry.rotamers, entry.rotamers[1:], strict=False)
            if a.count == b.count
        )
    assert ties > 0  # ARG, LYS, MET : le départage par le nom sert réellement


def test_a_modified_file_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    original = residue_rotamers._read_bytes

    def altered(name: str) -> bytes:
        content = original(name)
        return content + b"\n" if name == "ILE.csv" else content

    load_rotamer_library.cache_clear()
    monkeypatch.setattr(residue_rotamers, "_read_bytes", altered)
    try:
        with pytest.raises(ReferenceDataError, match=r"ILE\.csv : SHA-256"):
            load_rotamer_library()
    finally:
        load_rotamer_library.cache_clear()


@pytest.mark.parametrize(
    ("change", "text"),
    [("extra", "en trop : \\['X.csv'\\]"), ("missing", "absents : \\['ILE.csv'\\]")],
)
def test_a_file_in_excess_or_missing_is_refused(
    monkeypatch: pytest.MonkeyPatch, change: str, text: str
) -> None:
    present = residue_rotamers._listed_files()
    altered = present | {"X.csv"} if change == "extra" else present - {"ILE.csv"}
    load_rotamer_library.cache_clear()
    monkeypatch.setattr(residue_rotamers, "_listed_files", lambda: altered)
    try:
        with pytest.raises(ReferenceDataError, match=text):
            load_rotamer_library()
    finally:
        load_rotamer_library.cache_clear()


# --- Politique ------------------------------------------------------------------------------


def test_the_policy_has_no_default() -> None:
    """Q-M5R-4 et Q-M5R.0-2 : argument obligatoire du constructeur, aucune forme par défaut."""
    _, protonation = _protonate("Ac-GGG-NH2")
    with pytest.raises(TypeError, match="rotamers"):
        PeptideBuilder(EXTENDED, protonation)  # type: ignore[call-arg]
    builder = PeptideBuilder(EXTENDED, protonation, rotamers=None)  # type: ignore[arg-type]
    peptide = parse_sequence("Ac-GGG-NH2", notation="one_letter")
    # P01 : une garde retirée ne doit jamais laisser passer une erreur Python non nommée.
    with pytest.raises(Exception) as raised:
        builder.construct(peptide, Journal())
    assert isinstance(raised.value, ConfigurationError)
    assert "aucune par défaut" in str(raised.value)


def test_an_unknown_policy_or_a_declaration_outside_declared_is_refused() -> None:
    with pytest.raises(ConfigurationError, match="inconnue"):
        RotamerPolicy("frequent")
    with pytest.raises(ConfigurationError, match="hors de la forme declared"):
        RotamerPolicy("rule", {"LYS1": "mttt"})


@pytest.mark.parametrize(
    ("declared", "text"),
    [
        ({"CYS2": "m", "THR3": "m", "ILE4": "mt", "LYS9": "mttt"}, "LYS9 : aucun résidu"),
        ({"ALA1": "m", "CYS2": "m", "THR3": "m", "ILE4": "mt"}, "ALA1 : résidu sans rotamère"),
        ({"CYS2": "m", "THR3": "m"}, "ILE4 : rotamère non déclaré"),
        ({"CYS2": "m", "THR3": "m", "ILE4": "zz"}, "ILE4 : rotamère 'zz' absent de Top8000"),
    ],
)
def test_declared_errors_are_named(declared: dict[str, str], text: str) -> None:
    journal = Journal()
    # B03 : erreur nommée attendue, jamais une KeyError.
    with pytest.raises(Exception) as raised:
        _construct(
            "Ac-ACTIG-NH2", HELIX, RotamerPolicy.declared_rotamers(declared), journal=journal
        )
    assert isinstance(raised.value, ConfigurationError)
    assert re.search(text, str(raised.value))
    assert [e.action for e in journal.entries] == ["build_refused"]


def test_ccd_ideal_keeps_the_results_of_step_5() -> None:
    journal = Journal()
    built = _construct("Ac-KDEY-NH2", HELIX, RotamerPolicy.ccd_ideal(), journal=journal)
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    assert entry.parameters["rotamers"] == []
    assert entry.parameters["rotamer_policy"].startswith("ccd_ideal")
    assert ROTAMER_LIMITATION not in built.limitations
    assert peptide_builder.SIDE_CHAIN_LIMITATION in built.limitations


# --- Géométrie : seuls les χ changent -------------------------------------------------------


def test_declared_chi_are_applied_exactly_and_bonds_are_unchanged() -> None:
    """Q-M5R-3 : rotation rigide ; χ posés à la valeur publiée, longueurs du CCD idéal."""
    library = load_rotamer_library()
    ideal = _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.ccd_ideal())
    rotated = _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.declared_rotamers(ACTIG_HELIX))
    atoms = rotated.structure.atoms
    index = _index(atoms)
    for label, name in ACTIG_HELIX.items():
        code, number = label[:3], int(label[3:])
        entry = library.get(code)
        assert entry is not None
        rotamer = entry.get(name)
        assert rotamer is not None
        for quad, value in zip(entry.chi_atoms, rotamer.chi, strict=True):
            p = [atoms[index[(number, n)]] for n in quad]
            measured = dihedral(*((a.x, a.y, a.z) for a in p))
            assert abs((measured - value + 180.0) % 360.0 - 180.0) < 1e-9
    judge = OverlapJudge(atoms, rotated.sites, rotated.protonation)
    before = {(a.residue_number, a.name): (a.x, a.y, a.z) for a in ideal.structure.atoms}
    for i, neighbours in judge.graph.items():
        for j in neighbours:
            a, b = atoms[i], atoms[j]
            new = math.dist((a.x, a.y, a.z), (b.x, b.y, b.z))
            old = math.dist(before[(a.residue_number, a.name)], before[(b.residue_number, b.name)])
            assert new == pytest.approx(old, abs=1e-9)


def test_replaced_hydrogens_are_the_rotated_hydrogens() -> None:
    """Les H définitifs sont reposés par HydrogenPlacer : ils doivent coïncider avec les H
    tournés avec la chaîne latérale, sur lesquels la forme `rule` a jugé."""
    library = load_rotamer_library()
    ideal = _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.ccd_ideal())
    rotated = _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.declared_rotamers(ACTIG_HELIX))
    atoms = ideal.structure.atoms
    judge = OverlapJudge(atoms, ideal.sites, ideal.protonation)
    rotor = SideChainRotor(_index(atoms), judge.graph)
    positions = [(a.x, a.y, a.z) for a in atoms]
    for label, name in ACTIG_HELIX.items():
        entry = library.get(label[:3])
        assert entry is not None
        rotamer = entry.get(name)
        assert rotamer is not None
        rotor.apply(positions, int(label[3:]), entry.chi_atoms, rotamer.chi, label)
    final = {(a.residue_number, a.name): (a.x, a.y, a.z) for a in rotated.structure.atoms}
    assert len(final) == len(atoms)
    for a, p in zip(atoms, positions, strict=True):
        assert math.dist(final[(a.residue_number, a.name)], p) < 1e-9, a.name


# --- Forme rule -----------------------------------------------------------------------------


def test_rule_chooses_by_frequency_and_journals_the_rejected() -> None:
    journal = Journal()
    built = _construct("Ac-KDEY-NH2", HELIX, RotamerPolicy.rule(), journal=journal)
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    chosen = {c["residue"]: c["rotamer"] for c in entry.parameters["rotamers"]}
    assert chosen == {"LYS1": "mttt", "ASP2": "m-30", "GLU3": "mt-10", "TYR4": "t80"}
    tyr = next(c for c in entry.parameters["rotamers"] if c["residue"] == "TYR4")
    assert tyr["rejected_before"] == [
        "m-80 : chevauchement A:ACE0:O–A:TYR4:CD2 : 0.85 Å (d 2.30 Å, > 4 liaisons)"
    ]
    assert ROTAMER_LIMITATION in built.limitations
    assert ROTATABLE_GROUPS_LIMITATION in built.limitations
    assert not steric_overlaps(built.structure.atoms, built.sites, built.protonation).serious


@pytest.mark.parametrize(("case", "residue"), sorted(RULE_REFUSED.items()))
def test_rule_refusals_name_the_residue_and_every_rotamer_tried(
    case: tuple[str, str], residue: str
) -> None:
    sequence, conformation = case
    library = load_rotamer_library()
    journal = Journal()
    with pytest.raises(BuildRefusedError) as raised:
        _construct(
            sequence,
            conformation,
            RotamerPolicy.rule(),
            ph=RULE_PH.get(sequence, 7.4),
            journal=journal,
        )
    error = raised.value
    assert error.refusal == NO_ROTAMER_REFUSAL
    message = str(error)
    assert f"aucun rotamère Top8000 de {residue} ne passe" in message
    assert "sans ajustement ni repli sur le CCD" in message
    entry = library.get(residue[:3])
    assert entry is not None
    tried = message.split("essayés : ", 1)[1].split(" ; ")
    assert [t.split(" : ")[0] for t in tried] == [r.name for r in entry.rotamers]
    assert journal.entries[-1].action == "build_refused"
    assert journal.entries[-1].parameters["refusal"] == NO_ROTAMER_REFUSAL


def test_rule_never_falls_back_on_the_ccd() -> None:
    """Sans rotamère qui passe, le refus est levé même si le CCD idéal passe (GDG en hélice) :
    aucun repli. Bibliothèque réduite à un rotamère Asp aux χ (0, 0), pour ce test seulement."""
    library = load_rotamer_library()
    entry = library.get("ASP")
    assert entry is not None
    eclipsed = dataclasses.replace(entry.rotamers[0], chi=(0.0, 0.0))
    residues = dict(library.residues)
    residues["ASP"] = dataclasses.replace(entry, rotamers=(eclipsed,))
    blocked = dataclasses.replace(library, residues=residues)
    _construct("H-GDG-OH", HELIX, RotamerPolicy.ccd_ideal(), ph=2.0)
    with pytest.raises(BuildRefusedError) as raised:
        _construct("H-GDG-OH", HELIX, RotamerPolicy.rule(), ph=2.0, library=blocked)
    assert raised.value.refusal == NO_ROTAMER_REFUSAL
    assert f"essayés : {eclipsed.name} : " in str(raised.value)


# --- Q-M5R.0-5 : Ac-ACTIG-NH2 hélice, ILE4 mt ----------------------------------------------


def test_actig_helix_ile4_mt_overlap_is_frozen() -> None:
    """Décision de Firas (8 décembre 2026, 1 h 33 UTC) : refus accepté avec χ1 = −63° publié.

    Limitation nommée au bilan : « Ac-ACTIG-NH2 hélice, ILE4 mt refusé par ILE4 C–HG23
    0,40281 Å (seuil 0,4 Å, Word 1999a p. 1718) ; marge 0,0028 Å, sous la résolution du CSV
    (χ entiers) ; seuil franchi vers χ1 ≈ −62,75° ». Un changement de rayons, de seuil, de
    comparaison ou de géométrie fait échouer ce test.
    """
    rules = load_steric_overlap()
    assert rules.serious_overlap == 0.4
    assert rules.serious_comparison == ">="
    built = _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.declared_rotamers(ACTIG_HELIX))
    report = steric_overlaps(built.structure.atoms, built.sites, built.protonation)
    assert [(p.first, p.second, p.bonds) for p in report.serious] == [
        ("A:ILE4:C", "A:ILE4:HG23", 4)
    ]
    assert report.serious[0].overlap == pytest.approx(ILE4_MT_OVERLAP, abs=5e-6)
    assert report.serious[0].overlap - rules.serious_overlap == pytest.approx(0.0028, abs=5e-5)
    with pytest.raises(BuildRefusedError) as raised:
        _construct("Ac-ACTIG-NH2", HELIX, RotamerPolicy.rule())
    message = str(raised.value)
    # O06 : la paire est à 4 liaisons, rapportée comme telle.
    assert "mt : chevauchement A:ILE4:C–A:ILE4:HG23 : 0.40 Å (d 2.47 Å, 4 liaisons)" in message
    # P09 : chaque rotamère écarté l'est par son premier motif, garde avec H d'abord.
    tried = message.split("essayés : ", 1)[1].split(" ; ")
    assert [t.split(" : ")[1].split()[0] for t in tried] == [
        "chevauchement",
        "chevauchement",
        "chevauchement",
        "garde",
        "garde",
        "garde",
        "garde",
    ]


@pytest.mark.parametrize(("chi1", "overlap"), ILE4_CHI1_SCAN)
def test_actig_helix_ile4_chi1_scan(chi1: float, overlap: float) -> None:
    """Tableau χ1 → chevauchement remis à Firas (Q-M5R.0-5) ; χ1 modifié pour ce test
    seulement, jamais dans la bibliothèque."""
    library = _with_chi(load_rotamer_library(), "ILE", "mt", (chi1, 169.0))
    built = _construct(
        "Ac-ACTIG-NH2", HELIX, RotamerPolicy.declared_rotamers(ACTIG_HELIX), library=library
    )
    atoms = built.structure.atoms
    index = _index(atoms)
    judge = OverlapJudge(atoms, built.sites, built.protonation)
    positions = [(a.x, a.y, a.z) for a in atoms]
    pair = judge.pair(index[(4, "C")], index[(4, "HG23")], positions, 4)
    assert pair.overlap == pytest.approx(overlap, abs=5e-7)
    assert pair.serious is (overlap >= 0.4)


# --- Garde-fou de l'étape 5 (Q-M5R.0-7) ----------------------------------------------------

RESULTS = Path(__file__).resolve().parents[1] / "validation" / "results"
ONLY_CHANGE = "Ac-EEEE-NH2_pH7.4_extended"
"""Garde-fou de Firas (Q-M5R.0-7) : « identique à module05_builder.yaml, sauf Ac-EEEE-NH2
étendu »."""


def _without(items: list[Any], case: str) -> list[Any]:
    return [x for x in items if case not in json.dumps(x, ensure_ascii=False)]


def test_step_5_results_are_unchanged_except_eeee_extended() -> None:
    """Résultats de `validation/module05_builder.py` (ccd_ideal) contre ceux de main 9bc6f6e
    (`module05_builder_before_5R.yaml`, copie telle quelle) : peptides, refus et contrôles
    identiques, hors provenance, sauf Ac-EEEE-NH2 étendu, désormais refusé par la garde
    étendue aux H. Seule substitution déclarée : le libellé de la garde (Q-M5R.0-6), ancien
    texte remplacé par le nouveau dans les messages de refus de l'étape 5.

    Ce test juge les fichiers versionnés : `validation/module05_builder.py` régénère le
    second et compare lui-même chaque cas construit à ses tables attendues ; les tests du
    constructeur (`test_peptide_builder.py`, `test_overlaps.py`) rejouent les mêmes cas."""
    before = yaml.safe_load((RESULTS / "module05_builder_before_5R.yaml").read_text("utf-8"))
    after = yaml.safe_load((RESULTS / "module05_builder.yaml").read_text("utf-8"))
    # Copie de validation/results/module05_builder.yaml de main 9bc6f6e, produite sur b1a96d2.
    assert before["provenance"]["commit"] == "b1a96d2e729f7a577e94781e38b1e09cb7206158"
    text = json.dumps(before, ensure_ascii=False)
    assert peptide_builder.CONTACT_REFUSAL_BEFORE_5R in text
    text = text.replace(
        peptide_builder.CONTACT_REFUSAL_BEFORE_5R, peptide_builder.CONTACT_REFUSAL
    ).replace(peptide_builder.GUARD_RULE_WORDING_BEFORE_5R, peptide_builder.GUARD_RULE_WORDING)
    renamed = json.loads(text)
    for key in ("peptides", "refusals", "checks"):
        assert _without(renamed[key], ONLY_CHANGE) == _without(after[key], ONLY_CHANGE), key
    assert ONLY_CHANGE in [p["case"] for p in before["peptides"]]
    assert ONLY_CHANGE not in [p["case"] for p in after["peptides"]]
    refusal = next(r for r in after["refusals"] if r["case"] == ONLY_CHANGE)
    assert refusal["refusal"] == "covalent_contact_possible"
    assert "garde étendue aux H" in refusal["message"]
    assert after["summary"]["failed"] == []
    assert after["summary"]["built"] == before["summary"]["built"] - 1


# --- Revue high de M5R.1 -------------------------------------------------------------------


def test_a_failed_diagnostic_never_hides_the_hydrogen_guard_refusal(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Comme `_refuse_contacts` (M5.3b) : le diagnostic des chevauchements n'est qu'un
    diagnostic ; son échec est écrit, `overlaps_computed` faux, le refus nommé est levé."""

    def broken(self: Any) -> Any:
        raise RuntimeError("diagnostic cassé")

    monkeypatch.setattr(OverlapJudge, "report", broken)
    journal = Journal()
    # F01 : le diagnostic ne laisse jamais passer son exception à la place du refus nommé.
    with pytest.raises(Exception) as raised:
        _construct("Ac-EEEE-NH2", EXTENDED, RotamerPolicy.ccd_ideal(), journal=journal)
    error = raised.value
    assert isinstance(error, BuildRefusedError)
    assert error.refusal == "covalent_contact_possible"
    assert (error.overlaps, error.overlaps_computed, error.overlaps_error) == (
        (),
        False,
        "RuntimeError",
    )
    assert "chevauchements non calculés (RuntimeError : diagnostic cassé)" in str(error)
    assert "hydrogen_contact_guard" in [e.action for e in journal.entries]
    entry = next(e for e in journal.entries if e.action == "hydrogen_contact_guard")
    assert entry.parameters["overlaps_computed"] is False


def test_the_hydrogen_guard_refuses_a_metal_by_name() -> None:
    """Même invariant que la garde des atomes lourds : un métal n'a rien à faire dans un
    peptide construit (`ReferenceDataError` nommée, jamais une borne silencieuse)."""
    built = _construct("Ac-GGG-NH2", EXTENDED, RotamerPolicy.ccd_ideal())
    atoms = list(built.structure.atoms)
    index = _index(atoms)
    k = index[(2, "HA2")]
    atoms[k] = dataclasses.replace(atoms[k], element="ZN")
    judge = OverlapJudge(built.structure.atoms, built.sites, built.protonation)
    positions = [(a.x, a.y, a.z) for a in atoms]
    pairs = [(index[(1, "O")], k)]
    criteria = peptide_builder.load_covalent_criteria()
    with pytest.raises(ReferenceDataError, match="métal dans un peptide construit"):
        peptide_builder.hydrogen_contact_pairs(atoms, positions, pairs, judge, criteria, 2)


# --- Arbitrage de M5R.1 (Firas, 8 décembre 2026, 3 h 19 UTC) -------------------------------


def _rule_choices(sequence: str, conformation: str, library: Any = None) -> list[Any]:
    journal = Journal()
    _construct(sequence, conformation, RotamerPolicy.rule(), library=library, journal=journal)
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    return [
        (c["residue"], c["rotamer"], c["rejected_before"]) for c in entry.parameters["rotamers"]
    ]


def test_rule_context_excludes_later_side_chains_still_to_choose() -> None:
    """Q-M5R.0-3 : les chaînes latérales des résidus suivants qui ont un rotamère à choisir
    ne sont pas jugées (P14). Ac-WGGR-NH2 en hélice : TRP1 garde `m100` (contre ARG4 au χ
    du CCD, il serait écarté)."""
    assert _rule_choices("Ac-WGGR-NH2", HELIX) == [
        ("TRP1", "m100", []),
        ("ARG4", "mtt180", []),
    ]


def test_rule_context_includes_every_atom_of_later_residues_without_rotamer() -> None:
    """Q-M5R.1-1 : un résidu suivant sans rotamère a sa position définitive, tous ses atomes
    sont jugés. Bibliothèque sans ARG (pour ce test seulement) : ARG4 devient fixe, et
    TRP1 `m100` est écarté contre lui."""
    library = load_rotamer_library()
    residues = dict(library.residues)
    del residues["ARG"]
    without_arg = dataclasses.replace(library, residues=residues)
    assert _rule_choices("Ac-WGGR-NH2", HELIX, without_arg) == [
        (
            "TRP1",
            "t60",
            ["m100 : chevauchement A:TRP1:CZ3–A:ARG4:NH2 : 0.75 Å (d 2.55 Å, > 4 liaisons)"],
        )
    ]


def test_rule_context_includes_the_cb_of_later_residues_with_a_rotamer() -> None:
    """Arbitrage de Firas (8 décembre 2026) : le CB d'un résidu suivant à rotamère est sur
    l'axe de χ1, sa position ne dépend d'aucun χ ; il est jugé pendant le choix des résidus
    précédents (ses HB, qui suivent χ1, ne le sont pas). Bibliothèque où ARG commence par
    `tpm170` (pour ce test seulement) : ARG1 l'écarte contre SER4:CB et prend `mtt180` ;
    sans CB dans le contexte, ARG1 garderait `tpm170` et SER4 serait refusé."""
    library = load_rotamer_library()
    arg = library.get("ARG")
    assert arg is not None
    tpm170 = next(r for r in arg.rotamers if r.name == "tpm170")
    assert arg.rotamers[0].name == "mtt180"
    residues = dict(library.residues)
    residues["ARG"] = dataclasses.replace(arg, rotamers=(tpm170, arg.rotamers[0]))
    reordered = dataclasses.replace(library, residues=residues)
    try:
        choices = _rule_choices("Ac-RGGS-NH2", HELIX, reordered)
    except BuildRefusedError as error:
        choices = [str(error)]
    assert choices == [
        (
            "ARG1",
            "mtt180",
            ["tpm170 : chevauchement A:ARG1:HH12–A:SER4:CB : 0.64 Å (d 2.06 Å, > 4 liaisons)"],
        ),
        ("SER4", "p", []),
    ]
    # Bibliothèque publiée : même choix, rien n'est écarté.
    assert _rule_choices("Ac-RGGS-NH2", HELIX) == [("ARG1", "mtt180", []), ("SER4", "p", [])]


@pytest.mark.parametrize("comp_id", ["ARG", "SER"])
def test_a_supplied_library_without_chi_atoms_is_refused_by_name(comp_id: str) -> None:
    """Une bibliothèque fournie au constructeur sans `chi_atoms` pour un résidu, premier
    (ARG1) ou suivant (SER4) : erreur nommée, jamais une `IndexError` ni un résidu laissé sans
    χ (le chargement la refuse déjà)."""
    library = load_rotamer_library()
    entry = library.get(comp_id)
    assert entry is not None
    residues = dict(library.residues)
    residues[comp_id] = dataclasses.replace(entry, chi_atoms=())
    broken = dataclasses.replace(library, residues=residues)
    with pytest.raises(Exception) as raised:
        _rule_choices("Ac-RGGS-NH2", HELIX, broken)
    assert isinstance(raised.value, ReferenceDataError)
    assert f"{comp_id} sans chi_atoms (forme rule)" in str(raised.value)


def test_a_duplicated_rotamer_name_is_refused() -> None:
    """R08 : un nom de rotamère en double dans un CSV est refusé, jamais départagé."""
    library = load_rotamer_library()
    ile = library.get("ILE")
    assert ile is not None
    content = residue_rotamers._read_bytes("ILE.csv")
    lines = content.decode("ascii").splitlines(keepends=True)
    doubled = "".join([*lines, lines[1]]).encode("ascii")
    chi_atoms = [list(q) for q in ile.chi_atoms]
    with pytest.raises(ReferenceDataError, match="nom de rotamère en double"):
        residue_rotamers._residue("ILE", doubled, chi_atoms)


def test_a_csv_without_chi_atoms_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    """R09 : un fichier versionné sans `chi_atoms` n'est jamais ignoré."""
    original = residue_rotamers.read_data_file

    def without_ile(name: str) -> Any:
        data = dict(original(name))
        data["chi_atoms"] = {k: v for k, v in data["chi_atoms"].items() if k != "ILE"}
        return data

    load_rotamer_library.cache_clear()
    monkeypatch.setattr(residue_rotamers, "read_data_file", without_ile)
    try:
        with pytest.raises(ReferenceDataError, match=r"fichier\(s\) sans chi_atoms : ILE\.csv"):
            load_rotamer_library()
    finally:
        load_rotamer_library.cache_clear()


def test_the_library_is_read_whatever_the_case_of_the_component() -> None:
    """R11 : le code du composant est lu en majuscules (CCD)."""
    library = load_rotamer_library()
    assert library.get("ile") is library.get("ILE") is not None


def test_an_incomplete_topology_stops_the_rotamer_choice(monkeypatch: pytest.MonkeyPatch) -> None:
    """P08 : sur une topologie incomplète, aucun rotamère n'est posé : `StructureError`."""

    class Incomplete(OverlapJudge):
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            super().__init__(*args, **kwargs)
            self.problems = ("site simulé hors topologie",)

    monkeypatch.setattr(peptide_builder, "OverlapJudge", Incomplete)
    with pytest.raises(Exception) as raised:
        _construct("Ac-KDEY-NH2", HELIX, RotamerPolicy.rule())
    assert isinstance(raised.value, StructureError)
    assert "rotamères : topologie incomplète" in str(raised.value)


def test_serious_among_judges_nothing_on_an_incomplete_topology() -> None:
    """O03 : aucune paire jugée sur un graphe incomplet."""
    built = _construct("Ac-GGG-NH2", EXTENDED, RotamerPolicy.ccd_ideal())
    judge = OverlapJudge(built.structure.atoms, built.sites, built.protonation)
    judge.problems = ("site simulé hors topologie",)
    positions = [(a.x, a.y, a.z) for a in built.structure.atoms]
    with pytest.raises(Exception) as raised:
        judge.serious_among([(0, 5)], positions)
    assert isinstance(raised.value, StructureError)
    assert "aucune paire jugée" in str(raised.value)


def test_the_hydrogen_guard_judges_pairs_at_three_bonds() -> None:
    """P26 et R-d : seules les paires à une ou deux liaisons sont exclues
    (`rules.hydrogen_guard_excluded_bonds` = 2) ; H(2)–CA(1), à trois liaisons, rapproché
    sous la borne (positions modifiées pour ce test), est rapporté."""
    geometry = peptide_builder.load_backbone_geometry()
    assert geometry.hydrogen_guard_excluded_bonds == 2
    assert "sans source" in geometry.hydrogen_guard_excluded_bonds_source
    assert geometry.hydrogen_guard_excluded_bonds_source.startswith(
        "Règle de construction (Q-M5R-5), sans source"
    )
    built = _construct("Ac-GGG-NH2", EXTENDED, RotamerPolicy.ccd_ideal())
    atoms = built.structure.atoms
    index = _index(atoms)
    judge = OverlapJudge(atoms, built.sites, built.protonation)
    positions = [(a.x, a.y, a.z) for a in atoms]
    h, ca = index[(2, "H")], index[(1, "CA")]
    assert judge.separation(h, 3)[ca] == 3
    ca_xyz = positions[ca]
    positions[h] = (ca_xyz[0] + 1.0, ca_xyz[1], ca_xyz[2])
    criteria = peptide_builder.load_covalent_criteria()
    found = peptide_builder.hydrogen_contact_pairs(
        atoms, positions, [(min(h, ca), max(h, ca))], judge, criteria, 2
    )
    assert [p.label for p in found] == ["A:GLY1:CA–A:GLY2:H"]


@pytest.mark.parametrize("value", [0, -1, 2.5, "2", True, None])
def test_the_excluded_bonds_rule_must_be_a_positive_integer(
    monkeypatch: pytest.MonkeyPatch, value: Any
) -> None:
    from pepforge.residues import backbone

    original = backbone.read_data_file

    def altered(name: str) -> Any:
        data = original(name)
        if name == backbone.BACKBONE_GEOMETRY:
            data = dict(data)
            data["rules"] = {**data["rules"], "hydrogen_guard_excluded_bonds": value}
        return data

    backbone.load_backbone_geometry.cache_clear()
    monkeypatch.setattr(backbone, "read_data_file", altered)
    try:
        with pytest.raises(ReferenceDataError, match="hydrogen_guard_excluded_bonds"):
            backbone.load_backbone_geometry()
    finally:
        backbone.load_backbone_geometry.cache_clear()
