"""Corrections R2 à R7 de la revue de code de M5.3 (M5.3b, cadrage accepté par Firas le
5 décembre 2026, 18 h 17 UTC).

R2 : diagnostic des refus `covalent_contact_possible` typé (`overlaps_computed`,
`overlaps_error`) dans l'exception et le journal ; R3 : problèmes de topologie rapportés avant
toute lecture de rayon ; R4 : garde nommée dans `_Topology` ; R5 : détails non significatifs et
atomes ou sites en cause nommés ; R6 : `_refuse_contacts` ne revient jamais ; R7 :
hydrogénation de diagnostic inscrite au journal. Aucun verdict des 28 cas ne change
(`tests/test_overlaps.py`, `validation/module05_builder.py`).
"""

from __future__ import annotations

import dataclasses
import pickle
import typing
from pathlib import Path
from typing import Any, NoReturn

import pytest

from pepforge.build import PeptideBuilder, ResidueSite, peptide_builder
from pepforge.build.overlaps import OverlapReport, _site_at, _Topology, steric_overlaps
from pepforge.build.rotamers import RotamerPolicy
from pepforge.checks import Status
from pepforge.checks.base import run_checks
from pepforge.config import PrepConfig
from pepforge.core import Link, LinkKind
from pepforge.exceptions import BuildRefusedError, ReferenceDataError, StructureError
from pepforge.io.sequence import parse_sequence
from pepforge.pipeline import HydrogenOutput, ProtonationStage, StageContext
from pepforge.pipeline.structure_checks import (
    CLASHES_INTRACHAIN,
    HYDROGEN_CHECKS,
    HYDROGENS,
    clashes_intrachain,
    hydrogens,
)
from pepforge.report.journal import Journal
from pepforge.residues.hydrogens import load_ccd_geometry, load_hydrogen_rules, residue_roles
from pepforge.residues.steric import load_steric_overlap

INSIGNIFICANT = "non significatif (topologie incomplète)"


def _build(
    sequence: str,
    ph: float,
    conformation: str,
    journal: Journal | None = None,
    puckers: dict[str, str] | None = None,
) -> Any:
    peptide = parse_sequence(sequence, notation="one_letter")
    context = StageContext(config=PrepConfig(ph=ph), workdir=Path("."))
    protonated = ProtonationStage().run(peptide, context)
    return PeptideBuilder(
        conformation, protonated, proline_puckers=puckers, rotamers=RotamerPolicy.ccd_ideal()
    ).construct(peptide, journal if journal is not None else Journal())


def _refusal(sequence: str, ph: float, journal: Journal) -> BuildRefusedError:
    with pytest.raises(BuildRefusedError) as raised:
        _build(sequence, ph, "extended", journal)
    return raised.value


def _entry(journal: Journal, action: str) -> Any:
    (entry,) = [e for e in journal.entries if e.action == action]
    return entry


# --- R2 : diagnostic typé -------------------------------------------------------------------


def test_a_computed_diagnostic_is_typed_in_the_refusal_and_the_journal() -> None:
    journal = Journal()
    error = _refusal("Ac-KDEY-NH2", 7.4, journal)
    assert error.refusal == "covalent_contact_possible"
    assert error.overlaps_computed is True
    assert error.overlaps_error is None
    assert len(error.overlaps) == 18
    entry = _entry(journal, "build_refused")
    assert entry.parameters["overlaps_computed"] is True
    assert entry.parameters["overlaps_error"] is None
    assert entry.parameters["overlaps_without_guard"] == list(error.overlaps)
    restored = pickle.loads(pickle.dumps(error))
    assert (
        restored.refusal,
        restored.overlaps,
        restored.overlaps_computed,
        restored.overlaps_error,
        str(restored),
    ) == (error.refusal, error.overlaps, True, None, str(error))


def test_a_failed_diagnostic_is_never_an_empty_list_that_says_no_overlap(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def broken(*args: Any, **kwargs: Any) -> Any:
        raise ReferenceDataError("données absentes")

    monkeypatch.setattr(peptide_builder, "steric_overlaps", broken)
    journal = Journal()
    error = _refusal("H-GDG-OH", 2.0, journal)
    assert error.overlaps == ()
    assert error.overlaps_computed is False
    assert error.overlaps_error == "ReferenceDataError"
    # Le message de l'exception reste dans le texte du refus (décision de Firas).
    assert "chevauchements non calculés (ReferenceDataError : données absentes)" in str(error)
    entry = _entry(journal, "build_refused")
    assert entry.parameters["overlaps_without_guard"] == []
    assert entry.parameters["overlaps_computed"] is False
    assert entry.parameters["overlaps_error"] == "ReferenceDataError"
    restored = pickle.loads(pickle.dumps(error))
    assert (restored.overlaps_computed, restored.overlaps_error) == (False, "ReferenceDataError")
    # Revue de Firas (N16) : l'entrée du diagnostic dit aussi « non calculé ».
    diagnostic = _entry(journal, "diagnostic_hydrogenation")
    assert diagnostic.parameters["overlaps_computed"] is False
    assert diagnostic.parameters["overlaps_error"] == "ReferenceDataError"


def test_an_unnamed_failure_of_the_diagnostic_is_typed_too(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def broken(*args: Any, **kwargs: Any) -> Any:
        raise IndexError("indice hors limites")

    monkeypatch.setattr(peptide_builder, "steric_overlaps", broken)
    error = _refusal("H-GDG-OH", 2.0, Journal())
    assert (error.overlaps_computed, error.overlaps_error) == (False, "IndexError")


def test_an_incomplete_topology_in_the_diagnostic_counts_as_not_computed(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def incomplete(*args: Any, **kwargs: Any) -> Any:
        report = steric_overlaps(*args, **kwargs)
        return dataclasses.replace(report, problems=("A:GLY1:XX : atome hors du CCD versionné",))

    monkeypatch.setattr(peptide_builder, "steric_overlaps", incomplete)
    journal = Journal()
    error = _refusal("H-GDG-OH", 2.0, journal)
    assert error.overlaps == ()
    assert (error.overlaps_computed, error.overlaps_error) == (False, "StructureError")
    assert (
        "chevauchements non calculés (StructureError : topologie incomplète : "
        "A:GLY1:XX : atome hors du CCD versionné)" in str(error)
    )
    assert _entry(journal, "build_refused").parameters["overlaps_computed"] is False


def test_a_computed_diagnostic_with_zero_overlap_is_distinguished(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Revue de Firas (N04, N07) : diagnostic calculé, zéro chevauchement (simulé) ; c'est
    exactement le cas que R2 distingue d'un diagnostic non calculé."""

    def none_found(*args: Any, **kwargs: Any) -> OverlapReport:
        report = steric_overlaps(*args, **kwargs)
        return dataclasses.replace(report, serious=(), worst=None, problems=())

    monkeypatch.setattr(peptide_builder, "steric_overlaps", none_found)
    journal = Journal()
    error = _refusal("H-GDG-OH", 2.0, journal)
    assert error.refusal == "covalent_contact_possible"
    assert (error.overlaps, error.overlaps_computed, error.overlaps_error) == ((), True, None)
    assert (
        "0 chevauchement(s) que structure.clashes_intrachain aurait trouvé(s) sans la garde : aucun"
        in str(error)
    )
    refused = _entry(journal, "build_refused")
    assert refused.parameters["overlaps_without_guard"] == []
    assert refused.parameters["overlaps_computed"] is True
    assert refused.parameters["overlaps_error"] is None
    diagnostic = _entry(journal, "diagnostic_hydrogenation")
    assert (
        diagnostic.parameters["overlaps_computed"],
        diagnostic.parameters["overlaps_error"],
    ) == (
        True,
        None,
    )
    restored = pickle.loads(pickle.dumps(error))
    assert (restored.overlaps, restored.overlaps_computed, restored.overlaps_error) == (
        (),
        True,
        None,
    )
    assert str(restored) == str(error)


def test_a_refusal_without_diagnostic_says_not_computed() -> None:
    journal = Journal()
    with pytest.raises(BuildRefusedError) as raised:
        _build("Ac-GPG-NH2", 7.4, "extended", journal, {"PRO2": "UP"})
    error = raised.value
    assert error.refusal == "proline_ring_no_closure"
    assert (error.overlaps, error.overlaps_computed, error.overlaps_error) == ((), False, None)
    entry = _entry(journal, "build_refused")
    assert (entry.parameters["overlaps_computed"], entry.parameters["overlaps_error"]) == (
        False,
        None,
    )
    assert not [e for e in journal.entries if e.action == "diagnostic_hydrogenation"]


# --- R7 : hydrogénation de diagnostic journalisée -------------------------------------------


def test_the_diagnostic_hydrogenation_is_journaled_before_the_refusal() -> None:
    journal = Journal()
    _refusal("H-GDG-OH", 2.0, journal)
    actions = [e.action for e in journal.entries]
    assert "diagnostic_hydrogenation" in actions
    assert "build_refused" in actions
    assert actions.index("diagnostic_hydrogenation") < actions.index("build_refused")
    entry = _entry(journal, "diagnostic_hydrogenation")
    assert entry.parameters["sites"] == ["A:GLY1", "A:ASP2", "A:GLY3"]
    assert entry.parameters["hydrogens_placed"] == 14
    assert entry.parameters["overlaps_computed"] is True
    assert entry.parameters["overlaps_error"] is None
    assert "structure hydrogénée jetée" in entry.reason
    # Les entrées du placement jeté ne sont pas recopiées.
    assert actions.count("diagnostic_hydrogenation") == 1
    assert len(actions) == 2


def test_a_failed_placement_is_journaled_without_a_hydrogen_count(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def broken(self: Any, *args: Any, **kwargs: Any) -> Any:
        raise StructureError("placement impossible")

    monkeypatch.setattr(peptide_builder.HydrogenPlacer, "place", broken)
    journal = Journal()
    error = _refusal("H-GDG-OH", 2.0, journal)
    assert (error.overlaps_computed, error.overlaps_error) == (False, "StructureError")
    entry = _entry(journal, "diagnostic_hydrogenation")
    assert entry.parameters["hydrogens_placed"] is None
    assert entry.parameters["overlaps_computed"] is False
    assert entry.parameters["overlaps_error"] == "StructureError"


# --- R6 -------------------------------------------------------------------------------------


def test_the_contact_refusal_never_returns() -> None:
    hints = typing.get_type_hints(PeptideBuilder._refuse_contacts)
    assert hints["return"] is NoReturn


# --- R4 : garde nommée de la topologie ------------------------------------------------------


def _charged_output(site: str) -> tuple[HydrogenOutput, HydrogenOutput]:
    built = _build("Ac-KDEY-NH2", 7.4, "alpha_helix")
    output = HydrogenOutput(built.structure, built.sites, built.placement, built.protonation)
    assignments = tuple(
        dataclasses.replace(a, site=site) if a.site == "1" and a.charge != 0 else a
        for a in built.protonation.assignments
    )
    assert assignments != built.protonation.assignments, "Lys 1 chargée attendue"
    protonation = dataclasses.replace(built.protonation, assignments=assignments)
    return output, dataclasses.replace(output, protonation=protonation)


@pytest.mark.parametrize(
    ("site", "expected"),
    [
        ("99", "position 99 hors des 4 résidu(s) du peptide"),
        ("K1", "site de protonation inconnu"),
        ("²", "site de protonation inconnu"),  # chiffre Unicode refusé par int()
        ("0", "état 'lys_protonated' du site '0' : position 0 hors des 4 résidu(s) du peptide"),
        ("-1", "du site '-1' : site de protonation inconnu"),
    ],
)
def test_a_protonation_site_outside_the_peptide_is_a_named_fail(site: str, expected: str) -> None:
    original, modified = _charged_output(site)
    try:
        results = run_checks(HYDROGEN_CHECKS, modified)
    except Exception as error:  # une exception qui s'échappe est le défaut visé
        raise AssertionError(f"exception non nommée {type(error).__name__}") from None
    by_id = {r.check_id: r for r in results}
    assert set(by_id) == {HYDROGENS, CLASHES_INTRACHAIN}
    clash = by_id[CLASHES_INTRACHAIN]
    assert clash.status is Status.FAIL
    assert clash.message.startswith("chevauchements non calculés : StructureError")
    assert expected in clash.message
    # structure.hydrogens garde son propre verdict, celui de la sortie non modifiée.
    assert by_id[HYDROGENS].status is hydrogens(original).status is Status.PASS


@pytest.mark.parametrize("position", [0, -1, 5])
def test_a_position_outside_the_sites_is_a_named_structure_error(position: int) -> None:
    """Revue de Firas (N20) : position 0, négative ou au-delà du dernier site."""
    built = _build("Ac-KDEY-NH2", 7.4, "alpha_helix")
    amino = [s for s in built.sites if not s.role.cap]
    with pytest.raises(StructureError) as caught:
        _site_at(amino, position, "site essai", ())
    assert str(caught.value).startswith(
        f"site essai : position {position} hors des 4 résidu(s) du peptide"
    )


def test_a_named_topology_refusal_keeps_the_problems_already_found() -> None:
    """Revue high : l'erreur nommée reprend les problèmes déjà relevés (R3)."""
    built = _build("Ac-KDEY-NH2", 7.4, "alpha_helix")
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:ASP2" and a.name == "CA")
    atoms.append(type(base)(**{**base.__dict__, "name": "ZZ1", "serial": 999}))
    charged = next(a for a in built.protonation.assignments if a.charge != 0)
    assignments = tuple(
        dataclasses.replace(a, site="99") if a is charged else a
        for a in built.protonation.assignments
    )
    protonation = dataclasses.replace(built.protonation, assignments=assignments)
    with pytest.raises(StructureError) as caught:
        steric_overlaps(atoms, built.sites, protonation)
    message = str(caught.value)
    assert "position 99 hors des 4 résidu(s) du peptide" in message
    assert "problèmes déjà relevés : A:ASP2:ZZ1 : atome hors du CCD versionné" in message


def test_a_disulfide_position_outside_the_sites_is_named() -> None:
    built = _build("H-CGC-OH", 7.4, "alpha_helix")
    peptide = parse_sequence("H-CGC-OH", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 1, 3)
    )
    bridged = ProtonationStage().run(
        peptide, StageContext(config=PrepConfig(ph=7.4), workdir=Path("."))
    )
    roles = residue_roles(bridged)
    sites = tuple(
        ResidueSite(site.label, role, site.previous)
        for site, role in zip(built.sites, roles, strict=True)
    )[:2]
    atoms = [a for a in built.structure.atoms if a.residue_id.label() != "A:CYS3"]
    with pytest.raises(StructureError, match=r"pont disulfure 1–3 : position 3 hors des 2"):
        _Topology(
            atoms, sites, bridged, load_steric_overlap(), load_hydrogen_rules(), load_ccd_geometry()
        )


def test_the_first_position_of_a_disulfide_outside_the_sites_is_named() -> None:
    """Revue de Firas (N22) : la première position du pont hors des sites donne une
    `StructureError` qui la nomme, puis un `FAIL` nommé de `clashes_intrachain`."""
    built = _build("H-ACAC-OH", 7.4, "alpha_helix")
    peptide = parse_sequence("H-ACAC-OH", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 2, 4)
    )
    bridged = ProtonationStage().run(
        peptide, StageContext(config=PrepConfig(ph=7.4), workdir=Path("."))
    )
    roles = residue_roles(bridged)
    sites = tuple(
        ResidueSite(site.label, role, site.previous)
        for site, role in zip(built.sites, roles, strict=True)
    )[:1]
    atoms = [a for a in built.structure.atoms if a.residue_id.label() == "A:ALA1"]
    try:
        _Topology(
            atoms, sites, bridged, load_steric_overlap(), load_hydrogen_rules(), load_ccd_geometry()
        )
    except StructureError as error:
        message = str(error)
    except Exception as error:  # une exception non nommée est le défaut visé
        raise AssertionError(f"exception non nommée {type(error).__name__}") from None
    else:
        raise AssertionError("pont hors des sites accepté sans erreur")
    assert message.startswith("pont disulfure 2–4 : position 2 hors des 1 ")
    structure = built.structure.__class__(
        atoms=atoms, peptide=built.structure.peptide, source="test"
    )
    result = clashes_intrachain(HydrogenOutput(structure, sites, built.placement, bridged))
    assert result.status is Status.FAIL
    assert result.message.startswith(
        "chevauchements non calculés : StructureError : pont disulfure 2–4 : position 2 hors des 1"
    )


# --- R3 et R5 : topologie incomplète --------------------------------------------------------


def _with_unknown_atom() -> tuple[Any, HydrogenOutput]:
    built = _build("Ac-GGG-NH2", 7.4, "alpha_helix")
    atoms = list(built.structure.atoms)
    base = next(a for a in atoms if a.residue_id.label() == "A:GLY2" and a.name == "CA")
    atoms.append(type(base)(**{**base.__dict__, "name": "CB", "serial": 999}))
    structure = built.structure.__class__(
        atoms=atoms, peptide=built.structure.peptide, source="test"
    )
    return built, HydrogenOutput(structure, built.sites, built.placement, built.protonation)


def test_topology_problems_are_reported_before_any_radius_is_read(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """R3 : sans rayon pour N, la cause réelle (atome hors du CCD) reste rapportée."""
    _, output = _with_unknown_atom()
    rules = load_steric_overlap()
    broken = dict(rules.__dict__)
    broken["radii"] = {k: v for k, v in rules.radii.items() if k != "N"}
    monkeypatch.setattr(
        "pepforge.build.overlaps.load_steric_overlap", lambda: type(rules)(**broken)
    )
    report = steric_overlaps(output.structure.atoms, output.sites, output.protonation)
    assert report.problems == ("A:GLY2:CB : atome hors du CCD versionné",)
    assert (report.serious, report.worst, report.judged_pairs) == ((), None, 0)
    result = clashes_intrachain(output)
    assert result.status is Status.FAIL
    assert "A:GLY2:CB : atome hors du CCD versionné" in result.message


def test_an_incomplete_topology_marks_the_details_as_not_significant() -> None:
    """R5 : comptes, paires et pire paire non significatifs ; atomes ou sites en cause nommés.
    Revue de Firas (N24) : rayons complets, donc seule la règle R3 (aucune paire jugée sur une
    topologie incomplète) est en jeu, jamais la garde des rayons."""
    _, output = _with_unknown_atom()
    rules = load_steric_overlap()
    assert all(rules.radius(c) > 0 for c in rules.radii)
    report = steric_overlaps(output.structure.atoms, output.sites, output.protonation)
    assert report.problems == ("A:GLY2:CB : atome hors du CCD versionné",)
    assert (report.serious, report.worst, report.judged_pairs) == ((), None, 0)
    result = clashes_intrachain(output)
    assert result.status is Status.FAIL
    assert result.message == (
        "topologie incomplète, chevauchements non jugés ; atomes ou sites en cause : "
        "A:GLY2:CB : atome hors du CCD versionné"
    )
    for key in ("paires_jugées", "chevauchements", "paires", "pire_paire"):
        assert result.details[key] == INSIGNIFICANT, key
    assert result.details["problèmes"] == "A:GLY2:CB : atome hors du CCD versionné"
