"""Étape A3 : géométrie des jonctions dans l'extraction.

A3.1 : l'aide `ideal_backbone`, qui construit les chaînes synthétiques des tests de
l'extraction et de l'étape C, produit des jonctions que A2 classe `normal`, à
leurs valeurs de référence exactes, sans déplacer aucun atome le long de x.
"""

from __future__ import annotations

import math
from dataclasses import replace as dc_replace
from itertools import pairwise
from pathlib import Path

import pytest
import yaml

from ideal_backbone import CONTEXT, N_TO_C, backbone_positions, reference
from pepforge.cli.main import main
from pepforge.core.structure import Atom, ResidueId, Structure
from pepforge.exceptions import ConfigurationError, ExtractionRefusedError
from pepforge.io import write_structure
from pepforge.io.junction_geometry import (
    JunctionGeometryStatus,
    MeasureState,
    assess_junction,
    blocks_by_default,
)
from pepforge.io.peptide_extraction import (
    STRUCTURE_GEOMETRY_ACCEPTED,
    ChainDecisions,
    Decision,
    ExtractionDecisions,
    ExtractionReport,
    JunctionCategory,
    analyze_chain,
    extract_chains,
    extract_peptides,
)
from pepforge.report.journal import Journal
from pepforge.residues.structure_components import load_peptide_bond_criterion

BOND = 1.33
"""Distance C–N des chaînes des tests (`test_peptide_extraction.BOND`)."""


def _chain(codes: list[str], gap: float = BOND) -> list[tuple[ResidueId, list[Atom]]]:
    residues: list[tuple[ResidueId, list[Atom]]] = []
    x = 0.0
    serial = 0
    for k, code in enumerate(codes):
        rid = ResidueId("A", k + 1, "", code)
        next_code = codes[k + 1] if k + 1 < len(codes) else None
        atoms = []
        for name, xyz in backbone_positions(code, next_code, x, 1 if k % 2 == 0 else -1).items():
            serial += 1
            atoms.append(Atom(serial, name, name[0], code, k + 1, "A", *xyz))
        residues.append((rid, atoms))
        x += N_TO_C + gap
    return residues


CODES = ["ALA", "GLY", "PRO", "SER", "PRO", "GLY", "LYS", "ALA"]


@pytest.mark.parametrize("index", range(len(CODES) - 1))
def test_synthetic_junctions_are_normal_at_their_reference_values(index: int) -> None:
    chain = _chain(CODES)
    result = assess_junction(chain[index], chain[index + 1], CONTEXT)
    assert result.status is JunctionGeometryStatus.NORMAL
    assert not blocks_by_default(result)
    (conformation,) = result.conformations
    values = {v.measure: v for v in conformation.measures}
    after = CODES[index + 1]
    for measure in ("ca_c_n", "o_c_n", "c_n_ca"):
        assert values[measure].value == pytest.approx(reference(after, measure), abs=1e-9)
        assert values[measure].state is MeasureState.NORMAL
    assert abs(values["omega"].value) == pytest.approx(180.0, abs=1e-9)
    assert values["c_n"].value == pytest.approx(BOND, abs=1e-12)


def test_synthetic_positions_along_x_are_those_of_the_former_helpers() -> None:
    """N(i) en x, C(i) en x + 2,0 Å, N(i+1) en x + 2,0 Å + écart : rien ne bouge sur x."""
    chain = _chain(CODES)
    for k, (_, atoms) in enumerate(chain):
        by_name = {a.name: a for a in atoms}
        x = k * (N_TO_C + BOND)
        assert by_name["N"].x == pytest.approx(x)
        assert by_name["C"].x == pytest.approx(x + N_TO_C)
        assert (by_name["N"].y, by_name["N"].z, by_name["C"].y, by_name["C"].z) == (0, 0, 0, 0)


def test_synthetic_o_to_next_n_distance_stays_outside_the_covalent_window() -> None:
    """O(i)–N(i+1) reste celle d'une vraie liaison peptidique (2,23 à 2,25 Å selon la
    classe du résidu suivant, 2,25 Å avec les anciennes aides) : au-delà de la borne
    covalente O–N de l'étape C, qui ne doit pas y voir un contact."""
    chain = _chain(CODES)
    bound = CONTEXT.covalent.max_distance("O", "N")
    for (_, first), (_, second) in pairwise(chain):
        o = next(a for a in first if a.name == "O")
        n = next(a for a in second if a.name == "N")
        d = math.dist((o.x, o.y, o.z), (n.x, n.y, n.z))
        assert d > bound
        assert d == pytest.approx(2.24, abs=0.02)


def test_ca_alternates_sides_so_that_omega_is_trans() -> None:
    chain = _chain(CODES)
    signs = [math.copysign(1.0, next(a for a in atoms if a.name == "CA").z) for _, atoms in chain]
    assert signs == [1.0 if k % 2 == 0 else -1.0 for k in range(len(CODES))]


# --- A3.2 : géométrie, décision accept_geometry et blocage dans l'extraction ----------------

S = JunctionGeometryStatus
J12 = "A:ALA1–A:ALA2"


def _atoms(
    codes: list[str],
    *,
    gaps: dict[int, float] | None = None,
    chain: str = "A",
    serial: int = 0,
) -> list[Atom]:
    """Chaîne synthétique idéale ; `gaps` : indice du résidu (≥ 1) → distance C–N avec le
    précédent. Résidus numérotés 1..n."""
    atoms: list[Atom] = []
    x = 0.0
    for k, code in enumerate(codes):
        if k:
            x += N_TO_C + (gaps or {}).get(k, BOND)
        next_code = codes[k + 1] if k + 1 < len(codes) else None
        for name, xyz in backbone_positions(code, next_code, x, 1 if k % 2 == 0 else -1).items():
            serial += 1
            atoms.append(Atom(serial, name, name[0], code, k + 1, chain, *xyz))
    return atoms


def _rotated(atom: Atom, degrees: float, **changes: object) -> Atom:
    """Atome tourné autour de l'axe x (l'axe C–N des chaînes synthétiques) : seul ω change."""
    t = math.radians(degrees)
    y = atom.y * math.cos(t) - atom.z * math.sin(t)
    z = atom.y * math.sin(t) + atom.z * math.cos(t)
    return dc_replace(atom, y=y, z=z, **changes)  # type: ignore[arg-type]


def _with(atoms: list[Atom], number: int, name: str, new: Atom) -> list[Atom]:
    return [new if (a.residue_number, a.name) == (number, name) else a for a in atoms]


def _get(atoms: list[Atom], number: int, name: str) -> Atom:
    return next(a for a in atoms if (a.residue_number, a.name) == (number, name))


def _twisted(codes: list[str] | None = None, degrees: float = 90.0) -> list[Atom]:
    """ω(1→2) tordu : CA(2) tourné autour de l'axe C–N, angles de jonction inchangés."""
    atoms = _atoms(codes or ["ALA", "ALA"])
    return _with(atoms, 2, "CA", _rotated(_get(atoms, 2, "CA"), degrees))


def _structure(atoms: list[Atom]) -> Structure:
    return Structure(atoms=tuple(atoms))


def _accept(*labels: str) -> ExtractionDecisions:
    return ExtractionDecisions(junctions=dict.fromkeys(labels, "accept_geometry"))


def _refused_report(structure: Structure, **kwargs: object) -> ExtractionReport:
    with pytest.raises(ExtractionRefusedError) as info:
        extract_peptides(structure, "A", journal=Journal(), **kwargs)  # type: ignore[arg-type]
    report = info.value.report
    assert isinstance(report, ExtractionReport)
    return report


def test_normal_junction_is_assessed_and_needs_no_decision() -> None:
    result = extract_peptides(_structure(_atoms(["ALA", "ALA"])), "A", journal=Journal())
    (junction,) = result.report.junctions
    assert junction.geometry is not None
    assert junction.geometry_status is S.NORMAL
    assert junction.geometry_blocking is False
    assert junction.geometry_decision is None
    assert result.report.junctions_by_geometry() == {"normal": 1}


@pytest.mark.parametrize(
    ("codes", "degrees", "status", "kind"),
    [
        (["ALA", "ALA"], 90.0, S.ATYPICAL, "omega_twisted"),
        (["ALA", "ALA"], 180.0, S.ATYPICAL, "cis_non_imide"),
        (["ALA", "HYP"], 180.0, S.CIS_IMIDE_NOT_ASSESSABLE, "cis_imide_not_assessable"),
    ],
)
def test_each_blocking_status_is_refused_then_accepted_explicitly(
    codes: list[str], degrees: float, status: S, kind: str
) -> None:
    structure = _structure(_twisted(codes, degrees))
    label = f"A:{codes[0]}1–A:{codes[1]}2"
    report = analyze_chain(structure, "A")
    (junction,) = report.junctions
    assert junction.geometry_status is status
    assert kind in {f.kind.value for f in junction.geometry.blocking_reasons}  # type: ignore[union-attr]
    assert junction.geometry_blocking is True
    assert junction.geometry_decision is Decision.REJECT
    assert any(
        r.startswith(f"jonction {label} : géométrie {status.value}") for r in report.refusals
    )
    accepted = analyze_chain(structure, "A", decisions=_accept(label))
    (kept,) = accepted.junctions
    # Exigence E2 : statut initial, caractère bloquant et décision, chacun conservé.
    assert kept.geometry_status is status
    assert kept.geometry_blocking is True
    assert kept.geometry_decision is Decision.ACCEPT_GEOMETRY
    assert kept.geometry == junction.geometry
    assert not any(r.startswith(f"jonction {label}") for r in accepted.refusals)


def test_cis_before_an_unknown_residue_is_not_assessable_as_decided_in_a2() -> None:
    """Constat d'A3 sur A2 (non modifié) : devant un code hors bibliothèque (MSE), ω n'est
    pas évalué (squelette α non confirmé), donc `not_assessable`, non bloquant ; le
    statut `cis_not_classified` n'est pas atteint. Le module 3 refuse déjà le résidu."""
    report = analyze_chain(_structure(_twisted(["ALA", "MSE"], 180.0)), "A")
    (junction,) = report.junctions
    assert junction.geometry_status is S.NOT_ASSESSABLE
    assert (junction.geometry_blocking, junction.geometry_decision) == (False, None)
    assert any("résidu modifié A:MSE2" in r for r in report.refusals)


def test_accepted_atypical_geometry_is_extracted_and_stays_atypical() -> None:
    structure = _structure(_twisted())
    _refused_report(structure)
    result = extract_peptides(structure, "A", journal=Journal(), decisions=_accept(J12))
    (junction,) = result.report.junctions
    assert junction.geometry_status is S.ATYPICAL
    assert junction.geometry_status is not S.NORMAL
    assert result.report.junctions_by_geometry() == {"atypical": 1}
    assert [j.label() for j in result.report.geometry_accepted()] == [J12]


def test_ambiguous_conformations_can_be_accepted_without_choosing_one() -> None:
    atoms = _atoms(["ALA", "ALA"])
    n2, ca2 = _get(atoms, 2, "N"), _get(atoms, 2, "CA")
    atoms = [a for a in atoms if (a.residue_number, a.name) not in ((2, "N"), (2, "CA"))]
    atoms += [
        dc_replace(n2, alt_loc="A"),
        dc_replace(ca2, alt_loc="A"),
        dc_replace(n2, serial=90, alt_loc="B"),
        _rotated(ca2, 90.0, serial=91, alt_loc="B"),
    ]
    structure = _structure(atoms)
    (junction,) = analyze_chain(structure, "A").junctions
    assert junction.geometry_status is S.AMBIGUOUS_CONFORMATIONS
    assert junction.geometry_decision is Decision.REJECT
    (kept,) = analyze_chain(structure, "A", decisions=_accept(J12)).junctions
    assert kept.geometry_decision is Decision.ACCEPT_GEOMETRY
    assert [c.alt_loc for c in kept.geometry.conformations] == ["A", "B"]  # type: ignore[union-attr]
    assert [c.status for c in kept.geometry.conformations] == [S.NORMAL, S.ATYPICAL]  # type: ignore[union-attr]


@pytest.mark.parametrize(("gap", "status"), [(0.5, S.OVERLAP), (1.85, S.AMBIGUOUS_DISTANCE)])
def test_overlap_and_ambiguous_distance_can_never_be_accepted(gap: float, status: S) -> None:
    structure = _structure(_atoms(["ALA", "ALA"], gaps={1: gap}))
    report = analyze_chain(structure, "A")
    (junction,) = report.junctions
    assert junction.geometry_status is status
    assert junction.geometry_decision is Decision.REJECT
    assert any("aucune décision ne lève ce cas" in r for r in report.refusals)
    with pytest.raises(ConfigurationError, match=rf"{J12} : {status.value} ne peut pas être levé"):
        analyze_chain(structure, "A", decisions=_accept(J12))


@pytest.mark.parametrize(("gap", "kind"), [(0.5, "overlap"), (1.85, "ambiguous_distance")])
def test_a_locked_finding_in_one_conformation_only_is_found(gap: float, kind: str) -> None:
    """Exigence E1 : statut global `ambiguous_conformations`, mais une seule conformation
    porte `overlap` ou `ambiguous_distance` : la décision reste impossible."""
    atoms = _atoms(["ALA", "ALA"])
    n2, ca2 = _get(atoms, 2, "N"), _get(atoms, 2, "CA")
    shift = gap - BOND
    atoms = [a for a in atoms if (a.residue_number, a.name) not in ((2, "N"), (2, "CA"))]
    atoms += [
        dc_replace(n2, alt_loc="A"),
        dc_replace(ca2, alt_loc="A"),
        dc_replace(n2, serial=90, alt_loc="B", x=n2.x + shift),
        dc_replace(ca2, serial=91, alt_loc="B", x=ca2.x + shift),
    ]
    structure = _structure(atoms)
    (junction,) = analyze_chain(structure, "A").junctions
    assert junction.geometry_status is S.AMBIGUOUS_CONFORMATIONS
    locked = {(f.kind.value, f.conformation) for f in junction.geometry.findings}  # type: ignore[union-attr]
    assert (kind, "B") in locked
    assert junction.geometry_decision is Decision.REJECT
    with pytest.raises(ConfigurationError, match=rf"{kind} \[B\] ne peut pas être levé"):
        analyze_chain(structure, "A", decisions=_accept(J12))


def test_split_does_not_bypass_an_ambiguous_distance() -> None:
    structure = _structure(_atoms(["ALA", "ALA"], gaps={1: 1.85}))
    report = _refused_report(structure, decisions=ExtractionDecisions(breaks="split"))
    (junction,) = report.junctions
    assert junction.category is JunctionCategory.BREAK_UNDECLARED
    assert junction.decision is Decision.SPLIT
    assert junction.geometry_status is S.AMBIGUOUS_DISTANCE
    assert any(
        r.startswith(f"jonction {J12} : géométrie ambiguous_distance") for r in report.refusals
    )


def test_a_break_beyond_the_covalent_bound_is_left_to_the_module_3() -> None:
    structure = _structure(_atoms(["ALA", "ALA"], gaps={1: 2.5}))
    result = extract_peptides(
        structure, "A", journal=Journal(), decisions=ExtractionDecisions(breaks="split")
    )
    (junction,) = result.report.junctions
    assert junction.geometry_status is S.BEYOND_BOND_WINDOW
    assert (junction.geometry_blocking, junction.geometry_decision) == (False, None)
    assert len(result.peptides) == 2


def _cis_before_pro() -> list[Atom]:
    return _twisted(["ALA", "PRO"], 180.0)


@pytest.mark.parametrize(
    ("atoms", "status"),
    [
        (lambda: _cis_before_pro(), S.CIS_IMIDE),
        (
            lambda: [a for a in _atoms(["ALA", "ALA"]) if (a.residue_number, a.name) != (1, "O")],
            S.INSUFFICIENT_DATA,
        ),
        (lambda: _atoms(["ALA", "HYP"]), S.NOT_ASSESSABLE),
    ],
)
def test_non_blocking_statuses_are_reported_without_refusal(atoms: object, status: S) -> None:
    report = analyze_chain(_structure(atoms()), "A")  # type: ignore[operator]
    (junction,) = report.junctions
    assert junction.geometry_status is status
    assert (junction.geometry_blocking, junction.geometry_decision) == (False, None)
    assert not any(r.startswith("jonction A:") and "géométrie" in r for r in report.refusals)


def test_terminal_cap_junction_is_reported_without_refusal() -> None:
    ace = [
        Atom(1, "CH3", "C", "ACE", 0, "A", -2.5, 0.0, 1.0),
        Atom(2, "C", "C", "ACE", 0, "A", -BOND, 0.0, 0.0),
        Atom(3, "O", "O", "ACE", 0, "A", -BOND - 0.6, 0.0, -1.0),
    ]
    atoms = ace + _atoms(["ALA", "ALA"], serial=10)
    report = analyze_chain(_structure(atoms), "A")
    assert report.junctions[0].geometry_status is S.TERMINAL_CAP
    assert report.junctions[0].geometry_decision is None


def test_a_decision_on_an_unknown_or_non_blocking_junction_is_refused() -> None:
    structure = _structure(_atoms(["ALA", "ALA"]))
    with pytest.raises(ConfigurationError, match="A:ALA1–A:ALA9 n'est pas une jonction"):
        analyze_chain(structure, "A", decisions=_accept("A:ALA1–A:ALA9"))
    with pytest.raises(ConfigurationError, match="géométrie normal, non bloquante"):
        analyze_chain(structure, "A", decisions=_accept(J12))
    with pytest.raises(ConfigurationError, match="n'est pas une jonction"):
        analyze_chain(structure, "A", decisions=_accept("A:ALA1-A:ALA2"))  # trait d'union


def test_only_accept_geometry_is_a_junction_decision() -> None:
    with pytest.raises(ValueError, match="valeurs possibles accept_geometry"):
        ExtractionDecisions(junctions={J12: "accept"})
    with pytest.raises(ConfigurationError, match="valeurs possibles accept_geometry"):
        ExtractionDecisions.from_dict({"junctions": {J12: "split"}})
    decided = ExtractionDecisions.from_dict({"junctions": {J12: "accept_geometry"}})
    assert decided.junctions == {J12: Decision.ACCEPT_GEOMETRY}
    assert decided.to_dict()["junctions"] == {J12: "accept_geometry"}
    assert "junctions" not in ExtractionDecisions().to_dict()


def test_accepting_one_junction_accepts_no_other() -> None:
    # CA(2) tourné : ω(1→2) et ω(2→3) tordus, CA–C–N(3) inchangé (rotation autour de x).
    structure = _structure(_twisted(["ALA", "ALA", "ALA"]))
    report = _refused_report(structure, decisions=_accept(J12))
    first, second = report.junctions
    assert first.geometry_decision is Decision.ACCEPT_GEOMETRY
    assert second.geometry_decision is Decision.REJECT
    assert [r.split(" : ")[0] for r in report.refusals] == ["jonction A:ALA2–A:ALA3"]


def test_a_decision_for_one_chain_does_not_accept_another() -> None:
    a = _twisted()
    b = [dc_replace(x, chain_id="B", serial=x.serial + 100, y=x.y + 20.0) for x in _twisted()]
    structure = _structure(a + b)
    chosen = ChainDecisions({"A": _accept(J12)})
    with pytest.raises(ExtractionRefusedError) as info:
        extract_chains(structure, ["A", "B"], journal=Journal(), decisions=chosen)
    assert info.value.report.chain_id == "B"  # type: ignore[union-attr]
    refusals = info.value.report.refusals  # type: ignore[union-attr]
    assert [r.split(" : ")[0] for r in refusals] == ["jonction A:ALA1–A:ALA2".replace("A:", "B:")]
    with pytest.raises(ConfigurationError, match="n'est pas une jonction de la chaîne B"):
        extract_chains(
            structure,
            ["A", "B"],
            journal=Journal(),
            decisions=ChainDecisions({"A": _accept(J12), "B": _accept(J12)}),
        )


def test_an_imposed_threshold_is_not_a_geometric_acceptance() -> None:
    """Q-A3-4 : le seuil range 1,85 Å en zone candidate ; A2 la juge atypical (+29 σ)."""
    structure = _structure(_atoms(["ALA", "ALA"], gaps={1: 1.85}))
    criterion = load_peptide_bond_criterion(1.9)
    report = _refused_report(structure, criterion=criterion)
    (junction,) = report.junctions
    assert junction.category is JunctionCategory.CONTINUOUS
    assert junction.geometry_status is S.ATYPICAL
    result = extract_peptides(
        structure, "A", journal=Journal(), criterion=criterion, decisions=_accept(J12)
    )
    assert result.report.junctions[0].geometry_status is S.ATYPICAL


def test_zero_occupancy_is_never_evidence_of_continuity() -> None:
    """Q-A3-5 : un C d'occupation nulle n'est plus mesuré par le module 3."""
    atoms = _atoms(["ALA", "ALA"])
    atoms = _with(atoms, 1, "C", dc_replace(_get(atoms, 1, "C"), occupancy=0.0))
    report = _refused_report(_structure(atoms))
    (junction,) = report.junctions
    assert junction.measurements == ()
    assert junction.category is JunctionCategory.CONTINUITY_UNMEASURABLE
    assert "occupation nulle : A:ALA1:C" in junction.evidence
    assert "jamais une preuve de continuité" in junction.evidence
    assert junction.geometry_status is S.INSUFFICIENT_DATA
    # Occupation positive ou absente : mesurée comme avant.
    for occupancy in (None, 0.5, 1.0):
        kept = _with(atoms, 1, "C", dc_replace(_get(atoms, 1, "C"), occupancy=occupancy))
        (measured,) = analyze_chain(_structure(kept), "A").junctions
        assert measured.distance == pytest.approx(BOND)


def test_geometry_traceability_in_report_and_journal() -> None:
    """Exigence E2 : statut initial, caractère bloquant et décision, distincts partout."""
    journal = Journal()
    result = extract_peptides(_structure(_twisted()), "A", journal=journal, decisions=_accept(J12))
    raw = result.report.to_dict()
    (junction,) = raw["junctions"]
    assert junction["geometry_status"] == "atypical"
    assert junction["geometry_blocking"] is True
    assert junction["geometry_decision"] == "accept_geometry"
    assert junction["geometry"]["status"] == "atypical"
    assert junction["geometry"]["blocks_by_default"] is True
    assert raw["junctions_by_geometry"] == {"atypical": 1}
    assert raw["decisions"]["junctions"] == {J12: "accept_geometry"}
    entry = journal.entries[-1]
    assert entry.action == "extract_peptide"
    assert entry.parameters["geometry_accepted"] == [
        {
            "junction": J12,
            "geometry_status": "atypical",
            "geometry_blocking": True,
            "geometry_decision": "accept_geometry",
        }
    ]
    assert entry.parameters["junctions_by_geometry"] == {"atypical": 1}
    assert entry.parameters["junctions"][0]["geometry_decision"] == "accept_geometry"
    journal.to_yaml()  # sérialisable tel quel


def test_refused_extraction_journal_keeps_the_geometry() -> None:
    journal = Journal()
    with pytest.raises(ExtractionRefusedError):
        extract_peptides(_structure(_twisted()), "A", journal=journal)
    entry = journal.entries[-1]
    assert entry.action == "extract_peptide_refused"
    (junction,) = entry.parameters["junctions"]
    assert (junction["geometry_status"], junction["geometry_blocking"]) == ("atypical", True)
    assert junction["geometry_decision"] == "reject"
    assert entry.parameters["geometry_accepted"] == []


def test_the_geometry_context_reuses_the_objects_given(monkeypatch: pytest.MonkeyPatch) -> None:
    """Mêmes critères que ceux de la continuité : aucune relecture quand ils sont fournis."""
    from pepforge.io import peptide_extraction
    from pepforge.residues.structure_components import load_peptide_geometry

    geometry = load_peptide_geometry()

    def forbidden(*_: object, **__: object) -> None:
        raise AssertionError("références géométriques relues alors qu'un objet était fourni")

    monkeypatch.setattr(peptide_extraction, "load_peptide_geometry", forbidden)
    criterion = load_peptide_bond_criterion(1.9)
    structure = _structure(_atoms(["ALA", "ALA"], gaps={1: 1.85}))
    report = analyze_chain(structure, "A", criterion=criterion, geometry=geometry)
    # Seuil fourni : 1,85 Å est candidate (pas ambiguous_distance), donc jugée en σ.
    assert report.junctions[0].geometry_status is S.ATYPICAL


# --- A3.3 : métadonnée du peptide et ligne de commande ------------------------------------


def test_metadata_lists_only_the_explicitly_accepted_junctions() -> None:
    structure = _structure(_twisted())
    result = extract_peptides(structure, "A", journal=Journal(), decisions=_accept(J12))
    (peptide,) = result.peptides
    assert (
        peptide.metadata[STRUCTURE_GEOMETRY_ACCEPTED] == f"{J12}=atypical/blocking/accept_geometry"
    )
    normal = extract_peptides(_structure(_atoms(["ALA", "ALA"])), "A", journal=Journal())
    assert STRUCTURE_GEOMETRY_ACCEPTED not in normal.peptides[0].metadata


def test_metadata_follows_the_segment_of_the_accepted_junction() -> None:
    """Après `split`, seule le segment qui contient la jonction acceptée la mentionne."""
    atoms = _twisted(["ALA", "ALA", "ALA", "ALA"])
    # Rupture entre 3 et 4 (2,5 Å) : la chaîne est reconstruite à partir du résidu 4.
    atoms = [dc_replace(a, x=a.x + 1.2) if a.residue_number == 4 else a for a in atoms]
    structure = _structure(atoms)
    decisions = ExtractionDecisions(
        breaks="split", junctions=dict.fromkeys((J12, "A:ALA2–A:ALA3"), "accept_geometry")
    )
    result = extract_peptides(structure, "A", journal=Journal(), decisions=decisions)
    first, second = result.peptides
    assert first.metadata[STRUCTURE_GEOMETRY_ACCEPTED] == (
        f"{J12}=atypical/blocking/accept_geometry,A:ALA2–A:ALA3=atypical/blocking/accept_geometry"
    )
    assert STRUCTURE_GEOMETRY_ACCEPTED not in second.metadata


def _pdb(tmp_path: Path, atoms: list[Atom]) -> Path:
    path = tmp_path / "chaine.pdb"
    write_structure(_structure(atoms), path, "pdb", journal=Journal())
    return path


def test_cli_refuses_a_blocking_junction_and_shows_its_geometry(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = _pdb(tmp_path, _twisted())
    assert main(["inspect", str(path), "--chain", "A"]) == 1
    out = capsys.readouterr()
    extraction = yaml.safe_load(out.out)["extraction"]
    assert extraction["jonctions_par_géométrie"] == {"atypical": 1}
    lines = extraction["géométrie_des_jonctions"]
    # Défaut F4-09 (A4.3) : contenu et nombre de lignes affirmés avant tout accès par indice.
    assert any(line.startswith("    omega_twisted (bloquante)") for line in lines), lines
    assert len(lines) == 2, lines
    assert lines[0] == f"{J12} | atypical | bloquante | reject"
    assert lines[1].startswith("    omega_twisted (bloquante) : ω = -90.0° entre 30.0° et 150.0°")
    assert any("décision accept_geometry possible" in r for r in extraction["refus"])
    assert "Traceback" not in out.err


def test_cli_junction_option_accepts_and_keeps_the_initial_status(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = _pdb(tmp_path, _twisted())
    assert main(["inspect", str(path), "--chain", "A", "--junction", f"{J12}=accept_geometry"]) == 0
    report = yaml.safe_load(capsys.readouterr().out)
    extraction = report["extraction"]
    assert extraction["décisions"]["junctions"] == {J12: "accept_geometry"}
    assert extraction["géométrie_des_jonctions"][0] == (
        f"{J12} | atypical | bloquante | accept_geometry"
    )
    assert extraction["géométries_acceptées"] == [f"{J12} | atypical | bloquante | accept_geometry"]
    # La ligne de continuité du module 3 est inchangée.
    assert extraction["jonctions"][0].endswith("| continuous | accept")
    (peptide,) = report["peptides"]
    assert peptide["géométries_acceptées"] == f"{J12}=atypical/blocking/accept_geometry"


@pytest.mark.parametrize(
    ("argv", "message"),
    [
        (
            ["--junction", f"{J12}=accept_geometry", "--junction", f"{J12}=accept_geometry"],
            "nommé deux fois",
        ),
        (["--junction", f"{J12}=accept"], "valeurs possibles accept_geometry"),
        (["--junction", f"{J12}"], "forme attendue"),
        (["--junction", "A:ALA1–A:ALA7=accept_geometry"], "n'est pas une jonction"),
    ],
)
def test_cli_junction_option_errors_are_readable(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], argv: list[str], message: str
) -> None:
    path = _pdb(tmp_path, _twisted())
    assert main(["inspect", str(path), "--chain", "A", *argv]) == 1
    err = capsys.readouterr().err
    assert message in err
    assert "Traceback" not in err


def test_cli_overlap_cannot_be_accepted(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = _pdb(tmp_path, _atoms(["ALA", "ALA"], gaps={1: 0.5}))
    assert main(["inspect", str(path), "--chain", "A", "--junction", f"{J12}=accept_geometry"]) == 1
    assert "overlap ne peut pas être levé" in capsys.readouterr().err
