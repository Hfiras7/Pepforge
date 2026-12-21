"""Contrôles de structure du niveau 0 (module 4, M4.2b).

Conception acceptée par Firas le 3 décembre 2026 (Q-M42b-1 à 9). Cas représentatifs : la
concordance complète des 39 cas de B est un critère de M4.4 (Q-M42b-6).
"""

from __future__ import annotations

import contextlib
import dataclasses
import hashlib
import itertools
import math
from pathlib import Path
from typing import Any

import pytest

from pepforge.checks import (
    AWAITING_STEP_DETAIL,
    COMPLEX_ONLY,
    CONTROLS,
    CheckResult,
    Status,
    audit,
    level_verdict,
    requested,
)
from pepforge.config import (
    InputRoute,
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.core.structure import Atom
from pepforge.exceptions import (
    ConfigurationError,
    QualityCheckError,
    RefusalCategory,
    SelectionRefusedError,
)
from pepforge.io import read_structure
from pepforge.io.altloc_selection import select_altlocs
from pepforge.io.junction_geometry import JunctionGeometryStatus
from pepforge.io.peptide_extraction import Junction, JunctionCategory, analyze_chain
from pepforge.io.retrieval import load_local_file
from pepforge.io.structure import declared_revision
from pepforge.pipeline import StageContext, StructureInput
from pepforge.pipeline.structure_checks import (
    ALTLOCS_RESOLVED,
    C_SIDE,
    CHIRALITY,
    CLASHES_INTRACHAIN,
    HYDROGENS,
    MISSING_HEAVY_ATOMS,
    N_SIDE,
    STRUCTURE_INPUT_CHECKS,
    TERMINAL_CAPS,
    CapJudgement,
    ObservedResidue,
    altlocs_resolved,
    cap_result,
    chirality,
    judge_cap,
    missing_heavy_atoms,
    observed_residues,
    refusal_result,
    run_structure_input,
    terminal_caps,
)
from pepforge.report.journal import Journal
from pepforge.residues.ccd import load_ccd_components
from pepforge.residues.structure_components import load_covalent_criteria

DATA = Path(__file__).parent / "data" / "structures"
REFERENCE = DATA / "reference"
LEVEL0 = ValidationLevel.FILE_CONFORMITY
FREE = SimulationGoal.FREE_PEPTIDE
COMPLEX = SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX
CCD = load_ccd_components()
CRITERIA = load_covalent_criteria()


def _config(path: Path, chains: tuple[str, ...], **kwargs: Any) -> PrepConfig:
    retrieved = load_local_file(str(path))
    values: dict[str, Any] = {
        "sha256": retrieved.content_sha256,
        "revision": declared_revision(retrieved),
        "model": 1,
    }
    values.update(kwargs)
    return PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(chains=chains, **values),
    )


def _run(
    config: PrepConfig, tmp_path: Path
) -> tuple[StructureInput | None, dict[str, CheckResult]]:
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    output = None
    with contextlib.suppress(QualityCheckError, SelectionRefusedError):
        output = run_structure_input(None, context)
    results = {r.check_id: r for r in context.check_results.get("input.structure", [])}
    return output, results


def _residues(name: str, chain: str, altloc: str | None = None) -> list[ObservedResidue]:
    structure = read_structure(str(REFERENCE / name), model=1, journal=Journal())
    if altloc:
        structure = select_altlocs(
            structure, (chain,), {chain: altloc}, journal=Journal()
        ).structure
    report = analyze_chain(structure, chain)
    return observed_residues(structure.atoms, report.residues)


@pytest.fixture(scope="module")
def capped_l(tmp_path_factory: pytest.TempPathFactory) -> StructureInput:
    config = _config(DATA / "capped_l_peptide.cif", ("A",))
    output, _ = _run(config, tmp_path_factory.mktemp("capped_l"))
    assert output is not None
    return output


# --- Catalogue : contrôles écrits, objectif, face attendue -----------------------------------


def test_the_stage_runs_the_seven_structure_checks_in_catalogue_order() -> None:
    ids = [c.check_id for c in STRUCTURE_INPUT_CHECKS]
    assert ids == [
        "structure.junction_assessment",
        ALTLOCS_RESOLVED,
        MISSING_HEAVY_ATOMS,
        TERMINAL_CAPS,
        CHIRALITY,
        HYDROGENS,
        CLASHES_INTRACHAIN,
    ]
    catalogue = {c.control_id: c for c in CONTROLS}
    for check in STRUCTURE_INPUT_CHECKS:
        assert catalogue[check.check_id].available
        assert catalogue[check.check_id].checklist_item == check.checklist_item


def test_the_terminal_caps_face_states_the_fail_warn_rule() -> None:
    """Précision Q-M42b-2 : la règle FAIL/WARN est écrite dans la face attendue."""
    face = {c.control_id: c for c in CONTROLS}[TERMINAL_CAPS].expected_face
    assert "FAIL" in face and "WARN réservé à une déclaration d'une autre source" in face
    assert "ACE : C, O et CH3" in face


def test_structure_geometry_is_replaced_by_the_intrachain_clashes() -> None:
    ids = {c.control_id for c in CONTROLS}
    assert "structure.geometry" not in ids
    assert {CLASHES_INTRACHAIN, "structure.clashes_interface"} <= ids


@pytest.mark.parametrize("control_id", ["structure.clashes_interface", "experiment.affinity"])
def test_complex_only_controls_follow_the_goal_read_in_the_configuration(control_id: str) -> None:
    """Q-M42b-8 : `NOT_APPLICABLE` pour un peptide libre, `FAIL` pour un complexe ; l'objectif
    est lu dans la configuration, jamais déduit."""
    control = {c.control_id: c for c in CONTROLS}[control_id]
    assert control.goals == COMPLEX_ONLY
    level = control.level
    free = {r.check_id: r for r in audit(level, [], InputRoute.SEQUENCE, FREE)}[control_id]
    complex_ = {r.check_id: r for r in audit(level, [], InputRoute.SEQUENCE, COMPLEX)}[control_id]
    assert free.status is Status.NOT_APPLICABLE
    assert free.message.endswith("non applicable (objectif peptide libre)")
    assert free.details["objectif"] == "free_peptide"
    assert complex_.status is Status.FAIL
    assert "pas encore implémenté" in complex_.message
    if control_id == "structure.clashes_interface":
        assert complex_.message.endswith("pas encore implémenté dans PepForge (12)")


def test_the_goal_is_mandatory_and_never_inferred() -> None:
    config = PrepConfig(sequence="AG", sequence_notation="one_letter")
    route = config.input_route()
    assert route is InputRoute.SEQUENCE
    with pytest.raises(ConfigurationError, match="objectif absent"):
        audit(LEVEL0, [], route, config.goal)  # type: ignore[arg-type]
    with pytest.raises(ConfigurationError, match="objectif absent"):
        level_verdict(LEVEL0, [], route, config.goal)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="SimulationGoal"):
        audit(LEVEL0, [], route, "free_peptide")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="au moins un objectif"):
        dataclasses.replace(CONTROLS[0], goals=frozenset())


def test_a_result_produced_for_a_complex_only_control_of_a_free_peptide_is_inconsistent() -> None:
    produced = [CheckResult("structure.clashes_interface", Status.PASS, "rien")]
    (result,) = [
        r
        for r in audit(LEVEL0, produced, InputRoute.SEQUENCE, FREE)
        if r.check_id == "structure.clashes_interface"
    ]
    assert result.status is Status.FAIL
    assert "ne s'applique pas à l'objectif peptide libre" in result.message


# --- Niveau 0 non atteint avant l'étape 5 : message explicite ---------------------------------


def test_level_0_is_not_reached_before_step_5_and_the_message_says_why(
    capped_l: StructureInput, tmp_path: Path
) -> None:
    """Comportement attendu (Firas) : hydrogènes et chevauchements restent non vérifiés
    jusqu'à l'étape 5 ; le niveau 0 n'est pas atteint, sans blocage, et le message le dit."""
    produced = [check(capped_l) for check in STRUCTURE_INPUT_CHECKS]
    produced += [
        CheckResult(c.control_id, Status.PASS, "simulé")
        for c in requested(LEVEL0)
        if c.control_id.startswith(
            ("inventory.", "script.", "peptide.", "protonation.", "solvation.", "protocol.")
        )
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.STRUCTURE_3D, FREE)
    assert not verdict.reached and not verdict.blocked
    assert verdict.awaiting_steps == {"5": (HYDROGENS, CLASHES_INTRACHAIN)}
    assert (
        "non atteint avant l'étape 5, comportement attendu : structure.hydrogens, "
        "structure.clashes_intrachain non vérifié(s) jusqu'à cette étape"
    ) in verdict.message
    assert verdict.counts[Status.NOT_APPLICABLE] == 1, "interface : complexe seul"


# --- structure.altlocs_resolved et catégorie typée des refus de B (Q-M42b-1) --------------------


def test_capped_l_peptide_passes_every_judged_structure_check(capped_l: StructureInput) -> None:
    results = {check.check_id: check(capped_l) for check in STRUCTURE_INPUT_CHECKS}
    for check_id in (ALTLOCS_RESOLVED, MISSING_HEAVY_ATOMS, TERMINAL_CAPS, CHIRALITY):
        assert results[check_id].status is Status.PASS, results[check_id].message
    assert results[CHIRALITY].details["centres_conformes"] == "6"
    assert results[TERMINAL_CAPS].message.startswith("2 groupe(s) terminal(aux) conforme(s)")
    for check_id in (HYDROGENS, CLASHES_INTRACHAIN):
        assert results[check_id].status is Status.NOT_VERIFIED
        assert results[check_id].details[AWAITING_STEP_DETAIL] == "5"


def test_1kv0_b_with_conformation_b_passes_and_reports_other_chains(tmp_path: Path) -> None:
    """Cas B-2 : `{B: B}` ; les altlocs de la chaîne A, hors sélection, ne sont pas jugés."""
    output, results = _run(_config(REFERENCE / "1KV0.cif.gz", ("B",), altlocs={"B": "B"}), tmp_path)
    assert output is not None
    assert results[ALTLOCS_RESOLVED].status is Status.PASS
    assert results[MISSING_HEAVY_ATOMS].status is Status.PASS
    assert results[CHIRALITY].status is Status.PASS
    assert results[CHIRALITY].details["centres_conformes"] == "65"
    assert "sans groupe terminal à juger" in results[TERMINAL_CAPS].message


def test_altlocs_of_unselected_chains_are_detailed_without_failure() -> None:
    """Cas B-10 : chaîne A sélectionnée, altlocs de la chaîne B rapportés seulement."""
    structure = read_structure(str(REFERENCE / "1KV0.cif.gz"), model=1, journal=Journal())
    result = altlocs_resolved(structure.atoms, ("A",))
    assert result.status is Status.PASS
    assert "B:PRO9" in result.details["altlocs_hors_sélection"]


def test_an_open_altloc_or_a_duplicate_atom_in_the_output_fails() -> None:
    """Relecture indépendante de la sortie : P-2 (altloc dans une chaîne sélectionnée)."""
    structure = read_structure(str(DATA / "capped_peptide.cif"), model=1, journal=Journal())
    result = altlocs_resolved(structure.atoms, ("A",))
    assert result.status is Status.FAIL
    assert result.message.startswith("altloc ouvert")
    assert "A:ALA1:CB[A]" in result.details["altlocs_ouverts"]
    atom = next(a for a in structure.atoms if not a.alt_loc)
    twice = altlocs_resolved([atom, dataclasses.replace(atom, serial=999)], ("A",))
    assert twice.status is Status.FAIL and twice.details["doublons"]


def _capped(tmp_path: Path, **kwargs: Any) -> PrepConfig:
    return _config(DATA / "capped_peptide.cif", ("A",), **kwargs)


def _micro(tmp_path: Path) -> PrepConfig:
    text = (
        (DATA / "capped_peptide.pdb")
        .read_text()
        .replace("ATOM      9  CB BALA A   1", "ATOM      9  CB BSER A   1", 1)
    )
    path = tmp_path / "micro.pdb"
    path.write_text(text)
    return _config(path, ("A",), altlocs={"A": "A"})


def _fingerprint(tmp_path: Path) -> PrepConfig:
    config = _capped(tmp_path, altlocs={"A": "A"})
    assert config.structure_selection is not None
    return PrepConfig(
        input_structure=config.input_structure,
        structure_selection=dataclasses.replace(config.structure_selection, sha256="0" * 64),
    )


def _revision(tmp_path: Path) -> PrepConfig:
    return _capped(tmp_path, altlocs={"A": "A"}, revision="9 (9.9, 2099-01-01)")


KV0 = REFERENCE / "1KV0.cif.gz"
CATEGORY_CASES = {
    RefusalCategory.UNRESOLVED: lambda tmp: _capped(tmp),
    RefusalCategory.MIXED: lambda tmp: _config(
        KV0, ("B",), altlocs={"B:LEU8": "A", "B:PRO9": "A", "B:HIS10": "B", "B:ASN11": "B"}
    ),
    RefusalCategory.LABEL_ABSENT: lambda tmp: _capped(tmp, altlocs={"A": "C"}),
    RefusalCategory.FINGERPRINT: _fingerprint,
    RefusalCategory.REVISION: _revision,
    RefusalCategory.DECISION: lambda tmp: _config(
        DATA / "capped_l_peptide.cif", ("A",), altlocs={"A": "A"}
    ),
    RefusalCategory.MICROHETEROGENEITY: _micro,
}


@pytest.mark.parametrize("category", list(CATEGORY_CASES), ids=lambda c: c.name)
def test_each_refusal_category_is_typed_and_translated(
    category: RefusalCategory, tmp_path: Path
) -> None:
    """Q-M42b-1 : chaque catégorie, obtenue réellement par l'étape B, est portée par le refus ;
    `non_résolu` donne « altloc ouvert », toute autre catégorie « non exécuté »."""
    config = CATEGORY_CASES[category](tmp_path)
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    with pytest.raises(SelectionRefusedError) as refused:
        run_structure_input(None, context)
    assert category in refused.value.categories
    assert len(refused.value.categories) == len(refused.value.reasons)
    (result,) = context.check_results["input.structure"]
    assert result.check_id == ALTLOCS_RESOLVED and result.status is Status.FAIL
    expected = "altloc ouvert" if category is RefusalCategory.UNRESOLVED else "non exécuté"
    assert result.message.startswith(expected)
    assert category.value in result.details["catégories_du_refus"]
    (entry,) = [
        e for e in context.journal.entries if e.action == "structure_selection_refused_check"
    ]
    assert category.value in entry.parameters["categories"]


def test_the_output_check_category_is_an_open_altloc(tmp_path: Path) -> None:
    """`sortie_non_résolue` : un atome en double dans une chaîne sélectionnée, sans altloc."""
    structure = read_structure(str(DATA / "capped_l_peptide.cif"), model=1, journal=Journal())
    atom = structure.atoms[0]
    doubled = dataclasses.replace(structure, atoms=(*structure.atoms, atom))
    with pytest.raises(SelectionRefusedError) as refused:
        select_altlocs(doubled, ("A",), {}, journal=Journal())
    assert refused.value.categories == (RefusalCategory.OUTPUT_UNRESOLVED,)
    assert refusal_result(refused.value).message.startswith("altloc ouvert")


def test_every_category_is_exercised_and_the_refusal_needs_one_per_reason() -> None:
    assert set(CATEGORY_CASES) | {RefusalCategory.OUTPUT_UNRESOLVED} == set(RefusalCategory)
    with pytest.raises(ValueError, match="une catégorie par motif"):
        SelectionRefusedError("m", ("a", "b"), (RefusalCategory.MIXED,))
    with pytest.raises(TypeError, match="RefusalCategory"):
        SelectionRefusedError("m", ("a",), ("mélange",))  # type: ignore[arg-type]


def test_a_refusal_is_never_a_pass_nor_a_not_verified() -> None:
    for category in RefusalCategory:
        result = refusal_result(SelectionRefusedError("m", ("motif",), (category,)))
        assert result.status is Status.FAIL


# --- structure.missing_heavy_atoms ------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "chain", "altloc"),
    [("1KV0.cif.gz", "B", "B"), ("1G1Z.cif.gz", "A", None), ("1NLS.cif.gz", "A", "A")],
)
def test_complete_real_chains_pass(name: str, chain: str, altloc: str | None) -> None:
    """Mesures M4.0 ; 1G1Z est jugé en entier depuis l'ajout de HYP (Q-M42b-4)."""
    result = missing_heavy_atoms(_residues(name, chain, altloc))
    assert result.status is Status.PASS, result.message
    assert result.details["hors_ccd_versionné"] == ""


def test_1orc_lys21_and_6wqa_are_incomplete() -> None:
    orc = missing_heavy_atoms(_residues("1ORC.cif.gz", "A", "A"))
    assert orc.status is Status.FAIL
    assert orc.details["atomes_manquants"] == "A:LYS21: CG, CD, CE, NZ"
    wqa = missing_heavy_atoms(_residues("6WQA.cif.gz", "A", "A"))
    assert wqa.status is Status.FAIL
    assert wqa.message.startswith("28 résidu(s) incomplet(s)")


def test_a_residue_outside_the_versioned_ccd_is_not_verified() -> None:
    residues = _residues("1KV0.cif.gz", "B", "B")
    renamed = [dataclasses.replace(residues[0], name="MLE"), *residues[1:]]
    result = missing_heavy_atoms(renamed)
    assert result.status is Status.NOT_VERIFIED
    assert "(MLE)" in result.details["hors_ccd_versionné"]


def test_oxt_absence_is_not_a_missing_atom_but_a_missing_ca_is() -> None:
    residues = _residues("1KV0.cif.gz", "B", "B")
    first = residues[0]
    assert "OXT" not in first.by_name()
    no_ca = dataclasses.replace(first, atoms=tuple(a for a in first.atoms if a.name != "CA"))
    result = missing_heavy_atoms([no_ca, *residues[1:]])
    assert result.status is Status.FAIL
    assert result.details["atomes_manquants"] == f"{first.label}: CA"


# --- structure.chirality ----------------------------------------------------------------------


def test_capped_peptide_has_its_involuntary_d_centres(tmp_path: Path) -> None:
    """CYS2:CA en conformation A ; ALA1:CA et CYS2:CA en conformation B (M4.1)."""
    _, a = _run(_capped(tmp_path, altlocs={"A": "A"}), tmp_path)
    assert a[CHIRALITY].status is Status.FAIL
    assert a[CHIRALITY].details["centres_inversés"] == "A:CYS2:CA (attendu R d'après le CCD)"
    _, b = _run(_capped(tmp_path, altlocs={"A": "B"}), tmp_path)
    assert b[CHIRALITY].details["centres_inversés"].split("; ") == [
        "A:ALA1:CA (attendu S d'après le CCD)",
        "A:CYS2:CA (attendu R d'après le CCD)",
    ]


def test_the_mirror_of_a_whole_peptide_inverts_every_centre(capped_l: StructureInput) -> None:
    labels = capped_l.results["A"].report.residues
    mirrored = [dataclasses.replace(a, x=-a.x) for a in capped_l.structure.atoms]
    result = chirality(observed_residues(mirrored, labels))
    assert result.status is Status.FAIL
    assert len(result.details["centres_inversés"].split("; ")) == 6


def test_a_centre_without_a_neighbour_or_outside_the_ccd_is_not_verified() -> None:
    residues = _residues("1KV0.cif.gz", "B", "B")
    first = residues[0]
    no_cb = dataclasses.replace(first, atoms=tuple(a for a in first.atoms if a.name != "CB"))
    result = chirality([no_cb, *residues[1:]])
    assert result.status is Status.NOT_VERIFIED
    assert result.details["centres_non_jugés"] == f"{first.label}:CA (CB absent(s))"
    unknown = chirality([dataclasses.replace(first, name="MLE")])
    assert unknown.status is Status.NOT_VERIFIED


def test_hyp_centres_of_1g1z_are_judged() -> None:
    residues = _residues("1G1Z.cif.gz", "A")
    hyp = [r for r in residues if r.name == "HYP"]
    assert hyp
    result = chirality(hyp)
    assert result.status is Status.PASS
    assert result.details["centres_conformes"] == str(2 * len(hyp))


def test_a_planar_centre_has_no_threshold_the_sign_decides() -> None:
    """Q-M42b-5 : aucune borne de planéité, inscrite « à déterminer »."""
    result = chirality(_residues("1KV0.cif.gz", "B", "B"))
    assert result.details["borne_de_planéité"].startswith("à déterminer")


# --- structure.terminal_caps ------------------------------------------------------------------


def _atom(name: str, element: str, residue: str, xyz: tuple[float, float, float]) -> Atom:
    return Atom(1, name, element, residue, 99, "A", *xyz)


def _cap(name: str, atoms: list[Atom]) -> ObservedResidue:
    return ObservedResidue(f"A:{name}99", name, tuple(atoms))


def _junction(capped_l: StructureInput, side: str) -> Junction:
    junctions = capped_l.results["A"].report.junctions
    return junctions[0] if side == N_SIDE else junctions[-1]


def _nh2_n(capped_l: StructureInput) -> Atom:
    return next(a for a in capped_l.structure.atoms if a.residue_name == "NH2")


def _judge(
    capped_l: StructureInput, side: str, declared: str, residue: ObservedResidue, **kw: Any
) -> CapJudgement:
    component = CCD.get(declared)
    assert component is not None
    return judge_cap(
        side,
        component,
        residue,
        kw.pop("junction", _junction(capped_l, side)),
        CRITERIA,
        declaration_from_name=kw.pop("from_name", True),
    )


def test_nme_with_n_c_declared_n_methylamide_passes(capped_l: StructureInput) -> None:
    n = _nh2_n(capped_l)
    nme = _cap(
        "NME",
        [_atom("N", "N", "NME", (n.x, n.y, n.z)), _atom("C", "C", "NME", (n.x + 1.45, n.y, n.z))],
    )
    assert _judge(capped_l, C_SIDE, "NME", nme).status is Status.PASS


def test_n_c_declared_amide_fails_whatever_the_name(capped_l: StructureInput) -> None:
    n = _nh2_n(capped_l)
    atoms = [
        _atom("N", "N", "NH2", (n.x, n.y, n.z)),
        _atom("C", "C", "NH2", (n.x + 1.45, n.y, n.z)),
    ]
    judgement = _judge(capped_l, C_SIDE, "NH2", _cap("NH2", atoms))
    assert judgement.status is Status.FAIL
    assert "non conformes au CCD" in judgement.message


def test_nme_with_a_lone_n_declared_n_methylamide_fails(capped_l: StructureInput) -> None:
    n = _nh2_n(capped_l)
    lone = _cap("NME", [_atom("N", "N", "NME", (n.x, n.y, n.z))])
    assert _judge(capped_l, C_SIDE, "NME", lone).status is Status.FAIL


def test_nhe_carrying_ches_atoms_declared_amide_fails(capped_l: StructureInput) -> None:
    """Cas exigé par Firas : `NHE` n'est jamais un indice de groupe terminal (tampon CHES)."""
    ches = [("N", "N"), ("C1", "C"), ("C2", "C"), ("C3", "C"), ("C4", "C"), ("C5", "C")]
    ches += [
        ("C6", "C"),
        ("C7", "C"),
        ("C8", "C"),
        ("S", "S"),
        ("O1", "O"),
        ("O2", "O"),
        ("O3", "O"),
    ]
    n = _nh2_n(capped_l)
    atoms = [_atom(name, el, "NHE", (n.x + 1.5 * i, n.y, n.z)) for i, (name, el) in enumerate(ches)]
    judgement = _judge(capped_l, C_SIDE, "NH2", _cap("NHE", atoms))
    assert judgement.status is Status.FAIL
    assert "non conformes au CCD" in judgement.message


def test_acetyl_without_oxygen_fails_and_full_acetyl_passes(capped_l: StructureInput) -> None:
    """Q-M42b-3 : règle ACE acceptée, cas FAIL synthétique (acétyle sans O)."""
    ace = [a for a in capped_l.structure.atoms if a.residue_name == "ACE"]
    full = ObservedResidue("A:ACE0", "ACE", tuple(ace))
    assert _judge(capped_l, N_SIDE, "ACE", full).status is Status.PASS
    without_o = dataclasses.replace(full, atoms=tuple(a for a in ace if a.element != "O"))
    judgement = _judge(capped_l, N_SIDE, "ACE", without_o)
    assert judgement.status is Status.FAIL
    assert "non conformes au CCD" in judgement.message


def test_an_acetyl_whose_carbonyl_is_misnamed_fails(capped_l: StructureInput) -> None:
    """Atomes conformes, mais l'atome mesuré par la jonction n'est pas le C carbonyle."""
    ace = {a.name: a for a in capped_l.structure.atoms if a.residue_name == "ACE"}
    swapped = (
        dataclasses.replace(ace["C"], name="CH3"),
        dataclasses.replace(ace["CH3"], name="C"),
        ace["O"],
    )
    judgement = _judge(capped_l, N_SIDE, "ACE", ObservedResidue("A:ACE0", "ACE", swapped))
    assert judgement.status is Status.FAIL
    assert "n'est pas l'atome de liaison C du CCD" in judgement.message


def test_a_cap_without_a_bond_to_its_neighbour_fails(capped_l: StructureInput) -> None:
    broken = dataclasses.replace(
        _junction(capped_l, C_SIDE), category=JunctionCategory.BREAK_UNDECLARED
    )
    n = _nh2_n(capped_l)
    cap = _cap("NH2", [n])
    judgement = _judge(capped_l, C_SIDE, "NH2", cap, junction=broken)
    assert judgement.status is Status.FAIL
    assert "aucune liaison au résidu voisin" in judgement.message


def test_a_name_discord_is_a_failure_in_the_structure_route_and_a_warning_elsewhere(
    capped_l: StructureInput,
) -> None:
    """Q-M42b-2 : atomes conformes (un N lié) mais nom NME, déclaré amide."""
    n = _nh2_n(capped_l)
    named_nme = _cap("NME", [dataclasses.replace(n, residue_name="NME")])
    structure_route = _judge(capped_l, C_SIDE, "NH2", named_nme, from_name=True)
    other_source = _judge(capped_l, C_SIDE, "NH2", named_nme, from_name=False)
    assert structure_route.status is Status.FAIL
    assert other_source.status is Status.WARN
    assert cap_result([other_source], [], []).status is Status.WARN


def test_an_unobserved_terminus_is_reported_without_judgement(tmp_path: Path) -> None:
    config = _config(
        REFERENCE / "1ORC.cif.gz",
        ("A",),
        altlocs={"A": "A"},
        decisions={"A": {"unobserved_termini": "observed_segment"}},
    )
    _, results = _run(config, tmp_path)
    assert results[TERMINAL_CAPS].status is Status.NOT_VERIFIED
    assert "extrémité N de A:GLN3…A:ASN61 non observée" in results[TERMINAL_CAPS].message
    assert results[MISSING_HEAVY_ATOMS].status is Status.FAIL


def test_no_judged_end_is_a_failure_never_a_pass() -> None:
    assert cap_result([], [], []).status is Status.FAIL


def test_a_real_junction_measured_the_capped_l_peptide_caps(capped_l: StructureInput) -> None:
    statuses = [j.geometry_status for j in capped_l.results["A"].report.junctions]
    assert statuses[0] is statuses[-1] is JunctionGeometryStatus.TERMINAL_CAP
    n = _nh2_n(capped_l)
    last_c = next(a for a in capped_l.structure.atoms if a.residue_name == "GLY" and a.name == "C")
    distance = math.dist((n.x, n.y, n.z), (last_c.x, last_c.y, last_c.z))
    assert CRITERIA.min_distance <= distance <= CRITERIA.max_distance("C", "N")


# --- Fichiers synthétiques inchangés ----------------------------------------------------------


def test_the_synthetic_files_used_here_are_unchanged() -> None:
    expected = {
        "capped_l_peptide.cif": "cbc74d6617e23a56d891407864973f6f31569e66480acbce92be646de9a8d11f",
    }
    for name, digest in expected.items():
        assert hashlib.sha256((DATA / name).read_bytes()).hexdigest() == digest


# --- Lacunes trouvées par les défauts injectés (S13, S14, S22 au premier passage) -----------


def test_a_cap_with_the_right_count_but_a_wrong_element_fails(capped_l: StructureInput) -> None:
    """Un seul atome lourd, mais un carbone : ce n'est pas le N de NH2, quel que soit son nom."""
    n = _nh2_n(capped_l)
    carbon = _cap("NH2", [dataclasses.replace(n, element="C")])
    judgement = _judge(capped_l, C_SIDE, "NH2", carbon)
    assert judgement.status is Status.FAIL
    assert "non conformes au CCD" in judgement.message


def test_a_cap_with_the_right_elements_but_wrong_bonds_fails(capped_l: StructureInput) -> None:
    """NME dont le C n'est pas lié au N, et acétyle sans liaison C–O (atomes à 3,0 Å, au-delà
    des critères covalents sourcés)."""
    n = _nh2_n(capped_l)
    apart = _cap(
        "NME",
        [_atom("N", "N", "NME", (n.x, n.y, n.z)), _atom("C", "C", "NME", (n.x + 3.0, n.y, n.z))],
    )
    assert _judge(capped_l, C_SIDE, "NME", apart).status is Status.FAIL
    ace = {a.name: a for a in capped_l.structure.atoms if a.residue_name == "ACE"}
    c, ch3 = ace["C"], ace["CH3"]
    # O éloigné de 3 Å du C carbonyle : C, O et CH3 présents, mais la liaison C–O manque.
    o = dataclasses.replace(ace["O"], x=c.x + 3.0, y=c.y, z=c.z)
    wrong = ObservedResidue("A:ACE0", "ACE", (c, ch3, o))
    judgement = _judge(capped_l, N_SIDE, "ACE", wrong)
    assert judgement.status is Status.FAIL
    assert "non conformes au CCD" in judgement.message


def _renamed_cap(capped_l: StructureInput, old: str, new: str) -> StructureInput:
    """Sortie construite où le groupe terminal `old` porte le nom `new`, la déclaration du
    `Peptide` restant celle de `old` : cas d'une discordance nom / déclaration."""
    result = capped_l.results["A"]
    report = result.report
    (label,) = [r for r in report.residues if f":{old}" in r]
    renamed = label.replace(f":{old}", f":{new}")

    def swap(text: str) -> str:
        return renamed if text == label else text

    atoms = tuple(
        dataclasses.replace(a, residue_name=new) if a.residue_id.label() == label else a
        for a in capped_l.structure.atoms
    )
    new_report = dataclasses.replace(
        report,
        residues=tuple(swap(r) for r in report.residues),
        junctions=tuple(
            dataclasses.replace(j, before=swap(j.before), after=swap(j.after))
            for j in report.junctions
        ),
        components=tuple(
            dataclasses.replace(
                c, residue=swap(c.residue), name=new if c.residue == label else c.name
            )
            for c in report.components
        ),
    )
    return dataclasses.replace(
        capped_l,
        structure=dataclasses.replace(capped_l.structure, atoms=atoms),
        results={"A": dataclasses.replace(result, report=new_report)},
    )


def test_in_the_structure_route_a_name_discord_fails_through_the_check(
    capped_l: StructureInput,
) -> None:
    """Q-M42b-2 par le contrôle lui-même : un seul N lié (atomes d'amide), nommé NME, alors
    que le `Peptide` déclare une amide ; la déclaration vient du nom, donc `FAIL`, pas `WARN`."""
    assert capped_l.peptides[0].c_terminus.key == "amide"
    result = terminal_caps(_renamed_cap(capped_l, "NH2", "NME"))
    assert result.status is Status.FAIL
    assert "nom NME discordant (déclaration tirée du nom : échec)" in result.message


# --- Revue de code (/code-review, niveau high, 3 décembre 2026) ------------------------------


def test_an_nme_methyl_named_by_an_engine_is_neither_missing_nor_misjudged(
    capped_l: StructureInput,
) -> None:
    """Constat 1 : NME écrit `N`, `CH3` (noms de tleap ou CHARMM-GUI). Les groupes terminaux
    ne sont pas jugés par nom d'atome dans `missing_heavy_atoms`, mais par `terminal_caps`."""
    n = _nh2_n(capped_l)
    nme = _cap(
        "NME",
        [_atom("N", "N", "NME", (n.x, n.y, n.z)), _atom("CH3", "C", "NME", (n.x + 1.45, n.y, n.z))],
    )
    missing = missing_heavy_atoms([nme])
    assert missing.status is Status.PASS
    assert missing.details["groupes_terminaux_jugés_par_terminal_caps"] == nme.label
    assert _judge(capped_l, C_SIDE, "NME", nme).status is Status.PASS
    assert missing_heavy_atoms([nme], caps=frozenset()).status is Status.FAIL


def test_a_cap_too_large_for_permutations_fails_without_hanging(capped_l: StructureInput) -> None:
    """Constat 2 : un groupe conjugué volumineux n'est pas jugé par permutations (borne de
    calcul), il rend un `FAIL` « non jugé » au lieu de bloquer l'étape."""
    from types import MappingProxyType

    from pepforge.residues.ccd import CcdComponent

    names = [f"C{i}" for i in range(9)]
    big = CcdComponent(
        comp_id="BIG",
        name="groupe synthétique",
        sha256="",
        pdbx_modified_date="",
        heavy_atoms=MappingProxyType({name: "C" for name in names}),
        heavy_bonds=tuple(itertools.pairwise(names)),
        hydrogens=(),
        leaving_atoms=(),
        leaving_heavy_atoms=MappingProxyType({}),
        leaving_heavy_bonds=(),
        stereo_centers=(),
    )
    atoms = [_atom(name, "C", "BIG", (1.5 * i, 0.0, 0.0)) for i, name in enumerate(names)]
    judgement = judge_cap(
        N_SIDE,
        big,
        _cap("BIG", atoms),
        _junction(capped_l, N_SIDE),
        CRITERIA,
        declaration_from_name=True,
    )
    assert judgement.status is Status.FAIL
    assert "non jugé" in judgement.message and "à implémenter" in judgement.message


def test_a_selection_refusal_survives_pickling() -> None:
    """Constat 3 : motifs et catégories conservés par `pickle` et `copy`."""
    import copy
    import pickle

    error = SelectionRefusedError("m", ("a",), (RefusalCategory.MIXED,))
    for clone in (pickle.loads(pickle.dumps(error)), copy.copy(error)):
        assert str(clone) == "m"
        assert clone.reasons == ("a",) and clone.categories == (RefusalCategory.MIXED,)


def test_an_invalid_ccd_table_is_a_reference_data_error(monkeypatch: pytest.MonkeyPatch) -> None:
    """Constat 4 : exception dédiée (règle de code 5), jamais un `ValueError` nu."""
    from pepforge.exceptions import ReferenceDataError
    from pepforge.residues import ccd

    for data in ({"source": "s", "components": {}}, {"components": {"ALA": {}}}):
        monkeypatch.setattr(ccd, "read_data_file", lambda name, data=data: data)
        ccd.load_ccd_components.cache_clear()
        with pytest.raises(ReferenceDataError):
            ccd.load_ccd_components()
    monkeypatch.undo()
    ccd.load_ccd_components.cache_clear()
    assert len(ccd.load_ccd_components().components) == 25


def test_missing_ideal_coordinates_are_refused_by_the_derivation(tmp_path: Path) -> None:
    """Constat 5 : `?` dans les coordonnées idéales d'un centre → refus, jamais un signe."""
    pytest.importorskip("gemmi")
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "ccd_components", root / "validation" / "ccd_components.py"
    )
    assert spec is not None and spec.loader is not None
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    source = root / "src" / "pepforge" / "residues" / "data" / "ccd" / "ALA.cif"
    lines = source.read_text(encoding="ascii").splitlines()
    for i, line in enumerate(lines):
        tokens = line.split()
        if tokens[:2] == ["ALA", "CA"] and len(tokens) == 21:
            tokens[15:18] = ["?", "?", "?"]
            lines[i] = " ".join(tokens)
    copy_path = tmp_path / "ALA.cif"
    copy_path.write_text("\n".join(lines) + "\n", encoding="ascii")
    with pytest.raises(ValueError, match="coordonnées idéales absentes"):
        script.component(copy_path)


def test_the_expected_step_5_line_never_accompanies_a_failure(capped_l: StructureInput) -> None:
    """Constat 6 : avec un échec réel, le message ne dit pas « comportement attendu »."""
    produced = [check(capped_l) for check in STRUCTURE_INPUT_CHECKS]
    produced = [
        CheckResult(CHIRALITY, Status.FAIL, "inversé") if r.check_id == CHIRALITY else r
        for r in produced
    ]
    produced += [
        CheckResult(c.control_id, Status.PASS, "simulé")
        for c in requested(LEVEL0)
        if c.control_id.startswith(
            ("inventory.", "script.", "peptide.", "protonation.", "solvation.", "protocol.")
        )
    ]
    verdict = level_verdict(LEVEL0, produced, InputRoute.STRUCTURE_3D, FREE)
    assert verdict.blocked
    assert "comportement attendu" not in verdict.message


def test_a_refusal_is_recorded_only_when_the_altloc_check_is_requested(tmp_path: Path) -> None:
    """Constat 8 : sans `structure.altlocs_resolved` parmi les contrôles, aucun résultat
    n'est ajouté pour lui ; le refus est relevé tel quel."""
    junction_only = [c for c in STRUCTURE_INPUT_CHECKS if c.check_id != ALTLOCS_RESOLVED]
    context = StageContext(config=_capped(tmp_path), workdir=tmp_path, journal=Journal())
    with pytest.raises(SelectionRefusedError):
        run_structure_input(None, context, checks=junction_only)
    assert "input.structure" not in context.check_results


# --- M4.4 : refus d'extraction après une sélection réussie (carte de Firas, 13 h 55 UTC) ------


def test_an_extraction_refusal_after_selection_still_judges_the_selection(
    tmp_path: Path,
) -> None:
    """Cas B-3 (`{B: A}`) : la sélection est faite, l'extraction refuse ; le résultat de
    `structure.altlocs_resolved` est inscrit (`PASS`), puis le refus est relevé tel quel."""
    from pepforge.exceptions import ExtractionRefusedError
    from pepforge.pipeline.stages import SelectedExtractionRefusedError

    config = _config(REFERENCE / "1KV0.cif.gz", ("B",), altlocs={"B": "A"})
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    with pytest.raises(ExtractionRefusedError) as caught:
        run_structure_input(None, context)
    error = caught.value
    assert isinstance(error, SelectedExtractionRefusedError)
    assert isinstance(error.__cause__, ExtractionRefusedError)
    assert str(error) == str(error.__cause__) and error.report is error.__cause__.report
    assert error.chains == ("B",)
    (result,) = context.check_results["input.structure"]
    assert result.check_id == ALTLOCS_RESOLVED and result.status is Status.PASS
    actions = [entry.action for entry in context.journal.entries]
    assert "structure_extraction_refused_check" in actions


def test_an_extraction_refusal_without_the_altloc_check_records_nothing(tmp_path: Path) -> None:
    from pepforge.pipeline.stages import SelectedExtractionRefusedError

    config = _config(REFERENCE / "1KV0.cif.gz", ("B",), altlocs={"B": "A"})
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    junction_only = [c for c in STRUCTURE_INPUT_CHECKS if c.check_id != ALTLOCS_RESOLVED]
    with pytest.raises(SelectedExtractionRefusedError):
        run_structure_input(None, context, checks=junction_only)
    assert "input.structure" not in context.check_results


def test_the_selected_extraction_refusal_survives_pickling(tmp_path: Path) -> None:
    import pickle

    from pepforge.pipeline.stages import SelectedExtractionRefusedError

    config = _config(REFERENCE / "1KV0.cif.gz", ("B",), altlocs={"B": "A"})
    context = StageContext(config=config, workdir=tmp_path, journal=Journal())
    with pytest.raises(SelectedExtractionRefusedError) as caught:
        run_structure_input(None, context)
    copy = pickle.loads(pickle.dumps(caught.value))
    assert str(copy) == str(caught.value) and copy.chains == ("B",)
    assert copy.atoms == caught.value.atoms
