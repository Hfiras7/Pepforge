"""Hydrogènes et extrémités (module 5, M5.1).

Décisions de Firas du 3 décembre 2026 (17 h 35 et 22 h 17 UTC) : Q-M5-1 et Q-M5-5 ;
Q-M5.0-1 à 6 et Q-M5.0-8. Trois niveaux :

- inventaire (`expected_hydrogens`) : table attendue de M5.0, comptée à la main, pour les
  12 peptides de référence, `capped_l_peptide` et Ac-GGG-NHMe ;
- placement (`HydrogenPlacer`) : géométrie de chaque règle relue sur la structure produite ;
- contrôle `structure.hydrogens` et étape `HydrogenStage`, de bout en bout sur des fichiers.
"""

from __future__ import annotations

import dataclasses
import math
from pathlib import Path
from typing import Any

import pytest

from contracts import assert_stage_contract
from pepforge.build import HydrogenPlacer, ResidueSite, StructureModifier, place_by_internal
from pepforge.checks import Status, audit
from pepforge.config import (
    PrepConfig,
    SimulationGoal,
    StructureSelection,
    ValidationLevel,
)
from pepforge.core import Link, LinkKind, ProtonationResult
from pepforge.core.structure import Atom, Connection, Structure
from pepforge.exceptions import (
    ChemistryError,
    ConfigurationError,
    QualityCheckError,
    ReferenceDataError,
    StructureError,
)
from pepforge.io.retrieval import load_local_file
from pepforge.io.sequence import parse_sequence
from pepforge.io.structure import declared_revision
from pepforge.pipeline import (
    HYDROGEN_CHECKS,
    STRUCTURE_INPUT_CHECKS,
    STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS,
    HydrogenInput,
    HydrogenOutput,
    HydrogenStage,
    ProtonationStage,
    StageContext,
    StructureInput,
    hydrogen_sites,
    run_stage,
)
from pepforge.pipeline.structure_checks import (
    CLASHES_INTRACHAIN,
    HYDROGENS,
    hydrogens,
    run_structure_input,
)
from pepforge.report.journal import Journal
from pepforge.residues.hydrogens import (
    Placement,
    ResidueRole,
    expected_hydrogens,
    load_ccd_geometry,
    load_hydrogen_rules,
    residue_roles,
)

DATA = Path(__file__).parent / "data" / "structures"
CAPPED_L = DATA / "capped_l_peptide.pdb"
RULES = load_hydrogen_rules()
CCD = load_ccd_geometry()

Vec = tuple[float, float, float]

HYDROGENS_ONLY = tuple(check for check in HYDROGEN_CHECKS if check.check_id == HYDROGENS)
"""Contrôle des hydrogènes seul : `capped_l_peptide` (Ac-ACTIG-NH2, chaînes latérales du CCD
idéal) porte un chevauchement connu (A:ILE4:HG22–A:ILE4:HD13, 0,47 Å, M5.3) qui ferait
échouer l'étape avant les vérifications de ces tests ; il est jugé à part
(`test_capped_l_peptide_has_the_known_ile_overlap`)."""


# --- Outils de test -------------------------------------------------------------------------


def _xyz(atom: Atom) -> Vec:
    return (atom.x, atom.y, atom.z)


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _angle(a: Vec, b: Vec, c: Vec) -> float:
    u, v = _sub(a, b), _sub(c, b)
    return math.degrees(math.acos(_dot(u, v) / math.sqrt(_dot(u, u) * _dot(v, v))))


def _dihedral(a: Vec, b: Vec, c: Vec, d: Vec) -> float:
    """Dièdre a–b–c–d en degrés (convention IUPAC : 180° = anti)."""
    b0, b1, b2 = _sub(a, b), _sub(c, b), _sub(d, c)
    norm = math.sqrt(_dot(b1, b1))
    b1 = (b1[0] / norm, b1[1] / norm, b1[2] / norm)
    v = _sub(b0, tuple(_dot(b0, b1) * x for x in b1))  # type: ignore[arg-type]
    w = _sub(b2, tuple(_dot(b2, b1) * x for x in b1))  # type: ignore[arg-type]
    return math.degrees(math.atan2(_dot(_cross(b1, v), w), _dot(v, w)))


def _roles(text: str, ph: float, **protonation: str) -> tuple[ResidueRole, ...]:
    peptide = parse_sequence(text, notation="one_letter")
    return _roles_of(peptide, ph, **protonation)


def _roles_of(peptide: Any, ph: float, **protonation: str) -> tuple[ResidueRole, ...]:
    context = StageContext(
        config=PrepConfig(ph=ph, protonation=dict(protonation)), workdir=Path(".")
    )
    return residue_roles(ProtonationStage().run(peptide, context))


def _count(roles: tuple[ResidueRole, ...]) -> int:
    return sum(len(expected_hydrogens(role, RULES, CCD)) for role in roles)


def _names(role: ResidueRole) -> list[str]:
    return [h.name for h in expected_hydrogens(role, RULES, CCD)]


def _config(path: Path, ph: float, **protonation: str) -> PrepConfig:
    retrieved = load_local_file(str(path))
    return PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection(
            chains=("A",),
            sha256=retrieved.content_sha256,
            revision=declared_revision(retrieved),
            model=1,
        ),
        ph=ph,
        goal=SimulationGoal.FREE_PEPTIDE,
        validation_level=ValidationLevel.FILE_CONFORMITY,
        protonation=dict(protonation),
    )


def _input(path: Path, ph: float, tmp_path: Path, **protonation: str) -> tuple[Any, ...]:
    context = StageContext(config=_config(path, ph, **protonation), workdir=tmp_path)
    structure_input = run_structure_input(
        None, context, checks=STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS
    )
    (peptide,) = structure_input.peptides
    protonation_result = ProtonationStage().run(peptide, context)
    return context, structure_input, protonation_result


def _hydrogenate(
    path: Path, ph: float, tmp_path: Path, **protonation: str
) -> tuple[StageContext, HydrogenOutput]:
    context, structure_input, protonation_result = _input(path, ph, tmp_path, **protonation)
    output = run_stage(
        HydrogenStage(),
        HydrogenInput(structure_input, protonation_result),
        context,
        HYDROGENS_ONLY,
    )
    return context, output


def _free_termini_file(tmp_path: Path) -> Path:
    """`capped_l_peptide` sans ACE ni NH2, avec un OXT : H-ACTIG-OH.

    OXT est posé sur l'axe C→N(NH2) du fichier, à 1,25 Å de C : géométrie de test, sans
    valeur de référence ; les hydrogènes de l'acide en dépendent seulement par leur repère.
    """
    lines: list[str] = []
    c_gly = n_cap = None
    for line in CAPPED_L.read_text(encoding="utf-8").splitlines():
        record = line[:6]
        if record.startswith(("HET ", "TER")):
            continue
        if record in ("ATOM  ", "HETATM"):
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if line[17:20] == "NH2":
                n_cap = xyz
            if line[17:20] in ("ACE", "NH2"):
                continue
            if line[17:20] == "GLY" and line[12:16].strip() == "C":
                c_gly = xyz
        if line.startswith("END"):
            assert c_gly is not None and n_cap is not None
            axis = _sub(n_cap, c_gly)
            scale = 1.25 / math.sqrt(_dot(axis, axis))
            o = tuple(c + scale * d for c, d in zip(c_gly, axis, strict=True))
            lines.append(
                f"ATOM     34  OXT GLY A   5    {o[0]:8.3f}{o[1]:8.3f}{o[2]:8.3f}"
                "  1.00 10.00           O  "
            )
        lines.append(line)
    path = tmp_path / "free_termini.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _atoms(structure: Structure, label: str) -> dict[str, Atom]:
    return {a.name: a for a in structure.atoms if a.residue_id.label() == label}


# --- Inventaire attendu : table de M5.0 (comptée à la main) ---------------------------------


@pytest.mark.parametrize(
    ("sequence", "ph", "protonation", "total"),
    [
        ("H-GGG-OH", 7.4, {}, 11),
        ("Ac-GGG-NH2", 7.4, {}, 14),
        ("Ac-KDEY-NH2", 7.4, {}, 37),
        ("Ac-EEEE-NH2", 7.4, {}, 29),
        ("H-GDG-OH", 2.0, {}, 14),
        ("Ac-GHG-NH2", 5.0, {}, 19),
        ("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}, 18),
        ("H-CG-OH", 7.4, {}, 10),
        ("Ac-RGDS-NH2", 7.4, {}, 30),
        ("H-RGDS-OH", 7.4, {}, 27),
        ("Ac-ACTIG-NH2", 7.4, {}, 36),
        ("Ac-GGG-NHMe", 7.4, {}, 16),
    ],
)
def test_reference_peptides_match_the_hand_counted_table(
    sequence: str, ph: float, protonation: dict[str, str], total: int
) -> None:
    assert _count(_roles(sequence, ph, **protonation)) == total


def test_a_disulfide_bridge_removes_both_thiol_hydrogens() -> None:
    peptide = parse_sequence("H-CGC-OH", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 1, 3)
    )
    roles = _roles_of(peptide, 7.4)
    assert _count(roles) == 13
    assert "HG" not in _names(roles[0]) and "HG" not in _names(roles[2])


def test_histidine_without_imposed_tautomer_is_refused_before_any_hydrogen() -> None:
    with pytest.raises(ChemistryError):
        _roles("Ac-GHG-NH2", 7.4)


@pytest.mark.parametrize(
    ("comp_id", "state", "count", "names"),
    [
        ("GLY", "", 3, ["H", "HA2", "HA3"]),
        ("ALA", "", 5, ["H", "HA", "HB1", "HB2", "HB3"]),
        ("SER", "", 5, ["H", "HA", "HB2", "HB3", "HG"]),
        ("CYS", "cys_protonated", 5, ["H", "HA", "HB2", "HB3", "HG"]),
        ("CYS", "cys_deprotonated", 4, ["H", "HA", "HB2", "HB3"]),
        ("THR", "", 7, ["H", "HA", "HB", "HG1", "HG21", "HG22", "HG23"]),
        ("ASP", "asp_deprotonated", 4, ["H", "HA", "HB2", "HB3"]),
        ("ASP", "asp_protonated", 5, ["H", "HA", "HB2", "HB3", "HD2"]),
        ("GLU", "glu_deprotonated", 6, ["H", "HA", "HB2", "HB3", "HG2", "HG3"]),
        ("GLU", "glu_protonated", 7, ["H", "HA", "HB2", "HB3", "HG2", "HG3", "HE2"]),
        ("TYR", "tyr_protonated", 9, ["H", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HH"]),
        ("TYR", "tyr_deprotonated", 8, ["H", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2"]),
        ("HIS", "his_protonated", 8, ["H", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2"]),
        ("HIS", "his_delta", 7, ["H", "HA", "HB2", "HB3", "HD1", "HD2", "HE1"]),
        ("HIS", "his_epsilon", 7, ["H", "HA", "HB2", "HB3", "HD2", "HE1", "HE2"]),
        ("PRO", "", 7, ["HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3"]),
    ],
)
def test_internal_residue_hydrogens_by_state(
    comp_id: str, state: str, count: int, names: list[str]
) -> None:
    found = _names(ResidueRole(comp_id, side_chain_state=state))
    assert len(found) == count
    assert sorted(found) == sorted(names)


def test_ile_lys_and_arg_counts() -> None:
    assert len(_names(ResidueRole("ILE"))) == 11
    assert len(_names(ResidueRole("LYS", side_chain_state="lys_protonated"))) == 13
    assert len(_names(ResidueRole("ARG", side_chain_state="arg_protonated"))) == 13


def test_neutral_lysine_loses_hz3_only() -> None:
    names = _names(ResidueRole("LYS", side_chain_state="lys_deprotonated"))
    assert len(names) == 12
    assert {"HZ1", "HZ2"} <= set(names) and "HZ3" not in names


def test_lysine_ammonium_takes_the_ammonium_length_only_when_protonated() -> None:
    protonated = expected_hydrogens(
        ResidueRole("LYS", side_chain_state="lys_protonated"), RULES, CCD
    )
    neutral = expected_hydrogens(
        ResidueRole("LYS", side_chain_state="lys_deprotonated"), RULES, CCD
    )
    assert {h.name for h in protonated if h.ammonium} == {"HZ1", "HZ2", "HZ3"}
    assert not any(h.ammonium for h in neutral)


def test_neutral_arginine_is_refused_with_a_named_reason() -> None:
    with pytest.raises(ChemistryError, match="tautomère"):
        expected_hydrogens(ResidueRole("ARG", side_chain_state="arg_deprotonated"), RULES, CCD)


def test_an_unknown_state_has_no_default() -> None:
    with pytest.raises(ReferenceDataError, match="sans règle"):
        expected_hydrogens(ResidueRole("LYS", side_chain_state="lys_zwitterion"), RULES, CCD)


def test_a_component_outside_the_versioned_ccd_is_refused() -> None:
    with pytest.raises(ReferenceDataError, match="absent du CCD versionné"):
        expected_hydrogens(ResidueRole("XYZ"), RULES, CCD)


def test_the_acetyl_cap_loses_its_aldehyde_hydrogen() -> None:
    assert sorted(_names(ResidueRole("ACE", cap=True))) == ["H1", "H2", "H3"]


def test_the_amide_and_methylamide_caps() -> None:
    amide = expected_hydrogens(ResidueRole("NH2", cap=True), RULES, CCD)
    assert {h.name for h in amide} == {"HN1", "HN2"}
    assert {h.placement for h in amide} == {Placement.AMIDE_CAP}
    nme = {
        h.name: h.placement for h in expected_hydrogens(ResidueRole("NME", cap=True), RULES, CCD)
    }
    assert set(nme) == {"HN2", "H1", "H2", "H3"}
    assert nme["HN2"] is Placement.BISECTOR


def test_n_terminal_ammonium_names_and_rule() -> None:
    role = ResidueRole("ALA", first=True, n_terminus="free_amine", n_state="nterm_protonated")
    expected = expected_hydrogens(role, RULES, CCD)
    nitrogen = [h for h in expected if h.parent == "N"]
    assert [h.name for h in nitrogen] == list(RULES.nterm_ammonium_names)
    assert all(h.placement is Placement.NTERM_AMMONIUM and h.ammonium for h in nitrogen)
    assert "H" not in [h.name for h in expected]


def test_n_terminal_neutral_amine_takes_the_ccd_names() -> None:
    role = ResidueRole("ALA", first=True, n_terminus="free_amine", n_state="nterm_deprotonated")
    nitrogen = [h.name for h in expected_hydrogens(role, RULES, CCD) if h.parent == "N"]
    assert nitrogen == ["H", "H2"]


def test_n_terminal_proline() -> None:
    charged = ResidueRole("PRO", first=True, n_terminus="free_amine", n_state="nterm_protonated")
    neutral = ResidueRole("PRO", first=True, n_terminus="free_amine", n_state="nterm_deprotonated")
    capped = ResidueRole("PRO", first=True, n_terminus="acetyl")
    assert [h.name for h in expected_hydrogens(charged, RULES, CCD) if h.parent == "N"] == [
        "H2",
        "H3",
    ]
    assert [h.name for h in expected_hydrogens(neutral, RULES, CCD) if h.parent == "N"] == ["H"]
    assert [h for h in expected_hydrogens(capped, RULES, CCD) if h.parent == "N"] == []


def test_c_terminal_acid() -> None:
    acid = ResidueRole("GLY", last=True, c_terminus="free_acid", c_state="cterm_protonated")
    base = ResidueRole("GLY", last=True, c_terminus="free_acid", c_state="cterm_deprotonated")
    assert "HXT" in _names(acid)
    assert "HXT" not in _names(base)


@pytest.mark.parametrize(
    "role",
    [
        ResidueRole("ALA", first=True, n_terminus="free_amine"),
        ResidueRole("ALA", first=True, n_terminus="unobserved"),
        ResidueRole("ALA", first=True, n_terminus=""),
        ResidueRole("ALA", last=True, c_terminus="free_acid"),
        ResidueRole("ALA", last=True, c_terminus="unobserved"),
    ],
)
def test_an_undecided_terminus_is_refused_without_default(role: ResidueRole) -> None:
    with pytest.raises(ChemistryError, match="aucun"):
        expected_hydrogens(role, RULES, CCD)


def test_residue_roles_follow_the_chain_with_caps() -> None:
    roles = _roles("Ac-GHG-NHMe", 7.4, **{"2": "his_delta"})
    assert [r.comp_id for r in roles] == ["ACE", "GLY", "HIS", "GLY", "NME"]
    assert roles[0].cap and roles[-1].cap
    assert roles[1].first and roles[1].n_terminus == "acetyl"
    assert roles[3].last and roles[3].c_terminus == "n_methylamide"
    assert roles[2].side_chain_state == "his_delta"


# --- Placement : géométrie relue sur la structure produite -----------------------------------


def test_place_by_internal_reproduces_its_internal_coordinates() -> None:
    a, b, c = (1.0, 0.3, -0.2), (0.0, 0.0, 0.0), (0.4, 1.4, 0.1)
    for dihedral in (180.0, -60.0, 60.0, 0.0):
        d = place_by_internal(a, b, c, 1.04, 109.5, dihedral)
        assert math.dist(c, d) == pytest.approx(1.04, abs=1e-9)
        assert _angle(b, c, d) == pytest.approx(109.5, abs=1e-9)
        found = _dihedral(a, b, c, d)
        assert math.cos(math.radians(found - dihedral)) == pytest.approx(1.0, abs=1e-12)


@pytest.fixture(scope="module")
def capped(tmp_path_factory: pytest.TempPathFactory) -> tuple[StageContext, HydrogenOutput]:
    return _hydrogenate(CAPPED_L, 7.4, tmp_path_factory.mktemp("capped"))


def test_capped_l_peptide_end_to_end(capped: tuple[StageContext, HydrogenOutput]) -> None:
    context, output = capped
    hydrogen_count = sum(1 for a in output.structure.atoms if a.element == "H")
    assert hydrogen_count == 36
    (result,) = context.check_results["build.hydrogens"]
    assert result.check_id == HYDROGENS
    assert result.status is Status.PASS
    assert result.details["hydrogènes_jugés"] == "36"
    assert "sans optimisation" in result.message
    assert "A:CYS2:HG CCD 1.344" in result.details["longueurs_du_CCD_écartées"]


def test_hydrogens_follow_their_residue_and_serials_are_renumbered(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    atoms = output.structure.atoms
    assert [a.serial for a in atoms] == list(range(1, len(atoms) + 1))
    labels = [a.residue_id.label() for a in atoms]
    blocks = [label for i, label in enumerate(labels) if i == 0 or labels[i - 1] != label]
    assert len(blocks) == len(set(blocks)), "chaque résidu forme un seul bloc"
    for label in blocks:
        elements = [a.element for a in atoms if a.residue_id.label() == label]
        first_h = elements.index("H")
        assert set(elements[first_h:]) == {"H"}, "hydrogènes après les atomes lourds"


def test_backbone_amide_hydrogens_lie_on_the_outer_bisector(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    s = output.structure
    pairs = [("A:ACE0", "A:ALA1"), ("A:ALA1", "A:CYS2"), ("A:THR3", "A:ILE4")]
    for previous, label in pairs:
        prev, here = _atoms(s, previous), _atoms(s, label)
        c, n, ca, h = _xyz(prev["C"]), _xyz(here["N"]), _xyz(here["CA"]), _xyz(here["H"])
        assert math.dist(n, h) == pytest.approx(RULES.lengths["nitrogen"], abs=1e-6)
        assert _angle(c, n, h) == pytest.approx(_angle(ca, n, h), abs=1e-6)
        total = _angle(c, n, h) + _angle(ca, n, h) + _angle(c, n, ca)
        assert total == pytest.approx(360.0, abs=1e-6), "H dans le plan C(i-1)–N–CA"


def test_the_amide_cap_hydrogens(capped: tuple[StageContext, HydrogenOutput]) -> None:
    _, output = capped
    gly, cap = _atoms(output.structure, "A:GLY5"), _atoms(output.structure, "A:NH26")
    o, c, n = _xyz(gly["O"]), _xyz(gly["C"]), _xyz(cap["N"])
    anti, syn = RULES.amide_cap_dihedrals
    for name, dihedral in ((RULES.amide_cap_anti, anti), (RULES.amide_cap_syn, syn)):
        h = _xyz(cap[name])
        assert math.dist(n, h) == pytest.approx(RULES.lengths["nitrogen"], abs=1e-6)
        assert _angle(c, n, h) == pytest.approx(RULES.amide_cap_angle, abs=1e-6)
        found = _dihedral(o, c, n, h)
        assert math.cos(math.radians(found - dihedral)) == pytest.approx(1.0, abs=1e-9)


def test_ccd_hydrogens_keep_the_ccd_direction_with_the_nuclear_length(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    """Q-M5.0-2 (b) : angle H–X–voisin du CCD idéal, longueur du jeu « noyau »."""
    _, output = capped
    cys = _atoms(output.structure, "A:CYS2")
    ideal = CCD.components["CYS"].atoms
    assert math.dist(_xyz(cys["SG"]), _xyz(cys["HG"])) == pytest.approx(1.3, abs=1e-6)
    measured = _angle(_xyz(cys["CB"]), _xyz(cys["SG"]), _xyz(cys["HG"]))
    reference = _angle(ideal["CB"].ideal, ideal["SG"].ideal, ideal["HG"].ideal)
    assert measured == pytest.approx(reference, abs=0.5)


def test_the_placer_is_a_structure_modifier_and_leaves_its_input_unchanged(
    tmp_path: Path,
) -> None:
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    placer = HydrogenPlacer(hydrogen_sites(structure_input, protonation))
    assert isinstance(placer, StructureModifier)
    before = structure_input.structure
    journal = Journal()
    after = placer.apply(before, journal)
    assert not any(a.element == "H" for a in before.atoms)
    assert sum(1 for a in after.atoms if a.element == "H") == 36
    actions = [e.action for e in journal.entries]
    assert actions.count("place_hydrogens") == 7
    assert actions[-1] == "renumber_atoms"


def test_placed_lengths_come_from_the_nuclear_set_not_from_the_ccd(tmp_path: Path) -> None:
    """Q-M5.0-2 (b), sans passer par le contrôle : S–H 1,30 Å (CCD 1,344), O–H 0,98 (0,967)."""
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    placement = HydrogenPlacer(hydrogen_sites(structure_input, protonation)).place(
        structure_input.structure, Journal()
    )
    cys = _atoms(placement.structure, "A:CYS2")
    thr = _atoms(placement.structure, "A:THR3")
    assert math.dist(_xyz(cys["SG"]), _xyz(cys["HG"])) == pytest.approx(1.3, abs=1e-6)
    assert math.dist(_xyz(thr["OG1"]), _xyz(thr["HG1"])) == pytest.approx(0.98, abs=1e-6)
    (report,) = [r for r in placement.residues if r.label == "A:CYS2"]
    assert report.ccd_length_differences == {"HG": "CCD 1.344 Å ; jeu noyau 1.30 Å"}


def test_each_site_knows_its_previous_residue(tmp_path: Path) -> None:
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    sites = hydrogen_sites(structure_input, protonation)
    assert [s.previous for s in sites] == [
        None,
        "A:ACE0",
        "A:ALA1",
        "A:CYS2",
        "A:THR3",
        "A:ILE4",
        "A:GLY5",
    ]


def test_the_stage_contract(tmp_path: Path) -> None:
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    assert_stage_contract(
        HydrogenStage(),  # type: ignore[arg-type]
        HydrogenInput(structure_input, protonation),
        tmp_path,
        _config(CAPPED_L, 7.4),
    )


@pytest.mark.parametrize(
    ("ph", "total", "n_names", "hxt"),
    [
        (7.4, 33, ["H1", "H2", "H3"], False),
        (2.0, 34, ["H1", "H2", "H3"], True),
        (12.0, 31, ["H", "H2"], False),
    ],
)
def test_free_termini_end_to_end(
    tmp_path: Path, ph: float, total: int, n_names: list[str], hxt: bool
) -> None:
    context, output = _hydrogenate(_free_termini_file(tmp_path), ph, tmp_path)
    (result,) = context.check_results["build.hydrogens"]
    assert result.status is Status.PASS, result.message
    assert sum(1 for a in output.structure.atoms if a.element == "H") == total
    ala = _atoms(output.structure, "A:ALA1")
    assert [n for n in ala if n in ("H", "H1", "H2", "H3")] == n_names
    assert ("HXT" in _atoms(output.structure, "A:GLY5")) is hxt


def test_n_terminal_ammonium_is_staggered_tetrahedral(tmp_path: Path) -> None:
    _, output = _hydrogenate(_free_termini_file(tmp_path), 7.4, tmp_path)
    ala = _atoms(output.structure, "A:ALA1")
    c, ca, n = _xyz(ala["C"]), _xyz(ala["CA"]), _xyz(ala["N"])
    for name, dihedral in zip(
        RULES.nterm_ammonium_names, RULES.nterm_ammonium_dihedrals, strict=True
    ):
        h = _xyz(ala[name])
        assert math.dist(n, h) == pytest.approx(RULES.lengths["nitrogen_ammonium"], abs=1e-6)
        assert _angle(ca, n, h) == pytest.approx(RULES.nterm_ammonium_angle, abs=1e-6)
        found = _dihedral(h, n, ca, c)
        assert math.cos(math.radians(found - dihedral)) == pytest.approx(1.0, abs=1e-9)


def _ideal_residue(comp_id: str, number: int) -> list[Atom]:
    """Atomes lourds non partants d'un composant, aux coordonnées idéales du CCD."""
    comp = CCD.components[comp_id]
    return [
        Atom(0, name, atom.element, comp_id, number, "A", *atom.ideal)
        for name, atom in comp.atoms.items()
        if atom.element != "H" and not atom.leaving
    ]


def _previous_carbon(comp_id: str) -> Atom:
    """C(i-1) fictif, posé à l'emplacement de l'H partant `H2` de l'azote (test seulement)."""
    comp = CCD.components[comp_id]
    return Atom(0, "C", "C", "GLY", 1, "A", *comp.atoms["H2"].ideal)


def test_neutral_lysine_removal_is_journaled_as_a_naming_convention() -> None:
    structure = Structure(atoms=(_previous_carbon("LYS"), *_ideal_residue("LYS", 2)))
    role = ResidueRole("LYS", side_chain_state="lys_deprotonated")
    journal = Journal()
    placement = HydrogenPlacer((ResidueSite("A:LYS2", role, "A:GLY1"),)).place(structure, journal)
    (report,) = placement.residues
    assert len(report.placed) == 12 and "HZ3" not in report.placed
    entries = [e for e in journal.entries if e.action == "hydrogen_naming_convention"]
    assert len(entries) == 1, "retrait de HZ3 journalisé (Q-M5.0-4)"
    entry = entries[0]
    assert "Q-M5.0-4" in entry.reason
    assert entry.parameters == {
        "residue": "A:LYS2",
        "state": "lys_deprotonated",
        "removed": ["HZ3"],
    }
    lys = _atoms(placement.structure, "A:LYS2")
    for name in ("HZ1", "HZ2"):
        assert math.dist(_xyz(lys["NZ"]), _xyz(lys[name])) == pytest.approx(1.02, abs=1e-6)


def test_protonated_lysine_takes_the_ammonium_length() -> None:
    structure = Structure(atoms=(_previous_carbon("LYS"), *_ideal_residue("LYS", 2)))
    role = ResidueRole("LYS", side_chain_state="lys_protonated")
    placement = HydrogenPlacer((ResidueSite("A:LYS2", role, "A:GLY1"),)).place(structure, Journal())
    lys = _atoms(placement.structure, "A:LYS2")
    for name in ("HZ1", "HZ2", "HZ3"):
        assert math.dist(_xyz(lys["NZ"]), _xyz(lys[name])) == pytest.approx(1.04, abs=1e-6)


def test_n_terminal_proline_ammonium_is_mirrored_by_the_ring_plane() -> None:
    structure = Structure(atoms=tuple(_ideal_residue("PRO", 1)))
    role = ResidueRole(
        "PRO",
        first=True,
        n_terminus="free_amine",
        n_state="nterm_protonated",
        c_terminus="",
    )
    placement = HydrogenPlacer((ResidueSite("A:PRO1", role),)).place(structure, Journal())
    pro = _atoms(placement.structure, "A:PRO1")
    n, ca, cd = _xyz(pro["N"]), _xyz(pro["CA"]), _xyz(pro["CD"])
    h2, h3 = _xyz(pro["H2"]), _xyz(pro["H3"])
    for h in (h2, h3):
        assert math.dist(n, h) == pytest.approx(RULES.lengths["nitrogen"], abs=1e-6)
    assert _angle(ca, n, h2) == pytest.approx(_angle(ca, n, h3), abs=1e-6)
    assert _angle(cd, n, h2) == pytest.approx(_angle(cd, n, h3), abs=1e-6)
    assert _dihedral(cd, ca, n, h2) == pytest.approx(-_dihedral(cd, ca, n, h3), abs=1e-6)


def test_file_hydrogens_are_replaced_and_the_difference_reported(
    capped: tuple[StageContext, HydrogenOutput], tmp_path: Path
) -> None:
    """Q-M5-5 (b) : écart nommé entre les H du fichier et les H placés, par résidu."""
    _, output = capped
    atoms = []
    for atom in output.structure.atoms:
        label = atom.residue_id.label()
        if label == "A:ALA1" and atom.name == "HB3":
            continue  # absent du fichier
        if label == "A:THR3" and atom.name == "HG1":
            atom = dataclasses.replace(atom, name="HO1", x=atom.x + 0.3)  # autre nom
        atoms.append(atom)
    with_file_h = dataclasses.replace(output.structure, atoms=tuple(atoms))
    journal = Journal()
    placement = HydrogenPlacer(output.sites).place(with_file_h, journal)
    reports = {r.label: r for r in placement.residues}
    assert reports["A:ALA1"].only_placed == ("HB3",)
    assert reports["A:THR3"].only_in_file == ("HO1",)
    assert reports["A:THR3"].only_placed == ("HG1",)
    assert reports["A:ILE4"].only_in_file == () and reports["A:ILE4"].only_placed == ()
    assert sum(1 for a in placement.structure.atoms if a.element == "H") == 36
    result = hydrogens(
        dataclasses.replace(output, structure=placement.structure, placement=placement)
    )
    assert result.status is Status.PASS
    gaps = result.details["écart_fichier_placés"]
    assert "A:ALA1 : fichier 4" in gaps and "A:THR3" in gaps and "A:ILE4" not in gaps
    logged = {
        e.parameters["residue"]: e.parameters
        for e in journal.entries
        if e.action == "place_hydrogens"
    }
    assert logged["A:THR3"]["only_in_file"] == ["HO1"]


def test_hydrogens_already_correct_in_the_file_are_reported_without_gap(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    placement = HydrogenPlacer(output.sites).place(output.structure, Journal())
    assert all(set(r.from_file) == set(r.placed) for r in placement.residues)
    for before, after in zip(output.structure.atoms, placement.structure.atoms, strict=True):
        assert before.name == after.name
        assert math.dist(_xyz(before), _xyz(after)) == pytest.approx(0.0, abs=1e-9)


def test_an_alternate_location_is_refused(capped: tuple[StageContext, HydrogenOutput]) -> None:
    _, output = capped
    atoms = tuple(
        dataclasses.replace(a, alt_loc="A") if a.residue_id.label() == "A:CYS2" else a
        for a in output.structure.atoms
    )
    with pytest.raises(StructureError, match="conformation alternative"):
        HydrogenPlacer(output.sites).place(
            dataclasses.replace(output.structure, atoms=atoms), Journal()
        )


def test_a_missing_heavy_atom_is_refused(capped: tuple[StageContext, HydrogenOutput]) -> None:
    _, output = capped
    atoms = tuple(
        a
        for a in output.structure.atoms
        if not (a.residue_id.label() == "A:THR3" and a.name == "OG1")
    )
    with pytest.raises(StructureError, match="OG1"):
        HydrogenPlacer(output.sites).place(
            dataclasses.replace(output.structure, atoms=atoms), Journal()
        )


# --- Contrôle structure.hydrogens : faces d'échec --------------------------------------------


def _with(output: HydrogenOutput, label: str, atom_name: str, **change: Any) -> HydrogenOutput:
    atoms = []
    for atom in output.structure.atoms:
        if atom.residue_id.label() == label and atom.name == atom_name:
            if change.get("drop"):
                continue
            atom = dataclasses.replace(atom, **change)
        atoms.append(atom)
    return dataclasses.replace(
        output, structure=dataclasses.replace(output.structure, atoms=tuple(atoms))
    )


def test_the_check_fails_on_a_missing_hydrogen(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    result = hydrogens(_with(capped[1], "A:ALA1", "HB2", drop=True))
    assert result.status is Status.FAIL
    assert "A:ALA1 : hydrogène(s) manquant(s) HB2" in result.message


def test_the_check_fails_on_an_extra_hydrogen(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    result = hydrogens(_with(capped[1], "A:THR3", "HG1", name="HG9"))
    assert result.status is Status.FAIL
    assert "en trop HG9" in result.message and "manquant(s) HG1" in result.message


def test_the_check_fails_on_a_wrong_bond_length(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    ile = _atoms(output.structure, "A:ILE4")
    shift = ile["HA"].x + 0.01
    result = hydrogens(_with(output, "A:ILE4", "HA", x=shift))
    assert result.status is Status.FAIL
    assert "A:ILE4:HA–CA" in result.message and "attendu 1.09" in result.message


def test_the_check_fails_on_a_hydrogen_nearer_another_heavy_atom(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    o = _atoms(output.structure, "A:ACE0")["O"]
    result = hydrogens(_with(output, "A:ALA1", "HA", x=o.x + 0.5, y=o.y, z=o.z))
    assert result.status is Status.FAIL
    assert "plus proche de A:ACE0:O" in result.message


def test_the_check_reports_the_ccd_lengths_set_aside(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    result = hydrogens(capped[1])
    assert result.details["convention"].startswith("noyau")
    assert "A:THR3:HG1 CCD 0.967" in result.details["longueurs_du_CCD_écartées"]
    assert result.details["limitation"].startswith("dièdre des groupes qui tournent")


# --- Étape et audit ------------------------------------------------------------------------


def test_the_input_stage_without_hydrogens_leaves_the_control_to_the_hydrogen_stage() -> None:
    before = [c.check_id for c in STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS]
    assert HYDROGENS in [c.check_id for c in STRUCTURE_INPUT_CHECKS]
    assert HYDROGENS not in before
    assert CLASHES_INTRACHAIN in [c.check_id for c in STRUCTURE_INPUT_CHECKS]
    assert CLASHES_INTRACHAIN not in before
    assert before == [
        c.check_id
        for c in STRUCTURE_INPUT_CHECKS
        if c.check_id not in (HYDROGENS, CLASHES_INTRACHAIN)
    ]
    assert [c.check_id for c in HYDROGEN_CHECKS] == [HYDROGENS, CLASHES_INTRACHAIN]


def test_capped_l_peptide_has_the_known_ile_overlap(tmp_path: Path) -> None:
    """M5.3 : avec tous les contrôles de l'étape, le fichier de test échoue sur un seul
    chevauchement, H de deux méthyles de ILE4 placés au dièdre du CCD idéal (sans
    optimisation) ; les hydrogènes eux-mêmes passent."""
    context, structure_input, protonation_result = _input(CAPPED_L, 7.4, tmp_path)
    with pytest.raises(QualityCheckError, match=r"structure\.clashes_intrachain"):
        run_stage(
            HydrogenStage(),
            HydrogenInput(structure_input, protonation_result),
            context,
            HYDROGEN_CHECKS,
        )
    by_id = {r.check_id: r for r in context.check_results["build.hydrogens"]}
    assert by_id[HYDROGENS].status is Status.PASS
    clash = by_id[CLASHES_INTRACHAIN]
    assert clash.status is Status.FAIL
    assert clash.details["chevauchements"] == "1"
    assert clash.details["paires"] == "A:ILE4:HG22–A:ILE4:HD13 : 0.47 Å (d 1.87 Å, > 4 liaisons)"


def test_the_audit_sees_one_passed_hydrogen_control(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    context, _ = capped
    produced = [r for results in context.check_results.values() for r in results]
    assert [r.check_id for r in produced].count(HYDROGENS) == 1
    report = audit(
        ValidationLevel.FILE_CONFORMITY,
        produced,
        context.config.input_route(),
        SimulationGoal.FREE_PEPTIDE,
    )
    (row,) = [r for r in report if r.check_id == HYDROGENS]
    assert row.status is Status.PASS


def test_a_refused_state_is_journaled_and_raised(tmp_path: Path) -> None:
    context, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    assignments = tuple(
        dataclasses.replace(a, state="cys_zwitterion") if a.site == "2" else a
        for a in protonation.assignments
    )
    # CYS2 rejoué avec un état inconnu : refus de données, rien n'est placé.
    broken = dataclasses.replace(protonation, assignments=assignments)
    with pytest.raises(ReferenceDataError, match="sans règle"):
        HydrogenStage().run(HydrogenInput(structure_input, broken), context)


def test_a_neutral_arginine_refusal_is_journaled(tmp_path: Path) -> None:
    """Refus porté par l'étape : CYS2 reçoit l'état `arg_deprotonated` (règle lue par état)."""
    context, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    assignments = tuple(
        dataclasses.replace(a, state="arg_deprotonated") if a.site == "2" else a
        for a in protonation.assignments
    )
    swapped = dataclasses.replace(protonation, assignments=assignments)
    with pytest.raises(ChemistryError, match="tautomère"):
        HydrogenStage().run(HydrogenInput(structure_input, swapped), context)
    entries = [e for e in context.journal.entries if e.action == "hydrogens_refused"]
    assert len(entries) == 1, "refus journalisé"
    entry = entries[0]
    assert "tautomère" in entry.parameters["error"]


def test_only_one_peptide_per_preparation(tmp_path: Path) -> None:
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    (result,) = structure_input.results.values()
    doubled: StructureInput = dataclasses.replace(
        structure_input, results={"A": result, "B": result}
    )
    with pytest.raises(ConfigurationError, match="un seul par préparation"):
        hydrogen_sites(doubled, protonation)


def test_the_protonation_must_be_that_of_the_extracted_peptide(tmp_path: Path) -> None:
    _, structure_input, _ = _input(CAPPED_L, 7.4, tmp_path)
    other = parse_sequence("Ac-GGGGG-NH2", notation="one_letter")
    context = StageContext(config=PrepConfig(ph=7.4), workdir=tmp_path)
    foreign: ProtonationResult = ProtonationStage().run(other, context)
    with pytest.raises(ConfigurationError, match="peptide extrait"):
        hydrogen_sites(structure_input, foreign)


def test_a_failed_check_stops_the_stage(
    capped: tuple[StageContext, HydrogenOutput], tmp_path: Path
) -> None:
    """`run_stage` lève sur un `FAIL` : aucun résultat hydrogéné faux ne passe."""
    _, output = capped

    class _Broken(HydrogenStage):
        def run(self, data: HydrogenInput, context: StageContext) -> HydrogenOutput:
            return _with(output, "A:ALA1", "HB2", drop=True)

    context = StageContext(config=_config(CAPPED_L, 7.4), workdir=tmp_path)
    with pytest.raises(QualityCheckError):
        run_stage(_Broken(), HydrogenInput(None, None), context, HYDROGEN_CHECKS)  # type: ignore[arg-type]


def test_site_labels_include_the_caps(capped: tuple[StageContext, HydrogenOutput]) -> None:
    _, output = capped
    assert [s.label for s in output.sites] == [
        "A:ACE0",
        "A:ALA1",
        "A:CYS2",
        "A:THR3",
        "A:ILE4",
        "A:GLY5",
        "A:NH26",
    ]
    assert output.sites[0].previous is None
    assert output.sites[1].previous == "A:ACE0"
    assert output.sites[-1].previous == "A:GLY5"
    assert isinstance(output.sites[0], ResidueSite)


# --- Revue de code (M5.1) : cas ajoutés -----------------------------------------------------


def _refusal(structure_input: StructureInput, protonation: ProtonationResult) -> str:
    """Message du refus de `hydrogen_sites`, vide s'il n'y a pas de refus."""
    try:
        hydrogen_sites(structure_input, protonation)
    except ConfigurationError as error:
        return str(error)
    except Exception as error:  # toute autre exception : refus non nommé, donc échec du test
        return f"{type(error).__name__} : {error}"
    return ""


@pytest.mark.parametrize("sequence", ["H-ACTIG-OH", "H-ACTIG-NH2", "Ac-ACTIG-OH"])
def test_protonation_of_the_same_codes_with_other_termini_is_refused(
    tmp_path: Path, sequence: str
) -> None:
    _, structure_input, _ = _input(CAPPED_L, 7.4, tmp_path)
    other = parse_sequence(sequence, notation="one_letter")
    context = StageContext(config=PrepConfig(ph=7.4), workdir=tmp_path)
    foreign = ProtonationStage().run(other, context)
    assert "extrémités ou liaisons" in _refusal(structure_input, foreign)


def test_protonation_with_another_disulfide_declaration_is_refused(tmp_path: Path) -> None:
    _, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    (peptide,) = structure_input.peptides
    assert peptide.disulfides == ()
    bridged = dataclasses.replace(
        protonation,
        peptide=dataclasses.replace(protonation.peptide, links=(Link(LinkKind.DISULFIDE, 1, 2),)),
    )
    assert "extrémités ou liaisons" in _refusal(structure_input, bridged)


def test_every_refusal_of_the_stage_is_journaled(
    capped: tuple[StageContext, HydrogenOutput], tmp_path: Path
) -> None:
    context, structure_input, protonation = _input(CAPPED_L, 7.4, tmp_path)
    atoms = tuple(
        a
        for a in structure_input.structure.atoms
        if not (a.residue_id.label() == "A:THR3" and a.name == "OG1")
    )
    broken = dataclasses.replace(
        structure_input, structure=dataclasses.replace(structure_input.structure, atoms=atoms)
    )
    with pytest.raises(StructureError):
        HydrogenStage().run(HydrogenInput(broken, protonation), context)
    entries = [e for e in context.journal.entries if e.action == "hydrogens_refused"]
    assert len(entries) == 1
    assert entries[0].parameters["error_type"] == "StructureError"


def test_the_check_fails_on_a_duplicated_hydrogen(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    (hb2,) = [
        a for a in output.structure.atoms if a.residue_id.label() == "A:ALA1" and a.name == "HB2"
    ]
    doubled = dataclasses.replace(
        output,
        structure=dataclasses.replace(output.structure, atoms=(*output.structure.atoms, hb2)),
    )
    result = hydrogens(doubled)
    assert result.status is Status.FAIL
    assert "A:ALA1 : atome(s) en double HB2" in result.message


def test_a_residue_split_in_the_file_gets_its_hydrogens_after_its_last_atom(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    heavy = [a for a in output.structure.atoms if a.element != "H"]
    (o_gly,) = [a for a in heavy if a.residue_id.label() == "A:GLY5" and a.name == "O"]
    reordered = [a for a in heavy if a is not o_gly] + [o_gly]  # O de GLY5 rangé à la fin
    structure = dataclasses.replace(output.structure, atoms=tuple(reordered))
    placed = HydrogenPlacer(output.sites).place(structure, Journal()).structure
    names = [(a.residue_id.label(), a.name) for a in placed.atoms]
    index_o = names.index(("A:GLY5", "O"))
    assert [names[i][1] for i in range(index_o + 1, index_o + 4)] == ["H", "HA2", "HA3"]
    assert sum(1 for label, _ in names[index_o + 1 :] if label == "A:GLY5") == 3


def test_a_declared_connection_to_a_removed_hydrogen_is_dropped_and_journaled(
    capped: tuple[StageContext, HydrogenOutput],
) -> None:
    _, output = capped
    atoms = tuple(
        dataclasses.replace(a, name="HN")
        if a.residue_id.label() == "A:CYS2" and a.name == "H"
        else a
        for a in output.structure.atoms
    )
    cys = next(a for a in atoms if a.residue_id.label() == "A:CYS2").residue_id
    ala = next(a for a in atoms if a.residue_id.label() == "A:ALA1").residue_id
    kept = Connection("covale", ala, "CB", cys, "SG", records=("LINK",))
    lost = Connection("covale", ala, "CB", cys, "HN", records=("CONECT",))
    structure = dataclasses.replace(output.structure, atoms=atoms, connections=(kept, lost))
    journal = Journal()
    placed = HydrogenPlacer(output.sites).place(structure, journal).structure
    assert placed.connections == (kept,)
    entries = [e for e in journal.entries if e.action == "drop_connection"]
    assert len(entries) == 1
    assert entries[0].parameters["atoms"] == ["A:CYS2:HN"]


def test_missing_heavy_atom_is_a_named_refusal_with_residue_and_atom() -> None:
    """Garde « atome lourd absent » de `HydrogenPlacer`, visée directement (D25, Firas,
    4 décembre 2026, 8 h 40 UTC) : refus nommé `StructureError` qui donne le résidu et
    l'atome en cause, jamais une exception Python non nommée."""
    atoms = [a for a in _ideal_residue("ALA", 2) if a.name != "CB"]
    structure = Structure(atoms=(_previous_carbon("ALA"), *atoms))
    placer = HydrogenPlacer((ResidueSite("A:ALA2", ResidueRole("ALA"), "A:GLY1"),))
    with pytest.raises(Exception) as caught:
        placer.place(structure, Journal())
    assert type(caught.value) is StructureError, f"refus non nommé : {caught.value!r}"
    assert str(caught.value) == "A:ALA2 : atome lourd CB absent, hydrogènes non placés"
