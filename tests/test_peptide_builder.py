"""Constructeur 3D (module 5, M5.2.1) : table attendue de M5.2.0, refus nommés, bout en bout.

Toutes les valeurs attendues sont écrites ici en clair, recopiées de la table de M5.2.0
(`/mnt/project-files/module-05/m5.2/M5.2.0-lectures-table-attendue.md`, §3) et du tableau
18.3.2.3 d'Engh et Huber (ITC F, éd. 2012, p. 482) : jamais relues dans le code testé.
Tolérances numériques (pas scientifiques) : 1e-6 Å et 1e-4° en mémoire ; après écriture
d'un PDB, 0,002 Å (√3 × 0,001) et, pour un angle, la borne calculée à partir des longueurs.
"""

from __future__ import annotations

import copy
import dataclasses
import math
from pathlib import Path
from typing import Any

import pytest
import yaml

from contracts import assert_builder_contract
from pepforge.build import (
    CONTACT_REFUSAL,
    BuiltPeptide,
    PeptideBuilder,
    StructureBuilder,
    check_buildable,
    peptide_builder,
)
from pepforge.build.rotamers import RotamerPolicy
from pepforge.checks import Status
from pepforge.config import PrepConfig, SimulationGoal, StructureSelection, ValidationLevel
from pepforge.core import Link, LinkKind, ProtonationResult
from pepforge.core.peptide import Modification, Peptide, Residue
from pepforge.core.structure import Atom, Structure
from pepforge.exceptions import (
    BuildRefusedError,
    ChemistryError,
    ConfigurationError,
    PepForgeError,
    QualityCheckError,
    ReferenceDataError,
)
from pepforge.io.retrieval import load_local_file
from pepforge.io.sequence import parse_sequence
from pepforge.io.structure import declared_revision, write_structure
from pepforge.pipeline import (
    HYDROGEN_CHECKS,
    STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS,
    HydrogenInput,
    HydrogenStage,
    ProtonationStage,
    StageContext,
    run_stage,
)
from pepforge.pipeline.structure_checks import run_structure_input
from pepforge.report.journal import Journal
from pepforge.residues import backbone
from pepforge.residues.backbone import load_backbone_geometry
from pepforge.residues.hydrogens import load_ccd_geometry
from pepforge.residues.library import load_default_library, read_data_file
from pepforge.residues.structure_components import load_covalent_criteria

Vec = tuple[float, float, float]

LENGTH_TOL = 1e-6
ANGLE_TOL = 1e-4
PDB_LENGTH_TOL = 0.002
PDB_COORDINATE_ERROR = math.sqrt(3) * 0.0005
"""Erreur maximale sur une position relue d'un PDB (trois coordonnées arrondies à 0,0005)."""

EXTENDED = "extended"
HELIX = "alpha_helix"
CONFORMATIONS = {EXTENDED: (180.0, 180.0, 180.0), HELIX: (-62.0, -41.0, 180.0)}

# --- Table attendue de M5.2.0 (§3.1 et §3.2) ------------------------------------------------

# Valeurs internes, tableau 18.3.2.3 (éd. 2012, p. 482) : colonnes Peptide et Glycine.
OWN = {
    "general": {"n_ca": 1.459, "n_ca_c": 111.0},
    "glycine": {"n_ca": 1.456, "n_ca_c": 113.1},
}
CA_C = 1.525  # colonne Peptide pour tous les résidus, Gly compris (Q-M5.2.0-7)
# Carbonyle C(i) et jonction C(i)–N(i+1) : classe du résidu i+1 (règle de Firas, 4/12 0 h 41).
CARBONYL = {
    "general": {"c_o": 1.229, "ca_c_o": 120.1, "ca_c_n": 117.2, "o_c_n": 122.7},
    "glycine": {"c_o": 1.232, "ca_c_o": 120.6, "ca_c_n": 116.2, "o_c_n": 123.2},
}
JUNCTION = {
    "general": {"c_n": 1.336, "c_n_ca": 121.7},
    "glycine": {"c_n": 1.326, "c_n_ca": 122.3},
}
# Groupes terminaux et acide libre : CCD idéal versionné (mesurés sur les CIF).
ACE_CH3_C = 1.5074
NME_N_C = 1.4691
FREE_ACID = {
    "GLY": {"c_o": 1.2081, "c_oxt": 1.3423, "ca_c_o": 120.051, "ca_c_oxt": 119.967},
    "SER": {"c_o": 1.2069, "c_oxt": 1.3419, "ca_c_o": 120.047, "ca_c_oxt": 119.953},
    "CYS": {"c_o": 1.2068, "c_oxt": 1.3427, "ca_c_o": 120.060, "ca_c_oxt": 119.977},
}
CCD_TOL_LENGTH = 1e-4
CCD_TOL_ANGLE = 1e-3
# χ du CCD idéal, sans rotamère (Q-M5.2-2), table de M5.2.0.
CHI = {
    "SER": [("N", "CA", "CB", "OG", -60.0)],
    "CYS": [("N", "CA", "CB", "SG", -60.0)],
    "THR": [("N", "CA", "CB", "OG1", 60.0)],
    "ASP": [("N", "CA", "CB", "CG", -65.0), ("CA", "CB", "CG", "OD1", 0.0)],
    "GLU": [
        ("N", "CA", "CB", "CG", -65.0),
        ("CA", "CB", "CG", "CD", 180.0),
        ("CB", "CG", "CD", "OE1", 0.0),
    ],
    "LYS": [
        ("N", "CA", "CB", "CG", -65.0),
        ("CA", "CB", "CG", "CD", 180.0),
        ("CB", "CG", "CD", "CE", 180.0),
        ("CG", "CD", "CE", "NZ", 180.0),
    ],
    "ARG": [
        ("N", "CA", "CB", "CG", 63.8),
        ("CA", "CB", "CG", "CD", 177.6),
        ("CB", "CG", "CD", "NE", 60.2),
        ("CG", "CD", "NE", "CZ", 180.0),
    ],
    "TYR": [("N", "CA", "CB", "CG", -60.0), ("CA", "CB", "CG", "CD1", 90.0)],
    "HIS": [("N", "CA", "CB", "CG", -158.2), ("CA", "CB", "CG", "ND1", -90.0)],
    "ILE": [("N", "CA", "CB", "CG1", -60.0), ("CA", "CB", "CG1", "CD1", 180.0)],
}
CHI_TOL = 0.1  # χ du CCD donnés au dixième de degré dans la table

# (séquence, pH, état imposé, atomes lourds, hydrogènes) : table de M5.2.0, §3.1.
TABLE: list[tuple[str, float, dict[str, str], int, int]] = [
    ("H-GGG-OH", 7.4, {}, 13, 11),
    ("Ac-GGG-NH2", 7.4, {}, 16, 14),
    ("Ac-GGG-NHMe", 7.4, {}, 17, 16),
    ("Ac-KDEY-NH2", 7.4, {}, 42, 37),
    ("Ac-EEEE-NH2", 7.4, {}, 40, 29),
    ("H-GDG-OH", 2.0, {}, 17, 14),
    ("Ac-GHG-NH2", 5.0, {}, 22, 19),
    ("Ac-GHG-NH2", 7.4, {"2": "his_epsilon"}, 22, 18),
    ("H-CG-OH", 7.4, {}, 11, 10),
    ("H-CGC-OH", 7.4, {}, 17, 15),  # sans pont (Q-M5.2.0-5) : les deux HG restent
    ("Ac-RGDS-NH2", 7.4, {}, 33, 30),
    ("H-RGDS-OH", 7.4, {}, 30, 27),
    ("Ac-ACTIG-NH2", 7.4, {}, 34, 36),
]

# Forme étendue : χ1 du CCD (−60 à −65°) contre O(i−1) quand φ = 180° ; refus nommé, avec
# la paire et la distance mesurées (critère de l'étape C, rayons covalents + 0,45 Å).
CONTACT_REFUSED = {
    "Ac-KDEY-NH2": ("A:LYS1:O–A:ASP2:OD1", 1.19),
    "H-GDG-OH": ("A:GLY1:O–A:ASP2:OD1", 1.19),
    "H-CGC-OH": ("A:GLY2:O–A:CYS3:SG", 1.99),
    "Ac-RGDS-NH2": ("A:GLY2:O–A:ASP3:OD1", 1.19),
    "H-RGDS-OH": ("A:GLY2:O–A:ASP3:OD1", 1.19),
    "Ac-ACTIG-NH2": ("A:ALA1:O–A:CYS2:SG", 1.99),
}
# Depuis 5R (Q-M5R-5, Q-M5R.0-7) : garde étendue aux H, inter-résidus ; seul cas de la table
# qui change, Ac-EEEE-NH2 étendu (O(i−1)–HG3 de Glu à 1,31 Å ≤ 1,42 Å, rayons O 0,66 et H 0,31
# de Cordero 2008, tableau 2, p. 2835, + 0,45 Å).
HYDROGEN_CONTACT_REFUSED = {
    "Ac-EEEE-NH2": (
        "A:ACE0:O–A:GLU1:HG3",
        "A:GLU1:O–A:GLU2:HG3",
        "A:GLU2:O–A:GLU3:HG3",
        "A:GLU3:O–A:GLU4:HG3",
    ),
}
CASES = [
    pytest.param(
        seq,
        ph,
        prot,
        heavy,
        h,
        conf,
        id=f"{seq}-pH{ph}{'-' if prot else ''}{'-'.join(prot.values())}-{conf}",
    )
    for seq, ph, prot, heavy, h in TABLE
    for conf in (EXTENDED, HELIX)
    if not (conf == EXTENDED and (seq in CONTACT_REFUSED or seq in HYDROGEN_CONTACT_REFUSED))
]


# --- Outils --------------------------------------------------------------------------------


RULE_WORDING_5R = (
    "règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), "
    "tolérance d'Open Babel (O'Boyle 2011)"
)
"""Libellé de la garde décidé par Firas (Q-M5R.0-6), recopié mot pour mot."""


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dist(a: Vec, b: Vec) -> float:
    return math.sqrt(_dot(_sub(a, b), _sub(a, b)))


def _angle(a: Vec, b: Vec, c: Vec) -> float:
    u, v = _sub(a, b), _sub(c, b)
    cosine = _dot(u, v) / math.sqrt(_dot(u, u) * _dot(v, v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _dihedral(a: Vec, b: Vec, c: Vec, d: Vec) -> float:
    b0, b1, b2 = _sub(a, b), _sub(c, b), _sub(d, c)
    norm = math.sqrt(_dot(b1, b1))
    b1 = (b1[0] / norm, b1[1] / norm, b1[2] / norm)
    v = _sub(b0, tuple(_dot(b0, b1) * x for x in b1))  # type: ignore[arg-type]
    w = _sub(b2, tuple(_dot(b2, b1) * x for x in b1))  # type: ignore[arg-type]
    return math.degrees(math.atan2(_dot(_cross(b1, v), w), _dot(v, w)))


def _wrap(angle: float) -> float:
    """Écart angulaire ramené dans ]−180°, 180°]."""
    return (angle + 180.0) % 360.0 - 180.0


def _protonate(peptide: Peptide, ph: float, protonation: dict[str, str]) -> ProtonationResult:
    context = StageContext(
        config=PrepConfig(ph=ph, protonation=dict(protonation)), workdir=Path(".")
    )
    return ProtonationStage().run(peptide, context)


def _build(
    sequence: str, conformation: str, ph: float = 7.4, protonation: dict[str, str] | None = None
) -> tuple[BuiltPeptide, Journal]:
    peptide = parse_sequence(sequence, notation="one_letter")
    journal = Journal()
    built = PeptideBuilder(
        conformation, _protonate(peptide, ph, protonation or {}), rotamers=RotamerPolicy.ccd_ideal()
    ).construct(peptide, journal)
    return built, journal


def _build_into(sequence: str, conformation: str, journal: Journal) -> BuiltPeptide:
    peptide = parse_sequence(sequence, notation="one_letter")
    return PeptideBuilder(
        conformation, _protonate(peptide, 7.4, {}), rotamers=RotamerPolicy.ccd_ideal()
    ).construct(peptide, journal)


def _xyz(structure: Structure) -> dict[tuple[int, str], Vec]:
    return {(a.residue_number, a.name): (a.x, a.y, a.z) for a in structure.atoms}


def _residues(structure: Structure) -> list[tuple[int, str]]:
    seen: dict[int, str] = {}
    for atom in structure.atoms:
        seen.setdefault(atom.residue_number, atom.residue_name)
    return sorted(seen.items())


def _class(code: str) -> str:
    return "glycine" if code == "GLY" else "general"


CAPS = {"ACE", "NH2", "NME"}


# --- Données : backbone_geometry.yaml ------------------------------------------------------


def test_internal_values_are_those_of_table_18_3_2_3() -> None:
    geometry = load_backbone_geometry()
    expected = {
        "general": (1.459, 0.020, 1.525, 0.026, 1.229, 0.019, 111.0, 2.7, 120.1, 2.1),
        "glycine": (1.456, 0.015, 1.514, 0.016, 1.232, 0.016, 113.1, 2.5, 120.6, 1.8),
        "proline": (1.468, 0.017, 1.524, 0.020, 1.228, 0.020, 112.1, 2.6, 120.2, 2.4),
    }
    for class_name, values in expected.items():
        got: list[float] = []
        for measure in ("n_ca", "ca_c", "c_o", "n_ca_c", "ca_c_o"):
            value = geometry.internal_value(measure, class_name)
            got += [value.value, value.sigma]
            assert "18.3.2.3" in value.source and "2012" in value.source
        assert tuple(got) == values, class_name
    assert "b626b61db4b55fb7697f827644af1babd754429df26c8e7e6dc766346b837338" in (
        geometry.table_source
    )


def test_junction_values_are_read_from_structure_geometry_not_repeated() -> None:
    geometry = load_backbone_geometry()
    for class_name, values in {**JUNCTION}.items():
        for measure, value in values.items():
            assert geometry.junction_value(measure, class_name).value == value
    for class_name, values in CARBONYL.items():
        for measure in ("ca_c_n", "o_c_n"):
            assert geometry.junction_value(measure, class_name).value == values[measure]
    text = (Path(backbone.__file__).parent / "data" / "backbone_geometry.yaml").read_text(
        encoding="utf-8"
    )
    for measure in ("c_n:", "ca_c_n:", "o_c_n:", "c_n_ca:"):
        assert f"\n    {measure}" not in text, f"{measure} recopié dans backbone_geometry.yaml"


@pytest.mark.parametrize("class_name", ["general", "glycine"])
def test_carbonyl_angles_sum_to_360(class_name: str) -> None:
    values = load_backbone_geometry().carbonyl(class_name)
    total = values["ca_c_n"].value + values["o_c_n"].value + values["ca_c_o"].value
    assert total == pytest.approx(360.0, abs=1e-9)
    expected = CARBONYL[class_name]
    assert sum(expected[k] for k in ("ca_c_n", "o_c_n", "ca_c_o")) == pytest.approx(360.0)


def test_residue_classes() -> None:
    geometry = load_backbone_geometry()
    assert geometry.residue_class("GLY") == "glycine"
    assert geometry.residue_class("PRO") == "proline"
    for code in load_default_library().residues:
        if code not in ("GLY", "PRO"):
            assert geometry.residue_class(code) == "general", code
    for code in ("HYP", "MSE", "SAR", "AZA"):
        assert geometry.residue_class(code) is None


def test_conformations_and_their_sources() -> None:
    geometry = load_backbone_geometry()
    extended = geometry.conformation(EXTENDED)
    helix = geometry.conformation(HELIX)
    assert (extended.phi, extended.psi, extended.omega) == CONFORMATIONS[EXTENDED]
    assert (helix.phi, helix.psi, helix.omega) == CONFORMATIONS[HELIX]
    assert "IUPAC" in extended.source and "3.2.1" in extended.source
    assert "Barlow" in helix.source and "3418712" in helix.source
    assert "−57°, −47°" in helix.source  # écart avec l'IUPAC, limitation écrite
    with pytest.raises(ReferenceDataError, match="inconnue"):
        geometry.conformation("beta_sheet")


def _load_with(monkeypatch: pytest.MonkeyPatch, change: Any) -> None:
    data = copy.deepcopy(read_data_file(backbone.BACKBONE_GEOMETRY))
    change(data)
    monkeypatch.setattr(backbone, "read_data_file", lambda name: data)
    backbone.load_backbone_geometry.__wrapped__()


def _set(path: str, value: Any) -> Any:
    def change(data: dict[str, Any]) -> None:
        *parents, last = path.split(".")
        node = data
        for key in parents:
            node = node[key]
        if value is _DELETE:
            del node[last]
        else:
            node[last] = value

    return change


_DELETE = object()


@pytest.mark.parametrize(
    ("path", "value", "message"),
    [
        ("version", 2, "version"),
        ("table_source", _DELETE, "table_source"),
        ("internal.general.source", _DELETE, "source"),
        ("internal.general.n_ca", [1.459], "écart type"),
        ("internal.general.n_ca", [1.459, 0.0], "non positif"),
        ("internal.general.n_ca", [True, 0.02], "nombre"),
        ("internal.general.n_ca", [float("nan"), 0.02], "nombre"),
        ("internal.general.c_n", [1.336, 0.023], "inconnue"),
        ("internal.aza", {"source": "x"}, "inconnue"),
        ("internal.general", _DELETE, "general"),
        ("rules.ca_c", "own", "rules.ca_c"),
        ("rules.carbonyl", "own", "rules.carbonyl"),
        ("rules.free_acid", "eh1991", "rules.free_acid"),
        ("rules.carbonyl_source", _DELETE, "carbonyl_source"),
        ("rules.carbonyl_planarity_tolerance", 0.0, "tolérance"),
        ("rules.carbonyl_planarity_tolerance_source", _DELETE, "tolerance_source"),
        ("conformations.extended.phi", -180.0, "IUPAC"),
        ("conformations.extended.psi", "180", "nombre"),
        ("conformations.alpha_helix.source", " ", "source"),
        ("conformations", {}, "conformations"),
        ("rules.nme_geometry", "eh1991", "inconnue"),
        ("rules.carbonyl_oxygen_dihedral", 0.0, "planéité"),
        ("rules.carbonyl_oxygen_dihedral_source", _DELETE, "oxygen_dihedral_source"),
        ("conformations.extended.omega", 0.0, "pas trans"),
    ],
)
def test_malformed_backbone_data_is_refused(
    monkeypatch: pytest.MonkeyPatch, path: str, value: Any, message: str
) -> None:
    with pytest.raises(ReferenceDataError, match=message):
        _load_with(monkeypatch, _set(path, value))


def test_a_non_planar_carbonyl_column_refuses_the_build(monkeypatch: pytest.MonkeyPatch) -> None:
    data = copy.deepcopy(read_data_file(backbone.BACKBONE_GEOMETRY))
    data["internal"]["general"]["ca_c_o"] = [120.2, 2.1]
    monkeypatch.setattr(backbone, "read_data_file", lambda name: data)
    geometry = backbone.load_backbone_geometry.__wrapped__()
    peptide = parse_sequence("Ac-AAA-NH2", notation="one_letter")
    builder = PeptideBuilder(
        HELIX, _protonate(peptide, 7.4, {}), geometry=geometry, rotamers=RotamerPolicy.ccd_ideal()
    )
    journal = Journal()
    with pytest.raises(ReferenceDataError, match=r"360\.1° au lieu de 360\.0°"):
        builder.construct(peptide, journal)
    assert journal.entries[-1].action == "build_refused"


# --- Table attendue : comptes, contrat ------------------------------------------------------


@pytest.mark.parametrize(("sequence", "ph", "protonation", "heavy", "hydrogens", "conf"), CASES)
def test_atom_counts_match_the_m5_2_0_table(
    sequence: str, ph: float, protonation: dict[str, str], heavy: int, hydrogens: int, conf: str
) -> None:
    built, _ = _build(sequence, conf, ph, protonation)
    elements = [a.element for a in built.structure.atoms]
    assert len(elements) - elements.count("H") == heavy
    assert elements.count("H") == hydrogens
    serials = [a.serial for a in built.structure.atoms]
    assert serials == list(range(1, len(serials) + 1))


def test_builder_contract() -> None:
    peptide = parse_sequence("Ac-RGDS-NH2", notation="one_letter")
    builder = PeptideBuilder(
        HELIX, _protonate(peptide, 7.4, {}), rotamers=RotamerPolicy.ccd_ideal()
    )
    assert isinstance(builder, StructureBuilder)
    assert_builder_contract(builder, peptide)


def test_build_is_deterministic() -> None:
    first, _ = _build("Ac-KDEY-NH2", HELIX)
    second, _ = _build("Ac-KDEY-NH2", HELIX)
    assert first.structure.atoms == second.structure.atoms


# --- Table attendue : géométrie du squelette ------------------------------------------------


@pytest.mark.parametrize(("sequence", "ph", "protonation", "heavy", "hydrogens", "conf"), CASES)
def test_backbone_geometry_matches_the_table(
    sequence: str, ph: float, protonation: dict[str, str], heavy: int, hydrogens: int, conf: str
) -> None:
    built, _ = _build(sequence, conf, ph, protonation)
    xyz = _xyz(built.structure)
    residues = _residues(built.structure)
    chain = [(n, code) for n, code in residues if code not in CAPS]
    phi, psi, omega = CONFORMATIONS[conf]
    for index, (number, code) in enumerate(chain):
        own = OWN[_class(code)]
        assert _dist(xyz[(number, "N")], xyz[(number, "CA")]) == pytest.approx(
            own["n_ca"], abs=LENGTH_TOL
        )
        assert _dist(xyz[(number, "CA")], xyz[(number, "C")]) == pytest.approx(CA_C, abs=LENGTH_TOL)
        assert _angle(xyz[(number, "N")], xyz[(number, "CA")], xyz[(number, "C")]) == (
            pytest.approx(own["n_ca_c"], abs=ANGLE_TOL)
        )
        following = residues[residues.index((number, code)) + 1 :]
        if index + 1 < len(chain):
            next_number, next_code = chain[index + 1]
            carbonyl, junction = CARBONYL[_class(next_code)], JUNCTION[_class(next_code)]
        elif following:  # NH2 ou NME : colonne « général » (Q-M5.2.0-4)
            next_number, next_code = following[0]
            carbonyl, junction = CARBONYL["general"], JUNCTION["general"]
        else:  # acide libre : CCD idéal, ψ_T vers OXT (règle 3.3.2)
            ideal = FREE_ACID[code]
            c, ca, n = xyz[(number, "C")], xyz[(number, "CA")], xyz[(number, "N")]
            o, oxt = xyz[(number, "O")], xyz[(number, "OXT")]
            assert _dist(c, o) == pytest.approx(ideal["c_o"], abs=CCD_TOL_LENGTH)
            assert _dist(c, oxt) == pytest.approx(ideal["c_oxt"], abs=CCD_TOL_LENGTH)
            assert _angle(ca, c, o) == pytest.approx(ideal["ca_c_o"], abs=CCD_TOL_ANGLE)
            assert _angle(ca, c, oxt) == pytest.approx(ideal["ca_c_oxt"], abs=CCD_TOL_ANGLE)
            assert _wrap(_dihedral(n, ca, c, oxt) - psi) == pytest.approx(0.0, abs=ANGLE_TOL)
            continue
        c, ca, o = xyz[(number, "C")], xyz[(number, "CA")], xyz[(number, "O")]
        n_next = xyz[(next_number, "N")]
        assert _dist(c, o) == pytest.approx(carbonyl["c_o"], abs=LENGTH_TOL)
        assert _dist(c, n_next) == pytest.approx(junction["c_n"], abs=LENGTH_TOL)
        assert _angle(ca, c, o) == pytest.approx(carbonyl["ca_c_o"], abs=ANGLE_TOL)
        assert _angle(ca, c, n_next) == pytest.approx(carbonyl["ca_c_n"], abs=ANGLE_TOL)
        assert _angle(o, c, n_next) == pytest.approx(carbonyl["o_c_n"], abs=ANGLE_TOL)
        # C plan : somme des trois angles à 360,0°.
        total = _angle(ca, c, o) + _angle(ca, c, n_next) + _angle(o, c, n_next)
        assert total == pytest.approx(360.0, abs=3 * ANGLE_TOL)
        n = xyz[(number, "N")]
        assert _wrap(_dihedral(n, ca, c, n_next) - psi) == pytest.approx(0.0, abs=ANGLE_TOL)
        if next_code == "NH2":
            continue
        partner = "C" if next_code == "NME" else "CA"
        ca_next = xyz[(next_number, partner)]
        assert _angle(c, n_next, ca_next) == pytest.approx(junction["c_n_ca"], abs=ANGLE_TOL)
        assert _wrap(_dihedral(ca, c, n_next, ca_next) - omega) == pytest.approx(0.0, abs=ANGLE_TOL)
        if next_code == "NME":
            assert _dist(n_next, ca_next) == pytest.approx(NME_N_C, abs=CCD_TOL_LENGTH)
            continue
        c_next = xyz[(next_number, "C")]
        assert _wrap(_dihedral(c, n_next, ca_next, c_next) - phi) == pytest.approx(
            0.0, abs=ANGLE_TOL
        )


@pytest.mark.parametrize("conf", [EXTENDED, HELIX])
def test_acetyl_cap_and_phi_of_residue_1(conf: str) -> None:
    built, _ = _build("Ac-GGG-NH2", conf)
    xyz = _xyz(built.structure)
    phi, _, omega = CONFORMATIONS[conf]
    ch3, c, o, n1 = xyz[(0, "CH3")], xyz[(0, "C")], xyz[(0, "O")], xyz[(1, "N")]
    assert _dist(ch3, c) == pytest.approx(ACE_CH3_C, abs=CCD_TOL_LENGTH)
    gly = CARBONYL["glycine"]  # classe du résidu 1 (Gly)
    assert _dist(c, o) == pytest.approx(gly["c_o"], abs=LENGTH_TOL)
    assert _dist(c, n1) == pytest.approx(JUNCTION["glycine"]["c_n"], abs=LENGTH_TOL)
    assert _angle(ch3, c, n1) == pytest.approx(gly["ca_c_n"], abs=ANGLE_TOL)
    assert _angle(ch3, c, o) == pytest.approx(gly["ca_c_o"], abs=ANGLE_TOL)
    assert _angle(c, n1, xyz[(1, "CA")]) == pytest.approx(
        JUNCTION["glycine"]["c_n_ca"], abs=ANGLE_TOL
    )
    assert _wrap(_dihedral(ch3, c, n1, xyz[(1, "CA")]) - omega) == pytest.approx(0, abs=1e-4)
    assert _wrap(_dihedral(c, n1, xyz[(1, "CA")], xyz[(1, "C")]) - phi) == pytest.approx(
        0, abs=1e-4
    )
    for atom in built.structure.atoms:
        assert atom.hetero is (atom.residue_name in CAPS)


def test_ca_c_of_glycine_is_the_peptide_column_and_the_gap_is_reported() -> None:
    built, journal = _build("Ac-RGDS-NH2", HELIX)
    assert built.deviations == (
        "A:GLY2 : CA–C 1.525 Å (colonne general, Q-M5.2.0-7) au lieu de 1.514 Å (colonne "
        "glycine), écart +0.011 Å",
    )
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    assert entry.parameters["deviations"] == list(built.deviations)
    no_gly, _ = _build("Ac-KDEY-NH2", HELIX)
    assert no_gly.deviations == ()


@pytest.mark.parametrize(("sequence", "ph", "protonation", "heavy", "hydrogens", "conf"), CASES)
def test_side_chain_chi_are_those_of_the_ideal_ccd(
    sequence: str, ph: float, protonation: dict[str, str], heavy: int, hydrogens: int, conf: str
) -> None:
    built, _ = _build(sequence, conf, ph, protonation)
    xyz = _xyz(built.structure)
    for number, code in _residues(built.structure):
        for a, b, c, d, chi in CHI.get(code, []):
            got = _dihedral(xyz[(number, a)], xyz[(number, b)], xyz[(number, c)], xyz[(number, d)])
            assert _wrap(got - chi) == pytest.approx(0.0, abs=CHI_TOL), (code, a, b, c, d)


def _volume(n: Vec, ca: Vec, c: Vec, cb: Vec) -> float:
    return _dot(_cross(_sub(n, ca), _sub(c, ca)), _sub(cb, ca))


@pytest.mark.parametrize(("sequence", "ph", "protonation", "heavy", "hydrogens", "conf"), CASES)
def test_chirality_is_that_of_the_ideal_ccd(
    sequence: str, ph: float, protonation: dict[str, str], heavy: int, hydrogens: int, conf: str
) -> None:
    """Cα L partout sauf Gly ; Cβ de Thr et d'Ile comme dans le CCD (signe du volume)."""
    built, _ = _build(sequence, conf, ph, protonation)
    xyz = _xyz(built.structure)
    ccd = load_ccd_geometry()
    for number, code in _residues(built.structure):
        if code in CAPS or code == "GLY":
            continue
        ideal = {name: atom.ideal for name, atom in ccd.get(code).atoms.items()}  # type: ignore[union-attr]
        names = [("N", "CA", "C", "CB")]
        if code == "THR":
            names.append(("CA", "CB", "OG1", "CG2"))
        if code == "ILE":
            names.append(("CA", "CB", "CG1", "CG2"))
        for a, center, c, d in names:
            built_sign = _volume(
                xyz[(number, a)], xyz[(number, center)], xyz[(number, c)], xyz[(number, d)]
            )
            ideal_sign = _volume(ideal[a], ideal[center], ideal[c], ideal[d])
            assert built_sign * ideal_sign > 0, (code, center)
        assert (
            _volume(
                xyz[(number, "N")], xyz[(number, "CA")], xyz[(number, "C")], xyz[(number, "CB")]
            )
            > 0
        ), "Cα L : volume orienté positif"


@pytest.mark.parametrize("conf", [EXTENDED, HELIX])
def test_amide_hydrogen_is_anti_to_the_previous_carbonyl_oxygen(conf: str) -> None:
    """Vérifié par la mesure, pas imposé une seconde fois (table de M5.2.0)."""
    built, _ = _build("Ac-GGG-NH2", conf)
    xyz = _xyz(built.structure)
    for number in (1, 2, 3):
        dihedral = _dihedral(
            xyz[(number, "H")], xyz[(number, "N")], xyz[(number - 1, "C")], xyz[(number - 1, "O")]
        )
        assert abs(_wrap(dihedral - 180.0)) == pytest.approx(0.0, abs=ANGLE_TOL)


def test_free_acid_limitation_and_journal_sources() -> None:
    acid, journal = _build("H-GGG-OH", HELIX)
    amide, _ = _build("Ac-GGG-NH2", HELIX)
    assert any("acide neutre, y compris pour COO−" in text for text in acid.limitations)
    assert not any("COO−" in text for text in amide.limitations)
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    parameters = entry.parameters
    assert (parameters["phi"], parameters["psi"], parameters["omega"]) == (-62.0, -41.0, 180.0)
    assert "Barlow" in parameters["conformation_source"]
    assert "18.3.2.3" in parameters["table_source"]
    assert parameters["rules"]["carbonyl"] == "following"
    assert "Q-M5.2.0-7" in parameters["rules"]["ca_c_source"]
    assert acid.structure.metadata["builder_conformation"] == HELIX


# --- H-CGC-OH sans pont (Q-M5.2.0-5) --------------------------------------------------------


def test_h_cgc_oh_is_built_without_a_bridge() -> None:
    built, _ = _build("H-CGC-OH", HELIX)
    xyz = _xyz(built.structure)
    assert built.structure.connections == ()
    assert (1, "HG") in xyz and (3, "HG") in xyz
    assert _dist(xyz[(1, "SG")], xyz[(3, "SG")]) > 3.0  # aucune liaison S–S, ni proche


def test_a_declared_bridge_is_a_named_refusal() -> None:
    peptide = parse_sequence("H-CGC-OH", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 1, 3)
    )
    builder = PeptideBuilder(
        HELIX, _protonate(peptide, 7.4, {}), rotamers=RotamerPolicy.ccd_ideal()
    )
    with pytest.raises(BuildRefusedError, match="pont disulfure") as error:
        builder.build(peptide, Journal())
    assert error.value.refusal == "disulfide_not_built"


# --- Refus nommés ---------------------------------------------------------------------------


@pytest.mark.parametrize("sequence", sorted(CONTACT_REFUSED))
def test_extended_side_chain_contact_is_a_named_refusal(sequence: str) -> None:
    """φ = 180° et χ1 du CCD : O(i−1) à distance de liaison ; refus, jamais un ajustement."""
    pair, distance = CONTACT_REFUSED[sequence]
    ph = 2.0 if sequence == "H-GDG-OH" else 7.4
    with pytest.raises(BuildRefusedError) as error:
        _build(sequence, EXTENDED, ph)
    message = str(error.value)
    assert message.startswith(CONTACT_REFUSAL)
    assert f"{pair} à {distance:.2f} Å" in message
    assert error.value.refusal == "covalent_contact_possible"


def test_contact_criterion_is_that_of_step_c() -> None:
    criteria = load_covalent_criteria()
    assert criteria.max_distance("O", "O") == pytest.approx(0.66 + 0.66 + 0.45)
    assert criteria.max_distance("O", "S") == pytest.approx(0.66 + 1.05 + 0.45)
    assert criteria.max_distance("O", "C") == pytest.approx(0.66 + 0.76 + 0.45)


@pytest.mark.parametrize(
    ("sequence", "pair", "distance", "bound"),
    [
        ("Ac-KDEY-NH2", "A:ACE0:O–A:TYR4:CD1", 2.01, 1.87),
        ("Ac-ACTIG-NH2", "A:ACE0:O–A:THR3:OG1", 2.31, 1.77),
    ],
)
def test_contact_guard_applies_to_the_helix_too(
    sequence: str, pair: str, distance: float, bound: float
) -> None:
    """Décision de Firas (4/12, 8 h 18 UTC) : même garde dans toutes les conformations.

    Les deux contacts courts de l'hélice sont évalués et rapportés au journal ; au-dessus de
    leur borne, ils ne font pas refuser la construction ; depuis M5.3, ils sont jugés par
    `structure.clashes_intrachain` (`FAIL` attendus, table `module05_overlaps_expected.yaml`).
    """
    built, journal = _build(sequence, HELIX)
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    expected = f"{pair} à {distance:.2f} Å (borne {bound:.2f} Å)"
    assert expected in entry.parameters["closest_contacts"]
    assert RULE_WORDING_5R in entry.parameters["contact_guard"]
    assert "provisoire" in entry.parameters["contact_guard_rule"]
    pairs = {
        p.label: p
        for p in peptide_builder.contact_pairs(
            built.structure.atoms,
            frozenset((i, i + 1) for i in range(7)),
            load_covalent_criteria(),
        )
    }
    assert pairs[pair].distance == pytest.approx(distance, abs=0.005)
    assert pairs[pair].bound == pytest.approx(bound)
    assert pairs[pair].distance > pairs[pair].bound


@pytest.mark.parametrize("sequence", sorted(HYDROGEN_CONTACT_REFUSED))
def test_the_guard_extended_to_hydrogens_refuses_the_named_case(sequence: str) -> None:
    """Q-M5R-5 : garde après la pose des H, inter-résidus seulement ; refus nommé, avec les
    chevauchements du peptide hydrogéné ; jamais une paire intra-résidu (clashes_intrachain)."""
    journal = Journal()
    with pytest.raises(BuildRefusedError) as raised:
        _build_into(sequence, EXTENDED, journal)
    error = raised.value
    assert error.refusal == "covalent_contact_possible"
    assert error.overlaps_computed is True and error.overlaps
    message = str(error)
    assert RULE_WORDING_5R in message and "garde étendue aux H, Q-M5R-5" in message
    for pair in HYDROGEN_CONTACT_REFUSED[sequence]:
        assert f"{pair} à 1.31 Å ≤ 1.42 Å" in message
    # P28 : l'entrée de journal est attendue, son absence est une assertion.
    assert "hydrogen_contact_guard" in [e.action for e in journal.entries]
    entry = next(e for e in journal.entries if e.action == "hydrogen_contact_guard")
    assert len(entry.parameters["contacts"]) == len(HYDROGEN_CONTACT_REFUSED[sequence])
    # Borne lue (Q-M5R.1-2) : rapportée dans le refus et dans son journal, avec sa source.
    geometry = load_backbone_geometry()
    assert "paires à plus de 2 liaisons" in message
    assert entry.parameters.get("excluded_bonds") == geometry.hydrogen_guard_excluded_bonds == 2
    assert entry.parameters.get("excluded_bonds_source") == (
        geometry.hydrogen_guard_excluded_bonds_source
    )
    assert [e.action for e in journal.entries][-1] == "build_refused"


def test_the_hydrogen_guard_refusal_reports_the_bound_actually_read() -> None:
    """Q-M5R.1-2 : la borne de la garde avec H vient de la géométrie du constructeur, jamais
    d'une valeur écrite dans le code ; le refus et son journal rapportent celle qui a servi."""
    geometry = dataclasses.replace(load_backbone_geometry(), hydrogen_guard_excluded_bonds=3)
    peptide = parse_sequence("Ac-EEEE-NH2", notation="one_letter")
    journal = Journal()
    builder = PeptideBuilder(
        EXTENDED,
        _protonate(peptide, 7.4, {}),
        rotamers=RotamerPolicy.ccd_ideal(),
        geometry=geometry,
    )
    with pytest.raises(BuildRefusedError) as raised:
        builder.construct(peptide, journal)
    assert "paires à plus de 3 liaisons" in str(raised.value)
    entry = next(e for e in journal.entries if e.action == "hydrogen_contact_guard")
    assert entry.parameters.get("excluded_bonds") == 3


def test_the_hydrogen_guard_bound_source_is_a_dedicated_field() -> None:
    """La source de la borne est un champ de `BackboneGeometry`, journalisé à part dans
    `build_peptide` : jamais recopiée une seconde fois dans `rules`."""
    geometry = load_backbone_geometry()
    assert "hydrogen_guard_excluded_bonds_source" not in geometry.rules
    assert geometry.hydrogen_guard_excluded_bonds_source.startswith("Règle de construction")


def test_the_hydrogen_guard_skips_pairs_within_two_bonds() -> None:
    """C(i)–N(i+1) (une liaison) a sa distance imposée par la construction, sous la borne :
    jamais évaluée ; les paires intra-résidu non plus."""
    built, journal = _build("Ac-GGG-NH2", EXTENDED)
    atoms = built.structure.atoms
    judge = peptide_builder.OverlapJudge(atoms, built.sites, built.protonation)
    positions = [(a.x, a.y, a.z) for a in atoms]
    every = [(i, j) for i in range(len(atoms)) for j in range(i + 1, len(atoms))]
    criteria = load_covalent_criteria()
    assert (
        peptide_builder.hydrogen_contact_pairs(
            atoms,
            positions,
            every,
            judge,
            criteria,
            load_backbone_geometry().hydrogen_guard_excluded_bonds,
        )
        == []
    )
    index = {(a.residue_number, a.name): k for k, a in enumerate(atoms)}
    near = (index[(1, "C")], index[(2, "N")])
    assert math.dist(positions[near[0]], positions[near[1]]) <= criteria.max_distance("C", "N")
    entry = next(e for e in journal.entries if e.action == "build_peptide")
    assert "Q-M5R-5" in entry.parameters["hydrogen_guard"]


def test_contact_guard_is_never_an_overlap_judgement() -> None:
    with pytest.raises(BuildRefusedError) as error:
        _build("Ac-RGDS-NH2", EXTENDED)
    message = str(error.value)
    assert RULE_WORDING_5R in message
    assert "recouvrement" not in message and "chevauchement" not in message.split("jamais")[0]
    assert "rotamère" in message


# --- Défauts survivants de la campagne M5.2.1 (accord de Firas, 4/12, 8 h 18 UTC) -----------


def test_d34_a_missing_side_chain_atom_is_refused_by_the_heavy_atom_guard(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Garde des atomes lourds attendus (`_atoms`) : un atome du CCD non construit est refusé."""
    original = PeptideBuilder._side_chain

    def without_og(comp: Any, placed: Any) -> dict[str, Any]:
        out = original(comp, placed)
        out.pop("OG", None)
        return out

    monkeypatch.setattr(PeptideBuilder, "_side_chain", staticmethod(without_og))
    journal = Journal()
    with pytest.raises(PepForgeError) as error:
        _build_into("Ac-GSG-NH2", HELIX, journal)
    assert isinstance(error.value, ReferenceDataError)
    assert "atomes lourds construits" in str(error.value) and "OG" in str(error.value)
    assert [e.action for e in journal.entries] == ["build_refused"]


def test_d49_hydrogen_placement_is_journaled_after_the_build() -> None:
    """Critère de l'étape 5 : toute modification de structure est journalisée."""
    built, journal = _build("Ac-GSG-NH2", HELIX)
    actions = [e.action for e in journal.entries]
    assert actions[0] == "build_peptide"
    placed = [e for e in journal.entries if e.action == "place_hydrogens"]
    assert len(placed) == 5  # ACE, GLY1, SER2, GLY3, NH2
    assert "renumber_atoms" in actions
    assert sum(len(r.placed) for r in built.placement.residues) == sum(
        1 for a in built.structure.atoms if a.element == "H"
    )


def _replace(sequence: str, **changes: Any) -> Peptide:
    return dataclasses.replace(parse_sequence(sequence, notation="one_letter"), **changes)


def test_other_named_refusals() -> None:
    geometry, ccd = load_backbone_geometry(), load_ccd_geometry()
    library = load_default_library()
    gly = parse_sequence("Ac-GGG-NH2", notation="one_letter")
    cases = {
        "cyclic_not_built": parse_sequence("H-GGG-OH", notation="one_letter").with_link(
            Link(LinkKind.HEAD_TO_TAIL, 1, 3)
        ),
        "modification_not_built": gly.with_modification(Modification("phosphorylation", 2)),
        "terminus_not_built": gly.with_n_terminus(library.unobserved_terminus),
        "no_backbone_reference": dataclasses.replace(
            gly, residues=(gly.residues[0], Residue("HYP"), gly.residues[2])
        ),
    }
    for refusal, peptide in cases.items():
        with pytest.raises(BuildRefusedError) as error:
            check_buildable(peptide, geometry, ccd)
        assert error.value.refusal == refusal
    mse = dataclasses.replace(gly, residues=(gly.residues[0], Residue("MSE"), gly.residues[2]))
    with pytest.raises(BuildRefusedError, match="sans source"):
        check_buildable(mse, geometry, ccd)


def test_unknown_or_missing_conformation_is_a_configuration_error() -> None:
    peptide = parse_sequence("Ac-GGG-NH2", notation="one_letter")
    protonation = _protonate(peptide, 7.4, {})
    with pytest.raises(Exception) as caught:
        PeptideBuilder("beta_sheet", protonation, rotamers=RotamerPolicy.ccd_ideal()).build(
            peptide, Journal()
        )
    # Refus nommé, jamais une KeyError (D26, Firas, 4 décembre 2026, 8 h 40 UTC).
    assert type(caught.value) is ConfigurationError, f"refus non nommé : {caught.value!r}"
    message = str(caught.value)
    assert "clé conformations.beta_sheet absente de backbone_geometry.yaml" in message
    assert "résidus concernés, aucun construit : ACE0, GLY1, GLY2, GLY3, NH24" in message
    geometry = load_backbone_geometry()
    injected = dataclasses.replace(geometry, conformations={HELIX: geometry.conformation(HELIX)})
    with pytest.raises(ConfigurationError, match="absente de géométrie fournie au constructeur"):
        PeptideBuilder(
            EXTENDED, protonation, geometry=injected, rotamers=RotamerPolicy.ccd_ideal()
        ).build(peptide, Journal())
    with pytest.raises(ReferenceDataError, match="aucune conformation définie"):
        PeptideBuilder(
            HELIX,
            protonation,
            geometry=dataclasses.replace(geometry, conformations={}),
            rotamers=RotamerPolicy.ccd_ideal(),
        ).build(peptide, Journal())
    with pytest.raises(TypeError):
        PeptideBuilder(protonation=protonation, rotamers=RotamerPolicy.ccd_ideal())  # type: ignore[call-arg]


def test_protonation_of_another_peptide_is_refused() -> None:
    peptide = parse_sequence("Ac-GGG-NH2", notation="one_letter")
    other = parse_sequence("Ac-GAG-NH2", notation="one_letter")
    with pytest.raises(ConfigurationError, match="protonation"):
        PeptideBuilder(HELIX, _protonate(other, 7.4, {}), rotamers=RotamerPolicy.ccd_ideal()).build(
            peptide, Journal()
        )


def test_histidine_without_tautomer_is_refused_before_building() -> None:
    peptide = parse_sequence("Ac-GHG-NH2", notation="one_letter")
    with pytest.raises(ChemistryError):
        _protonate(peptide, 7.4, {})


def test_build_refused_error_survives_pickling() -> None:
    import pickle

    error = BuildRefusedError("message", "proline_ring_no_closure")
    copy_ = pickle.loads(pickle.dumps(error))
    assert (str(copy_), copy_.refusal) == ("message", "proline_ring_no_closure")


# --- Bout en bout : inventaire attendu contre fichier produit -------------------------------


def _angle_bound(*lengths: float) -> float:
    """Borne de l'erreur d'angle (degrés) due à l'arrondi des positions d'un PDB relu.

    Chaque position est déplacée d'au plus δ = √3 × 0,0005 Å ; un angle a–b–c varie alors
    d'au plus 2δ/|ba| + 2δ/|bc| radians (sommet compris).
    """
    return math.degrees(sum(2 * PDB_COORDINATE_ERROR / length for length in lengths))


def _end_to_end(
    built: BuiltPeptide, tmp_path: Path, ph: float, protonation: dict[str, str], fmt: str
) -> tuple[StageContext, Structure]:
    path = tmp_path / ("built.cif" if fmt == "mmcif" else f"built.{fmt}")
    write_structure(built.structure, path, fmt, journal=Journal())
    retrieved = load_local_file(str(path))
    config = PrepConfig(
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
    context = StageContext(config=config, workdir=tmp_path)
    structure_input = run_structure_input(
        None, context, checks=STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS
    )
    (peptide,) = structure_input.peptides
    protonated = ProtonationStage().run(peptide, context)
    data = HydrogenInput(structure_input, protonated)
    try:
        output = run_stage(HydrogenStage(), data, context, HYDROGEN_CHECKS)
    except QualityCheckError:
        # Seul un chevauchement (M5.3, FAIL attendu de la table) est accepté : les résultats
        # sont enregistrés avant l'arrêt ; la structure hydrogénée est refaite dans un
        # contexte à part, pour les comptes, sans toucher au journal de la préparation.
        failed = {
            r.check_id
            for rs in context.check_results.values()
            for r in rs
            if r.status.value == "fail"
        }
        if failed != {"structure.clashes_intrachain"}:
            raise
        output = HydrogenStage().run(data, StageContext(config=context.config, workdir=path.parent))
    return context, output.structure


def _slug(sequence: str, ph: float, protonation: dict[str, str], conformation: str) -> str:
    """Nom du cas dans `module05_overlaps_expected.yaml` (même forme que la validation)."""
    states = "_".join(protonation.values())
    return f"{sequence}_pH{ph}{'_' + states if states else ''}_{conformation}"


OVERLAPS_EXPECTED = {
    case["case"]: case
    for case in yaml.safe_load(
        (
            Path(__file__).parent.parent / "validation" / "data" / "module05_overlaps_expected.yaml"
        ).read_text(encoding="utf-8")
    )["cases"]
}
"""Table attendue des chevauchements (M5.3), calculée hors dépôt par un code indépendant."""


def _clash_status(case: str) -> Status:
    return Status.FAIL if OVERLAPS_EXPECTED[case]["status"] == "fail" else Status.PASS


@pytest.mark.parametrize(("sequence", "ph", "protonation", "heavy", "hydrogens", "conf"), CASES)
def test_written_file_passes_the_structure_checks(
    tmp_path: Path,
    sequence: str,
    ph: float,
    protonation: dict[str, str],
    heavy: int,
    hydrogens: int,
    conf: str,
) -> None:
    built, _ = _build(sequence, conf, ph, protonation)
    context, rehydrogenated = _end_to_end(built, tmp_path, ph, protonation, "pdb")
    statuses = {r.check_id: r.status for rs in context.check_results.values() for r in rs}
    assert statuses == {
        "structure.altlocs_resolved": Status.PASS,
        "structure.junction_assessment": Status.PASS,
        "structure.missing_heavy_atoms": Status.PASS,
        "structure.terminal_caps": Status.PASS,
        "structure.chirality": Status.PASS,
        "structure.clashes_intrachain": _clash_status(_slug(sequence, ph, protonation, conf)),
        "structure.hydrogens": Status.PASS,
    }
    elements = [a.element for a in rehydrogenated.atoms]
    assert (len(elements) - elements.count("H"), elements.count("H")) == (heavy, hydrogens)
    # Relu après écriture : longueurs à 0,002 Å, angles à la borne calculée.
    reread = _xyz(rehydrogenated)
    memory = _xyz(built.structure)
    for key, position in memory.items():
        if key[1].startswith("H"):
            continue
        assert _dist(position, reread[key]) <= PDB_COORDINATE_ERROR + 1e-9
    chain = [(n, c) for n, c in _residues(built.structure) if c not in CAPS]
    for number, code in chain:
        n, ca, c = reread[(number, "N")], reread[(number, "CA")], reread[(number, "C")]
        assert _dist(n, ca) == pytest.approx(OWN[_class(code)]["n_ca"], abs=PDB_LENGTH_TOL)
        assert _dist(ca, c) == pytest.approx(CA_C, abs=PDB_LENGTH_TOL)
        bound = _angle_bound(OWN[_class(code)]["n_ca"], CA_C)
        assert _angle(n, ca, c) == pytest.approx(OWN[_class(code)]["n_ca_c"], abs=bound)


@pytest.mark.parametrize("sequence", ["H-GDG-OH", "Ac-GGG-NHMe"])
def test_written_mmcif_passes_the_structure_checks(tmp_path: Path, sequence: str) -> None:
    ph = 2.0 if sequence == "H-GDG-OH" else 7.4
    built, _ = _build(sequence, HELIX, ph)
    context, _ = _end_to_end(built, tmp_path, ph, {}, "mmcif")
    statuses = {r.status for rs in context.check_results.values() for r in rs}
    assert statuses == {Status.PASS}


def test_atoms_are_heavy_atoms_of_the_ccd_in_its_order() -> None:
    built, _ = _build("Ac-KDEY-NH2", HELIX)
    ccd = load_ccd_geometry()
    for number, code in _residues(built.structure):
        names = [
            a.name for a in built.structure.atoms if a.residue_number == number and a.element != "H"
        ]
        component = ccd.get(code)
        assert component is not None
        ideal = [n for n, a in component.atoms.items() if a.element != "H" and not a.leaving]
        assert names == ideal, code
    assert all(isinstance(a, Atom) for a in built.structure.atoms)


# --- Revue de code (/code-review high) ------------------------------------------------------


def test_a_hydrogen_refusal_is_journaled_as_a_refusal_not_a_build() -> None:
    """Arg neutre (pH 13,9) : refus du placement ; aucun `build_peptide` au journal."""
    peptide = parse_sequence("Ac-GRG-NH2", notation="one_letter")
    journal = Journal()
    with pytest.raises(ChemistryError, match="Arg"):
        PeptideBuilder(
            HELIX, _protonate(peptide, 13.9, {}), rotamers=RotamerPolicy.ccd_ideal()
        ).construct(peptide, journal)
    assert [e.action for e in journal.entries] == ["build_refused"]
    assert journal.entries[0].parameters["error_type"] == "ChemistryError"


def test_a_peptide_carrying_other_protonation_states_is_refused() -> None:
    """Peptide déjà protoné à pH 2 (Asp neutre) avec une protonation à pH 7,4 : refus."""
    peptide = parse_sequence("H-GDG-OH", notation="one_letter")
    at_ph_2 = _protonate(peptide, 2.0, {}).peptide
    with pytest.raises(ConfigurationError, match="états de protonation"):
        PeptideBuilder(
            HELIX, _protonate(peptide, 7.4, {}), rotamers=RotamerPolicy.ccd_ideal()
        ).build(at_ph_2, Journal())
    built = PeptideBuilder(
        HELIX, _protonate(peptide, 2.0, {}), rotamers=RotamerPolicy.ccd_ideal()
    ).build(at_ph_2, Journal())
    assert built.peptide == at_ph_2


def test_the_protonation_used_is_kept_with_the_build() -> None:
    """Le peptide reçu peut ne porter aucun état : ceux construits sont dans `protonation`."""
    peptide = parse_sequence("Ac-GHG-NH2", notation="one_letter")
    protonation = _protonate(peptide, 7.4, {"2": "his_epsilon"})
    built = PeptideBuilder(HELIX, protonation, rotamers=RotamerPolicy.ccd_ideal()).construct(
        peptide, Journal()
    )
    assert built.protonation is protonation
    assert built.structure.peptide is not None
    assert built.structure.peptide.residues[1].protonation is None
    assert built.protonation.peptide.residues[1].protonation == "his_epsilon"


def test_c_c_across_a_residue_junction_is_evaluated_but_not_towards_nme() -> None:
    """C(k)–C(k+1) est une paire 1-4 entre résidus (évaluée) ; vers NME, une paire 1-3."""
    built, _ = _build("Ac-GGG-NHMe", HELIX)
    labels = {
        p.label
        for p in peptide_builder.contact_pairs(
            built.structure.atoms, frozenset((i, i + 1) for i in range(5)), load_covalent_criteria()
        )
    }
    assert "A:GLY1:C–A:GLY2:C" in labels and "A:ACE0:C–A:GLY1:C" in labels
    assert "A:GLY3:C–A:NME4:C" not in labels
