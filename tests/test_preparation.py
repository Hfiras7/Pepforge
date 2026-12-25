"""Préparation complète en voie séquence, rapport et relance (étape 10, M10.1).

Ce que la CI vérifie **sans** outil externe : le bloc `build` et les notes obligatoires de la
configuration, l'étape de construction et les cinq contrôles `structure.*` qu'elle produit, les
refus nommés (voie structure 3D, complexe, configuration incomplète), le rapport partiel à
l'échec de chaque étape qui peut échouer sans outil, et la forme des deux fichiers du rapport.
Les tests marqués `external` demandent psfgen (`PEPFORGE_PSFGEN`), NAMD (`PEPFORGE_NAMD3`) ou la
boîte déclarée (`PEPFORGE_WATER_BOX`) et ne tournent qu'avec `--run-external`.
"""

from __future__ import annotations

import hashlib
import inspect
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
import yaml

from pepforge.build import PROLINE_REFUSAL
from pepforge.checks import PEPTIDE_CHECKS, PROTONATION_CHECKS
from pepforge.checks.base import Check, CheckResult, Status
from pepforge.cli.main import main as cli_main
from pepforge.config import (
    BuildSpec,
    Engine,
    PrepConfig,
    ProtocolSpec,
    SimulationGoal,
    SolvationSpec,
    StructureSelection,
    ValidationLevel,
)
from pepforge.engines.namd import OPTION_DISABLED
from pepforge.engines.namd_protocol import PRODUCTION_BLOCKED
from pepforge.exceptions import (
    ConfigurationError,
    PepForgeError,
    QualityCheckError,
    ReportWriteError,
    UnsupportedFeatureError,
)
from pepforge.io.sequence import SequenceNotation, parse_sequence
from pepforge.pipeline import build_checks as build_checks_module
from pepforge.pipeline import preparation as preparation_module
from pepforge.pipeline.build_checks import (
    BUILD_CHECKS,
    CONFORMATION_ABSENT,
    ROTAMERS_ABSENT,
    BuildInput,
    BuildStage,
    built_ends,
    built_terminal_caps,
)
from pepforge.pipeline.preparation import (
    AUDIT_IMPOSSIBLE,
    NO_CAP_TO_JUDGE,
    NO_CENTRE_TO_JUDGE,
    NOT_RECORDED,
    SEQUENCE_REQUIRED,
    STRUCTURE_ROUTE_REFUSED,
    PreparationTools,
    run_preparation,
    verdict_scope,
)
from pepforge.pipeline.solvation_checks import (
    NO_BOX_CAUSE,
    SOLVATION_CHECKS,
    SolvationOutput,
    SolvationStage,
)
from pepforge.pipeline.stage import StageContext, raw_verdict_mention, run_stage
from pepforge.pipeline.stages import ProtonationStage, SequenceInputStage
from pepforge.pipeline.structure_checks import (
    CHIRALITY,
    TERMINAL_CAPS,
    chirality,
    judge_cap,
    judge_peptide_ends,
)
from pepforge.pipeline.topology_checks import TopologyOutput, TopologyStage
from pepforge.report import preparation as report_module
from pepforge.report.journal import Journal
from pepforge.report.preparation import (
    EXCLUDED_KEY,
    REPORT_MARKDOWN,
    REPORT_YAML,
    SECTION_TITLES,
    load_excluded_elements,
    read_config_section,
    write_report,
)
from pepforge.residues import solvation_rules
from pepforge.residues.library import read_data_file
from protocol_test_spec import make_test_spec

NOTES = {
    "ph": "pH physiologique de l'étude",
    "build.conformation": "hélice attendue pour ce peptide",
    "build.rotamers": "forme règle de l'étape 5R",
    "solvation.margin_angstrom": "marge d'essai, à sourcer",
    "solvation.salt_concentration_molar": "0,15 M, force ionique physiologique",
    "solvation.ion_solute_min_angstrom": "convention 5 Å",
    "solvation.ion_ion_min_angstrom": "convention 5 Å",
    "solvation.seed": "graine déclarée pour la reproductibilité",
}
"""Les huit notes obligatoires relevées en M10.0 pour ces deux cas (Q-M10.0-6 (a))."""

SOLVATION = SolvationSpec(
    box_shape="cube",
    margin_angstrom=12.0,
    salt_concentration_molar=0.15,
    neutralize=True,
    cation="sodium",
    anion="chloride",
    ion_count_method="cell_minus_solute_volume",
    water_box="charmm_gui_9743015367",
    water_box_tiling=True,
    ion_solute_min_angstrom=5.0,
    ion_ion_min_angstrom=5.0,
    seed=1,
)


def _config(
    sequence: str = "H-CG-OH",
    *,
    conformation: str = "alpha_helix",
    rotamers: str = "rule",
    level: ValidationLevel = ValidationLevel.FILE_CONFORMITY,
    **kwargs: Any,
) -> PrepConfig:
    values: dict[str, Any] = {
        "sequence": sequence,
        "sequence_notation": "one_letter",
        "engine": Engine.NAMD,
        "forcefield": "charmm36m",
        "water_model": "charmm_modified_tip3p",
        "goal": SimulationGoal.FREE_PEPTIDE,
        "ph": 7.4,
        "build": BuildSpec(conformation=conformation, rotamers=rotamers),
        "solvation": SOLVATION,
        "protocol": make_test_spec(),
        "validation_level": level,
        "notes": dict(NOTES),
    }
    values.update(kwargs)
    return PrepConfig(**values)


def _build_input(config: PrepConfig, context: StageContext) -> BuildInput:
    """Séquence et protonation passées par `run_stage`, entrée de la construction."""
    peptide = run_stage(
        SequenceInputStage(SequenceNotation(config.sequence_notation or "")),
        config.sequence,
        context,
        PEPTIDE_CHECKS,
    )
    protonated = run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS)
    return BuildInput(peptide, protonated)


def _built(config: PrepConfig, tmp_path: Path) -> tuple[StageContext, Any]:
    context = StageContext(config=config, workdir=tmp_path)
    peptide = run_stage(
        SequenceInputStage(SequenceNotation(config.sequence_notation or "")),
        config.sequence,
        context,
        PEPTIDE_CHECKS,
    )
    protonated = run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS)
    output = run_stage(BuildStage(), BuildInput(peptide, protonated), context, BUILD_CHECKS)
    return context, output


# --------------------------------------------------------- bloc build de la configuration


def test_build_block_has_no_default_and_is_listed_as_an_open_decision() -> None:
    """Q-M10-2 (a) : conformation et politique de rotamères sans défaut, listées."""
    spec = BuildSpec()
    assert spec.conformation is None and spec.rotamers is None
    assert spec.missing_decisions() == ["conformation de départ", "politique de rotamères"]
    missing = _config(build=BuildSpec()).missing_decisions()
    assert "conformation de départ" in missing
    assert "politique de rotamères" in missing


def test_build_block_is_not_asked_for_an_imported_structure() -> None:
    """Une structure importée n'est pas construite : son bloc `build` est sans objet."""
    config = PrepConfig(
        input_structure="1KV0.cif",
        structure_selection=StructureSelection(
            chains=("A",), sha256="0" * 64, revision="undeclared", model=1
        ),
    )
    assert not any("conformation" in m for m in config.missing_decisions())


def test_build_block_round_trips_through_yaml(tmp_path: Path) -> None:
    config = _config(
        build=BuildSpec(
            conformation="extended",
            rotamers="declared",
            declared_rotamers={"LYS1": "mttt"},
            proline_puckers={"PRO2": "UP"},
        ),
        notes={**NOTES, "build.proline_puckers": "pucker relevé dans la structure de départ"},
    )
    path = tmp_path / "config.yaml"
    config.to_yaml(path)
    assert PrepConfig.from_yaml(path) == config


def test_an_unknown_rotamer_policy_is_refused_by_name() -> None:
    with pytest.raises(ConfigurationError, match="politiques admises"):
        BuildSpec.from_dict({"rotamers": "au_hasard"})


def test_an_unknown_build_key_is_refused_never_ignored() -> None:
    with pytest.raises(ConfigurationError, match="clés inconnues"):
        BuildSpec.from_dict({"conformation": "extended", "rotamer": "rule"})


@pytest.mark.parametrize("conformation", [["extended"], {"nom": "extended"}, 3])
def test_a_conformation_that_is_not_a_name_is_refused_by_name(conformation: Any) -> None:
    """Revue de code n° 4 de M10.1 : une liste arrivait jusqu'au constructeur (`TypeError`)."""
    with pytest.raises(Exception) as raised:
        BuildSpec.from_dict({"conformation": conformation, "rotamers": "rule"})
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert str(raised.value) == (
        f"`build.conformation` doit être un texte (valeur lue : {conformation!r})"
    )


@pytest.mark.parametrize(
    ("key", "value", "expected"),
    [
        ("sequence", 1234, "`sequence` doit être un texte (valeur lue : 1234)"),
        ("input_structure", ["1KV0.cif"], "`input_structure` doit être un texte"),
        ("forcefield", {"nom": "charmm36m"}, "`forcefield` doit être un texte"),
        ("water_model", 3, "`water_model` doit être un texte"),
        ("ph", "7.4", "`ph` doit être un nombre (valeur lue : '7.4')"),
        ("ph", True, "`ph` doit être un nombre (valeur lue : True)"),
        ("solvation.margin_angstrom", "12", "`solvation.margin_angstrom` doit être un nombre"),
        ("solvation.seed", 1.5, "`solvation.seed` doit être un entier (valeur lue : 1.5)"),
        ("solvation.seed", True, "`solvation.seed` doit être un entier (valeur lue : True)"),
        ("solvation.water_box_tiling", "oui", "`solvation.water_box_tiling` doit être un booléen"),
        ("solvation.neutralize", 1, "`solvation.neutralize` doit être un booléen"),
        ("build.rotamers", 3, "`build.rotamers` doit être un texte (valeur lue : 3)"),
    ],
)
def test_a_simple_value_of_the_wrong_type_is_refused_by_name(
    key: str, value: Any, expected: str
) -> None:
    """Revue de code n° 6 de M10.1 : une valeur mal typée dans le YAML (`sequence: 1234`) levait
    une exception Python dans l'étape qui s'en sert ; elle est refusée à la lecture, nommée."""
    data = _config().to_dict()
    block, _, field_name = key.rpartition(".")
    target = data[block] if block else data
    target[field_name] = value
    with pytest.raises(Exception) as raised:
        PrepConfig.from_dict(data)
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert expected in str(raised.value)


def test_an_integer_is_read_as_a_number_where_a_number_is_expected() -> None:
    """Un entier vaut un nombre (`ph: 7`, `margin_angstrom: 12`) ; rien d'autre n'est converti."""
    data = _config().to_dict()
    data["ph"] = 7
    data["solvation"]["margin_angstrom"] = 12
    config = PrepConfig.from_dict(data)
    assert config.ph == 7 and config.solvation.margin_angstrom == 12


# ------------------------------------------------------------- notes obligatoires (Q-M10-7)


def test_each_decision_without_a_versioned_source_demands_a_note() -> None:
    """Les huit notes relevées en M10.0 : sans elles, la configuration est incomplète."""
    config = _config(notes={})
    missing = config.missing_notes()
    assert [key for key, _ in missing] == [
        "ph",
        "build.conformation",
        "build.rotamers",
        "solvation.margin_angstrom",
        "solvation.salt_concentration_molar",
        "solvation.ion_solute_min_angstrom",
        "solvation.ion_ion_min_angstrom",
        "solvation.seed",
    ]
    assert len(missing) == 8
    with pytest.raises(ConfigurationError, match="note pour le pH de référence"):
        config.require_complete()
    assert _config().missing_notes() == []


def test_declared_rotamers_demand_their_own_note_like_the_puckers() -> None:
    """Revue de code de M10.1 : un rotamère déclaré est un choix par résidu, comme un pucker."""
    build = BuildSpec(
        conformation="alpha_helix", rotamers="declared", declared_rotamers={"A:LYS1": "mttt"}
    )
    config = _config("H-KG-OH", build=build)
    assert ("build.declared_rotamers", "les rotamères déclarés") in config.missing_notes()
    noted = _config("H-KG-OH", build=build, notes={**NOTES, "build.declared_rotamers": "essai"})
    assert noted.missing_notes() == []


def test_an_imposed_protonation_state_demands_its_own_note() -> None:
    config = _config("Ac-RGDS-NH2", protonation={"N": "nterm_neutral"})
    assert ("protonation.N", "l'état de protonation imposé N") in config.missing_notes()
    config.notes = {**NOTES, "protonation.N": "amine neutre imposée, mesure RMN"}
    assert config.missing_notes() == []


def test_an_empty_note_does_not_count_as_a_note() -> None:
    config = _config(notes={**NOTES, "ph": "   "})
    assert [key for key, _ in config.missing_notes()] == ["ph"]


def test_a_null_note_does_not_count_as_a_note() -> None:
    """Revue de code n° 3 de M10.1 : `notes: {ph: }` donnait le texte « None », compté comme une
    note ; une note nulle manque, et `missing_decisions` la nomme."""
    data = {**_config().to_dict(), "notes": {**NOTES, "ph": None}}
    config = PrepConfig.from_dict(data)
    assert [key for key, _ in config.missing_notes()] == ["ph"]
    with pytest.raises(Exception) as raised:
        config.require_complete()
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert "note pour le pH de référence" in str(raised.value)


def test_an_empty_notes_block_reads_as_no_note() -> None:
    """`notes:` sans valeur vaut l'absence de notes, comme `protonation` ; chaque décision prise
    réclame alors la sienne, par son nom (revue de code n° 3 de M10.1 : `AttributeError`)."""
    try:
        config = PrepConfig.from_dict({**_config().to_dict(), "notes": None})
    except Exception as error:
        raise AssertionError(f"bloc vide refusé : {type(error).__name__} : {error}") from error
    assert config.notes == {}
    assert len(config.missing_notes()) == 8
    with pytest.raises(Exception) as raised:
        config.require_complete()
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)


@pytest.mark.parametrize(
    ("notes", "expected"),
    [
        (["une", "liste"], "`notes` doit être un dictionnaire de textes (valeur lue : list)"),
        ("une phrase", "`notes` doit être un dictionnaire de textes (valeur lue : str)"),
        ({**NOTES, "ph": 7.4}, "`notes['ph']` doit être un texte (valeur lue : 7.4)"),
    ],
)
def test_a_notes_block_that_is_not_texts_is_refused_by_name(notes: Any, expected: str) -> None:
    """Revue de code n° 3 de M10.1 : refus nommé à la lecture, jamais une `AttributeError`."""
    with pytest.raises(Exception) as raised:
        PrepConfig.from_dict({**_config().to_dict(), "notes": notes})
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert expected in str(raised.value)


def test_a_decision_not_yet_taken_asks_for_no_note() -> None:
    """La note justifie une valeur prise ; une valeur absente est déjà une décision manquante."""
    config = _config(solvation=SolvationSpec(), notes={})
    keys = [key for key, _ in config.missing_notes()]
    assert not any(key.startswith("solvation.") for key in keys)
    assert "ph" in keys


# ------------------------------------------------------------ étape de construction (M10.1)


def test_the_build_stage_judges_the_five_structure_controls(tmp_path: Path) -> None:
    """Les cinq contrôles que l'audit rendait « demandé mais non exécuté » avant M10.1."""
    context, _ = _built(_config("Ac-RGDS-NH2"), tmp_path)
    results = context.check_results["build.construct"]
    assert [r.check_id for r in results] == [
        "structure.missing_heavy_atoms",
        "structure.terminal_caps",
        "structure.chirality",
        "structure.hydrogens",
        "structure.clashes_intrachain",
    ]
    assert all(r.status is Status.PASS for r in results), [r.message for r in results]


def test_free_termini_are_a_pass_that_judges_nothing(tmp_path: Path) -> None:
    """Relevé de M10.1 : un peptide à extrémités libres n'a aucun groupe à juger."""
    context, _ = _built(_config("H-CG-OH"), tmp_path)
    results = context.check_results["build.construct"]
    caps = next(r for r in results if r.check_id == "structure.terminal_caps")
    assert caps.status is Status.PASS
    assert "extrémité(s) libre(s), sans groupe terminal à juger" in caps.message
    assert "free_amine" in caps.details["extrémités_libres"]
    assert caps.details["conformes"] == ""
    assert caps.details["groupes_jugés"] == "0"


def test_built_caps_are_judged_on_their_atoms_and_their_measured_bond(tmp_path: Path) -> None:
    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    ends = built_ends(output)
    sides = {side: (key, cap) for side, key, cap, _ in ends.ends}
    assert sides["N"] == ("acetyl", "A:ACE0")
    assert sides["C"] == ("amide", "A:NH25")
    junctions = {side: junction for side, _, _, junction in ends.ends}
    assert junctions["N"] is not None and junctions["C"] is not None
    assert all(j.measurements for j in junctions.values() if j is not None)


def test_built_caps_pass_when_the_check_judges_them_outside_the_stage(tmp_path: Path) -> None:
    """A10 et F1 (campagne de M10.1, décision de Firas du 24 décembre 2026) : le contrôle est
    appelé lui-même sur la construction, hors de `run_stage`, pour qu'une jonction mesurée à
    l'envers soit vue par une assertion, et non comme l'arrêt de l'étape."""
    config = _config("Ac-RGDS-NH2")
    context = StageContext(config=config, workdir=tmp_path)
    output = BuildStage().run(_build_input(config, context), context)
    result = built_terminal_caps(output)
    assert result.status is Status.PASS, result.message
    assert result.details["groupes_jugés"] == "2"


def test_a_cap_pulled_away_from_the_backbone_fails_its_bond(tmp_path: Path) -> None:
    """Rien n'est supposé lié : la jonction est mesurée sur les coordonnées construites."""
    from dataclasses import replace as _replace

    from pepforge.pipeline.build_checks import built_terminal_caps

    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    moved = tuple(
        _replace(atom, x=atom.x + 50.0) if atom.residue_id.label() == "A:ACE0" else atom
        for atom in output.built.structure.atoms
    )
    structure = replace(output.built.structure, atoms=moved)
    broken = replace(output, built=replace(output.built, structure=structure))
    result = built_terminal_caps(broken)
    assert result.status is Status.FAIL
    assert "aucune liaison au résidu voisin" in result.message
    # F2b (campagne de M10.1) : aucun résidu n'est déclaré manquant entre un groupe construit et
    # le squelette, donc une jonction rompue est une rupture non déclarée.
    assert "(jonction break_undeclared)" in result.message, result.message


def test_a_build_without_backbone_residue_is_refused_by_name(tmp_path: Path) -> None:
    """A11 (décision de Firas du 24 décembre 2026) : une garde inatteignable par une séquence
    reste une garde à vérifier. Construction synthétique réduite à ses groupes terminaux ;
    assertion de type : toute exception est capturée, puis son type et son texte sont exigés."""
    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    caps = tuple(site for site in output.built.sites if site.role.cap)
    assert len(caps) == 2  # précondition : ACE et NH2 seuls restent
    caps_only = replace(output, built=replace(output.built, sites=caps))
    with pytest.raises(Exception) as raised:
        built_ends(caps_only)
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert "construction sans résidu de squelette" in str(raised.value)


def test_a_missing_conformation_is_refused_by_name(tmp_path: Path) -> None:
    """La garde des décisions manquantes refuse la conformation absente, et non la garde qui la
    double (`CONFORMATION_ABSENT`). Assertion de type (A1, décision de Firas du 24 décembre
    2026) : toute exception est capturée, puis son type et son texte sont exigés."""
    config = _config(build=BuildSpec(rotamers="rule"))
    context = StageContext(config=config, workdir=tmp_path)
    peptide = run_stage(
        SequenceInputStage(SequenceNotation("one_letter")), "H-CG-OH", context, PEPTIDE_CHECKS
    )
    protonated = run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS)
    with pytest.raises(Exception) as raised:
        BuildStage().run(BuildInput(peptide, protonated), context)
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert "décision(s) manquante(s)" in str(raised.value)
    assert "`build.conformation`" in str(raised.value)
    assert CONFORMATION_ABSENT not in str(raised.value)


def test_a_conformation_missing_behind_the_decisions_check_is_refused_by_name(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Garde qui remplace un `assert` (décision de Firas du 24 décembre 2026, point 3) : elle ne
    s'atteint qu'en neutralisant le contrôle des décisions manquantes, ce que fait ce test."""
    config = _config(build=BuildSpec(rotamers="rule"))
    context = StageContext(config=config, workdir=tmp_path)
    data = _build_input(config, context)
    monkeypatch.setattr(BuildSpec, "missing_decisions", lambda self: [])
    with pytest.raises(Exception) as raised:
        BuildStage().run(data, context)
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert CONFORMATION_ABSENT in str(raised.value)


def test_the_rotamer_policy_refuses_a_missing_decision_by_name() -> None:
    """Garde de `_policy` qui remplace un `assert` (décision de Firas du 24 décembre 2026)."""
    with pytest.raises(Exception) as raised:
        build_checks_module._policy(BuildSpec(conformation="alpha_helix"))
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert ROTAMERS_ABSENT in str(raised.value)


@pytest.mark.parametrize("pucker", ["UP", "DOWN"])
def test_a_declared_proline_pucker_reaches_the_builder(tmp_path: Path, pucker: str) -> None:
    """A4 (décision de Firas du 24 décembre 2026) : le pucker déclaré dans
    `build.proline_puckers` est celui que le constructeur bâtit, lu dans son journal
    (`proline_rings`). Un refus du constructeur est relevé par une assertion, jamais comme un
    arrêt sans assertion."""
    config = _config(
        "Ac-GPG-NH2",
        build=BuildSpec(
            conformation="alpha_helix", rotamers="rule", proline_puckers={"PRO2": pucker}
        ),
        notes={**NOTES, "build.proline_puckers": "pucker déclaré pour l'essai"},
    )
    context = StageContext(config=config, workdir=tmp_path)
    data = _build_input(config, context)
    try:
        BuildStage().run(data, context)
    except Exception as error:
        raise AssertionError(f"construction refusée : {type(error).__name__} : {error}") from error
    entry = next(e for e in context.journal.entries if e.action == "build_peptide")
    rings = entry.parameters["proline_rings"]
    assert [(ring["residue"], ring["pucker"]) for ring in rings] == [("A:PRO2", pucker)]


def test_the_two_declared_puckers_build_two_different_rings(tmp_path: Path) -> None:
    """A4 : UP et DOWN donnent des χ2 de signes opposés, sans supposer la convention de signe."""
    chi2: dict[str, float] = {}
    for pucker in ("UP", "DOWN"):
        config = _config(
            "Ac-GPG-NH2",
            build=BuildSpec(
                conformation="alpha_helix", rotamers="rule", proline_puckers={"PRO2": pucker}
            ),
            notes={**NOTES, "build.proline_puckers": "pucker déclaré pour l'essai"},
        )
        context = StageContext(config=config, workdir=tmp_path / pucker)
        data = _build_input(config, context)
        try:
            BuildStage().run(data, context)
        except Exception as error:
            raise AssertionError(
                f"construction refusée ({pucker}) : {type(error).__name__} : {error}"
            ) from error
        entry = next(e for e in context.journal.entries if e.action == "build_peptide")
        chi2[pucker] = float(entry.parameters["proline_rings"][0]["chi2"])
    assert chi2["UP"] * chi2["DOWN"] < 0, chi2


def test_a_proline_in_extended_form_stops_the_preparation_by_its_named_refusal(
    tmp_path: Path,
) -> None:
    """A4 (décision de Firas du 24 décembre 2026, 13 h 29 UTC, point 3) : en forme étendue
    (φ = 180°), le cycle de la proline n'a aucune solution de fermeture (Ho et al. 2005) ;
    `pepforge prepare` s'arrête à la construction 3D sur ce refus nommé, que le rapport partiel
    porte (étape, type, libellé du refus, identifiant `refusal` au journal), sans trace Python.
    Limitation inscrite : aucun peptide portant une proline ne se prépare en forme étendue."""
    config = _config(
        "Ac-GPG-NH2",
        build=BuildSpec(conformation="extended", rotamers="rule", proline_puckers={"PRO2": "UP"}),
        notes={**NOTES, "build.proline_puckers": "pucker déclaré pour l'essai"},
    )
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config.to_dict(), allow_unicode=True), encoding="utf-8")
    done = _cli("prepare", str(path), "--workdir", str(tmp_path / "prep"))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    named = f"Échec à l'étape « construction 3D » (BuildRefusedError) : {PROLINE_REFUSAL} : "
    assert named in done.stderr, done.stderr
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    failure = written.get("échec") or {}
    assert failure.get("étape") == "construction 3D", failure
    assert failure.get("type") == "BuildRefusedError", failure
    assert str(failure.get("message", "")).startswith(f"{PROLINE_REFUSAL} : A:PRO2, φ = 180.0°")
    assert written.get("dernière_étape_terminée") == "protonation", written
    refusals = [
        entry.get("parameters", {}).get("refusal")
        for entry in written.get("3_journal", [])
        if entry.get("action") == "build_refused"
    ]
    assert refusals == ["proline_ring_no_closure"], refusals
    markdown = (tmp_path / "prep" / REPORT_MARKDOWN).read_text(encoding="utf-8")
    assert PROLINE_REFUSAL in markdown


def test_a_refused_build_is_journalised_with_its_cause(tmp_path: Path) -> None:
    """Le refus du constructeur passe tel quel, et le journal garde son type et son message."""
    config = _config("Ac-RGDS-NH2", conformation="extended")
    context = StageContext(config=config, workdir=tmp_path)
    peptide = run_stage(
        SequenceInputStage(SequenceNotation("one_letter")), "Ac-RGDS-NH2", context, PEPTIDE_CHECKS
    )
    protonated = run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS)
    with pytest.raises(PepForgeError):
        BuildStage().run(BuildInput(peptide, protonated), context)
    by_builder = [e for e in context.journal.entries if e.action == "build_refused"]
    by_stage = [e for e in context.journal.entries if e.action == "build_stage_refused"]
    assert len(by_builder) == 1 and len(by_stage) == 1
    assert by_builder[0].parameters["refusal"] == "no_rotamer_without_overlap"
    assert by_stage[0].parameters["conformation"] == "extended"
    assert by_stage[0].parameters["rotamers"] == "rule"


# ----------------------------------------------------------------- refus de `prepare`


def test_an_imported_structure_is_refused_with_its_reason(tmp_path: Path) -> None:
    config = PrepConfig(
        input_structure="1KV0.cif",
        structure_selection=StructureSelection(
            chains=("A",), sha256="0" * 64, revision="undeclared", model=1
        ),
        engine=Engine.NAMD,
        forcefield="charmm36m",
        water_model="charmm_modified_tip3p",
        goal=SimulationGoal.FREE_PEPTIDE,
        ph=7.4,
    )
    with pytest.raises(UnsupportedFeatureError) as error:
        run_preparation(config, tmp_path / "prep")
    assert STRUCTURE_ROUTE_REFUSED in str(error.value)


def _complete_structure_route_config() -> PrepConfig:
    """Voie structure 3D complète, notes comprises : seule la voie peut la refuser."""
    return PrepConfig(
        input_structure="1KV0.cif",
        structure_selection=StructureSelection(
            chains=("A",), sha256="0" * 64, revision="undeclared", model=1
        ),
        engine=Engine.NAMD,
        forcefield="charmm36m",
        water_model="charmm_modified_tip3p",
        goal=SimulationGoal.FREE_PEPTIDE,
        ph=7.4,
        solvation=SOLVATION,
        protocol=make_test_spec(),
        validation_level=ValidationLevel.FILE_CONFORMITY,
        notes={key: note for key, note in NOTES.items() if not key.startswith("build.")},
    )


def test_a_complete_structure_route_configuration_is_refused_by_its_route(
    tmp_path: Path,
) -> None:
    """C3 (décision de Firas du 24 décembre 2026) : même complète, une configuration de voie
    structure 3D est refusée par le refus nommé de la voie, avant le dossier de travail ;
    assertion de type."""
    config = _complete_structure_route_config()
    config.require_complete()  # précondition : rien d'autre que la voie ne peut la refuser
    with pytest.raises(Exception) as raised:
        run_preparation(config, tmp_path / "prep")
    assert isinstance(raised.value, UnsupportedFeatureError), repr(raised.value)
    assert STRUCTURE_ROUTE_REFUSED in str(raised.value)
    assert not (tmp_path / "prep").exists()


def test_a_configuration_without_sequence_is_refused_behind_the_route_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Garde qui remplace un `assert` (décision de Firas du 24 décembre 2026, point 3) : elle ne
    s'atteint qu'en neutralisant `_check_route`, ce que fait ce test."""
    monkeypatch.setattr(preparation_module, "_check_route", lambda config: None)
    with pytest.raises(Exception) as raised:
        run_preparation(_complete_structure_route_config(), tmp_path / "prep")
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert SEQUENCE_REQUIRED in str(raised.value)
    assert not (tmp_path / "prep").exists()


def test_the_audit_section_refuses_a_missing_route_or_goal_by_name() -> None:
    """Garde de `_audit_section` qui remplace un `assert` (décision de Firas du 24 décembre
    2026) : voie absente, puis objectif absent."""
    for config in (PrepConfig(goal=SimulationGoal.FREE_PEPTIDE), _config(goal=None)):
        with pytest.raises(Exception) as raised:
            preparation_module._audit_section(config, [])
        assert isinstance(raised.value, ConfigurationError), repr(raised.value)
        assert AUDIT_IMPOSSIBLE in str(raised.value)


@pytest.mark.parametrize(
    ("field", "value", "named"),
    [
        ("engine", Engine.GROMACS, "moteur 'gromacs'"),
        ("forcefield", "amber_ff14sb", "champ de force 'amber_ff14sb'"),
        ("water_model", "tip4p", "modèle d'eau 'tip4p'"),
    ],
)
def test_an_engine_forcefield_or_water_model_not_written_is_refused_by_name(
    tmp_path: Path, field: str, value: Any, named: str
) -> None:
    """Revue de code de M10.1 : l'enchaînement n'écrit que NAMD, CHARMM36m et son eau TIP3P
    modifiée ; une configuration qui demande autre chose est refusée avant la première étape,
    jamais préparée avec eux sous un autre nom."""
    with pytest.raises(UnsupportedFeatureError, match=re.escape(named)):
        run_preparation(_config(**{field: value}), tmp_path / "prep")
    assert not (tmp_path / "prep").exists()


def test_a_complex_is_refused_until_step_12(tmp_path: Path) -> None:
    config = _config(
        goal=SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX,
        receptor="DCC",
        notes={**NOTES},
    )
    with pytest.raises(UnsupportedFeatureError, match="étape 12"):
        run_preparation(config, tmp_path / "prep")


def test_an_incomplete_configuration_is_refused_before_the_first_stage(tmp_path: Path) -> None:
    with pytest.raises(ConfigurationError, match="Configuration incomplète"):
        run_preparation(_config(notes={}), tmp_path / "prep")
    assert not (tmp_path / "prep" / REPORT_YAML).exists()


def test_the_three_tool_options_go_together() -> None:
    with pytest.raises(ConfigurationError, match="les trois valeurs vont ensemble"):
        PreparationTools(psfgen=Path("psfgen")).toolchain()
    assert PreparationTools().toolchain() is None


# ------------------------------------------------------- rapport partiel, étape par étape


def _partial(config: PrepConfig, tmp_path: Path) -> dict[str, Any]:
    result = run_preparation(config, tmp_path / "prep", PreparationTools())
    assert not result.succeeded
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["échec"] == result.failure
    return result.failure or {}


def test_a_failed_sequence_stops_at_the_first_stage(tmp_path: Path) -> None:
    failure = _partial(_config("H-CZZ-OH"), tmp_path)
    assert failure["étape"] == "séquence"


def test_when_the_first_stage_fails_no_stage_is_finished(tmp_path: Path) -> None:
    result = run_preparation(_config("H-CZZ-OH"), tmp_path / "prep", PreparationTools())
    assert result.sections["dernière_étape_terminée"] == preparation_module.NO_STAGE_FINISHED


def test_a_failed_protonation_is_reported_as_such(tmp_path: Path) -> None:
    failure = _partial(
        _config(
            "H-CG-OH",
            protonation={"1": "etat_inconnu"},
            notes={**NOTES, "protonation.1": "x"},
        ),
        tmp_path,
    )
    assert failure["étape"] == "protonation"


def test_a_refused_build_is_reported_as_such(tmp_path: Path) -> None:
    failure = _partial(_config("Ac-RGDS-NH2", conformation="extended"), tmp_path)
    assert failure["étape"] == "construction 3D"


def test_a_refused_parametrisation_is_reported_as_such(tmp_path: Path) -> None:
    """Peptide d'un seul résidu : refus nommé de l'adaptateur CHARMM36m (étape 6)."""
    failure = _partial(_config("H-A-OH"), tmp_path)
    assert failure["étape"] == "adaptateur CHARMM36m"


def test_without_psfgen_the_topology_fails_as_not_executed(tmp_path: Path) -> None:
    """Sans l'option psfgen et NAMD, les douze contrôles sont « non exécuté », jamais « non
    vérifié » (M7.2b), et le niveau 0 n'est pas atteint."""
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert result.failure is not None
    assert result.failure["étape"] == "topologie NAMD"
    assert "option psfgen désactivée" in result.failure["message"]
    verdict = result.sections["5_audit_et_niveaux"]["verdicts_par_niveau"][0]
    assert verdict["atteint"] is False
    statuses = {
        r.check_id: r.status for r in result.results() if r.check_id.startswith("structure.")
    }
    assert statuses and all(status is Status.PASS for status in statuses.values())


def test_the_partial_report_names_the_last_finished_stage(tmp_path: Path) -> None:
    """L'étape qui échoue est nommée dans `échec`, jamais comme la dernière terminée (revue)."""
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert result.sections["échec"]["étape"] == "topologie NAMD"
    assert result.sections["dernière_étape_terminée"] == "adaptateur CHARMM36m"
    on_disk = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert on_disk["dernière_étape_terminée"] == "adaptateur CHARMM36m"
    assert "4_contrôles_par_étape" in result.sections
    assert set(result.sections["4_contrôles_par_étape"]) == {
        "input.sequence",
        "normalize.protonation",
        "build.construct",
        "topologie NAMD",
    }


# ----------------------------------------------------------------------------- rapport


def test_the_report_writes_both_files_with_every_section(tmp_path: Path) -> None:
    sections = {key: {"exemple": 1} for key in SECTION_TITLES if key != EXCLUDED_KEY}
    paths = write_report(sections, tmp_path)
    assert paths["yaml"].name == REPORT_YAML and paths["markdown"].name == REPORT_MARKDOWN
    markdown = paths["markdown"].read_text(encoding="utf-8")
    for title in SECTION_TITLES.values():
        assert f"## {title}" in markdown
    written = yaml.safe_load(paths["yaml"].read_text(encoding="utf-8"))
    # La table des éléments exclus est versionnée : le rapport la porte toujours (Q-M10-4 (a)).
    assert written == {**sections, EXCLUDED_KEY: load_excluded_elements()}


def test_the_excluded_elements_table_holds_the_relevé_and_the_closed_shape() -> None:
    """La seule forme qui ne varie plus est la graine, fixée en M10.1 (Q-M10.0-3 (a))."""
    table = load_excluded_elements()
    shapes = [shape for family in table["families"] for shape in family["shapes"]]
    assert len(shapes) == len(set(shapes)) == 21
    assert "Info: RANDOM NUMBER SEED     N" not in shapes
    assert [entry["shape"] for entry in table["closed"]] == ["Info: RANDOM NUMBER SEED     N"]


def test_an_unknown_section_is_written_too_never_lost(tmp_path: Path) -> None:
    paths = write_report({"1_configuration": {}, "section_inconnue": "valeur"}, tmp_path)
    assert "## section_inconnue" in paths["markdown"].read_text(encoding="utf-8")


def test_the_report_carries_a_configuration_that_can_be_read_back(tmp_path: Path) -> None:
    """Règle 8 : une préparation se relance depuis le seul fichier produit par le rapport."""
    config = _config("Ac-RGDS-NH2")
    write_report({"1_configuration": config.to_dict()}, tmp_path)
    # D2 (décision de Firas du 24 décembre 2026) : la section relue elle-même, avant toute garde.
    assert read_config_section(tmp_path / REPORT_YAML) == config.to_dict()
    assert PrepConfig.from_dict(read_config_section(tmp_path / REPORT_YAML)) == config


def test_a_plain_configuration_file_is_accepted_too(tmp_path: Path) -> None:
    config = _config()
    path = tmp_path / "config.yaml"
    config.to_yaml(path)
    assert PrepConfig.from_dict(read_config_section(path)) == config


def test_the_report_files_are_excluded_from_their_own_inventory(tmp_path: Path) -> None:
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    listed = {entry["fichier"] for entry in result.sections["10_fichiers_produits"]}
    assert REPORT_YAML not in listed and REPORT_MARKDOWN not in listed


def test_the_report_says_that_a_note_is_not_a_source(tmp_path: Path) -> None:
    """Q-M10.0-6 : les distances minimales des ions restent « règle provisoire, à sourcer »."""
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    section = result.sections["notes_obligatoires"]
    assert set(section["une_note_ne_vaut_pas_source"]) == {
        "solvation.ion_solute_min_angstrom",
        "solvation.ion_ion_min_angstrom",
    }
    for text in section["une_note_ne_vaut_pas_source"].values():
        assert "à sourcer" in text
    assert "à sourcer" in result.sections["7_solvatation"]["distances_des_ions"]


def test_the_report_carries_each_solvation_rule_with_its_source(tmp_path: Path) -> None:
    """Critère transféré de l'étape 8 (décision de Firas du 21 décembre 2026), relevé non rempli
    par la revue de code n° 3 de M10.1 : la décision ou la source de chaque règle de
    `residues/data/solvation.yaml` est dans le rapport, lue dans le fichier versionné, son
    SHA-256 à côté, et ses commentaires recopiés."""
    run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    rules = written["7_solvatation"].get("règles_de_construction", {})
    assert rules.get("fichier") == "residues/data/solvation.yaml"
    raw = solvation_rules.solvation_rules_bytes()
    assert rules.get("sha256") == hashlib.sha256(raw).hexdigest()
    assert rules.get("règles_et_sources") == read_data_file(solvation_rules.SOLVATION)
    comments = [
        line.strip().removeprefix("#").strip()
        for line in solvation_rules.solvation_rules_bytes().decode("utf-8").splitlines()
        if line.strip().startswith("#")
    ]
    assert comments and rules.get("commentaires_du_fichier") == comments
    sources = rules["règles_et_sources"]
    assert sources["box"]["shape_source"].startswith("Q-M8-3")
    assert "à sourcer" in sources["ions"]["avogadro_source"]
    markdown = (tmp_path / "prep" / REPORT_MARKDOWN).read_text(encoding="utf-8")
    assert f"- **shape_source** : {sources['box']['shape_source']}" in markdown


def test_a_water_box_that_is_a_directory_is_named_in_a_partial_report(tmp_path: Path) -> None:
    """Revue de code n° 3 de M10.1 : un dossier donné pour la boîte (la boîte de CHARMM-GUI
    décompressée au lieu de son fichier) levait une `IsADirectoryError` sans rapport. La raison
    est écrite dans la section 6 et la préparation s'arrête sur l'échec nommé d'une étape."""
    box = tmp_path / "boite-decompressee"
    box.mkdir()
    try:
        result = run_preparation(
            _config("H-CG-OH"), tmp_path / "prep", PreparationTools(water_box=box)
        )
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    assert result.failure is not None
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["6_outils_et_matériel"]["boite_eau"] == {
        "chemin": str(box),
        "sha256": "pas un fichier",
    }


def test_an_unreadable_declared_file_is_named_in_the_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 3 de M10.1 : une `OSError` à la lecture d'un fichier déclaré est écrite
    dans la section 6, jamais levée pendant l'écriture du rapport."""
    box = tmp_path / "boite.crd"
    box.write_text("boîte\n", encoding="utf-8")
    real = preparation_module._sha256

    def refused(path: Path) -> str:
        # Seule la boîte déclarée est illisible ; les fichiers produits se lisent toujours.
        if path == box:
            raise PermissionError(13, "Permission denied", str(path))
        return real(path)

    monkeypatch.setattr(preparation_module, "_sha256", refused)
    try:
        result = run_preparation(
            _config("H-CG-OH"), tmp_path / "prep", PreparationTools(water_box=box)
        )
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    assert result.failure is not None
    section = result.sections["6_outils_et_matériel"]
    assert section["boite_eau"]["sha256"] == "fichier illisible (Permission denied)"


def test_a_declared_path_that_cannot_be_examined_is_named_in_the_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 4 de M10.1 : un dossier parent qui refuse l'accès fait relever
    `EACCES` par `Path.exists` lui-même ; la raison est écrite, jamais levée."""
    box = tmp_path / "verrouille" / "boite.crd"
    real_stat = Path.stat

    def stat(self: Path, *args: Any, **kwargs: Any) -> Any:
        if self == box:
            raise PermissionError(13, "Permission denied", str(self))
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", stat)
    try:
        result = run_preparation(
            _config("H-CG-OH"), tmp_path / "prep", PreparationTools(water_box=box)
        )
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    assert result.failure is not None
    section = result.sections["6_outils_et_matériel"]
    assert section["boite_eau"]["sha256"] == "fichier illisible (Permission denied)"


def test_an_unnamed_exception_is_named_in_the_partial_report_then_raised(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 4 de M10.1 : une exception Python hors de `PepForgeError` (un défaut de
    PepForge) laissait le rapport de l'étape précédente, sans `échec`. Le rapport partiel la
    nomme, puis elle est relancée telle quelle, jamais convertie en refus nommé."""

    def broken(self: BuildStage, data: BuildInput, context: StageContext) -> Any:
        raise RuntimeError("défaut simulé du constructeur")

    monkeypatch.setattr(BuildStage, "run", broken)
    with pytest.raises(RuntimeError, match="défaut simulé du constructeur"):
        run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written.get("échec") == {
        "étape": "construction 3D",
        "type": "RuntimeError",
        "message": "défaut simulé du constructeur",
    }
    assert written["dernière_étape_terminée"] == "protonation"
    failed = [e for e in written["3_journal"] if e["action"] == "preparation_failed"]
    assert [e.get("reason") for e in failed] == [preparation_module.UNNAMED_FAILURE]
    assert failed[0]["parameters"]["error_type"] == "RuntimeError"


def _failing_report_after_the_stage(
    monkeypatch: pytest.MonkeyPatch, stage_error: Exception
) -> dict[str, bool]:
    """La construction échoue, puis l'écriture du rapport partiel échoue à son tour ; l'état
    rendu se remet à zéro entre deux préparations."""
    state = {"broken": False}
    real_files_section = preparation_module._files_section

    def broken(self: BuildStage, data: BuildInput, context: StageContext) -> Any:
        state["broken"] = True
        raise stage_error

    def files_section(workdir: Path) -> Any:
        if state["broken"]:
            raise OSError(28, "No space left on device")
        return real_files_section(workdir)

    monkeypatch.setattr(BuildStage, "run", broken)
    monkeypatch.setattr(preparation_module, "_files_section", files_section)
    return state


def test_a_report_failure_never_replaces_an_unnamed_exception(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 5 de M10.1 : l'erreur du rapport partiel est attachée au défaut de
    l'étape, qui reste l'exception relevée."""
    _failing_report_after_the_stage(monkeypatch, RuntimeError("défaut simulé du constructeur"))
    with pytest.raises(Exception) as raised:
        run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert type(raised.value) is RuntimeError, repr(raised.value)
    assert str(raised.value) == "défaut simulé du constructeur"
    assert getattr(raised.value, "__notes__", []) == [
        f"{preparation_module.REPORT_NOT_WRITTEN} (OSError : [Errno 28] No space left on device)"
    ]


def test_a_report_failure_never_replaces_a_named_refusal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Revue de code n° 5 de M10.1 : un refus nommé reste le refus relevé, et la CLI écrit la
    note qui dit que le rapport partiel n'a pas pu s'écrire."""
    state = _failing_report_after_the_stage(monkeypatch, ConfigurationError("refus simulé"))
    with pytest.raises(Exception) as raised:
        run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert type(raised.value) is ConfigurationError, repr(raised.value)
    assert str(raised.value) == "refus simulé"
    state["broken"] = False
    path = tmp_path / "config.yaml"
    _config("H-CG-OH").to_yaml(path)
    try:
        code = cli_main(["prepare", str(path), "--workdir", str(tmp_path / "cli")])
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    err = capsys.readouterr().err
    assert code == 1
    assert err.startswith("Erreur : refus simulé\n"), err
    assert f"  {preparation_module.REPORT_NOT_WRITTEN} (OSError : " in err, err


def _write_report_failing(monkeypatch: pytest.MonkeyPatch, failing_calls: set[int]) -> list[int]:
    """`write_report` qui échoue (disque plein) aux appels numérotés donnés, à partir de 1."""
    calls: list[int] = []
    real_write_report = preparation_module.write_report

    def write_report(sections: dict[str, Any], directory: Path) -> Any:
        calls.append(len(calls) + 1)
        if calls[-1] in failing_calls:
            raise OSError(28, "No space left on device")
        return real_write_report(sections, directory)

    monkeypatch.setattr(preparation_module, "write_report", write_report)
    return calls


def test_a_report_that_fails_after_a_successful_step_is_named_on_the_second_attempt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 7 de M10.1 : le rapport de l'étape « protonation », réussie, ne s'écrit
    pas une première fois ; la seconde tentative nomme l'échec du rapport, l'étape reste
    terminée, et l'erreur d'écriture est relevée telle quelle."""
    _write_report_failing(monkeypatch, {2})
    try:
        result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    assert result.failure == {
        "étape": "rapport après l'étape « protonation »",
        "type": "OSError",
        "message": "[Errno 28] No space left on device",
    }
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written.get("échec", {}).get("étape") == "rapport après l'étape « protonation »"
    assert written.get("échec", {}).get("type") == "OSError"
    assert written["dernière_étape_terminée"] == "protonation"
    failed = [e for e in written["3_journal"] if e["action"] == "preparation_failed"]
    assert [e.get("reason") for e in failed] == [preparation_module.REPORT_FAILURE]


def test_a_report_that_cannot_be_written_again_keeps_the_previous_one(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revues de code n° 7 et 9 de M10.1 : si la seconde tentative échoue aussi, rien sur le
    disque ne le dit : `ReportWriteError`, refus nommé, est levée, l'erreur d'écriture (avec sa
    note « rapport partiel non écrit ») pour cause, et le rapport de l'étape précédente reste."""
    _write_report_failing(monkeypatch, {2, 3})
    with pytest.raises(Exception) as raised:
        run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert type(raised.value) is ReportWriteError, repr(raised.value)
    assert str(raised.value) == (
        "rapport après l'étape « protonation » : non écrit ([Errno 28] No space left on device) "
        "; la seconde tentative a échoué aussi, le rapport sur le disque est celui de l'étape "
        "précédente"
    )
    cause = raised.value.__cause__
    assert isinstance(cause, OSError)
    assert getattr(cause, "__notes__", []) == [
        f"{preparation_module.REPORT_NOT_WRITTEN} (OSError : [Errno 28] No space left on device)"
    ]
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["dernière_étape_terminée"] == "séquence"
    assert "échec" not in written


def test_an_interrupted_report_write_leaves_the_previous_report_whole(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 7 de M10.1 : une écriture interrompue ne tronque jamais le rapport ; les
    deux fichiers restent ceux du rapport précédent, ensemble, sans fichier `.partiel`."""
    write_report({"1_configuration": {"premier": 1}}, tmp_path)
    before = {name: (tmp_path / name).read_bytes() for name in (REPORT_YAML, REPORT_MARKDOWN)}
    real_write_text = Path.write_text

    def write_text(self: Path, *args: Any, **kwargs: Any) -> int:
        if self.name == f"{REPORT_MARKDOWN}.partiel":
            raise OSError(28, "No space left on device")
        return real_write_text(self, *args, **kwargs)

    monkeypatch.setattr(Path, "write_text", write_text)
    with pytest.raises(OSError):
        write_report({"1_configuration": {"second": 2}}, tmp_path)
    after = {name: (tmp_path / name).read_bytes() for name in (REPORT_YAML, REPORT_MARKDOWN)}
    assert after == before
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted([REPORT_YAML, REPORT_MARKDOWN])


def test_a_failed_replacement_leaves_no_partial_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 8 de M10.1 : un remplacement refusé (fichier verrouillé sous Windows) est
    relevé tel quel, et aucun fichier `.partiel` ne reste dans le dossier."""
    write_report({"1_configuration": {"premier": 1}}, tmp_path)
    real_replace = os.replace

    def replace(source: Any, target: Any) -> None:
        if Path(target).name == REPORT_MARKDOWN:
            raise PermissionError(13, "Permission denied", str(target))
        real_replace(source, target)

    monkeypatch.setattr(report_module.os, "replace", replace)
    with pytest.raises(PermissionError):
        write_report({"1_configuration": {"second": 2}}, tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted([REPORT_YAML, REPORT_MARKDOWN])


def test_a_partial_file_that_cannot_be_removed_never_hides_the_first_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 9 de M10.1 : le remplacement échoue, puis le retrait d'un `.partiel`
    (tenu par un antivirus) échoue aussi ; l'erreur relevée reste celle du remplacement, et
    l'autre `.partiel` est quand même retiré."""
    write_report({"1_configuration": {"premier": 1}}, tmp_path)
    real_replace, real_unlink = os.replace, Path.unlink

    def replace(source: Any, target: Any) -> None:
        if Path(target).name == REPORT_MARKDOWN:
            raise PermissionError(13, "remplacement refusé", str(target))
        real_replace(source, target)

    def unlink(self: Path, *args: Any, **kwargs: Any) -> None:
        if self.name == f"{REPORT_YAML}.partiel":
            raise PermissionError(13, "retrait refusé", str(self))
        real_unlink(self, *args, **kwargs)

    monkeypatch.setattr(report_module.os, "replace", replace)
    monkeypatch.setattr(Path, "unlink", unlink)
    with pytest.raises(PermissionError, match="remplacement refusé"):
        write_report({"1_configuration": {"second": 2}}, tmp_path)
    assert not (tmp_path / f"{REPORT_MARKDOWN}.partiel").exists()


def test_a_partial_report_file_is_not_a_produced_file(tmp_path: Path) -> None:
    """Revue de code n° 8 de M10.1 : un `.partiel` laissé là n'entre jamais dans la section 10."""
    for name in ("produit.pdb", REPORT_YAML, f"{REPORT_MARKDOWN}.partiel", "sous/x.partiel"):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text("x\n", encoding="utf-8")
    listed = [entry["fichier"] for entry in preparation_module._files_section(tmp_path)]
    assert listed == ["produit.pdb"]


def test_a_workdir_that_cannot_be_created_is_refused_by_name(tmp_path: Path) -> None:
    """Revue de code n° 8 de M10.1 : un parent qui est un fichier levait une `OSError`."""
    (tmp_path / "fichier").write_text("x\n", encoding="utf-8")
    workdir = tmp_path / "fichier" / "prep"
    with pytest.raises(Exception) as raised:
        run_preparation(_config("H-CG-OH"), workdir, PreparationTools())
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert f"dossier de travail impossible à examiner ou à créer : {workdir}" in str(raised.value)
    done = _cli("prepare", str(_write_config(tmp_path)), "--workdir", str(workdir))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    assert done.stderr.startswith("Erreur : dossier de travail impossible"), done.stderr


def test_the_cli_names_a_report_that_cannot_be_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Revue de code n° 8 de M10.1 : disque plein pendant le rapport, sans trace Python."""
    _write_report_failing(monkeypatch, {2, 3})
    try:
        code = cli_main(["prepare", str(_write_config(tmp_path)), "--workdir", str(tmp_path / "p")])
    except Exception as error:
        raise AssertionError(f"exception non nommée : {type(error).__name__} : {error}") from error
    err = capsys.readouterr().err
    assert code == 1
    assert err.startswith(
        "Erreur : rapport après l'étape « protonation » : non écrit ([Errno 28] No space left "
        "on device)"
    ), err
    assert "Traceback" not in err


def test_an_input_output_error_raised_by_a_stage_stays_a_defect(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 9 de M10.1 : une `OSError` levée par une étape elle-même (un fichier
    produit absent) est un défaut, nommé dans le rapport partiel puis relancé avec sa trace,
    jamais présenté comme une écriture du rapport impossible."""

    def broken(self: BuildStage, data: BuildInput, context: StageContext) -> Any:
        raise FileNotFoundError(2, "No such file or directory", "produit.pdb")

    monkeypatch.setattr(BuildStage, "run", broken)
    with pytest.raises(FileNotFoundError):
        cli_main(["prepare", str(_write_config(tmp_path)), "--workdir", str(tmp_path / "p")])
    written = yaml.safe_load((tmp_path / "p" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written.get("échec", {}).get("type") == "FileNotFoundError"
    failed = [e for e in written["3_journal"] if e["action"] == "preparation_failed"]
    assert [e.get("reason") for e in failed] == [preparation_module.UNNAMED_FAILURE]


def test_a_stage_output_is_recorded_before_its_checks_are_judged(tmp_path: Path) -> None:
    """Revue de code n° 13 de M10.1 : la sortie d'une étape est versée au rapport dès qu'elle est
    produite, avant ses contrôles ; un contrôle en échec ne la fait plus disparaître du rapport
    partiel. L'étape enveloppée garde son nom : ses résultats restent rangés sous lui."""

    class Produces:
        name = "essai.produit"

        def run(self, data: str, context: StageContext) -> str:
            return f"sortie de {data}"

    def judged(status: Status) -> Check[str]:
        return Check(
            "essai.contrôle",
            "contrôle d'essai",
            lambda subject: CheckResult("essai.contrôle", status, f"{status.value} sur {subject}"),
        )

    recorded: list[str] = []
    stage = preparation_module._RecordedStage(Produces(), recorded.append)
    context = StageContext(config=_config(), workdir=tmp_path)
    with pytest.raises(Exception) as raised:
        run_stage(stage, "l'entrée", context, (judged(Status.FAIL),))
    assert isinstance(raised.value, QualityCheckError), repr(raised.value)
    assert recorded == ["sortie de l'entrée"]
    judged_results = context.check_results.get("essai.produit", [])
    assert [r.check_id for r in judged_results] == ["essai.contrôle"]
    recorded.clear()
    again = StageContext(config=_config(), workdir=tmp_path)
    assert run_stage(stage, "l'entrée", again, (judged(Status.PASS),)) == "sortie de l'entrée"
    assert recorded == ["sortie de l'entrée"]


def test_a_failed_topology_check_keeps_the_notes_of_the_stage(tmp_path: Path) -> None:
    """Revue de code n° 13 de M10.1 : sans l'option psfgen, la topologie échoue (contrôles
    « non exécuté ») après avoir écrit les entrées de psfgen. Sa note « psfgen non lancé (option
    désactivée) : fichiers non vérifiés » reste au rapport partiel relu, une seule fois."""
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert result.failure is not None
    assert result.failure["étape"] == "topologie NAMD"
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["dernière_étape_terminée"] == "adaptateur CHARMM36m"
    assert written["9_à_vérifier_à_la_main"]["notes_sans_verdict"] == [OPTION_DISABLED]


def test_only_the_notes_a_stage_adds_are_recorded() -> None:
    """Revue de code n° 14 de M10.1 : une étape qui rend les fichiers reçus, notes comprises,
    suivis des siennes (solvatation non exécutée) ne fait verser que les siennes ; des fichiers
    produits par l'étape elle-même font verser toutes leurs notes."""
    added = preparation_module._added_notes
    assert added(("reçue 1", "reçue 2", "cause"), ("reçue 1", "reçue 2")) == ["cause"]
    assert added(("assemblé", "densité"), ("reçue 1", "reçue 2")) == ["assemblé", "densité"]
    assert added(("reçue 1",), ("reçue 1", "reçue 2")) == ["reçue 1"]
    assert added(("propre",), ()) == ["propre"]


def _write_config(directory: Path) -> Path:
    path = directory / "config.yaml"
    _config("H-CG-OH").to_yaml(path)
    return path


def test_a_git_command_that_fails_is_not_read_as_a_modified_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Hors d'un dépôt git (paquet installé), l'état de l'arbre est « non relevé », jamais faux."""
    monkeypatch.setattr(preparation_module, "_git", lambda *args: NOT_RECORDED)
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    tools = result.sections["6_outils_et_matériel"]
    assert tools["git_head"] == NOT_RECORDED
    assert tools["git_arbre_propre"] == NOT_RECORDED


def _git_repository(root: Path, sources: str = ".") -> None:
    """Dépôt git jetable, arbre propre : un fichier suivi, et les sources de PepForge (le seul
    fichier `OWN_SOURCE`) suivies dans le sous-dossier `sources` (revue de code n° 11)."""
    own = root / sources / preparation_module.OWN_SOURCE
    own.parent.mkdir(parents=True)
    own.write_text("# sources de PepForge\n", encoding="utf-8")
    (root / "suivi.txt").write_text("suivi\n", encoding="utf-8")
    for command in (
        ["init", "-q"],
        ["add", "suivi.txt", str(own.relative_to(root))],
        ["-c", "user.name=test", "-c", "user.email=test@example.invalid", "commit", "-qm", "0"],
    ):
        subprocess.run(["git", *command], cwd=root, check=True, capture_output=True)


def test_a_workdir_inside_the_repository_does_not_dirty_the_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 6 de M10.1 : les fichiers de la préparation, rapport compris, ne comptent
    pas comme des modifications du dépôt, et l'état ne change pas d'un rapport au suivant."""
    root = tmp_path / "depot"
    _git_repository(root)
    monkeypatch.setattr(preparation_module, "_repository_root", lambda: root.resolve())
    run_preparation(_config("H-CG-OH"), root / "prep", PreparationTools())
    written = yaml.safe_load((root / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["6_outils_et_matériel"]["git_arbre_propre"] is True
    # Sans l'exclusion, git voit bien le dossier de travail : la mesure n'est pas vide par
    # construction.
    seen = subprocess.run(
        ["git", "status", "--porcelain"], cwd=root, capture_output=True, text=True, check=True
    )
    assert seen.stdout.strip() == "?? prep/"


def test_a_workdir_name_is_never_read_as_a_pattern(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 7 de M10.1 : lu comme un motif, le nom `prep[1]` excluait aussi le
    fichier non suivi `prep1`, et l'arbre était dit propre à tort."""
    root = tmp_path / "depot"
    _git_repository(root)
    (root / "prep1").write_text("non suivi\n", encoding="utf-8")
    monkeypatch.setattr(preparation_module, "_repository_root", lambda: root.resolve())
    result = run_preparation(_config("H-CG-OH"), root / "prep[1]", PreparationTools())
    assert result.sections["6_outils_et_matériel"]["git_arbre_propre"] is False


@pytest.mark.parametrize("modified", [False, True])
def test_pepforge_in_a_subfolder_of_a_larger_repository(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, modified: bool
) -> None:
    """Revue de code n° 9 de M10.1 : PepForge dans un sous-dossier d'un dépôt plus grand. Le
    dossier de travail est exclu depuis la racine du dépôt git, et un fichier modifié hors du
    sous-dossier de PepForge compte toujours."""
    root = tmp_path / "these"
    _git_repository(root, "pep")
    if modified:
        (root / "suivi.txt").write_text("modifié\n", encoding="utf-8")
    monkeypatch.setattr(preparation_module, "_repository_root", lambda: (root / "pep").resolve())
    result = run_preparation(_config("H-CG-OH"), root / "pep" / "prep", PreparationTools())
    assert result.sections["6_outils_et_matériel"]["git_arbre_propre"] is (not modified)


def test_an_installed_package_records_no_git_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 11 de M10.1 : PepForge installé (`site-packages`) dans un environnement
    virtuel placé dans un dépôt git (celui de la thèse) ; la tête et l'état de ce dépôt-là ne sont
    jamais écrits à la place de « non relevé »."""
    root = tmp_path / "these"
    _git_repository(root)
    installed = root / ".venv/lib/python3.13/site-packages/pepforge/pipeline/preparation.py"
    installed.parent.mkdir(parents=True)
    installed.write_text("# installé\n", encoding="utf-8")
    monkeypatch.setattr(preparation_module, "__file__", str(installed))
    # Lancé depuis le dépôt de la thèse : git, lancé sans dossier déclaré, y trouverait sa tête.
    monkeypatch.chdir(root)
    assert preparation_module._repository_root() is None
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    section = result.sections["6_outils_et_matériel"]
    assert section["git_head"] == NOT_RECORDED
    assert section["git_arbre_propre"] == NOT_RECORDED


def test_sources_not_tracked_by_the_enclosing_repository_record_no_git_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 11 de M10.1 : des sources copiées dans un dossier ignoré d'un autre dépôt
    ne sont pas suivies par lui ; sa tête ne désigne pas le code lancé, et n'est pas écrite."""
    root = tmp_path / "these"
    _git_repository(root)
    (root / ".gitignore").write_text("outils/\n", encoding="utf-8")
    copied = root / "outils" / "pepforge"
    (copied / preparation_module.OWN_SOURCE).parent.mkdir(parents=True)
    (copied / preparation_module.OWN_SOURCE).write_text("# copie\n", encoding="utf-8")
    monkeypatch.setattr(preparation_module, "_repository_root", lambda: copied.resolve())
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    section = result.sections["6_outils_et_matériel"]
    assert section["git_head"] == NOT_RECORDED
    assert section["git_arbre_propre"] == NOT_RECORDED


def test_another_untracked_file_of_the_repository_still_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Seul le dossier de travail est exclu : tout autre fichier non suivi compte toujours."""
    root = tmp_path / "depot"
    _git_repository(root)
    (root / "autre.txt").write_text("non suivi\n", encoding="utf-8")
    monkeypatch.setattr(preparation_module, "_repository_root", lambda: root.resolve())
    result = run_preparation(_config("H-CG-OH"), root / "prep", PreparationTools())
    assert result.sections["6_outils_et_matériel"]["git_arbre_propre"] is False


def test_a_clean_tree_is_read_as_clean(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # Racine du dépôt hors du dossier de travail : l'état est celui du dépôt entier.
    own = preparation_module.OWN_SOURCE
    answers = {
        ("ls-files", "--error-unmatch", "--", own): own,
        ("rev-parse", "HEAD"): "0" * 40,
        ("rev-parse", "--show-toplevel"): str(tmp_path / "depot-ailleurs"),
        ("status", "--porcelain"): "",
    }
    monkeypatch.setattr(preparation_module, "_git", lambda *args: answers[args])
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    assert result.sections["6_outils_et_matériel"]["git_arbre_propre"] is True


def test_each_launch_shows_its_raw_verdict_and_the_verdict_kept_after_the_exception() -> None:
    """Q-M10.0-4 (a) : verdict brut du journal, verdict retenu du contrôle, exception nommée."""
    journal = Journal()
    journal.record(
        "namd_protocol_run",
        "point_unique lancé par NAMD (+p1)",
        verdict="namd3 : FAIL ; catégorie unexpected_warning ; code 0",
        **raw_verdict_mention("energy.single_point_pme", "FAIL"),
    )
    journal.record(
        "namd_single_point",
        "énergie en point unique par NAMD (M7.2a)",
        verdict="namd3 : PASS ; code 0",
        **raw_verdict_mention("energy.single_point", "PASS"),
    )
    journal.record(
        "namd_protocol_run",
        "minimisation lancé par NAMD (+p1)",
        verdict="namd3 : FAIL ; code 1",
        **raw_verdict_mention("energy.minimization", "FAIL"),
    )
    journal.record("solvation", "une entrée sans verdict n'est pas un lancement")
    results = [
        CheckResult(
            "energy.single_point_pme",
            Status.PASS,
            "conforme",
            details={"exception_eau": "2 lignes acceptées", "exception_eau_motif": "TIP3, étape 8"},
        ),
        CheckResult("energy.single_point", Status.PASS, "conforme"),
    ]
    launches = preparation_module._launches(journal, results)
    assert [launch["contrôle"] for launch in launches] == [
        "energy.single_point_pme",
        "energy.single_point",
        "energy.minimization",
    ]
    pme, vacuum, minimization = launches
    assert (pme["verdict_brut_statut"], pme["verdict_retenu"]) == ("FAIL", "pass")
    assert pme["exception_appliquée"] == "2 lignes acceptées"
    assert pme["motif_de_l_exception"] == "TIP3, étape 8"
    assert vacuum["exception_appliquée"] == preparation_module.NO_EXCEPTION
    # Un lancement sans résultat de son contrôle n'est jamais réussi.
    assert minimization["verdict_retenu"] == "non jugé"
    manual = preparation_module._manual_section(results, [], launches)
    assert manual["exceptions_appliquées"] == [
        "point_unique lancé par NAMD (+p1) : 2 lignes acceptées "
        "(verdict brut FAIL, retenu pass par energy.single_point_pme)"
    ]


# ------------------------------------------------------------ constats de la revue de M10.1


def test_declared_rotamers_under_another_policy_are_refused_when_read() -> None:
    """Un rotamère déclaré sous `rule` ne serait jamais appliqué : refusé, jamais ignoré."""
    with pytest.raises(ConfigurationError, match="aucun rotamère ne se déclare"):
        BuildSpec.from_dict(
            {"conformation": "extended", "rotamers": "rule", "declared_rotamers": {"LYS1": "mttt"}}
        )


def test_declared_rotamers_under_another_policy_are_refused_by_the_stage(tmp_path: Path) -> None:
    """Même refus quand le `BuildSpec` est construit en Python, sans passer par le YAML."""
    build = BuildSpec(conformation="extended", rotamers="rule", declared_rotamers={"CYS1": "m"})
    config = _config("H-CG-OH", build=build)
    with pytest.raises(ConfigurationError, match=r"`build\.declared_rotamers`"):
        _built(config, tmp_path)


def test_an_unknown_policy_built_in_python_is_refused_by_the_stage(tmp_path: Path) -> None:
    config = _config("H-CG-OH", build=BuildSpec(conformation="extended", rotamers="inconnue"))
    with pytest.raises(ConfigurationError, match="inconnue"):
        _built(config, tmp_path)


def test_a_non_empty_workdir_is_refused_before_any_stage(tmp_path: Path) -> None:
    workdir = tmp_path / "prep"
    workdir.mkdir()
    (workdir / "ancien.log").write_text("passage précédent\n", encoding="utf-8")
    with pytest.raises(ConfigurationError, match="dossier de travail non vide"):
        run_preparation(_config("H-CG-OH"), workdir, PreparationTools())
    assert sorted(p.name for p in workdir.iterdir()) == ["ancien.log"]


def test_an_existing_empty_workdir_is_accepted(tmp_path: Path) -> None:
    workdir = tmp_path / "prep"
    workdir.mkdir()
    result = run_preparation(_config("H-CG-OH"), workdir, PreparationTools())
    assert (workdir / REPORT_YAML).exists()
    assert result.failure is not None and result.failure["étape"] == "topologie NAMD"


def test_the_cli_writes_the_partial_report_and_names_the_failed_stage(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        yaml.safe_dump(_config("H-CG-OH").to_dict(), allow_unicode=True), encoding="utf-8"
    )
    code = cli_main(["prepare", str(config_path), "--workdir", str(tmp_path / "prep")])
    captured = capsys.readouterr()
    assert code == 1
    assert "Échec à l'étape « topologie NAMD »" in captured.err
    assert (tmp_path / "prep" / REPORT_YAML).exists()
    assert (tmp_path / "prep" / REPORT_MARKDOWN).exists()
    # Relance depuis le seul rapport (règle 8) : même configuration, même arrêt.
    again = cli_main(
        ["prepare", str(tmp_path / "prep" / REPORT_YAML), "--workdir", str(tmp_path / "relance")]
    )
    assert again == 1
    first = read_config_section(tmp_path / "prep" / REPORT_YAML)
    second = read_config_section(tmp_path / "relance" / REPORT_YAML)
    assert first == second


def _cli(*args: str) -> subprocess.CompletedProcess[str]:
    """La CLI lancée dans un sous-processus, comme par l'utilisateur : une exception Python qui
    la traverserait se verrait comme une trace sur la sortie d'erreur, jamais comme l'arrêt du
    test (H5 à H7, décision de Firas du 24 décembre 2026)."""
    return subprocess.run(
        [sys.executable, "-m", "pepforge.cli.main", *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        timeout=600,
        check=False,
    )


@pytest.mark.parametrize(
    ("content", "expected"),
    [
        ("- une\n- liste\n", "ne contient pas un dictionnaire YAML"),
        ("clé: [non fermée\n", "YAML illisible"),
        ("1_configuration: [1, 2]\n", "n'est pas un dictionnaire"),
    ],
)
def test_the_cli_names_an_unreadable_configuration_without_a_traceback(
    tmp_path: Path, content: str, expected: str
) -> None:
    path = tmp_path / "config.yaml"
    path.write_text(content, encoding="utf-8")
    done = _cli("prepare", str(path), "--workdir", str(tmp_path / "prep"))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    assert done.stderr.startswith("Erreur : ") and expected in done.stderr, done.stderr


def test_the_cli_names_a_configuration_that_is_not_utf8(tmp_path: Path) -> None:
    """Revue de code n° 3 de M10.1 : un YAML enregistré en Latin-1 (ou en ANSI de Windows)
    traversait la CLI sous forme de trace (`UnicodeDecodeError`)."""
    path = tmp_path / "config.yaml"
    path.write_bytes("notes:\n  ph: pH de l'étude\n".encode("latin-1"))
    done = _cli("prepare", str(path), "--workdir", str(tmp_path / "prep"))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    assert done.stderr.startswith("Erreur : "), done.stderr
    assert "contenu non UTF-8" in done.stderr, done.stderr
    with pytest.raises(Exception) as raised:
        read_config_section(path)
    assert isinstance(raised.value, ConfigurationError), repr(raised.value)
    assert f"{path} : fichier illisible, contenu non UTF-8" in str(raised.value)


def test_the_cli_names_a_sequence_that_is_not_text(tmp_path: Path) -> None:
    """Revue de code n° 6 de M10.1 : `sequence: 1234` donnait une `AttributeError` et sa trace."""
    data = _config().to_dict()
    data["sequence"] = 1234
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")
    done = _cli("prepare", str(path), "--workdir", str(tmp_path / "prep"))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    assert done.stderr.startswith("Erreur : `sequence` doit être un texte"), done.stderr
    assert not (tmp_path / "prep").exists()


def test_the_cli_names_a_missing_configuration_file(tmp_path: Path) -> None:
    done = _cli("prepare", str(tmp_path / "absent.yaml"), "--workdir", str(tmp_path / "p"))
    assert "Traceback" not in done.stderr, done.stderr
    assert done.returncode == 1, done.stderr
    assert done.stderr.startswith("Erreur : ") and "fichier illisible" in done.stderr


# ------------------------------- terminal_caps en voie séquence : la déclaration vient du Peptide
# Consigne de Firas du 23 décembre 2026 (22 h 32 UTC, point 1) : jamais du nom du résidu ;
# `declaration_from_name=True` reste réservé à la voie structure 3D, choix passé explicitement.


def _renamed_built_cap(output: Any, label: str, name: str) -> Any:
    """La construction, avec le groupe terminal `label` renommé `name`, atomes inchangés."""
    atoms = output.built.structure.atoms
    old = next(a.residue_id for a in atoms if a.residue_id.label() == label)
    new_label = replace(old, name=name).label()
    renamed = tuple(
        replace(atom, residue_name=name) if atom.residue_id.label() == label else atom
        for atom in atoms
    )
    sites = tuple(
        replace(site, label=new_label)
        if site.label == label
        else replace(site, previous=new_label)
        if site.previous == label
        else site
        for site in output.built.sites
    )
    structure = replace(output.built.structure, atoms=renamed)
    return replace(output, built=replace(output.built, structure=structure, sites=sites))


def test_the_declaration_source_is_passed_explicitly_without_a_default() -> None:
    """Aucune valeur par défaut : chaque appelant dit d'où vient la déclaration."""
    for function in (judge_peptide_ends, judge_cap):
        parameter = inspect.signature(function).parameters["declaration_from_name"]
        assert parameter.kind is inspect.Parameter.KEYWORD_ONLY, function.__name__
        assert parameter.default is inspect.Parameter.empty, function.__name__


def test_a_built_cap_whose_name_diverges_from_the_peptide_follows_the_peptide(
    tmp_path: Path,
) -> None:
    """Le groupe N-terminal porte les atomes d'ACE, comme le `Peptide` le déclare (acétyle),
    mais il est nommé NME. Le contrôle suit le `Peptide` : atomes conformes à ACE, nom
    discordant, donc un avertissement. Une lecture par le nom rendrait un `FAIL` (voie
    structure 3D), ou jugerait les atomes contre NME."""
    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    renamed = _renamed_built_cap(output, "A:ACE0", "NME")
    assert renamed.peptide.n_terminus.key == "acetyl"
    result = built_terminal_caps(renamed)
    assert result.status is Status.WARN, result.message
    assert (
        "extrémité N déclarée ACE (A:NME0) : atomes conformes, mais nom NME discordant"
        in result.message
    )
    assert "déclaration tirée du nom" not in result.message
    assert result.details["groupes_jugés"] == "2"


def test_a_built_cap_is_judged_against_the_peptide_declaration_never_its_name(
    tmp_path: Path,
) -> None:
    """L'inverse : le groupe C-terminal construit est une amide nommée NH2, mais le `Peptide`
    déclare un N-méthylamide. Les atomes sont jugés contre la déclaration du `Peptide` (NME :
    N et C), donc `FAIL` ; une lecture par le nom (NH2) rendrait un `PASS`."""
    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    declared = parse_sequence("Ac-RGDS-NHMe", notation=SequenceNotation.ONE_LETTER)
    assert declared.c_terminus.key == "n_methylamide"
    result = built_terminal_caps(replace(output, peptide=declared))
    assert result.status is Status.FAIL, result.message
    assert "extrémité C déclarée NME (A:NH25) : atomes lourds" in result.message
    assert "non conformes au CCD" in result.message


# --------------------------------------- portée des verdicts écrite dans le rapport (points 2 et 3)


def _build_results(sections: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {e["check_id"]: e for e in sections["4_contrôles_par_étape"]["build.construct"]}


def _audit_results(sections: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {e["check_id"]: e for e in sections["5_audit_et_niveaux"]["audit"]}


def test_an_empty_caps_pass_is_written_as_judging_no_cap(tmp_path: Path) -> None:
    """Point 2 : le `PASS` de terminal_caps d'un peptide aux deux extrémités libres est écrit
    « aucun groupe terminal à juger », à côté du statut, dans les deux sections et les deux
    fichiers du rapport relu ; le statut reste `PASS`."""
    run_preparation(_config("H-CG-OH"), tmp_path / "prep", PreparationTools())
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    for entries in (_build_results(written), _audit_results(written)):
        caps = entries[TERMINAL_CAPS]
        assert caps["status"] == "pass"
        assert caps.get("portée") == NO_CAP_TO_JUDGE == "aucun groupe terminal à juger"
        assert list(caps)[:3] == ["check_id", "status", "portée"]
    markdown = (tmp_path / "prep" / REPORT_MARKDOWN).read_text(encoding="utf-8")
    shown = re.findall(
        r"- \*\*check_id\*\* : structure\.terminal_caps\n\s*- \*\*status\*\* : pass\n"
        r"\s*- \*\*portée\*\* : (.+)\n",
        markdown,
    )
    assert shown == [NO_CAP_TO_JUDGE, NO_CAP_TO_JUDGE]


def test_the_chirality_scope_gives_the_centres_judged_and_the_open_planarity_bound(
    tmp_path: Path,
) -> None:
    """Point 3 : nombre de centres jugés et borne de planéité « à déterminer », dans le rapport
    relu ; les groupes terminaux jugés sont comptés de même."""
    run_preparation(_config("Ac-RGDS-NH2"), tmp_path / "prep", PreparationTools())
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    for entries in (_build_results(written), _audit_results(written)):
        assert entries[CHIRALITY]["status"] == "pass"
        assert entries[CHIRALITY].get("portée") == (
            "3 centre(s) jugé(s) ; borne de planéité : à déterminer (aucune source vérifiée) : "
            "le signe seul décide"
        )
        assert entries[TERMINAL_CAPS].get("portée") == "2 groupe(s) terminal(aux) jugé(s)"
        assert "portée" not in entries["structure.hydrogens"]
    markdown = (tmp_path / "prep" / REPORT_MARKDOWN).read_text(encoding="utf-8")
    assert (
        markdown.count("- **portée** : 3 centre(s) jugé(s) ; borne de planéité : à déterminer") == 2
    )


def test_inverted_centres_are_counted_among_the_centres_judged(tmp_path: Path) -> None:
    """Un centre inversé est jugé (et en échec) : il compte parmi les centres jugés."""
    _, output = _built(_config("Ac-RGDS-NH2"), tmp_path)
    mirrored = tuple(replace(atom, x=-atom.x) for atom in output.built.structure.atoms)
    structure = replace(output.built.structure, atoms=mirrored)
    result = chirality(replace(output, built=replace(output.built, structure=structure)).residues())
    assert result.status is Status.FAIL
    assert (result.details["centres_jugés"], result.details["centres_conformes"]) == ("3", "0")
    assert verdict_scope(result) == (
        "3 centre(s) jugé(s) ; borne de planéité : à déterminer (aucune source vérifiée) : "
        "le signe seul décide"
    )


def test_a_peptide_without_centre_is_written_as_judging_no_centre(tmp_path: Path) -> None:
    _, output = _built(_config("H-GG-OH"), tmp_path)
    result = chirality(output.residues())
    assert result.status is Status.PASS
    assert verdict_scope(result) == (
        f"{NO_CENTRE_TO_JUDGE} ; borne de planéité : à déterminer (aucune source vérifiée) : "
        "le signe seul décide"
    )


def test_a_result_without_its_counts_has_no_written_scope() -> None:
    """Un contrôle « demandé mais non exécuté » de l'audit ne porte aucun compte : pas de
    portée écrite, rien n'est déduit du texte du message."""
    for check_id in (TERMINAL_CAPS, CHIRALITY):
        assert verdict_scope(CheckResult(check_id, Status.FAIL, "non exécuté")) is None
    assert verdict_scope(CheckResult("structure.hydrogens", Status.PASS, "x")) is None


# ------------------------------------------------------------------- tests external


@pytest.mark.external
def test_the_solvation_fails_without_its_water_box(tmp_path: Path) -> None:
    """psfgen réel, boîte absente : sept contrôles « non exécuté », rapport partiel."""
    psfgen, namd3 = os.environ.get("PEPFORGE_PSFGEN"), os.environ.get("PEPFORGE_NAMD3")
    if not psfgen or not namd3:
        pytest.skip("PEPFORGE_PSFGEN ou PEPFORGE_NAMD3 non déclaré : outils figés introuvables")
    tools = PreparationTools(
        psfgen=Path(psfgen), namd3=Path(namd3), platform="Linux-x86_64-multicore"
    )
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "solvatation NAMD"
    assert "non exécuté" in result.failure["message"]


@pytest.mark.external
def test_a_water_box_directory_stops_the_solvation_by_name(tmp_path: Path) -> None:
    """Revue de code n° 3 de M10.1 : psfgen réel, un dossier donné pour la boîte. La section 6
    écrit « pas un fichier » et la solvatation s'arrête par le refus nommé de la boîte."""
    psfgen, namd3 = os.environ.get("PEPFORGE_PSFGEN"), os.environ.get("PEPFORGE_NAMD3")
    if not psfgen or not namd3:
        pytest.skip("PEPFORGE_PSFGEN ou PEPFORGE_NAMD3 non déclaré : outils figés introuvables")
    box = tmp_path / "boite-decompressee"
    box.mkdir()
    tools = PreparationTools(
        psfgen=Path(psfgen), namd3=Path(namd3), platform="Linux-x86_64-multicore", water_box=box
    )
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "solvatation NAMD"
    assert result.failure["type"] == "WaterBoxError", result.failure
    assert f"{box} illisible" in result.failure["message"]
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["6_outils_et_matériel"]["boite_eau"]["sha256"] == "pas un fichier"


@pytest.mark.external
def test_the_report_of_the_last_step_is_guarded_like_the_others(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 8 de M10.1 : outils et boîte réels, le rapport de la dernière étape
    (« protocole NAMD », septième écriture) ne s'écrit pas une première fois ; la seconde
    tentative nomme l'échec du rapport, et le rapport garde la section de la solvatation
    (système placé). Les notes du protocole ne sont pas vérifiées ici : avec le `ProtocolSpec`
    de test, le protocole n'en écrit aucune. Elles le sont, avec un `ProtocolSpec` d'étude, par
    `test_a_failed_protocol_check_keeps_the_notes_of_the_protocol` (revue de code n° 13 ;
    décision de Firas du 24 décembre 2026)."""
    psfgen = os.environ.get("PEPFORGE_PSFGEN")
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    box = os.environ.get("PEPFORGE_WATER_BOX")
    if not psfgen or not namd3 or not box:
        pytest.skip("PEPFORGE_PSFGEN, PEPFORGE_NAMD3 ou PEPFORGE_WATER_BOX non déclaré")
    tools = PreparationTools(
        psfgen=Path(psfgen),
        namd3=Path(namd3),
        platform="Linux-x86_64-multicore",
        water_box=Path(box),
    )
    calls = _write_report_failing(monkeypatch, {7})
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "rapport après l'étape « protocole NAMD »"
    assert len(calls) == 8
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written.get("échec", {}).get("étape") == "rapport après l'étape « protocole NAMD »"
    assert written["dernière_étape_terminée"] == "protocole NAMD"
    assert written["7_solvatation"]["placé"] != "non exécuté"


@pytest.mark.external
def test_an_incomplete_protocol_stops_at_the_protocol_stage(tmp_path: Path) -> None:
    """psfgen et boîte réels, `ProtocolSpec` vide : refus nommé de l'écrivain du protocole."""
    psfgen = os.environ.get("PEPFORGE_PSFGEN")
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    box = os.environ.get("PEPFORGE_WATER_BOX")
    if not psfgen or not namd3 or not box:
        pytest.skip("PEPFORGE_PSFGEN, PEPFORGE_NAMD3 ou PEPFORGE_WATER_BOX non déclaré")
    tools = PreparationTools(
        psfgen=Path(psfgen),
        namd3=Path(namd3),
        platform="Linux-x86_64-multicore",
        water_box=Path(box),
    )
    result = run_preparation(_config("H-CG-OH", protocol=ProtocolSpec()), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "protocole NAMD"


@pytest.mark.external
def test_level_1_is_reached_on_a_reference_peptide(tmp_path: Path) -> None:
    """Q-M10-6 (a) : le niveau 1 montré atteint, outils figés et boîte déclarée."""
    psfgen = os.environ.get("PEPFORGE_PSFGEN")
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    box = os.environ.get("PEPFORGE_WATER_BOX")
    if not psfgen or not namd3 or not box:
        pytest.skip("PEPFORGE_PSFGEN, PEPFORGE_NAMD3 ou PEPFORGE_WATER_BOX non déclaré")
    tools = PreparationTools(
        psfgen=Path(psfgen),
        namd3=Path(namd3),
        platform="Linux-x86_64-multicore",
        water_box=Path(box),
    )
    result = run_preparation(
        _config("H-CG-OH", level=ValidationLevel.NUMERIC_COHERENCE), tmp_path / "prep", tools
    )
    assert result.succeeded, result.failure
    # Point 4 de la consigne du 23 décembre 2026 : les niveaux atteints se lisent dans l'audit
    # du `rapport.yaml` relu sur le disque, jamais dans les sections gardées en mémoire.
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    verdicts = written["5_audit_et_niveaux"]["verdicts_par_niveau"]
    assert verdicts[0]["atteint"] is True
    assert verdicts[1]["atteint"] is True
    # Projection de M10.0 pour le cas 9 : 37 PASS + 1 WARN sur 38, puis 40 + 1 sur 41.
    assert (verdicts[0]["applicables"], verdicts[0]["comptes"]["pass"]) == (38, 37)
    assert (verdicts[1]["applicables"], verdicts[1]["comptes"]["pass"]) == (41, 40)
    assert verdicts[0]["comptes"]["warn"] == verdicts[1]["comptes"]["warn"] == 1
    assert verdicts[1]["comptes"]["fail"] == verdicts[1]["comptes"]["not_verified"] == 0
    assert _build_results(written)[TERMINAL_CAPS].get("portée") == NO_CAP_TO_JUDGE
    # Q-M10.0-4 (a) : chaque lancement de NAMD, verdict brut et verdict retenu après exception.
    launches = written["6_outils_et_matériel"]["lancements"]
    assert [launch["contrôle"] for launch in launches] == [
        "energy.single_point",
        "energy.single_point_pme",
        "energy.minimization",
    ]
    assert all(launch["verdict_retenu"] == "pass" for launch in launches)
    assert launches[0]["verdict_brut_statut"] == "PASS"
    for launch in launches[1:]:
        # La ligne TIP3 rend le verdict brut FAIL ; l'exception versionnée de l'étape 8 l'accepte.
        assert launch["verdict_brut_statut"] == "FAIL"
        assert launch["exception_appliquée"] != "aucune"
    assert len(written["9_à_vérifier_à_la_main"]["exceptions_appliquées"]) == 2


def _forced_failure(check: Check[Any]) -> Check[Any]:
    """Le même contrôle, rendu en échec : la sortie de l'étape existe, son contrôle échoue."""

    def forced(subject: Any) -> CheckResult:
        return replace(check.function(subject), status=Status.FAIL, message="échec provoqué")

    return replace(check, function=forced)


@pytest.mark.external
def test_a_failed_solvation_check_keeps_the_placed_system_and_its_notes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 13 de M10.1 : outils et boîte réels, un contrôle `solvation.*` forcé en
    échec après le placement. La section 7 décrit le système placé, jamais « non exécuté », et
    les notes de la solvatation (assemblage, densité finale) restent au rapport partiel relu."""
    psfgen = os.environ.get("PEPFORGE_PSFGEN")
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    box = os.environ.get("PEPFORGE_WATER_BOX")
    if not psfgen or not namd3 or not box:
        pytest.skip("PEPFORGE_PSFGEN, PEPFORGE_NAMD3 ou PEPFORGE_WATER_BOX non déclaré")
    tools = PreparationTools(
        psfgen=Path(psfgen),
        namd3=Path(namd3),
        platform="Linux-x86_64-multicore",
        water_box=Path(box),
    )
    first, *others = SOLVATION_CHECKS
    monkeypatch.setattr(preparation_module, "SOLVATION_CHECKS", (_forced_failure(first), *others))
    produced: list[SolvationOutput] = []
    original = SolvationStage.run

    def run(self: SolvationStage, data: Any, context: StageContext) -> SolvationOutput:
        output = original(self, data, context)
        produced.append(output)
        return output

    monkeypatch.setattr(SolvationStage, "run", run)
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "solvatation NAMD"
    assert f"{first.check_id} : échec provoqué" in result.failure["message"]
    assert len(produced) == 1
    system = produced[0].system
    assert system is not None
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["dernière_étape_terminée"] == "topologie NAMD"
    placed = written["7_solvatation"]["placé"]
    assert isinstance(placed, dict), placed
    assert placed["comptes"] == dict(system.counts)
    expected = list(produced[0].files.notes)
    assert expected
    notes = written["9_à_vérifier_à_la_main"]["notes_sans_verdict"]
    assert [note for note in notes if note in expected] == expected


@pytest.mark.external
def test_a_failed_protocol_check_keeps_the_notes_of_the_protocol(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 13 de M10.1 : outils et boîte réels, `ProtocolSpec` d'étude (production
    non écrite, note `PRODUCTION_BLOCKED`) et un contrôle `protocol.*` forcé en échec. La note du
    protocole reste au rapport partiel relu, une seule fois."""
    psfgen = os.environ.get("PEPFORGE_PSFGEN")
    namd3 = os.environ.get("PEPFORGE_NAMD3")
    box = os.environ.get("PEPFORGE_WATER_BOX")
    if not psfgen or not namd3 or not box:
        pytest.skip("PEPFORGE_PSFGEN, PEPFORGE_NAMD3 ou PEPFORGE_WATER_BOX non déclaré")
    tools = PreparationTools(
        psfgen=Path(psfgen),
        namd3=Path(namd3),
        platform="Linux-x86_64-multicore",
        water_box=Path(box),
    )
    original = preparation_module.protocol_stage_checks

    def forced_checks(level: ValidationLevel) -> tuple[Check[Any], ...]:
        first, *others = original(level)
        return (_forced_failure(first), *others)

    monkeypatch.setattr(preparation_module, "protocol_stage_checks", forced_checks)
    config = _config("H-CG-OH", protocol=replace(make_test_spec(), purpose="study"))
    result = run_preparation(config, tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "protocole NAMD"
    assert "échec provoqué" in result.failure["message"]
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["dernière_étape_terminée"] == "solvatation NAMD"
    assert written["9_à_vérifier_à_la_main"]["notes_sans_verdict"].count(PRODUCTION_BLOCKED) == 1


@pytest.mark.external
def test_a_solvation_without_its_box_records_the_topology_notes_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Revue de code n° 14 de M10.1 : psfgen et NAMD réels, boîte absente. La solvatation rend
    les fichiers de la topologie, notes comprises, suivis de sa cause ; chaque note de la
    topologie figure une seule fois au rapport partiel relu, suivie de la cause."""
    psfgen, namd3 = os.environ.get("PEPFORGE_PSFGEN"), os.environ.get("PEPFORGE_NAMD3")
    if not psfgen or not namd3:
        pytest.skip("PEPFORGE_PSFGEN ou PEPFORGE_NAMD3 non déclaré : outils figés introuvables")
    tools = PreparationTools(
        psfgen=Path(psfgen), namd3=Path(namd3), platform="Linux-x86_64-multicore"
    )
    produced: list[TopologyOutput] = []
    original = TopologyStage.run

    def run(self: TopologyStage, data: Any, context: StageContext) -> TopologyOutput:
        output = original(self, data, context)
        produced.append(output)
        return output

    monkeypatch.setattr(TopologyStage, "run", run)
    result = run_preparation(_config("H-CG-OH"), tmp_path / "prep", tools)
    assert result.failure is not None
    assert result.failure["étape"] == "solvatation NAMD"
    assert len(produced) == 1
    expected = list(produced[0].files.notes)
    assert expected
    written = yaml.safe_load((tmp_path / "prep" / REPORT_YAML).read_text(encoding="utf-8"))
    assert written["9_à_vérifier_à_la_main"]["notes_sans_verdict"] == [*expected, NO_BOX_CAUSE]
