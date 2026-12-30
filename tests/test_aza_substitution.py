"""Substitution aza-β³ en voie séquence (étape 11B, M11B.1).

Trois familles, dans l'ordre de la méthode de travail : **U** (unitaires, chaque pièce prise
seule), **K** (contrats et inventaires déclarés) et **I** (intégration, une construction et ses
neuf contrôles de bout en bout). La campagne de défauts injectés et la validation V1 à V5 sont
pour M11B.2 (instruction de Firas du 29 décembre 2026).
"""

from __future__ import annotations

import ast
import math
import pathlib
import tempfile
from typing import Any

import pytest

from pepforge.build.aza import (
    AZA_LIMITATION,
    AZA_SIDE_CHAIN_REFUSAL,
    INVERTOMER_NEGATIVE,
    INVERTOMER_POSITIVE,
    INVERTOMER_UNDISTINGUISHED,
    TORSION_DEFINITIONS,
    TORSION_NAMES,
    oriented_volume,
)
from pepforge.build.peptide_builder import (
    MULTIPLE_SUBSTITUTION_REFUSAL,
    NAMED_REFUSALS,
    TERMINAL_SUBSTITUTION_REFUSAL,
)
from pepforge.checks.base import Status, run_checks
from pepforge.config import BuildSpec, PrepConfig
from pepforge.core.peptide import Link, LinkKind, Modification
from pepforge.exceptions import (
    BuildRefusedError,
    ConfigurationError,
    PeptideModelError,
    ReferenceDataError,
)
from pepforge.io.aza_templates import available_aza_codes, aza_template
from pepforge.io.sequence import SequenceNotation, parse_sequence
from pepforge.pipeline.aza_checks import (
    AZA_CHECKS,
    AZA_JUNCTION,
    DOWNSTREAM_RIGID_BODY,
    SUBSTITUTED_RESIDUE,
    UPSTREAM_UNCHANGED,
    _terms,
    cross_covariance_determinant,
    downstream_rigid_body,
    pairwise_deviation,
    rigid_motion,
)
from pepforge.pipeline.aza_substitution import substitute_aza_residues
from pepforge.pipeline.build_checks import BuildInput, BuildStage, build_checks_for
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import ProtonationStage, SequenceInputStage
from pepforge.report import Journal
from pepforge.residues import aza_geometry as aza_module
from pepforge.residues.aza_geometry import (
    FIRST_HAND,
    HANDS,
    JUNCTION_TERMS,
    REFERENCE_MEASURES,
    TOLERANCE_TERMS,
    WITHOUT_SOURCE,
    aza_geometry,
)

# --- Aides -------------------------------------------------------------------


def _config(
    sequence: str,
    label: str,
    code: str = "AZAL",
    conformation: str = "extended",
    torsions: tuple[float, float, float] = (180.0, 180.0, 180.0),
    invertomer: str | None = INVERTOMER_POSITIVE,
    rotamers: str = "ccd_ideal",
) -> PrepConfig:
    spec = BuildSpec(
        conformation=conformation,
        rotamers=rotamers,
        aza_substitutions={label: code},
        aza_torsions={label: list(torsions)},
        aza_invertomers={label: invertomer} if invertomer else {},
    )
    return PrepConfig(
        engine="namd",
        forcefield="charmm36m",
        water_model="charmm_modified_tip3p",
        goal="free_peptide",
        ph=7.4,
        sequence=sequence,
        sequence_notation="one_letter",
        build=spec,
    )


def _build(config: PrepConfig) -> tuple[Any, list[Any]]:
    """Construit et juge : rend la sortie de l'étape et les résultats de ses contrôles."""
    context = StageContext(config=config, workdir=pathlib.Path(tempfile.mkdtemp()))
    notation = SequenceNotation(config.sequence_notation or "")
    peptide = SequenceInputStage(notation).run(config.sequence or "", context)
    protonated = ProtonationStage().run(peptide, context)
    output = BuildStage().run(BuildInput(peptide, protonated), context)
    return output, run_checks(build_checks_for(config.build), output)


def _result(results: list[Any], check_id: str) -> Any:
    return next(r for r in results if r.check_id == check_id)


def _points(output: Any, number: int) -> dict[str, tuple[float, float, float]]:
    return {
        atom.name: (atom.x, atom.y, atom.z)
        for atom in output.built.structure.atoms
        if atom.residue_id.number == number
    }


# --- U : la géométrie versionnée ---------------------------------------------


def test_u_geometry_declares_a_class_and_a_source_for_every_term() -> None:
    """Chaque terme porte sa classe et sa source ; un terme sans source porte son raisonnement."""
    geometry = aza_geometry()
    sections = (geometry.junction, geometry.internal, geometry.hydrogen)
    for value in (v for section in sections for v in section.values()):
        assert value.source.strip(), value.measure
        if value.klass == WITHOUT_SOURCE:
            assert value.reasoning.strip(), f"{value.measure} : raisonnement du choix absent"
        else:
            assert not value.reasoning, f"{value.measure} : raisonnement sur un terme sourcé"


def test_u_ten_terms_wait_for_step_11c_and_eight_have_no_source() -> None:
    """Le compte annoncé au rapport est celui du fichier, pas un nombre écrit à la main.

    M11B.0 annonçait **cinq** termes sans source ; il y en a **huit**, les trois directions
    d'hydrogènes s'étant ajoutées une fois la pose écrite (relevé de M11B.1, présenté à Firas).
    """
    geometry = aza_geometry()
    assert len(geometry.without_source()) == 8
    assert len(geometry.terms_judged_later()) == 10


def test_u_carbonyl_sum_is_three_hundred_and_sixty_degrees() -> None:
    """La planéité du carbonyle vient de la colonne elle-même, aucune valeur n'est déduite."""
    junction = aza_geometry().junction
    total = junction["ca_c_n"].value + junction["o_c_n"].value + junction["ca_c_o"].value
    assert total == pytest.approx(360.0, abs=0.05)


def test_u_tolerances_are_derived_from_the_format() -> None:
    """Les quatre tolérances sont lues, positives, et portent leur dérivation écrite.

    Trois sont déduites du pas du format `.pdb` ; la quatrième, la marge du déterminant du
    corps rigide, est une règle de construction du projet, à sourcer, et sa dérivation le dit
    (revue de code n° 37 : le nom du groupe ne doit pas faire passer la quatrième pour une
    tolérance de relecture).
    """
    geometry = aza_geometry()
    for term in TOLERANCE_TERMS:
        tolerance = geometry.tolerance(term)
        assert tolerance.value > 0.0 and tolerance.unit and tolerance.derivation
    # 2√3·ε, ε = 5·10⁻⁴ Å : la valeur du fichier est bien celle que sa dérivation annonce.
    assert geometry.tolerance("distance").value == pytest.approx(
        2.0 * math.sqrt(3.0) * geometry.tolerance("coordinate").value, rel=1e-12
    )


def test_u_an_unknown_tolerance_is_refused_by_name() -> None:
    with pytest.raises(ReferenceDataError, match="tolérance « inconnue » absente"):
        aza_geometry().tolerance("inconnue")


def test_u_each_reference_value_carries_its_hand() -> None:
    """Quatre valeurs par grandeur, deux de première main : la marque voyage avec la valeur."""
    geometry = aza_geometry()
    assert set(geometry.reference_values) == set(REFERENCE_MEASURES)
    for measure in REFERENCE_MEASURES:
        reference = geometry.reference_values[measure]
        assert len(reference.values) == 4
        assert sum(1 for value in reference.values if value.first_hand) == 2
        for value in reference.values:
            assert value.hand in HANDS and value.source.strip() and value.compound.strip()
        # Les deux de seconde main sont reprises d'une table, sans incertitude propre.
        for value in reference.values:
            if not value.first_hand:
                assert value.uncertainty is None
                assert "NON LU" in value.source
    first = geometry.reference_values["n_n"].values[0]
    assert first.hand == FIRST_HAND
    assert "première main" in first.describe("angstrom")


# --- U : les templates --------------------------------------------------------


def test_u_two_templates_are_declared_and_only_azal_is_used() -> None:
    assert set(available_aza_codes()) == {"AZAL", "AZGL"}
    azal = aza_template("AZAL")
    assert azal.side_chain_root == "CB"
    assert len(azal.reading.template.atoms) == 15
    azgl = aza_template("AZGL")
    assert azgl.side_chain_root is None


def test_u_an_unknown_template_is_refused_by_name() -> None:
    with pytest.raises(ConfigurationError, match="AZXX"):
        aza_template("AZXX")


# --- U : le corps rigide, et le signe lu avant toute correction ---------------


def _turn(point: tuple[float, float, float], degrees: float) -> tuple[float, float, float]:
    angle = math.radians(degrees)
    x, y, z = point
    return (math.cos(angle) * x - math.sin(angle) * y, math.sin(angle) * x + math.cos(angle) * y, z)


_CLOUD: tuple[tuple[float, float, float], ...] = (
    (1.0, 0.0, 0.0),
    (0.0, 1.5, 0.3),
    (-1.2, 0.4, -0.7),
    (0.5, -1.1, 1.3),
    (2.0, 0.7, -0.4),
)


def _move(degrees: float, shift: tuple[float, float, float]) -> list[tuple[float, float, float]]:
    """Déplacement rigide propre du nuage d'essai : rotation autour de z, puis translation."""
    return [
        tuple(v + d for v, d in zip(_turn(point, degrees), shift, strict=True)) for point in _CLOUD
    ]


def test_u_a_proper_displacement_has_a_positive_determinant() -> None:
    moved = _move(37.0, (1.5, -2.0, 0.25))
    assert cross_covariance_determinant(_CLOUD, moved) > 0.0
    assert pairwise_deviation(_CLOUD, moved)[0] < 1e-12
    translation, rotation = rigid_motion(_CLOUD, moved)
    assert rotation == pytest.approx(37.0, abs=1e-9)
    assert translation > 0.0


def test_u_a_reflection_is_seen_only_by_the_sign_read_before_correction() -> None:
    """Précision 4 de Firas : sans le signe lu avant correction, le contrôle ne voit rien.

    Mesuré ici, et c'est le cœur du contrôle : une réflexion conserve **toutes** les distances
    internes, donc la mesure de rigidité est aveugle ; et la rotation reconstruite depuis un
    repère orthonormé n'y sert à rien, puisqu'elle rend une valeur arbitraire sans signe
    (101,97° ici pour un déplacement de 37°) que rien ne distingue d'un déplacement propre d'un
    autre angle. Seul `det(H)`, lu avant toute correction de signe, change de signe.
    """
    moved = _move(37.0, (1.5, -2.0, 0.25))
    mirrored = [(x, y, -z) for x, y, z in moved]
    assert pairwise_deviation(_CLOUD, mirrored)[0] < 1e-12  # aveugle à la réflexion
    mirrored_angle = rigid_motion(_CLOUD, mirrored)[1]
    # La valeur exacte n'a aucun sens : elle dépend du triplet d'atomes dont `rigid_motion`
    # tire son repère. C'est précisément ce qui la rend inutilisable comme détecteur de
    # réflexion, et la raison pour laquelle le contrôle lit `det(H)`.
    assert mirrored_angle == pytest.approx(106.46732755612263, abs=1e-9)
    assert 0.0 < mirrored_angle < 180.0  # un angle d'allure ordinaire : aucun signal
    assert cross_covariance_determinant(_CLOUD, moved) > 0.0
    assert cross_covariance_determinant(_CLOUD, mirrored) < 0.0  # le seul juge


def test_u_a_flat_cloud_leaves_the_sign_undetermined() -> None:
    """Nuage aplati : `det(H)` est nul, et une SVD laisserait le signe indéterminé de même."""
    flat = ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0))
    assert cross_covariance_determinant(flat, flat) == pytest.approx(0.0, abs=1e-12)


def test_u_a_deformation_is_seen_by_the_internal_distances() -> None:
    moved = list(_CLOUD)
    moved[2] = (moved[2][0] + 0.4, moved[2][1], moved[2][2])
    gap, first, second = pairwise_deviation(_CLOUD, moved)
    assert gap > 0.1
    assert {first, second} & {2}


# --- K : inventaires déclarés --------------------------------------------------


def test_k_every_build_refusal_of_the_source_is_declared() -> None:
    """Aucun `BuildRefusedError` ne porte un motif absent de `NAMED_REFUSALS`.

    Le code source est relu : un refus ajouté sans être déclaré fait échouer ce test, et c'est
    ce qui tient la règle « aucun défaut arrêté par une exception Python non nommée ».
    """
    raised: set[str] = set()
    passed_by_callers: set[str] = set()
    constants: dict[str, str] = {}
    trees: dict[str, ast.Module] = {}
    for name in ("peptide_builder", "aza", "rotamers"):
        source = (
            pathlib.Path(__file__).resolve().parents[1]
            / "src"
            / "pepforge"
            / "build"
            / f"{name}.py"
        ).read_text(encoding="utf-8")
        trees[name] = ast.parse(source)
    # Les constantes sont collectées sur les trois fichiers AVANT de lire les appels : un motif
    # peut être défini dans un module et employé dans un autre (`NO_ROTAMER_REFUSAL`).
    for tree in trees.values():
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant):
                for target in node.targets:
                    if isinstance(target, ast.Name) and isinstance(node.value.value, str):
                        constants[target.id] = node.value.value
    for name, tree in trees.items():
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            if getattr(node.func, "id", "") != "BuildRefusedError":
                continue
            assert len(node.args) >= 2, f"{name}.py:{node.lineno} : refus sans motif nommé"
            motif = node.args[1]
            if isinstance(motif, ast.Constant):
                raised.add(str(motif.value))
            elif isinstance(motif, ast.Name) and motif.id in constants:
                raised.add(constants[motif.id])
            elif isinstance(motif, ast.Name):
                # Un motif reçu en paramètre (`_unit(..., refusal)`) : il n'est pas nommé ici
                # mais chez ses appelants, dont chacun est vérifié ci-dessous. Sans cette
                # branche, rendre le motif obligatoire au lieu d'un défaut aurait fait échouer
                # le balayage (revue n° 36 de M11B.1).
                passed_by_callers.add(f"{name}.py:{node.lineno}:{motif.id}")
            else:  # pragma: no cover - une expression ne serait pas un motif nommé
                pytest.fail(f"{name}.py:{node.lineno} : motif de refus calculé, non nommé")
    # Chaque appel qui transmet un motif reçu en paramètre est vérifié chez son appelant : le
    # motif passé à `_unit` doit être l'une des constantes déclarées.
    # `aza.py` seul : `peptide_builder` et `rotamers` ont leur propre `_unit`, à deux arguments,
    # qui ne lève aucun refus.
    for node in ast.walk(trees["aza"]):
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") == "_unit":
            assert len(node.args) == 3, f"aza.py:{node.lineno} : _unit sans motif nommé"
            motif_argument = node.args[2]
            assert isinstance(motif_argument, ast.Name), f"aza.py:{node.lineno}"
            assert motif_argument.id in constants, f"aza.py:{node.lineno}"
            raised.add(constants[motif_argument.id])
    assert passed_by_callers, "le balayage ne voit plus le motif transmis en paramètre"
    assert raised == set(NAMED_REFUSALS)
    assert len(NAMED_REFUSALS) == 16
    assert len(set(NAMED_REFUSALS)) == len(NAMED_REFUSALS)


def test_k_the_five_aza_refusals_are_the_ones_of_step_11b() -> None:
    """Les cinq motifs de l'étape 11B, et chacun dit une chose différente.

    `aza_direction_undefined` est venu de la revue n° 36 : `aza_invertomer_impossible` était
    posé sur **toutes** les directions dégénérées, y compris celles des hydrogènes du CH₂, qui
    ne disent rien de l'invertomère de l'azote.
    """
    assert set(NAMED_REFUSALS[-5:]) == {
        MULTIPLE_SUBSTITUTION_REFUSAL,
        TERMINAL_SUBSTITUTION_REFUSAL,
        AZA_SIDE_CHAIN_REFUSAL,
        "aza_invertomer_impossible",
        "aza_direction_undefined",
    }
    assert len(set(NAMED_REFUSALS)) == len(NAMED_REFUSALS), "un motif est déclaré deux fois"


def test_k_the_chirality_extension_leaves_every_existing_caller_unchanged() -> None:
    """Première garde de la décision 2 de Firas : l'argument vaut « aucun template ».

    `structure.chirality` sert à **toutes** les préparations, pas aux seules substitutions. La
    garde demandée est que l'argument soit optionnel et vaille « aucun template », de sorte que
    tout comportement existant soit inchangé. Ce test le fige sur les trois formes d'appel : sans
    l'argument, avec `None` et avec un dictionnaire vide, les trois résultats sont identiques, et
    un résidu hors du CCD qu'aucun template ne couvre retombe bien en `NOT_VERIFIED`.

    La seconde garde — zéro écart sur les validations des modules 4, 5 et 10 — ne peut pas être un
    test unitaire : elle est rapportée au bilan, avec ce que ce conteneur a pu rejouer et ce qu'il
    n'a pas pu.
    """
    from pepforge.pipeline.structure_checks import chirality

    output, _ = _build(_config("Ac-GGG-NH2", "GLY2"))
    residues = output.residues()
    bare = chirality(residues)
    none = chirality(residues, templates=None)
    empty = chirality(residues, templates={})
    for other in (none, empty):
        assert other.status is bare.status
        assert other.message == bare.message
        assert other.details == bare.details
    # Sans template, le résidu aza est hors du CCD versionné et le contrôle le dit comme avant.
    assert bare.status is Status.NOT_VERIFIED
    assert "hors CCD versionné" in bare.message
    assert "AZAL" in bare.details["hors_ccd_versionné"]
    assert bare.details["azote_pyramidal"] == "aucun template déclaré"
    # Avec le template, la deuxième branche : rien à juger, et la garantie de 11A est nommée.
    covered = chirality(residues, templates=output.templates())
    assert covered.status is Status.PASS
    assert "aucun carbone stéréogène déclaré" in covered.details["couverts_par_un_template"]
    assert "read_fragment" in covered.details["couverts_par_un_template"]
    assert covered.details["hors_ccd_versionné"] == ""  # la clé reste ce qu'elle était : vide
    assert "barrière d'inversion" in covered.details["azote_pyramidal"]


def test_k_the_scope_names_the_template_covered_residue_not_only_the_message() -> None:
    """La portée écrite au rapport nomme le résidu couvert par un template, et l'azote pyramidal.

    Le rapport donne à juger la clé `portée`, jamais le texte du message (consigne de Firas du
    23 décembre 2026). Or un résidu couvert par un template ne compte pour aucun centre jugé :
    sans les lignes ajoutées en M11B.3, `verdict_scope` l'aurait passé sous silence et le `PASS`
    se serait lu comme un `PASS` ordinaire. Constat de la revue de code de M11B.3.
    """
    from pepforge.pipeline.preparation import verdict_scope
    from pepforge.pipeline.structure_checks import chirality

    output, _ = _build(_config("Ac-GGG-NH2", "GLY2"))
    residues = output.residues()

    covered = chirality(residues, templates=output.templates())
    scope = verdict_scope(covered)
    assert scope is not None
    # Ce que la portée doit dire : qu'un résidu est couvert, sans carbone stéréogène déclaré, et
    # que l'azote pyramidal reste non jugé jusqu'à 11D.
    assert "AZAL" in scope
    assert "aucun carbone stéréogène déclaré" in scope
    assert "barrière d'inversion" in scope
    assert "borne de planéité" in scope

    # Sans template, la portée est exactement celle d'avant M11B.3 : aucune de ces mentions.
    bare_scope = verdict_scope(chirality(residues))
    assert bare_scope is not None
    assert "AZAL" not in bare_scope
    assert "carbone stéréogène" not in bare_scope
    assert "borne de planéité" in bare_scope


def test_k_the_four_controls_are_out_of_the_module_four_catalogue() -> None:
    """Hors catalogue jusqu'à 11C : aucun `checklist_item`, et la portée le dit à chaque fois."""
    from pepforge.checks.levels import CONTROLS

    identifiers = {check.check_id for check in AZA_CHECKS}
    assert identifiers == {
        UPSTREAM_UNCHANGED,
        SUBSTITUTED_RESIDUE,
        DOWNSTREAM_RIGID_BODY,
        AZA_JUNCTION,
    }
    assert identifiers.isdisjoint({control.control_id for control in CONTROLS})
    assert all(check.checklist_item is None for check in AZA_CHECKS)


def test_k_the_controls_are_joined_only_when_a_substitution_is_declared() -> None:
    plain = BuildSpec(conformation="extended", rotamers="ccd_ideal")
    assert len(build_checks_for(plain)) == 5
    assert len(build_checks_for(_config("Ac-GGG-NH2", "GLY2").build)) == 9


def test_k_three_torsions_are_named_with_their_atoms() -> None:
    assert len(TORSION_NAMES) == len(TORSION_DEFINITIONS) == 3
    assert "C(i−1)–N–NX–CA" in TORSION_DEFINITIONS[0]
    assert "NX–CA–C–N(i+1)" in TORSION_DEFINITIONS[2]


# --- U : les refus de la déclaration ------------------------------------------


@pytest.mark.parametrize(
    ("label", "code", "invertomer", "match"),
    [
        ("GLY1", "AZAL", INVERTOMER_POSITIVE, "ni la première ni la dernière"),
        ("GLY3", "AZAL", INVERTOMER_POSITIVE, "ni la première ni la dernière"),
    ],
)
def test_u_a_terminal_position_is_refused_by_name(
    label: str, code: str, invertomer: str, match: str
) -> None:
    with pytest.raises(BuildRefusedError, match=match) as raised:
        _build(_config("Ac-GGG-NH2", label, code, invertomer=invertomer))
    assert raised.value.refusal == TERMINAL_SUBSTITUTION_REFUSAL


def test_u_a_label_naming_another_residue_is_refused() -> None:
    """La position et le code du résidu remplacé sont déclarés : un décalage est refusé."""
    with pytest.raises(ConfigurationError, match="ALA2 nomme ALA en position 2"):
        _build(_config("Ac-GGG-NH2", "ALA2"))


def test_u_azgl_is_refused_for_a_bond_length_that_is_not_sourced() -> None:
    """Décision de Firas du 29 décembre 2026 : refus nommé, jamais un repli sur 1,02 Å."""
    with pytest.raises(ReferenceDataError, match="dont la longueur X–H n'est pas sourcée"):
        _build(_config("Ac-GGG-NH2", "GLY2", "AZGL", invertomer=None))


def test_u_torsions_must_be_three_numbers() -> None:
    with pytest.raises(ConfigurationError, match="trois"):
        BuildSpec.from_dict(
            {
                "conformation": "extended",
                "rotamers": "ccd_ideal",
                "aza_substitutions": {"GLY2": "AZAL"},
                "aza_torsions": {"GLY2": [180.0, 180.0]},
                "aza_invertomers": {"GLY2": INVERTOMER_POSITIVE},
            }
        )


def test_u_an_orphan_declaration_is_refused() -> None:
    with pytest.raises(ConfigurationError):
        BuildSpec.from_dict(
            {
                "conformation": "extended",
                "rotamers": "ccd_ideal",
                "aza_torsions": {"GLY2": [180.0, 180.0, 180.0]},
            }
        )


def test_u_a_substitution_needs_a_note_in_the_report() -> None:
    """Une décision prise sans source versionnée réclame sa note (`missing_notes`)."""
    missing = {key for key, _ in _config("Ac-GGG-NH2", "GLY2").missing_notes()}
    assert {"build.aza_substitutions", "build.aza_torsions", "build.aza_invertomers"} <= missing


# --- I : une construction de bout en bout et ses neuf contrôles ---------------


def test_i_a_substituted_tripeptide_builds_and_the_three_parts_pass() -> None:
    """`Ac-GGG-NH2`, GLY2 → AZAL : les trois parties du critère 2 sont satisfaites."""
    output, results = _build(_config("Ac-GGG-NH2", "GLY2"))
    assert output.reference is not None and output.reference_refusal is None
    assert len(results) == 9
    for check_id in (UPSTREAM_UNCHANGED, SUBSTITUTED_RESIDUE, DOWNSTREAM_RIGID_BODY):
        assert _result(results, check_id).status is Status.PASS, check_id
    junction = _result(results, AZA_JUNCTION)
    assert junction.status is Status.NOT_VERIFIED
    assert "le jugement est en 11C" in junction.message
    # La portée est écrite dans chacun des quatre résultats.
    for check in AZA_CHECKS:
        assert "hors du catalogue du module 4" in _result(results, check.check_id).details["portée"]


def test_i_the_built_backbone_has_four_atoms_and_the_declared_terms() -> None:
    """Le squelette construit porte N, NX, CA, C, et chaque terme est celui qui est déclaré."""
    output, _ = _build(_config("Ac-GGG-NH2", "GLY2"))
    points = _points(output, 2)
    assert {"N", "NX", "CA", "C", "O", "CB"} <= set(points)
    geometry = aza_geometry()
    assert math.dist(points["N"], points["NX"]) == pytest.approx(
        geometry.internal_value("n_nx").value, abs=1e-9
    )
    assert math.dist(points["NX"], points["CA"]) == pytest.approx(
        geometry.internal_value("nx_ca").value, abs=1e-9
    )
    assert oriented_volume(points["N"], points["CA"], points["NX"], points["CB"]) > 0.0


def test_i_the_declared_invertomer_mirrors_the_side_chain() -> None:
    """Les deux invertomères sont deux positions miroir : le signe du volume suit la déclaration."""
    positive, _ = _build(_config("Ac-GGG-NH2", "GLY2", invertomer=INVERTOMER_POSITIVE))
    negative, results = _build(_config("Ac-GGG-NH2", "GLY2", invertomer=INVERTOMER_NEGATIVE))
    up, down = _points(positive, 2), _points(negative, 2)
    assert oriented_volume(up["N"], up["CA"], up["NX"], up["CB"]) > 0.0
    assert oriented_volume(down["N"], down["CA"], down["NX"], down["CB"]) < 0.0
    # Le squelette ne bouge pas : seule la chaîne latérale change de côté.
    for name in ("N", "NX", "CA", "C"):
        assert up[name] == down[name]
    assert up["CB"] != down["CB"]
    assert _result(results, SUBSTITUTED_RESIDUE).status is Status.PASS


def test_i_the_upstream_exclusion_names_the_carbonyl_oxygen() -> None:
    """`O(i−1)` est exclu **nommément** de l'égalité exacte, et mesuré par la partie 2."""
    _, results = _build(_config("Ac-GGG-NH2", "GLY2"))
    upstream = _result(results, UPSTREAM_UNCHANGED)
    assert "A:GLY1:O" in upstream.message
    assert SUBSTITUTED_RESIDUE in upstream.details["portée"]
    measured = _result(results, SUBSTITUTED_RESIDUE).details
    assert "c_o(i−1)" in measured and "o_c_n(i−1)" in measured


def test_i_a_refused_reference_is_reported_never_passed() -> None:
    """Référence refusée : les deux parties qui en dépendent sont « non exécutées ».

    Jamais réussies : « non exécuté » est un `FAIL` (règle Q-M4-1).
    """
    output, results = _build(_config("Ac-RGDS-NH2", "ASP3"))
    assert output.reference is None
    assert output.reference_refusal is not None
    for check_id in (UPSTREAM_UNCHANGED, DOWNSTREAM_RIGID_BODY):
        result = _result(results, check_id)
        assert result.status is Status.FAIL
        assert "non exécuté" in result.message
    # La partie 2 ne dépend pas de la référence : elle est jugée quand même.
    assert _result(results, SUBSTITUTED_RESIDUE).status is Status.PASS


def test_i_a_reference_that_builds_gives_the_three_parts() -> None:
    """`Ac-RGDS-NH2` en hélice α et forme règle : la référence se construit, les trois passent.

    C'est la déclaration du cas de référence 10 du dépôt (hélice α, politique `rule`) : en forme
    étendue et en `ccd_ideal`, le peptide tout standard est lui-même refusé par la garde de
    contact covalent, et il n'y a donc pas de point de comparaison.
    """
    output, results = _build(
        _config("Ac-RGDS-NH2", "ASP3", conformation="alpha_helix", rotamers="rule")
    )
    assert output.reference is not None
    for check_id in (UPSTREAM_UNCHANGED, SUBSTITUTED_RESIDUE, DOWNSTREAM_RIGID_BODY):
        assert _result(results, check_id).status is Status.PASS, check_id
    downstream = _result(results, DOWNSTREAM_RIGID_BODY)
    assert "translation" in downstream.message and "det(H)" in downstream.message


def test_i_a_reflected_downstream_fails_with_its_named_reason() -> None:
    """La branche `FAIL` de l'aval réfléchi, exercée **dans** le contrôle (décision 1 de Firas
    du 30 décembre 2026).

    Pourquoi ce test existe. La logique de signe de cette branche a été fausse deux fois — la
    revue n° 35 comparait `det(H)` à zéro exact, la n° 36 n'avait pas le plancher de bruit — et
    c'est Firas qui a exigé que le signe soit lu à part. Avant M11B.3, aucun test n'entrait dans
    la branche : les deux tests désignés n'exerçaient que les aides
    (`cross_covariance_determinant`, `pairwise_deviation`, `rigid_motion`), donc le statut, le
    message et les `details` de la seule branche qui distingue une réflexion d'un déplacement
    propre n'étaient vérifiés par rien. C'est le défaut D8 de la campagne de M11B.2.

    Le matériel est celui de la docstring de `rigid_motion` : un bloc aval réfléchi. Il est pris
    sur une construction **réelle**, dont l'aval compte bien plus de trois atomes non coplanaires,
    pour que le plancher de bruit de `det(C)` ne l'intercepte pas et que la branche soit atteinte
    par le signe seul.
    """
    import dataclasses

    output, results = _build(
        _config("Ac-RGDS-NH2", "ASP3", conformation="alpha_helix", rotamers="rule")
    )
    assert _result(results, DOWNSTREAM_RIGID_BODY).status is Status.PASS

    position = next(iter(output.aza))
    reflected = tuple(
        dataclasses.replace(atom, z=-atom.z) if atom.residue_id.number > position else atom
        for atom in output.built.structure.atoms
    )
    subject = dataclasses.replace(
        output,
        built=dataclasses.replace(
            output.built,
            structure=dataclasses.replace(output.built.structure, atoms=reflected),
        ),
    )
    result = downstream_rigid_body(subject)

    assert result.status is Status.FAIL
    assert "aval réfléchi et non déplacé" in result.message
    assert "est négatif" in result.message
    # Le signe est lu sur le rapport, et le `details` le porte : la mesure de rigidité, elle,
    # reste aveugle, et le message le dit en toutes lettres.
    assert "les distances internes sont pourtant conservées" in result.message
    assert result.details["signe"].startswith("det(H) / det(C) = -")
    assert "lu avant toute correction" in result.details["signe"]
    # Ni translation ni rotation : elles n'ont de sens qu'après la rigidité ET le signe.
    assert "déplacement" not in result.details


def test_i_removing_an_aspartate_changes_the_net_charge() -> None:
    """La substitution est appliquée avant la protonation : le module 2 recalcule la charge."""
    context = StageContext(
        config=_config("Ac-RGDS-NH2", "ASP3"), workdir=pathlib.Path(tempfile.mkdtemp())
    )
    peptide = SequenceInputStage(SequenceNotation("one_letter")).run("Ac-RGDS-NH2", context)
    assert ProtonationStage().run(peptide, context).net_charge == 1


def test_i_the_report_section_announces_before_it_gives() -> None:
    """Section 11 : la valeur est annoncée comme valeur de construction avant d'être donnée."""
    from pepforge.pipeline.preparation import _aza_section

    config = _config("Ac-GGG-NH2", "GLY2")
    output, _ = _build(config)
    section = _aza_section(output, config)
    annonce = section["valeurs_de_construction"]["annonce"]
    assert "VALEURS DE CONSTRUCTION" in annonce
    assert "Aucun contrôle de PepForge ne juge ces valeurs avant l'étape 11C" in annonce
    built = section["construit"]["AZAL2"]
    assert built["accepté_de_rdkit"] and built["décidé_par_pepforge"]
    assert built["racine_de_chaîne_latérale"] == "CB"
    for measure in REFERENCE_MEASURES:
        valeurs = section["références_de_la_jonction"][measure]["valeurs"]
        assert sum(1 for v in valeurs if "première main" in v) == 2
        assert sum(1 for v in valeurs if "seconde main" in v) == 2


def test_i_a_declared_substitution_puts_the_section_in_a_partial_report() -> None:
    """Même sans construction, la section porte ce qui a été demandé."""
    from pepforge.pipeline.preparation import _aza_section

    section = _aza_section(None, _config("Ac-GGG-NH2", "GLY2"))
    assert section["construit"] == "non exécuté"
    assert section["déclaré"]["substitutions"] == {"GLY2": "AZAL"}


def test_u_the_report_section_of_the_substitution_has_a_title_and_a_place() -> None:
    """La section 11 porte un titre et se range après la solvatation, jamais en dernier.

    Revue de code n° 34 de M11B.1 : sans entrée dans `SECTION_TITLES`, la section était écrite
    après l'échec et la dernière étape terminée, sous sa clé brute en guise de titre Markdown.
    """
    from pepforge.report.preparation import SECTION_TITLES

    keys = list(SECTION_TITLES)
    assert SECTION_TITLES["11_substitution_aza"] == "Substitution aza-β³ (étape 11B)"
    assert keys.index("11_substitution_aza") == keys.index("7_solvatation") + 1
    assert keys.index("11_substitution_aza") < keys.index("échec")


def test_u_the_substituted_residue_carries_its_own_carbonyl_terms() -> None:
    """Les cinq termes du carbonyle propre du résidu aza sont mesurés, et depuis le squelette.

    Revue de code n° 34 de M11B.1 : `CA–C`, `C=O` et les trois angles du carbonyle du résidu *i*
    n'étaient mesurés par rien (`missing_heavy_atoms` et `chirality` rendent `NOT_VERIFIED` hors
    du CCD). Ils sont lus dans `backbone_geometry.yaml`, colonne du résidu *i+1* pour le
    carbonyle (`carbonyl: following`) et règle `rules.ca_c` pour `CA–C` : la même source que le
    constructeur, et jamais `aza_geometry.yaml`, qui ne les porte pas.
    """
    _, results = _build(_config("Ac-GGG-NH2", "GLY2"))
    judged = _result(results, SUBSTITUTED_RESIDUE)
    assert judged.status is Status.PASS
    own = ("ca_c(i)", "c_o(i)", "ca_c_o(i)", "ca_c_n(i→i+1)", "o_c_n(i)")
    for name in own:
        assert "backbone_geometry.yaml" in judged.details[name], name
        assert "écart 0.000000" in judged.details[name], name
    # Les termes du carbonyle de *i−1* restent distincts : deux termes de même grandeur, de deux
    # sources, qui portaient le même nom et dont l'un écrasait l'autre dans les détails.
    for name in ("c_o(i−1)", "ca_c_o(i−1)", "o_c_n(i−1)", "ca_c_n(i−1)"):
        assert "aza_geometry.yaml" in judged.details[name], name


def test_u_the_planarity_guard_is_read_from_the_module_5_file() -> None:
    """La garde de planéité a une seule source, celle du module 5, jamais une copie.

    Écart relevé par le vérificateur de M11B.1 : deux constantes de `aza_geometry.py` doublaient
    `rules.carbonyl_planarity_sum` et `rules.carbonyl_planarity_tolerance` de
    `backbone_geometry.yaml`. Une même grandeur avait donc deux sources, que rien n'aurait
    tenues en accord si l'une changeait.
    """
    from pepforge.residues.aza_geometry import planarity_guard
    from pepforge.residues.backbone import load_backbone_geometry

    backbone = load_backbone_geometry()
    assert planarity_guard() == (backbone.planarity_sum, backbone.planarity_tolerance)
    root = pathlib.Path(__file__).resolve().parents[1]
    source = (root / "src/pepforge/residues/aza_geometry.py").read_text(encoding="utf-8")
    assert "360.0" not in source and "0.05" not in source


def test_u_the_dihedral_sign_agrees_with_the_three_other_implementations() -> None:
    """Le signe du dièdre du contrôle est celui des trois autres implémentations du dépôt.

    Revue de code n° 34 de M11B.1 : `_dihedral` rendait le dièdre de signe **inverse**, ce
    qu'aucun test ne voyait, les termes versionnés de l'étape 11B ne valant que 0° ou 180°, où
    une inversion est invisible. Revue n° 35 : la docstring annonçait ce test, qui n'existait
    pas. Il compare sur des dièdres qui ne valent ni 0° ni 180°, les seuls où le signe se lit.
    """
    import math

    from pepforge.build.peptide_builder import _dihedral as builder_dihedral
    from pepforge.build.rotamers import dihedral as rotamer_dihedral
    from pepforge.engines.amide_bonds import dihedral_degrees
    from pepforge.pipeline.aza_checks import _dihedral as check_dihedral

    for expected in (60.0, -60.0, 120.0, -35.0, 150.0):
        angle = math.radians(expected)
        points = [
            (1.0, 1.0, 0.0),
            (0.0, 0.0, 0.0),
            (1.5, 0.0, 0.0),
            (1.5 + math.cos(math.pi / 3), math.cos(angle), math.sin(angle)),
        ]
        a, b, c, d = points
        engine = dihedral_degrees(points)
        assert engine is not None
        measured = (
            check_dihedral(a, b, c, d),
            builder_dihedral(a, b, c, d),
            rotamer_dihedral(a, b, c, d),
            engine,
        )
        first = measured[0]
        for other in measured[1:]:
            assert other == pytest.approx(first, abs=1e-9), (
                f"dièdre construit à {expected}° : les implémentations du dépôt ne s'accordent "
                f"pas sur son signe ({measured})"
            )
        # Et le signe est bien celui de la construction, pas son opposé.
        assert first > 0.0 if expected > 0.0 else first < 0.0


def test_u_a_coplanar_downstream_cannot_be_judged_by_any_sign() -> None:
    """Un aval coplanaire rend le signe indéterminé, et c'est la vérité mathématique.

    Revue de code n° 35 de M11B.1 : comparer `det(H)` à **zéro exact** ne distinguait rien. Sur
    un aval exactement coplanaire, les deux déterminants valent 10⁻¹⁹ Å⁶ au lieu de zéro, et
    leur signe est du bruit d'arrondi : le relecteur a mesuré un cas où le verdict s'inversait,
    un déplacement propre étant déclaré réfléchi. Le signe se lit désormais sur le rapport
    det(H) / det(C), sans échelle, et seulement si det(C) dépasse le plancher de bruit.

    Réfléchir un nuage plan par son propre plan le laisse en place : toute réflexion d'un nuage
    plan **est** un déplacement propre de ce nuage, donc aucun signe ne peut les distinguer.
    `NOT_VERIFIED` n'est pas ici un aveu d'impuissance, c'est le seul verdict juste.
    """
    import math

    from pepforge.pipeline.aza_checks import (
        cross_covariance_determinant,
        determinant_noise_floor,
    )
    from pepforge.residues.aza_geometry import aza_geometry

    safety = aza_geometry().tolerance("rigid_body_determinant_safety").value
    tilt = math.radians(20.0)
    flat = [
        (x, y * math.cos(tilt), y * math.sin(tilt))
        for x, y in ((0.0, 0.0), (1.5, 0.1), (3.0, -0.1), (4.5, 0.05), (6.0, 0.0))
    ]
    solid = [(0.0, 0.0, 0.0), (1.5, 0.2, 0.3), (2.9, -0.4, 1.1), (4.1, 0.9, -0.7)]

    flat_determinant = cross_covariance_determinant(flat, flat)
    assert flat_determinant != 0.0, "un nuage plan ne rend pas zéro exact : c'est tout le point"
    assert flat_determinant <= determinant_noise_floor(flat) * safety
    assert cross_covariance_determinant(solid, solid) > determinant_noise_floor(solid) * safety

    # Le rapport reste exactement ±1 sur un nuage non dégénéré, parce que H = C·Rᵀ.
    angle = math.radians(37.0)
    moved = [
        (x * math.cos(angle) - y * math.sin(angle), x * math.sin(angle) + y * math.cos(angle), z)
        for x, y, z in solid
    ]
    reference = cross_covariance_determinant(solid, solid)
    assert cross_covariance_determinant(solid, moved) / reference == pytest.approx(1.0, abs=1e-9)
    mirrored = [(x, y, -z) for x, y, z in moved]
    assert cross_covariance_determinant(solid, mirrored) / reference == pytest.approx(
        -1.0, abs=1e-9
    )


def test_u_torsions_of_the_wrong_count_are_refused_by_name_from_code_too() -> None:
    """Une déclaration bâtie en code, et non lue en YAML, passe par la même garde nommée.

    Revue de code n° 35 de M11B.1 : l'indexation `torsions[0], torsions[1], torsions[2]`
    précédait la garde de `AzaResidue.__post_init__`, qui devenait du code mort, et une
    déclaration à deux torsions levait un `IndexError` **nu** — exactement l'exception Python
    non nommée que la règle 5 interdit. Le chemin YAML avait sa garde, le chemin direct non.
    """
    spec = BuildSpec(
        conformation="extended",
        rotamers="ccd_ideal",
        aza_substitutions={"GLY2": "AZAL"},
        aza_torsions={"GLY2": [180.0, 180.0]},
        aza_invertomers={"GLY2": INVERTOMER_POSITIVE},
    )
    from pepforge.pipeline.aza_substitution import declared_aza_residues

    with pytest.raises(ConfigurationError) as refused:
        declared_aza_residues(spec)
    assert "2 torsion(s) déclarée(s), trois attendues" in str(refused.value)


def test_k_the_check_contract_has_exactly_the_fields_this_module_copies() -> None:
    """`build_checks_for` recopie un `Check` champ par champ : ce test fige la liste.

    Revue de code n° 36 de M11B.1 : la reconstruction laissait tomber **en silence** le
    quatrième champ, `checklist_item` — que les quatre contrôles aza laissent à `None`, étant
    hors catalogue, de sorte que rien ne se voyait —, et elle aurait laissé tomber de même tout
    champ ajouté ensuite. Il est désormais recopié, et le typage n'autorisant pas
    `dataclasses.replace` à changer le paramètre de type du `Check`, la garde est ici : si
    `Check` gagne un champ, ce test échoue et quelqu'un doit décider ce que la copie en fait.
    """
    import dataclasses

    from pepforge.checks.base import Check

    names = tuple(field.name for field in dataclasses.fields(Check))
    assert names == ("check_id", "description", "function", "checklist_item"), (
        "`Check` a gagné un champ : `build_checks_for` le perdrait en recopiant les contrôles "
        f"aza (champs actuels : {names})"
    )


# Les cinq paires que la décision 1 (b) de Firas du 30 décembre 2026 désigne : le carbone de la
# chaîne latérale, ses trois hydrogènes et les deux hydrogènes du CH2 du squelette, jugés contre
# l'oxygène du carbonyle du résidu aza et celui du résidu précédent.
_JUDGED_PAIRS = ("CB", "HB1", "HB2", "HB3", "HA1", "HA2")


def _distances_to_the_two_oxygens(conformation: str) -> dict[tuple[str, str], float]:
    """Les douze distances des cinq paires jugées, dans la conformation donnée."""
    output, _ = _build(_config("Ac-GAG-NH2", "ALA2", conformation=conformation))
    atoms = {(a.residue_number, a.name): a for a in output.built.structure.atoms}
    oxygens = {"O(i)": atoms[(2, "O")], "O(i−1)": atoms[(1, "O")]}
    return {
        (name, label): math.dist(
            (atoms[(2, name)].x, atoms[(2, name)].y, atoms[(2, name)].z),
            (oxygen.x, oxygen.y, oxygen.z),
        )
        for name in _JUDGED_PAIRS
        for label, oxygen in oxygens.items()
    }


def test_i_the_judged_pairs_do_not_depend_on_the_neighbours_conformation() -> None:
    """Décision 1 (b) : le contact est indépendant de la CONFORMATION DU SQUELETTE.

    Les positions relatives des cinq paires jugées sont entièrement fixées par ω, tenu à 180°
    par convention, par les trois torsions déclarées et par la pyramide de l'azote. La forme
    étendue et l'hélice α éprouvent donc **la même géométrie aza deux fois**, ce qui est un
    fait plus fort que deux mesures concordantes. Ce test le fige : si une évolution du
    constructeur faisait dépendre la géométrie du résidu aza de la conformation des résidus α
    voisins, il échouerait ici et non sur un verdict de chevauchement.

    **Ce que ce test n'établit PAS, et qu'il ne faut pas lui faire dire** (M11B.3) : le contact
    n'est pas indépendant de l'**identité du résidu suivant**. L'oxygène du carbonyle propre de
    l'aza prend la classe du résidu i+1 (`carbonyl: following`), donc `HB1···O` mesure 1,98617 Å
    quand le suivant est une glycine et 1,97824 Å quand il est de classe « général » — c'est la
    cause de l'écart 0,58 / 0,59 entre P2 et P4/P6. Ce test ne fait varier que la
    **conformation**, à résidu suivant constant.
    """
    extended = _distances_to_the_two_oxygens("extended")
    helix = _distances_to_the_two_oxygens("alpha_helix")
    assert set(extended) == set(helix)
    # Égalité au bruit du calcul en virgule flottante près, jamais octet pour octet : les deux
    # constructions n'enchaînent pas les mêmes opérations pour arriver au même point.
    worst = max(abs(extended[key] - helix[key]) for key in extended)
    assert worst < 1e-12, worst


def test_i_the_worst_overlap_is_a_hydrogen_and_the_carbon_stays_under_the_bound() -> None:
    """Décision 1 (a) : l'atome en cause est un hydrogène du méthyle, jamais « le méthyle ».

    `CB` lui-même reste sous le seuil de 0,4 Å, ce qui est cohérent avec la topologie :
    `CB···C` est à trois liaisons donc exclu, `CB···O` à quatre donc jugé, `HB···O` à cinq
    donc jugé aussi. Un rapport qui nommerait « le méthyle » enverrait le lecteur chercher le
    carbone, où il ne trouverait rien d'anormal.
    """
    _, results = _build(_config("Ac-GAG-NH2", "ALA2"))
    overlaps = _result(results, "structure.clashes_intrachain")
    assert overlaps.status is Status.FAIL
    pairs = overlaps.details["paires"]
    assert "AZAL2:HB1" in pairs and "AZAL2:HB2" in pairs
    # Le carbone n'est nommé dans aucune paire sérieuse.
    assert "AZAL2:CB" not in pairs


def test_k_the_three_hydrogen_terms_are_not_lumped_together() -> None:
    """Décision 5 : deux angles sp³ dérivables du CCD, un dièdre qui ne l'est pas.

    Le dièdre idéal du méthyle d'ALA est référencé à N–CA–CB–H, un méthyle porté par un
    carbone et non par un azote d'amine : il n'y a rien à transférer. Annoncer pour les trois
    termes le même travail de dérivation serait annoncer un travail qui n'existe pas.
    """
    assert "side_chain_root_h_dihedral" in AZA_LIMITATION
    assert "n'en est PAS dérivable" in AZA_LIMITATION
    assert "groupes tournants" in AZA_LIMITATION
    terms = aza_geometry()
    dihedral = terms.hydrogen_value("side_chain_root_h_dihedral")
    assert "PAS dérivable du CCD" in dihedral.reasoning
    for angle in ("h_ca_h", "side_chain_root_h"):
        assert "PAS dérivable du CCD" not in terms.hydrogen_value(angle).reasoning


def test_k_the_report_says_that_no_control_tells_the_invertomers_apart() -> None:
    """Décision 3, première condition : les deux invertomères sont images exacts l'un de l'autre.

    Toute grandeur interne au résidu leur est donc identique, chevauchements compris, et
    aucun contrôle de PepForge ne peut les distinguer. La seconde condition, que 11C dérive
    toute la bibliothèque sur le même invertomère, est écrite dans le même texte.
    """
    from pepforge.pipeline.preparation import _aza_section

    section = _aza_section(None, _config("Ac-GGG-NH2", "GLY2"))
    written = section["déclaré"]["invertomère_non_distingué"]
    assert written == INVERTOMER_UNDISTINGUISHED
    assert "AUCUN contrôle de PepForge ne distingue" in written
    assert "11D" in written and "11C dérive toute la bibliothèque" in written


def test_k_omega_has_a_single_source_and_it_is_the_conformation() -> None:
    """ω de la jonction C(i−1)–N n'est pas dans `aza_geometry.yaml` : il vient de la conformation.

    Les deux valeurs étaient à 180,0°, donc rien ne se voyait ; mais une conformation dont ω
    différerait aurait laissé la seule jonction qui précède un résidu aza en trans, et
    `structure.substituted_residue_as_declared` aurait rendu `PASS` quand même, puisqu'il
    comparait la mesure à la même constante dupliquée. C'est l'écart que `planarity_guard()`
    ferme pour la garde de planéité (revue de code n° 37 de M11B.1).
    """
    assert "omega" not in JUNCTION_TERMS
    with pytest.raises(ReferenceDataError) as absent:
        aza_geometry().junction_value("omega")
    assert "« omega » absent" in str(absent.value)
    # Le fichier n'en porte aucune valeur : une clé réintroduite ferait échouer ce test.
    text = (pathlib.Path(aza_module.__file__).parent / "data" / "aza_geometry.yaml").read_text(
        encoding="utf-8"
    )
    assert "\n  omega:" not in text


def test_u_the_judged_omega_is_the_one_the_caller_passes() -> None:
    """Le terme ω jugé est celui que l'appelant passe, avec sa provenance, jamais une constante.

    Le contrôle lit ω dans `built.conformation`, la même source que le constructeur. Ce test
    le vérifie sur une valeur qu'aucun fichier du dépôt ne porte, pour qu'un retour à une
    constante le fasse échouer.
    """
    output, _ = _build(_config("Ac-GGG-NH2", "GLY2"))
    aza = output.aza[2]
    terms = _terms(aza_geometry(), aza, "general", (170.0, "source de test"))
    omega = next(term for term in terms if term.name == "omega")
    assert (omega.expected, omega.origin) == (170.0, "source de test")
    assert omega.kind == "dihedral"


# --- U : le journal de la substitution ----------------------------------------


def test_u_the_journal_records_the_three_torsions_and_the_invertomer() -> None:
    """Les paramètres de l'opération sont au journal, pas seulement son objet.

    Exigence 1 de Firas du 30 décembre 2026 : l'entrée `substitute_residue` n'enregistrait ni
    les trois torsions ni l'invertomère, alors que ce sont eux qui décident de la conformation
    construite et donc du verdict stérique. Ce test échoue si l'un d'eux manque.
    """
    torsions = (-150.0, 70.0, 175.0)
    config = _config("Ac-GAG-NH2", "ALA2", torsions=torsions, invertomer=INVERTOMER_NEGATIVE)
    notation = SequenceNotation(config.sequence_notation or "")
    context = StageContext(config=config, workdir=pathlib.Path(tempfile.mkdtemp()))
    SequenceInputStage(notation).run(config.sequence or "", context)
    entry = next(e for e in context.journal.entries if e.action == "substitute_residue")
    for name, value in zip(TORSION_NAMES, torsions, strict=True):
        assert name in entry.parameters, f"torsion {name} absente du journal"
        assert entry.parameters[name] == value
    assert entry.parameters["invertomer"] == INVERTOMER_NEGATIVE


# --- U : la contrainte héritée de Peptide.mutate -------------------------------


@pytest.mark.parametrize(
    ("declare", "motif"),
    [
        (
            lambda peptide: peptide.with_modification(Modification("phosphorylation", 2)),
            "phosphorylation",
        ),
        (
            lambda peptide: peptide.with_link(Link(LinkKind.DISULFIDE, 2, 5)),
            "disulfure",
        ),
    ],
    ids=["modification", "pont_disulfure"],
)
def test_u_the_substitution_inherits_the_refusal_of_peptide_mutate(
    declare: Any, motif: str
) -> None:
    """La substitution hérite du refus de `Peptide.mutate`, et par le chemin de 11B.

    Critère 4 du plan. `substitute_aza_residues` passe par `Peptide.mutate`, qui refuse déjà une
    position portant une modification ou un pont disulfure. Les deux tests existants
    (`tests/test_peptide.py`) figent ce refus au niveau de `Peptide` ; ceux-ci le figent au
    niveau de l'étape, pour que l'héritage soit désigné là où il est revendiqué.
    """
    peptide = declare(parse_sequence("Ac-CCGDC-NH2", notation="one_letter"))
    spec = BuildSpec(
        conformation="extended",
        rotamers="ccd_ideal",
        aza_substitutions={"CYS2": "AZAL"},
        aza_torsions={"CYS2": [-160.0, 50.0, -150.0]},
        aza_invertomers={"CYS2": INVERTOMER_POSITIVE},
    )
    with pytest.raises(PeptideModelError, match=motif):
        substitute_aza_residues(peptide, spec, Journal())
