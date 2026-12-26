"""Tests des trois contrôles du fragment (étape 11A) : valence, stéréochimie, protonation.

Chaque contrôle est jugé sur ce qu'il **dit** autant que sur son statut : un `PASS` nomme
sa portée, un `NOT_VERIFIED` nomme l'étape capable de juger, et aucun ne laisse croire
qu'il a vérifié ce qu'il n'a pas vérifié.
"""

from __future__ import annotations

import pytest

from pepforge.checks.base import Status
from pepforge.checks.fragment_checks import (
    FRAGMENT_CHECKS,
    check_protonation,
    check_stereochemistry,
    check_valence,
    judge_fragment,
)
from pepforge.core.residue_template import (
    AnchorSite,
    BondOrder,
    ResidueTemplate,
    StereoCenter,
    StereoTag,
    TemplateAnchor,
    TemplateAtom,
    TemplateBond,
)
from pepforge.exceptions import ConfigurationError

LIBRARY = "rdkit 2025.9.6 (essai)"


def _template(*, charge: int = 0, charged_atom: int = 0, stereo: bool = False) -> ResidueTemplate:
    atoms = (
        TemplateAtom("N", "N"),
        TemplateAtom("H1", "H"),
        TemplateAtom("H2", "H"),
        TemplateAtom("CA", "C"),
        TemplateAtom("HA1", "H"),
        TemplateAtom("HA2", "H"),
        TemplateAtom("C", "C"),
        TemplateAtom("O", "O", formal_charge=charged_atom),
    )
    bonds = (
        TemplateBond("N", "H1", BondOrder.SINGLE),
        TemplateBond("N", "H2", BondOrder.SINGLE),
        TemplateBond("N", "CA", BondOrder.SINGLE),
        TemplateBond("CA", "HA1", BondOrder.SINGLE),
        TemplateBond("CA", "HA2", BondOrder.SINGLE),
        TemplateBond("CA", "C", BondOrder.SINGLE),
        TemplateBond("C", "O", BondOrder.DOUBLE),
    )
    centers = (StereoCenter("CA", ("N", "HA1", "HA2", "C"), StereoTag.CLOCKWISE),) if stereo else ()
    return ResidueTemplate(
        code="GLYT",
        label="fragment d'essai",
        atoms=atoms,
        bonds=bonds,
        anchors=(
            TemplateAnchor(AnchorSite.N, "N", ("H2",)),
            TemplateAnchor(AnchorSite.C, "C", ()),
        ),
        net_charge=charge,
        stereo_centers=centers,
    )


def test_the_three_checks_run_in_order_and_none_is_skipped() -> None:
    results = judge_fragment(_template(), valence_judged_by=LIBRARY)
    assert [result.check_id for result in results] == list(FRAGMENT_CHECKS)
    assert all(result.details["portée"] for result in results)


def test_the_source_of_the_valence_verdict_must_be_named() -> None:
    """Erreur nommée de `pepforge.exceptions` : le rapport ne montre jamais de trace Python."""
    with pytest.raises(ConfigurationError, match="source du verdict de valence"):
        judge_fragment(_template(), valence_judged_by="  ")


def test_the_valence_check_says_what_it_recomputed_and_what_it_accepted() -> None:
    result = check_valence(_template(), valence_judged_by=LIBRARY)
    assert result.status is Status.PASS
    assert "8 atomes, 7 liaisons" in result.message
    assert LIBRARY in result.message
    assert "aucune table de valences" in result.message
    assert LIBRARY in result.details["portée"]


def test_the_stereochemistry_check_is_not_verified_when_a_center_is_declared() -> None:
    """Un template n'a pas de coordonnées : le sens déclaré ne peut pas être mesuré."""
    result = check_stereochemistry(_template(stereo=True))
    assert result.status is Status.NOT_VERIFIED
    assert "CA (C, clockwise)" in result.message
    assert "structure.chirality" in result.message
    assert result.details["jugé_par"].startswith("structure.chirality")


def test_the_stereochemistry_check_passes_when_no_center_is_declared() -> None:
    result = check_stereochemistry(_template())
    assert result.status is Status.PASS
    assert result.details["centres_déclarés"] == "0"
    assert "pyramidal" in result.message


def test_the_passing_scope_names_where_the_guarantee_lives() -> None:
    """Précision de Firas (26 décembre 2026) : ce `PASS` tient à la lecture, pas au contrôle.

    Un centre perçu et non déclaré refuse déjà la lecture (`FragmentPerceptionError`), donc
    « aucun centre déclaré » ne cache pas un centre oublié. La garantie vit ailleurs que dans
    le contrôle, et la portée doit le nommer pour qu'un relecteur ne le devine pas.
    """
    scope = check_stereochemistry(_template()).details["portée"]
    assert "FragmentPerceptionError" in scope
    assert "io/fragment.py" in scope
    # La garantie ne couvre ni un centre que l'entrée laisse non spécifié (RDKit n'en perçoit
    # alors aucune configuration, donc la lecture n'a rien à refuser), ni un template construit
    # dans `core` sans passer par la lecture : la portée nomme les deux (revue n° 28).
    assert "non spécifié" in scope
    assert "`core`" in scope


def test_the_protonation_check_recomputes_the_net_charge() -> None:
    result = check_protonation(_template(charge=-1, charged_atom=-1))
    assert result.status is Status.PASS
    assert "charge nette -1" in result.message
    assert "O (O, -1)" in result.message
    assert result.details["charge_après_greffage"] == "-1"
    assert "module 2" in result.message and "11C" in result.message


def test_the_protonation_check_does_not_judge_the_state_at_the_study_ph() -> None:
    result = check_protonation(_template())
    assert result.status is Status.PASS
    assert "non jugé ici : module 2, étape 11C" in result.message
    assert "module 2" in result.details["portée"]


def _unchecked(template: ResidueTemplate, **changes: object) -> ResidueTemplate:
    """Construit un template **sans** les gardes de `core`, pour les branches d'échec.

    `ResidueTemplate` refuse à la construction un atome isolé ou une charge nette
    fausse : ces deux états ne peuvent donc pas venir du constructeur. Les contrôles
    les jugent quand même — ils recalculent au lieu de faire confiance au type —, et
    ce détour est le seul moyen de le vérifier. Il n'est employé que dans ce fichier.
    """
    values = {
        "code": template.code,
        "label": template.label,
        "atoms": template.atoms,
        "bonds": template.bonds,
        "anchors": template.anchors,
        "net_charge": template.net_charge,
        "stereo_centers": template.stereo_centers,
        "provenance": dict(template.provenance),
    }
    values.update(changes)
    unchecked = object.__new__(ResidueTemplate)
    for name, value in values.items():
        object.__setattr__(unchecked, name, value)
    return unchecked


def test_an_isolated_atom_fails_the_valence_check() -> None:
    """Le contrôle ne fait pas confiance au type : il recalcule depuis le template."""
    template = _template()
    broken = _unchecked(template, atoms=(*template.atoms, TemplateAtom("CB", "C")))
    result = check_valence(broken, valence_judged_by=LIBRARY)
    assert result.status is Status.FAIL
    assert "atome sans liaison (CB)" in result.message
    assert result.details["portée"] == "cohérence structurelle recalculée depuis le template"


def test_a_net_charge_that_does_not_match_fails_the_protonation_check() -> None:
    result = check_protonation(_unchecked(_template(), net_charge=2))
    assert result.status is Status.FAIL
    assert "charge nette déclarée +2" in result.message
    assert "somme des charges formelles +0" in result.message


def test_two_separate_pieces_fail_the_valence_check() -> None:
    """Le message affirme « d'un seul tenant » : le contrôle le recalcule donc vraiment."""
    template = _template()
    cut = tuple(bond for bond in template.bonds if bond.pair != frozenset({"N", "CA"}))
    result = check_valence(_unchecked(template, bonds=cut), valence_judged_by=LIBRARY)
    assert result.status is Status.FAIL
    assert "2 morceaux séparés" in result.message
    assert "H1, H2, N" in result.message


def test_a_bond_declared_twice_fails_the_valence_check() -> None:
    template = _template()
    doubled = (*template.bonds, TemplateBond("CA", "N", BondOrder.SINGLE))
    result = check_valence(_unchecked(template, bonds=doubled), valence_judged_by=LIBRARY)
    assert result.status is Status.FAIL
    assert "liaison déclarée deux fois (CA–N)" in result.message


def test_the_valence_message_lists_every_problem_at_once() -> None:
    """Un contrôle ne s'arrête pas au premier écart : il les nomme tous."""
    template = _template()
    cut = tuple(bond for bond in template.bonds if bond.pair != frozenset({"N", "CA"}))
    broken = _unchecked(
        template,
        atoms=(*template.atoms, TemplateAtom("CB", "C")),
        bonds=(*cut, TemplateBond("CA", "C", BondOrder.SINGLE)),
    )
    result = check_valence(broken, valence_judged_by=LIBRARY)
    assert result.status is Status.FAIL
    assert "atome sans liaison (CB)" in result.message
    assert "liaison déclarée deux fois (C–CA)" in result.message
    assert "morceaux séparés" in result.message
