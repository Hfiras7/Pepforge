"""Contrôles de la sortie de `StructureInputStage` (module 4, étapes M4.1 et M4.2b).

Ces contrôles vivent dans `pipeline` et non dans `checks` : ils lisent les statuts
géométriques de `pepforge.io` (`not_assessable`), que `checks` n'a pas le droit
d'importer. La matrice de dépendances reste inchangée (arbitrage Q-M4-2 de Firas,
2 décembre 2026). Le résultat produit est un `CheckResult` ordinaire, que
`pepforge.checks.levels.audit` pèse selon le niveau demandé.

Règle (arbitrage Q-M4-3) : une jonction dont une mesure n'a aucune référence publiée
(HYP, MSE, N-méthylés, aza-β³) n'est jamais déclarée réussie. Le contrôle rend
« non vérifié » ; l'audit en fait un échec à partir du niveau 2, sauf décision
explicite et justifiée dans `structure_selection.accept_not_assessable`. Les groupes
terminaux (`terminal_cap`) ne sont pas concernés : ils relèvent du contrôle des
extrémités (`structure.terminal_caps`).

M4.2b (conception acceptée par Firas le 3 décembre 2026, Q-M42b-1 à 9) ajoute les contrôles
de structure du niveau 0 : conformations alternatives résolues, atomes lourds manquants,
groupes terminaux jugés sur leurs atomes, chiralité, hydrogènes et chevauchements
intrachaîne. Les atomes et les centres R/S viennent du CCD versionné
(`pepforge.residues.ccd`), la connectivité des critères covalents sourcés
(`covalent_geometry.yaml`) et des jonctions de l'extraction : aucun seuil nouveau.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from itertools import permutations
from typing import Any

from pepforge.build.aza import expected_aza_hydrogens
from pepforge.build.overlaps import steric_overlaps
from pepforge.checks.base import Check, CheckResult, Status
from pepforge.checks.levels import AWAITING_STEP_DETAIL, UNDECIDED_DETAIL
from pepforge.core.peptide import Peptide
from pepforge.core.residue_template import ResidueTemplate
from pepforge.core.structure import Atom
from pepforge.exceptions import (
    PepForgeError,
    ReferenceDataError,
    RefusalCategory,
    SelectionRefusedError,
    StructureError,
)
from pepforge.io.junction_geometry import BackboneKind
from pepforge.io.peptide_extraction import (
    STRUCTURE_RESIDUES,
    ComponentCategory,
    ExtractionResult,
    Junction,
    JunctionCategory,
)
from pepforge.pipeline.stage import StageContext, run_stage
from pepforge.pipeline.stages import (
    HydrogenOutput,
    SelectedExtractionRefusedError,
    StructureInput,
    StructureInputStage,
    unassessed_junctions,
)
from pepforge.residues.ccd import CcdComponent, CcdTable, load_ccd_components
from pepforge.residues.hydrogens import (
    Placement,
    expected_hydrogens,
    load_ccd_geometry,
    load_hydrogen_rules,
)
from pepforge.residues.structure_components import (
    CovalentCriteria,
    StructureComponents,
    load_covalent_criteria,
    load_structure_components,
)

JUNCTION_ASSESSMENT = "structure.junction_assessment"
_ITEM = "structure.junction_geometry"

JUDGING_STEPS: dict[BackboneKind, str] = {
    BackboneKind.ALPHA_DECLARED_IMIDE: (
        "aucune étape : pas de référence publiée (HYP), décision explicite seulement"
    ),
    BackboneKind.UNKNOWN: (
        "résidu non standard : 11D s'il s'agit d'un aza-β³ (dérivation quantique ; reconnu "
        "par la bibliothèque à l'étape 11), sinon aucune étape (MSE, N-méthylés, "
        "D-acides aminés, autres résidus modifiés) : décision explicite seulement"
    ),
}
"""Étape capable de juger une jonction non jugée, selon le squelette des résidus qui la
privent de référence (arbitrage de Firas du 3 décembre 2026). Le squelette est lu dans la
bibliothèque, jamais deviné d'après le nom : tant que la bibliothèque aza-β³ n'existe pas
(étape 11), un aza-β³ n'est pas distinguable des autres résidus non standards, d'où une
seule entrée `UNKNOWN` qui nomme les deux cas."""

STANDARD_BACKBONE_STEP = (
    "aucune étape : squelette standard sans référence publiée pour cette mesure "
    "(par exemple ω tordu devant PRO, références séparées trans et cis), "
    "décision explicite seulement"
)
"""Cas d'une jonction non jugée entre deux squelettes standards : l'étape A ne donne
aucune référence pour une mesure d'une jonction tordue quand la classe n'a que des
références séparées trans et cis (`structure_geometry.yaml`)."""


def judging_step(junction: Junction) -> str:
    """Étape capable de juger une jonction `not_assessable` (texte de `JUDGING_STEPS`)."""
    geometry = junction.geometry
    kinds = () if geometry is None else geometry.backbone
    steps = [JUDGING_STEPS[kind] for kind in kinds if kind in JUDGING_STEPS]
    if not steps:
        return STANDARD_BACKBONE_STEP
    return " / ".join(dict.fromkeys(steps))


def assess_junctions(junctions: Iterable[Junction], accepted: Mapping[str, str]) -> CheckResult:
    """Résultat de `structure.junction_assessment` pour des jonctions et des décisions.

    `PASS` si chaque jonction est jugée ; sinon `NOT_VERIFIED`, avec les jonctions non
    jugées, celles qui ont une décision (et sa justification) et celles qui n'en ont pas.
    """
    junctions = list(junctions)
    unassessed = unassessed_junctions(junctions)
    if not unassessed:
        return CheckResult(
            JUNCTION_ASSESSMENT,
            Status.PASS,
            "chaque jonction est jugée contre une référence publiée",
            checklist_item=_ITEM,
        )
    decided = [label for label in unassessed if label in accepted]
    undecided = [label for label in unassessed if label not in accepted]
    details = {
        "non_jugées": "; ".join(unassessed),
        "acceptées_par_décision": "; ".join(decided),
        UNDECIDED_DETAIL: "; ".join(undecided),
    }
    details.update({f"justification {label}": accepted[label] for label in decided})
    by_label = {junction.label(): junction for junction in junctions}
    details.update({f"jugeable par {label}": judging_step(by_label[label]) for label in unassessed})
    return CheckResult(
        JUNCTION_ASSESSMENT,
        Status.NOT_VERIFIED,
        f"{len(unassessed)} jonction(s) sans référence publiée, non vérifiée(s) : "
        + ", ".join(unassessed)
        + (f" ; décision explicite pour {len(decided)}" if decided else "")
        + " ; étape capable de les juger : "
        + " ; ".join(f"{label} → {details[f'jugeable par {label}']}" for label in unassessed),
        checklist_item=_ITEM,
        details=details,
    )


def _junction_assessment(output: StructureInput) -> CheckResult:
    junctions = (j for result in output.results.values() for j in result.report.junctions)
    return assess_junctions(junctions, output.accepted_not_assessable)


# --- M4.2b : identifiants et items de la checklist 04 ---------------------------------------

ALTLOCS_RESOLVED = "structure.altlocs_resolved"
MISSING_HEAVY_ATOMS = "structure.missing_heavy_atoms"
TERMINAL_CAPS = "structure.terminal_caps"
CHIRALITY = "structure.chirality"
HYDROGENS = "structure.hydrogens"
CLASHES_INTRACHAIN = "structure.clashes_intrachain"

_ALTLOCS_ITEM = "structure.altlocs"
_MISSING_ITEM = "structure.missing_atoms"
_TERMINI_ITEM = "structure.termini"
_STEREO_ITEM = "structure.stereochemistry"
_HYDROGENS_ITEM = "structure.hydrogens_ph"
_CLASHES_ITEM = "structure.clashes"

HYDROGEN = "H"
"""Symbole de l'hydrogène ; le deutérium (`D`) est traité comme un hydrogène par `_is_heavy`
et compté avec lui dans `structure.hydrogens`."""

_ALTLOC_OPEN_CATEGORIES = frozenset({RefusalCategory.UNRESOLVED, RefusalCategory.OUTPUT_UNRESOLVED})
"""Catégories de refus de B qui sont un altloc ouvert (Q-M42b-1) ; toute autre catégorie
rend le contrôle « non exécuté », avec sa cause."""


def _is_heavy(atom: Atom) -> bool:
    return atom.element.upper() not in (HYDROGEN, "D")


def _join(items: Iterable[str]) -> str:
    return "; ".join(items)


# --- structure.altlocs_resolved -------------------------------------------------------------


def altlocs_resolved(atoms: Iterable[Atom], chains: Sequence[str]) -> CheckResult:
    """Relecture indépendante de la sortie de B : aucun indicateur d'altloc ni atome en double
    dans les chaînes sélectionnées. Les altlocs des autres chaînes sont rapportés, sans échec
    (Q-M4-7)."""
    selected = set(chains)
    open_atoms: list[str] = []
    duplicates: list[str] = []
    outside: list[str] = []
    seen: set[tuple[Any, str]] = set()
    for atom in atoms:
        label = f"{atom.residue_id.label()}:{atom.name}"
        if atom.chain_id not in selected:
            if atom.alt_loc and atom.residue_id.label() not in outside:
                outside.append(atom.residue_id.label())
            continue
        if atom.alt_loc:
            open_atoms.append(f"{label}[{atom.alt_loc}]")
        identity = (atom.residue_id, atom.name)
        if identity in seen:
            duplicates.append(label)
        seen.add(identity)
    details = {
        "chaînes_sélectionnées": ", ".join(chains),
        "altlocs_hors_sélection": _join(outside),
    }
    if open_atoms or duplicates:
        return CheckResult(
            ALTLOCS_RESOLVED,
            Status.FAIL,
            f"altloc ouvert dans les chaînes sélectionnées : {len(open_atoms)} atome(s) à "
            f"indicateur d'altloc, {len(duplicates)} atome(s) en double",
            checklist_item=_ALTLOCS_ITEM,
            details={
                **details,
                "altlocs_ouverts": _join(open_atoms),
                "doublons": _join(duplicates),
            },
        )
    return CheckResult(
        ALTLOCS_RESOLVED,
        Status.PASS,
        "aucun altloc ouvert ni atome en double dans les chaînes sélectionnées"
        + (f" ; {len(outside)} résidu(s) à altloc hors sélection, non jugé(s)" if outside else ""),
        checklist_item=_ALTLOCS_ITEM,
        details=details,
    )


def refusal_result(error: SelectionRefusedError) -> CheckResult:
    """Traduit un refus de l'étape B en résultat de `structure.altlocs_resolved`, d'après la
    catégorie typée de chaque motif, jamais d'après le texte (Q-M42b-1).

    `non_résolu` ou `sortie_non_résolue` : `FAIL` « altloc ouvert ». Toute autre catégorie :
    `FAIL` « non exécuté », avec la cause recopiée. Jamais `PASS`, jamais « non vérifié ».
    """
    categories = tuple(dict.fromkeys(c.value for c in error.categories))
    details = {
        "catégories_du_refus": ", ".join(categories),
        "motifs_du_refus": _join(error.reasons),
    }
    if _ALTLOC_OPEN_CATEGORIES & set(error.categories):
        return CheckResult(
            ALTLOCS_RESOLVED,
            Status.FAIL,
            "altloc ouvert : sélection refusée par l'étape B ("
            + ", ".join(categories)
            + ") : "
            + " ; ".join(error.reasons),
            checklist_item=_ALTLOCS_ITEM,
            details=details,
        )
    return CheckResult(
        ALTLOCS_RESOLVED,
        Status.FAIL,
        "non exécuté : sélection refusée par l'étape B avant toute sortie ("
        + ", ".join(categories)
        + ") : "
        + " ; ".join(error.reasons),
        checklist_item=_ALTLOCS_ITEM,
        details=details,
    )


def run_structure_input(
    data: Any,
    context: StageContext,
    stage: StructureInputStage | None = None,
    checks: Sequence[Check[StructureInput]] | None = None,
) -> StructureInput:
    """`run_stage` de `StructureInputStage` avec `STRUCTURE_INPUT_CHECKS`, qui ne perd jamais
    un refus de B : le refus est traduit en résultat de `structure.altlocs_resolved`
    (`refusal_result`), inscrit dans `context.check_results` et au journal, puis relevé.

    Un refus d'extraction **après** une sélection réussie (`SelectedExtractionRefusedError`)
    ne perd pas non plus le jugement de la sélection : `structure.altlocs_resolved` est
    exécuté sur la structure sélectionnée, inscrit de même, puis le refus d'extraction est
    relevé tel quel (M4.4, carte de Firas du 3 décembre 2026, 13 h 55 UTC). Les autres
    contrôles, qui jugent le peptide extrait, ne sont pas exécutés."""
    stage = stage or StructureInputStage()
    checks = STRUCTURE_INPUT_CHECKS if checks is None else checks
    try:
        return run_stage(stage, data, context, checks)
    except SelectedExtractionRefusedError as error:
        if ALTLOCS_RESOLVED not in {check.check_id for check in checks}:
            raise
        result = altlocs_resolved(error.atoms, error.chains)
        context.check_results[stage.name] = [result]
        context.journal.record(
            "structure_extraction_refused_check",
            "refus d'extraction après une sélection réussie : la sélection reste jugée",
            check_id=result.check_id,
            status=result.status.value,
        )
        raise
    except SelectionRefusedError as error:
        if ALTLOCS_RESOLVED not in {check.check_id for check in checks}:
            raise
        result = refusal_result(error)
        context.check_results[stage.name] = [result]
        context.journal.record(
            "structure_selection_refused_check",
            "refus de la sélection traduit en résultat de contrôle (catégorie typée)",
            check_id=result.check_id,
            status=result.status.value,
            categories=[c.value for c in error.categories],
        )
        raise


# --- Résidus jugés : ceux du squelette des chaînes sélectionnées ----------------------------


@dataclass(frozen=True)
class ObservedResidue:
    """Résidu du squelette lu dans la structure sélectionnée : étiquette, nom, atomes."""

    label: str
    name: str
    atoms: tuple[Atom, ...]

    def by_name(self) -> dict[str, Atom]:
        return {atom.name: atom for atom in self.atoms}


def observed_residues(atoms: Iterable[Atom], labels: Sequence[str]) -> list[ObservedResidue]:
    """Résidus `labels` (ordre du rapport d'extraction), avec leurs atomes."""
    grouped: dict[str, list[Atom]] = {label: [] for label in labels}
    names: dict[str, str] = {}
    for atom in atoms:
        label = atom.residue_id.label()
        if label in grouped:
            grouped[label].append(atom)
            names[label] = atom.residue_name
    return [ObservedResidue(label, names.get(label, ""), tuple(grouped[label])) for label in labels]


def _chain_residues(output: StructureInput) -> dict[str, list[ObservedResidue]]:
    """Chaîne sélectionnée → résidus du squelette (groupes terminaux compris)."""
    return {
        chain: observed_residues(output.structure.atoms, result.report.residues)
        for chain, result in output.results.items()
    }


# --- structure.missing_heavy_atoms ------------------------------------------------------------


def missing_heavy_atoms(
    residues: Iterable[ObservedResidue],
    table: CcdTable | None = None,
    caps: frozenset[str] | None = None,
) -> CheckResult:
    """Atomes lourds du CCD versionné, hors atomes partants, absents d'un résidu.

    `FAIL` si un atome manque ; sinon `NOT_VERIFIED` si un résidu est absent du CCD versionné
    (N-méthylés, autres composants), avec leur liste ; sinon `PASS`. Les atomes en trop ne
    sont pas jugés ici, ni OXT (atome partant, reconstruit à l'étape 5).

    Les groupes terminaux (`caps`, par défaut ceux de `structure_components.yaml`) ne sont pas
    jugés ici par nom d'atome : leurs atomes lourds et leurs liaisons relèvent de
    `structure.terminal_caps`, qui ne lit jamais les noms (un méthyle de NME nommé `CH3` par
    un moteur reste le `C` du CCD). Ils sont nommés dans les détails.
    """
    table = table or load_ccd_components()
    if caps is None:
        components = load_structure_components()
        caps = frozenset(components.n_terminal_caps) | frozenset(components.c_terminal_caps)
    missing: list[str] = []
    unknown: list[str] = []
    deferred: list[str] = []
    judged = 0
    for residue in residues:
        if residue.name.upper() in caps:
            deferred.append(residue.label)
            continue
        component = table.get(residue.name)
        if component is None:
            unknown.append(f"{residue.label} ({residue.name})")
            continue
        judged += 1
        present = set(residue.by_name())
        absent = [name for name in component.heavy_atoms if name not in present]
        if absent:
            missing.append(f"{residue.label}: {', '.join(absent)}")
    details = {
        "résidus_jugés": str(judged),
        "atomes_manquants": _join(missing),
        "hors_ccd_versionné": _join(unknown),
        "groupes_terminaux_jugés_par_terminal_caps": _join(deferred),
        "source": table.source,
    }
    if missing:
        return CheckResult(
            MISSING_HEAVY_ATOMS,
            Status.FAIL,
            f"{len(missing)} résidu(s) incomplet(s) d'après le CCD : " + _join(missing),
            checklist_item=_MISSING_ITEM,
            details=details,
        )
    if unknown:
        return CheckResult(
            MISSING_HEAVY_ATOMS,
            Status.NOT_VERIFIED,
            f"{len(unknown)} résidu(s) absent(s) du CCD versionné, non vérifié(s) : "
            + _join(unknown),
            checklist_item=_MISSING_ITEM,
            details=details,
        )
    return CheckResult(
        MISSING_HEAVY_ATOMS,
        Status.PASS,
        f"aucun atome lourd manquant ({judged} résidu(s) jugé(s) contre le CCD versionné)",
        checklist_item=_MISSING_ITEM,
        details=details,
    )


def _missing_heavy_atoms(output: StructureInput) -> CheckResult:
    residues = [r for chain in _chain_residues(output).values() for r in chain]
    return missing_heavy_atoms(residues)


# --- structure.chirality ----------------------------------------------------------------------


def signed_volume(
    center: Atom | tuple[float, float, float],
    a: Atom | tuple[float, float, float],
    b: Atom | tuple[float, float, float],
    d: Atom | tuple[float, float, float],
) -> float:
    """Volume orienté `(a - c) · ((b - c) × (d - c))`, méthode de la mesure M4.0."""

    def xyz(p: Atom | tuple[float, float, float]) -> tuple[float, float, float]:
        return (p.x, p.y, p.z) if isinstance(p, Atom) else p

    c = xyz(center)
    u, v, w = (tuple(q[i] - c[i] for i in range(3)) for q in (xyz(a), xyz(b), xyz(d)))
    cross = (v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0])
    return sum(u[i] * cross[i] for i in range(3))


def _template_element(template: ResidueTemplate, name: str) -> str:
    """Élément de l'atome `name` du template, par son nom déclaré.

    L'atome existe forcément : `ResidueTemplate` refuse à la construction un centre stéréogène
    posé sur un atome inconnu (`PeptideModelError`). La garde nommée est là pour que, si cet
    invariant changeait, le contrôle le dise au lieu de lever une `StopIteration` nue.
    """
    for atom in template.atoms:
        if atom.name == name:
            return atom.element
    raise StructureError(
        f"ResidueTemplate {template.code} : centre stéréogène sur l'atome {name}, absent de ses "
        "atomes déclarés"
    )


PYRAMIDAL_NITROGEN_NOTE = (
    "l'azote substitué d'un résidu aza est pyramidal (trois substituants et un doublet), donc "
    "formellement stéréogène ; il n'est jamais jugé ici, et sa stabilité configurationnelle est "
    "la barrière d'inversion, mesurée à l'étape 11D"
)
"""Écrit dès qu'un template couvre un résidu, quelle que soit la branche (décision 2 de Firas
du 30 décembre 2026). Ce n'est pas tiré d'un centre déclaré : l'étape 11A **refuse** de déclarer
un centre que RDKit ne perçoit pas, donc le template d'un aza n'en déclare aucun sur son azote."""

NO_REFERENCE_SIGN = (
    "aucun signe de référence : un ResidueTemplate ne porte aucune coordonnée (chimie seule, "
    "étape 11A), donc le signe du volume orienté n'a rien à quoi se comparer ; l'étape 11C le "
    "fournira avec la géométrie MP2 du fragment coiffé"
)
"""Motif du `NOT_VERIFIED` de la troisième branche : un template qui déclare un carbone
stéréogène. Aucun template de l'étape 11B n'est dans ce cas."""

NO_STEREOGENIC_CARBON = (
    "aucun carbone stéréogène déclaré, donc rien à juger ; l'absence est établie en amont et "
    "non supposée ici : `read_fragment` REFUSE un centre perçu et non déclaré (étape 11A)"
)
"""Motif de la deuxième branche, le cas d'`AZAL`. Elle ne fait retomber aucun statut."""


def chirality(
    residues: Iterable[ObservedResidue],
    table: CcdTable | None = None,
    templates: Mapping[str, ResidueTemplate] | None = None,
) -> CheckResult:
    """Signe du volume orienté de chaque centre R/S du CCD, comparé au signe des coordonnées
    idéales (Q-M42b-5 : le signe seul décide ; borne de planéité à déterminer).

    `FAIL` si un centre est inversé ; sinon `NOT_VERIFIED` si un centre n'est pas jugeable
    (centre ou voisin absent, volume nul) ou si un résidu est absent du CCD versionné ;
    sinon `PASS`.

    `templates` (Q-M11B-5 (a), appliquée par la décision 2 de Firas du 30 décembre 2026)
    associe un code de résidu au template déclaré qui le décrit, pour les résidus hors du CCD
    versionné. **Optionnel et valant « aucun template »** : sans lui, le comportement est
    exactement celui d'avant, et tous les appelants existants restent inchangés. Trois branches,
    pour un résidu absent du CCD mais couvert par un template :

    1. il n'est plus rangé dans `hors_ccd_versionné`, donc il ne fait plus retomber le contrôle
       en `NOT_VERIFIED` par défaut ;
    2. si le template ne déclare **aucun carbone stéréogène** — le cas d'`AZAL` — il n'y a rien
       à juger (`NO_STEREOGENIC_CARBON`, qui nomme la garantie de l'étape 11A) ;
    3. s'il en déclare un, le contrôle rend `NOT_VERIFIED` en nommant l'absence de signe de
       référence (`NO_REFERENCE_SIGN`).

    Dans les trois cas, la portée dit que l'azote substitué pyramidal reste non jugé
    (`PYRAMIDAL_NITROGEN_NOTE`).
    """
    table = table or load_ccd_components()
    declared = dict(templates or {})
    inverted: list[str] = []
    unjudged: list[str] = []
    unknown: list[str] = []
    covered: list[str] = []
    without_reference: list[str] = []
    conform = 0
    for residue in residues:
        component = table.get(residue.name)
        if component is None:
            template = declared.get(residue.name)
            if template is None:
                unknown.append(f"{residue.label} ({residue.name})")
                continue
            carbons = [
                center
                for center in template.stereo_centers
                if _template_element(template, center.atom) == "C"
            ]
            if carbons:
                without_reference.extend(f"{residue.label}:{center.atom}" for center in carbons)
            else:
                covered.append(f"{residue.label} ({residue.name})")
            continue
        atoms = residue.by_name()
        for center in component.stereo_centers:
            names = (center.atom, *center.neighbours)
            absent = [n for n in names if n not in atoms]
            where = f"{residue.label}:{center.atom}"
            if absent:
                unjudged.append(f"{where} ({', '.join(absent)} absent(s))")
                continue
            volume = signed_volume(*(atoms[n] for n in names))
            if volume == 0:
                unjudged.append(f"{where} (volume nul, signe indéfini)")
                continue
            if (volume > 0) == (center.ideal_volume_sign > 0):
                conform += 1
            else:
                inverted.append(f"{where} (attendu {center.config} d'après le CCD)")
    details = {
        # Compte des centres jugés (conformes et inversés), pour que le rapport le dise sans
        # relire le texte des autres clés (consigne de Firas du 23 décembre 2026, M10.1).
        "centres_jugés": str(conform + len(inverted)),
        "centres_conformes": str(conform),
        "centres_inversés": _join(inverted),
        "centres_non_jugés": _join(unjudged),
        "hors_ccd_versionné": _join(unknown),
        "couverts_par_un_template": (
            f"{_join(covered)} : {NO_STEREOGENIC_CARBON}" if covered else "aucun"
        ),
        "sans_signe_de_référence": (
            f"{_join(without_reference)} : {NO_REFERENCE_SIGN}" if without_reference else "aucun"
        ),
        "azote_pyramidal": (
            PYRAMIDAL_NITROGEN_NOTE if covered or without_reference else "aucun template déclaré"
        ),
        "borne_de_planéité": "à déterminer (aucune source vérifiée) : le signe seul décide",
        "source": table.source,
    }
    if inverted:
        return CheckResult(
            CHIRALITY,
            Status.FAIL,
            f"{len(inverted)} centre(s) inversé(s) par rapport au CCD : " + _join(inverted),
            checklist_item=_STEREO_ITEM,
            details=details,
        )
    if unjudged or unknown or without_reference:
        return CheckResult(
            CHIRALITY,
            Status.NOT_VERIFIED,
            f"{conform} centre(s) conforme(s) ; non vérifiés : "
            + _join(
                [
                    *unjudged,
                    *(f"{u} hors CCD versionné" for u in unknown),
                    *(f"{c} ({NO_REFERENCE_SIGN})" for c in without_reference),
                ]
            ),
            checklist_item=_STEREO_ITEM,
            details=details,
        )
    return CheckResult(
        CHIRALITY,
        Status.PASS,
        f"{conform} centre(s) chiral(aux) conforme(s) au CCD"
        + (f" ; {_join(covered)} : {NO_STEREOGENIC_CARBON}" if covered else ""),
        checklist_item=_STEREO_ITEM,
        details=details,
    )


def _chirality(output: StructureInput) -> CheckResult:
    residues = [r for chain in _chain_residues(output).values() for r in chain]
    return chirality(residues)


# --- structure.terminal_caps ------------------------------------------------------------------


N_SIDE = "N"
C_SIDE = "C"

_LINK_ATOM = {N_SIDE: "C", C_SIDE: "N"}
"""Atome du groupe terminal mesuré par la jonction de l'extraction : la jonction est toujours
C(i)–N(i+1), donc le C carbonyle d'un groupe N-terminal et le N d'un groupe C-terminal. C'est
la définition de la liaison peptidique, pas un paramètre."""

_BONDED_CATEGORIES = (JunctionCategory.CONTINUOUS, JunctionCategory.NUMBERING_DISCONTINUITY)
"""Catégories de jonction où la liaison C–N est présente (étape C)."""


MAX_CAP_PERMUTATIONS = 40320
"""Borne de calcul (8!), pas un paramètre scientifique : au-delà, la correspondance par
permutations n'est pas tentée (ACE, NH2 et NME en demandent au plus 2)."""


class CapTooLargeError(PepForgeError):
    """Groupe terminal trop grand pour la correspondance par permutations."""


@dataclass(frozen=True)
class CapJudgement:
    """Jugement d'une extrémité : statut, message, et le groupe jugé."""

    status: Status
    message: str


def _bonded(first: Atom, second: Atom, criteria: CovalentCriteria) -> bool:
    distance = math.dist((first.x, first.y, first.z), (second.x, second.y, second.z))
    return criteria.min_distance <= distance <= criteria.max_distance(first.element, second.element)


def heavy_atoms_match(
    atoms: Sequence[Atom], component: CcdComponent, criteria: CovalentCriteria
) -> dict[str, str] | None:
    """Correspondance atome observé → atome du CCD qui conserve les éléments et les liaisons
    (liaisons observées par les critères covalents sourcés), ou `None` s'il n'y en a aucune.
    Les noms observés ne servent jamais : seuls les éléments et la connectivité décident.
    Au-delà de `MAX_CAP_PERMUTATIONS` correspondances entre atomes d'un même élément,
    `CapTooLargeError` est levée plutôt qu'un calcul sans fin."""
    heavy = [a for a in atoms if _is_heavy(a)]
    reference = list(component.heavy_atoms)
    if len(heavy) != len(reference):
        return None
    if sorted(a.element.upper() for a in heavy) != sorted(component.heavy_atoms.values()):
        return None
    elements = list(component.heavy_atoms.values())
    candidates = math.prod(math.factorial(elements.count(e)) for e in set(elements))
    if candidates > MAX_CAP_PERMUTATIONS:
        raise CapTooLargeError(
            f"groupe terminal {component.comp_id} : {candidates} correspondances à essayer "
            f"(plus de {MAX_CAP_PERMUTATIONS}) ; correspondance par graphe à implémenter"
        )
    expected = {frozenset(bond) for bond in component.heavy_bonds}
    for order in permutations(reference):
        if any(
            a.element.upper() != component.heavy_atoms[n] for a, n in zip(heavy, order, strict=True)
        ):
            continue
        observed = {
            frozenset((order[i], order[j]))
            for i in range(len(heavy))
            for j in range(i + 1, len(heavy))
            if _bonded(heavy[i], heavy[j], criteria)
        }
        if observed == expected:
            return {a.name: n for a, n in zip(heavy, order, strict=True)}
    return None


def judge_cap(
    side: str,
    declared_component: CcdComponent,
    residue: ObservedResidue,
    junction: Junction | None,
    criteria: CovalentCriteria,
    *,
    declaration_from_name: bool,
) -> CapJudgement:
    """Juge un groupe terminal déclaré sur ses atomes lourds et sa liaison au résidu voisin.

    Règle (Q-M42b-2, Q-M42b-3) : atomes lourds et liaisons du composant du CCD (NH2 : un N ;
    NME : N–C ; ACE : C, O, CH3, le C lié à O et à CH3), et l'atome de liaison du groupe
    (`_LINK_ATOM`) lié au résidu voisin par la jonction de l'extraction. Atomes non conformes :
    `FAIL`, quel que soit le nom. Atomes conformes mais nom différent du composant déclaré :
    `FAIL` si la déclaration vient du nom (voie structure 3D), `WARN` sinon.
    """
    what = f"extrémité {side} déclarée {declared_component.comp_id} ({residue.label})"
    try:
        match = heavy_atoms_match(residue.atoms, declared_component, criteria)
    except CapTooLargeError as exc:
        return CapJudgement(Status.FAIL, f"{what} : non jugé, {exc}")
    if match is None:
        found = sorted(f"{a.name}({a.element})" for a in residue.atoms if _is_heavy(a))
        expected = ", ".join(f"{n}({e})" for n, e in declared_component.heavy_atoms.items())
        return CapJudgement(
            Status.FAIL,
            f"{what} : atomes lourds {', '.join(found) or 'aucun'} non conformes au CCD "
            f"({expected} et leurs liaisons)",
        )
    link = _LINK_ATOM[side]
    linked_atom = next((obs for obs, ref in match.items() if ref == link), None)
    if junction is None or junction.category not in _BONDED_CATEGORIES:
        state = "absente" if junction is None else junction.category.value
        return CapJudgement(
            Status.FAIL, f"{what} : aucune liaison au résidu voisin (jonction {state})"
        )
    if linked_atom != link:
        # La jonction a mesuré l'atome nommé `link` du groupe ; celui-ci doit être l'atome de
        # liaison du CCD, sinon la liaison mesurée n'est pas celle du groupe déclaré.
        return CapJudgement(
            Status.FAIL,
            f"{what} : la jonction mesure l'atome {link} du groupe, qui n'est pas l'atome de "
            f"liaison {link} du CCD (correspondance : {match})",
        )
    if residue.name.upper() != declared_component.comp_id:
        status = Status.FAIL if declaration_from_name else Status.WARN
        return CapJudgement(
            status,
            f"{what} : atomes conformes, mais nom {residue.name} discordant"
            + (" (déclaration tirée du nom : échec)" if declaration_from_name else ""),
        )
    return CapJudgement(Status.PASS, f"{what} : atomes lourds et liaison conformes")


def cap_components(components: StructureComponents) -> dict[str, str]:
    """Clé d'extrémité (`termini.yaml`) → composant du CCD qui la porte."""
    caps = {key: name for name, key in components.n_terminal_caps.items()}
    caps.update({key: name for name, key in components.c_terminal_caps.items()})
    return caps


def _peptide_ends(
    peptide: Peptide, result: ExtractionResult
) -> list[tuple[str, str, str | None, Junction | None]]:
    """Pour chaque extrémité : côté, clé déclarée, étiquette du groupe terminal adjacent
    (composant `terminal_cap` du rapport) et jonction entre ce groupe et le peptide."""
    labels = list(result.report.residues)
    body = peptide.metadata[STRUCTURE_RESIDUES].split(",")
    caps = {
        c.residue for c in result.report.components if c.category is ComponentCategory.TERMINAL_CAP
    }
    junctions = {(j.before, j.after): j for j in result.report.junctions}
    first, last = labels.index(body[0]), labels.index(body[-1])
    n_cap = labels[first - 1] if first > 0 and labels[first - 1] in caps else None
    c_cap = labels[last + 1] if last + 1 < len(labels) and labels[last + 1] in caps else None
    return [
        (
            N_SIDE,
            peptide.n_terminus.key,
            n_cap,
            junctions.get((n_cap, body[0])) if n_cap else None,
        ),
        (
            C_SIDE,
            peptide.c_terminus.key,
            c_cap,
            junctions.get((body[-1], c_cap)) if c_cap else None,
        ),
    ]


def terminal_caps(
    output: StructureInput,
    table: CcdTable | None = None,
    components: StructureComponents | None = None,
    criteria: CovalentCriteria | None = None,
) -> CheckResult:
    """Chaque extrémité déclarée du `Peptide`, jugée sur les atomes de son groupe terminal.

    Voie structure 3D : la déclaration est tirée du nom du résidu (`structure_components`),
    donc une discordance est un `FAIL` (Q-M42b-2). Une extrémité non observée est rapportée
    sans jugement (`NOT_VERIFIED`) ; une extrémité libre n'a pas de groupe à juger (OXT et
    hydrogènes de l'amine relèvent de l'étape 5).
    """
    ends: list[PeptideEnds] = []
    for result in output.results.values():
        for peptide in result.peptides:
            body = peptide.metadata[STRUCTURE_RESIDUES].split(",")
            where = f"{body[0]}…{body[-1]}"
            ends.append(PeptideEnds(peptide, where, _peptide_ends(peptide, result)))
    return judge_peptide_ends(
        output.structure.atoms,
        ends,
        table=table,
        components=components,
        criteria=criteria,
        declaration_from_name=True,
    )


@dataclass(frozen=True)
class PeptideEnds:
    """Extrémités d'un peptide à juger : le peptide, où il est, et une entrée par extrémité.

    `ends` porte, par extrémité : le côté (`N_SIDE`, `C_SIDE`), la clé d'extrémité déclarée,
    l'étiquette du groupe terminal adjacent s'il y en a un, et la jonction mesurée entre ce
    groupe et le peptide.
    """

    peptide: Peptide
    where: str
    ends: Sequence[tuple[str, str, str | None, Junction | None]]


def judge_peptide_ends(
    atoms: Sequence[Atom],
    peptides: Sequence[PeptideEnds],
    *,
    table: CcdTable | None = None,
    components: StructureComponents | None = None,
    criteria: CovalentCriteria | None = None,
    declaration_from_name: bool,
) -> CheckResult:
    """Cœur de `structure.terminal_caps`, commun aux deux voies d'entrée (étape 10, M10.1).

    La voie structure 3D (`terminal_caps`) tire la déclaration du nom du résidu, donc une
    discordance y est un `FAIL` ; la voie séquence la tire du `Peptide`, une autre source, donc
    une discordance y est un avertissement (règle de `judge_cap`, Q-M42b-2). Le jugement
    lui-même — atomes lourds du CCD versionné, liaisons du composant, atome de liaison lié au
    résidu voisin — est le même, et la façon d'obtenir les extrémités est la seule différence.
    """
    table = table or load_ccd_components()
    components = components or load_structure_components()
    criteria = criteria or load_covalent_criteria()
    by_key = cap_components(components)
    judged: list[CapJudgement] = []
    unobserved: list[str] = []
    free: list[str] = []
    for entry in peptides:
        where = entry.where
        for side, key, cap, junction in entry.ends:
            if not peptide_terminus_is_chemical(entry.peptide, side):
                unobserved.append(f"extrémité {side} de {where} non observée")
                continue
            if key not in by_key:
                if cap is not None:
                    judged.append(
                        CapJudgement(
                            Status.FAIL,
                            f"extrémité {side} de {where} déclarée {key}, mais groupe "
                            f"terminal {cap} présent",
                        )
                    )
                else:
                    free.append(f"extrémité {side} de {where} : {key}")
                continue
            component = table.get(by_key[key])
            if component is None or cap is None:
                judged.append(
                    CapJudgement(
                        Status.FAIL,
                        f"extrémité {side} de {where} déclarée {key} : "
                        + (
                            "aucun groupe terminal adjacent"
                            if cap is None
                            else f"composant {by_key[key]} absent du CCD versionné"
                        ),
                    )
                )
                continue
            (residue,) = observed_residues(atoms, [cap])
            judged.append(
                judge_cap(
                    side,
                    component,
                    residue,
                    junction,
                    criteria,
                    declaration_from_name=declaration_from_name,
                )
            )
    return cap_result(judged, unobserved, free)


def peptide_terminus_is_chemical(peptide: Peptide, side: str) -> bool:
    """Faux pour une extrémité non chimique (`unobserved`) : rien à juger sur ses atomes."""
    terminus = peptide.n_terminus if side == N_SIDE else peptide.c_terminus
    return terminus.chemical


def cap_result(
    judged: Sequence[CapJudgement], unobserved: Sequence[str], free: Sequence[str]
) -> CheckResult:
    """Résultat de `structure.terminal_caps` : le pire des jugements (FAIL, puis non vérifié
    pour une extrémité non observée, puis WARN), jamais un réussi par défaut."""
    failed = [j.message for j in judged if j.status is Status.FAIL]
    warned = [j.message for j in judged if j.status is Status.WARN]
    passed = [j.message for j in judged if j.status is Status.PASS]
    details = {
        # Compte des groupes terminaux jugés : zéro pour un peptide aux deux extrémités libres,
        # dont le `PASS` ne juge alors aucun groupe et que le rapport écrit comme tel
        # (consigne de Firas du 23 décembre 2026, M10.1).
        "groupes_jugés": str(len(judged)),
        "échecs": _join(failed),
        "avertissements": _join(warned),
        "conformes": _join(passed),
        "non_observées": _join(unobserved),
        "extrémités_libres": _join(free),
    }
    if failed:
        status, message = Status.FAIL, _join(failed)
    elif unobserved:
        status, message = Status.NOT_VERIFIED, _join(unobserved) + " : aucun groupe à juger"
    elif warned:
        status, message = Status.WARN, _join(warned)
    elif passed or free:
        status = Status.PASS
        parts = (
            [f"{len(passed)} groupe(s) terminal(aux) conforme(s) à la déclaration"]
            if passed
            else []
        )
        if free:
            parts.append(f"{len(free)} extrémité(s) libre(s), sans groupe terminal à juger")
        message = " ; ".join(parts)
    else:
        status, message = Status.FAIL, "aucune extrémité jugée"
    return CheckResult(
        TERMINAL_CAPS, status, message, checklist_item=_TERMINI_ITEM, details=details
    )


# --- Contrôles en attente de l'étape 5 ------------------------------------------------------


def _hydrogens(output: StructureInput) -> CheckResult:
    """Non vérifié avant l'étape 5 (Q-M4-8) : la correspondance entre les noms d'hydrogènes et
    un état de protonation du module 2 appartient à l'étape 5."""
    counts = {
        chain: sum(1 for a in output.structure.atoms if a.chain_id == chain and not _is_heavy(a))
        for chain in output.results
    }
    return CheckResult(
        HYDROGENS,
        Status.NOT_VERIFIED,
        "hydrogènes non jugés avant l'étape 5 (cohérence avec l'état de protonation au pH "
        "retenu) ; " + ", ".join(f"chaîne {c} : {n} hydrogène(s) lu(s)" for c, n in counts.items()),
        checklist_item=_HYDROGENS_ITEM,
        details={
            AWAITING_STEP_DETAIL: "5",
            **{f"hydrogènes {c}": str(n) for c, n in counts.items()},
        },
    )


def _clashes_intrachain(output: StructureInput) -> CheckResult:
    """Non vérifié sans l'étape des hydrogènes : les chevauchements se mesurent sur une
    structure à hydrogènes explicites, placés selon la protonation du module 2. Ils sont jugés
    par `HydrogenStage` (`HYDROGEN_CHECKS`, M5.3) ; sans cette étape, le résultat reste
    « non vérifié », jamais réussi."""
    return CheckResult(
        CLASHES_INTRACHAIN,
        Status.NOT_VERIFIED,
        "chevauchements intrachaîne non jugés sans l'étape des hydrogènes : ils se mesurent "
        "avec des hydrogènes explicites placés selon la protonation du module 2 "
        "(HydrogenStage, étape 5, M5.3)",
        checklist_item=_CLASHES_ITEM,
        details={
            AWAITING_STEP_DETAIL: "5",
            "chaînes": ", ".join(output.results),
        },
    )


def _altlocs_resolved(output: StructureInput) -> CheckResult:
    return altlocs_resolved(output.structure.atoms, tuple(output.results))


STRUCTURE_INPUT_CHECKS: tuple[Check[StructureInput], ...] = (
    Check(
        JUNCTION_ASSESSMENT,
        "chaque jonction jugée contre une référence publiée (non vérifiée sinon)",
        _junction_assessment,
        checklist_item=_ITEM,
    ),
    Check(
        ALTLOCS_RESOLVED,
        "aucun altloc ouvert ni atome en double dans les chaînes sélectionnées",
        _altlocs_resolved,
        checklist_item=_ALTLOCS_ITEM,
    ),
    Check(
        MISSING_HEAVY_ATOMS,
        "atomes lourds du CCD versionné présents, hors atomes partants",
        _missing_heavy_atoms,
        checklist_item=_MISSING_ITEM,
    ),
    Check(
        TERMINAL_CAPS,
        "groupes terminaux jugés sur leurs atomes lourds et leur liaison",
        terminal_caps,
        checklist_item=_TERMINI_ITEM,
    ),
    Check(
        CHIRALITY,
        "centres R/S conformes au CCD (signe du volume orienté)",
        _chirality,
        checklist_item=_STEREO_ITEM,
    ),
    Check(
        HYDROGENS,
        "hydrogènes cohérents avec le pH retenu (non vérifié avant l'étape 5)",
        _hydrogens,
        checklist_item=_HYDROGENS_ITEM,
    ),
    Check(
        CLASHES_INTRACHAIN,
        "aucun chevauchement intrachaîne (non vérifié sans l'étape des hydrogènes)",
        _clashes_intrachain,
        checklist_item=_CLASHES_ITEM,
    ),
)
"""Contrôles à passer à `run_stage` avec `StructureInputStage` (ou `run_structure_input`)."""


STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS: tuple[Check[StructureInput], ...] = tuple(
    check
    for check in STRUCTURE_INPUT_CHECKS
    if check.check_id not in (HYDROGENS, CLASHES_INTRACHAIN)
)
"""Contrôles de `StructureInputStage` quand l'étape des hydrogènes suit (module 5, M5.1 et
M5.3) : `structure.hydrogens` et `structure.clashes_intrachain` sont alors jugés par
`HydrogenStage` (`HYDROGEN_CHECKS`), et un seul résultat est produit pour chacun (l'audit
refuse deux résultats pour un même contrôle). Sans étape des hydrogènes,
`STRUCTURE_INPUT_CHECKS` garde les deux résultats « non vérifié »."""

BOND_TOLERANCE = 1e-3
"""Écart toléré (Å) entre une liaison X–H et la longueur du jeu « noyau » : tolérance
numérique sur les coordonnées **en mémoire** produites par `HydrogenPlacer` (écart réel
~1e-15), pas un seuil chimique (les longueurs sont imposées). Un fichier écrit à trois
décimales puis relu peut s'écarter de √3·10⁻³ Å par atome : la relecture d'un fichier
produit (étape 7) devra fixer sa propre tolérance, dérivée de la précision d'écriture."""

ROTATING_GROUPS_LIMITATION = (
    "dièdre des groupes qui tournent (CH3, OH, SH, NH3+ de Lys) repris du CCD idéal, sans "
    "optimisation (décision de Firas, Q-M5-1)"
)


def hydrogens(output: HydrogenOutput) -> CheckResult:
    """`structure.hydrogens` (M5.1) : inventaire attendu contre structure produite.

    Pour chaque résidu : hydrogènes attendus pour son rôle et l'état de protonation du
    module 2 (noms), puis chaque liaison X–H relue contre la longueur du jeu « noyau », et
    l'atome lourd le plus proche de chaque H, qui doit être son porteur. `FAIL` au premier
    écart, tous les écarts rapportés.
    """
    rules, ccd = load_hydrogen_rules(), load_ccd_geometry()
    atoms: dict[str, list[Atom]] = {}
    for atom in output.structure.atoms:
        atoms.setdefault(atom.residue_id.label(), []).append(atom)
    heavy_all = [a for a in output.structure.atoms if _is_heavy(a)]
    problems: list[str] = []
    differences: list[str] = []
    total = 0
    for site in output.sites:
        if site.aza is not None:
            # Résidu aza-β³ (étape 11B) : ni ses hydrogènes attendus ni les éléments de leurs
            # porteurs ne sont dans le CCD, qui ne décrira jamais un hydrazide de squelette
            # (mesuré en M11.0). Les deux viennent du template versionné, la seule source qui
            # les porte ; le reste du contrôle — inventaire, longueurs du jeu « noyau », atome
            # lourd le plus proche — est exactement le même.
            expected = expected_aza_hydrogens(site.aza)
            elements = site.aza.elements()
            comp = None
        else:
            expected = expected_hydrogens(site.role, rules, ccd)
            comp = ccd.get(site.role.comp_id)
            if comp is None:
                # Garde nommée, pas un `assert` : `expected_hydrogens` vient de lever pour un
                # composant absent, mais un `assert` disparaît sous `python -O` (décision de
                # Firas du 24 décembre 2026, règle 5).
                raise ReferenceDataError(
                    f"{site.role.comp_id} : composant absent du CCD versionné alors que ses "
                    "hydrogènes attendus ont été établis ; aucun élément de porteur à lire"
                )
            elements = {name: (a.element, a.aromatic) for name, a in comp.atoms.items()}
        residue_atoms = atoms.get(site.label, [])
        repeated = sorted(n for n, c in Counter(a.name for a in residue_atoms).items() if c > 1)
        if repeated:
            problems.append(f"{site.label} : atome(s) en double {', '.join(repeated)}")
        present = {a.name: a for a in residue_atoms if not _is_heavy(a)}
        heavy = {a.name: a for a in residue_atoms if _is_heavy(a)}
        names = [h.name for h in expected]
        missing = [n for n in names if n not in present]
        extra = sorted(set(present) - set(names))
        if missing:
            problems.append(f"{site.label} : hydrogène(s) manquant(s) {', '.join(missing)}")
        if extra:
            problems.append(f"{site.label} : hydrogène(s) en trop {', '.join(extra)}")
        for h in expected:
            hydrogen = present.get(h.name)
            parent = heavy.get(h.parent)
            if hydrogen is None:
                continue
            total += 1
            if parent is None:
                problems.append(f"{site.label}:{h.name} : porteur {h.parent} absent")
                continue
            carrier = elements.get(h.parent)
            if carrier is None:
                problems.append(
                    f"{site.label}:{h.name} : élément du porteur {h.parent} inconnu de la "
                    "source de topologie du résidu"
                )
                continue
            length = rules.length(carrier[0], carrier[1], h.ammonium)
            measured = math.dist(
                (hydrogen.x, hydrogen.y, hydrogen.z), (parent.x, parent.y, parent.z)
            )
            if abs(measured - length) > BOND_TOLERANCE:
                problems.append(
                    f"{site.label}:{h.name}–{h.parent} {measured:.3f} Å, attendu {length:.2f} Å"
                )
            nearest = min(
                heavy_all,
                key=lambda a: math.dist((hydrogen.x, hydrogen.y, hydrogen.z), (a.x, a.y, a.z)),
            )
            if (
                nearest is not parent
                and math.dist(
                    (hydrogen.x, hydrogen.y, hydrogen.z), (nearest.x, nearest.y, nearest.z)
                )
                < measured - BOND_TOLERANCE
            ):
                problems.append(
                    f"{site.label}:{h.name} plus proche de {nearest.residue_id.label()}:"
                    f"{nearest.name} que de son porteur {h.parent}"
                )
            if h.placement is Placement.CCD and comp is not None and h.name in comp.atoms:
                ideal = comp.atoms[h.name].ideal
                ccd_length = math.dist(ideal, comp.atoms[h.parent].ideal)
                if round(ccd_length, 2) != round(length, 2):
                    differences.append(
                        f"{site.label}:{h.name} CCD {ccd_length:.3f} Å, jeu noyau {length:.2f} Å"
                    )
    file_gaps = [
        f"{r.label} : fichier {len(r.from_file)} ({' '.join(r.from_file) or 'aucun'}), "
        f"placés {len(r.placed)}"
        for r in output.placement.residues
        if set(r.from_file) != set(r.placed)
    ]
    details = {
        "convention": "noyau (Q-M5.0-1)",
        "longueurs": rules.lengths_source,
        "hydrogènes_jugés": str(total),
        "limitation": ROTATING_GROUPS_LIMITATION,
        "longueurs_du_CCD_écartées": "; ".join(differences) or "aucune",
        "écart_fichier_placés": "; ".join(file_gaps) or "aucun",
    }
    if problems:
        return CheckResult(
            HYDROGENS,
            Status.FAIL,
            _join(problems),
            checklist_item=_HYDROGENS_ITEM,
            details=details,
        )
    return CheckResult(
        HYDROGENS,
        Status.PASS,
        f"{total} hydrogènes conformes à l'état de protonation du module 2 au pH "
        f"{output.protonation.ph:g} (noms, porteurs, longueurs du jeu « noyau ») ; "
        + ROTATING_GROUPS_LIMITATION,
        checklist_item=_HYDROGENS_ITEM,
        details=details,
    )


OVERLAP_LIMITATION = (
    "calcul par paires (r1 + r2 − d), qui n'est pas une équation des articles : ni mesure par "
    "points ni occlusion OneDotEach (Williams 2018, manuscrit accepté p. 12) ; faces des "
    "cycles aromatiques non modélisées comme accepteurs"
)


def clashes_intrachain(output: HydrogenOutput, comparison: str | None = None) -> CheckResult:
    """`structure.clashes_intrachain` (M5.3) : chevauchements sérieux du peptide hydrogéné.

    Règles de `steric_overlap.yaml` (Q-M5.3-1 à 8) : rayons de Williams 2018 (tableau II,
    colonne noyau), paires séparées par plus de trois liaisons, liaison H selon Word 1999a
    p. 1715, chevauchement sérieux à partir de 0,4 Å. `FAIL` à la première paire en
    chevauchement, toutes les paires rapportées ; sur une topologie incomplète, `FAIL` sans
    aucune paire jugée, le message nommant les atomes ou les sites en cause (M5.3b, R3 et
    R5) ; `PASS` sinon, avec la pire paire jugée. `comparison` (« >= » ou « > ») ne sert qu'à
    comparer les deux lectures de la borne (Q-M5.3-1).
    """
    peptide = {site.label for site in output.sites}
    atoms = [a for a in output.structure.atoms if a.residue_id.label() in peptide]
    outside = sorted(
        {a.residue_id.label() for a in output.structure.atoms} - peptide,
    )
    outside_text = (
        f"{len(output.structure.atoms) - len(atoms)} atome(s) hors du peptide, non jugés "
        f"ici (eau, ions, ligands, autres chaînes ; interface : structure.clashes_interface, "
        f"étape 12) : {', '.join(outside)}"
        if outside
        else "aucun"
    )
    try:
        report = steric_overlaps(atoms, output.sites, output.protonation, comparison=comparison)
    except PepForgeError as error:
        return CheckResult(
            CLASHES_INTRACHAIN,
            Status.FAIL,
            f"chevauchements non calculés : {type(error).__name__} : {error}",
            checklist_item=_CLASHES_ITEM,
            details={"erreur": str(error)},
        )
    rules = report.rules
    details = {
        "règle": rules.overlap_rule,
        "rayons": rules.radii_source,
        "borne": f"{report.comparison} {rules.serious_overlap:g} Å ; {rules.serious_source}",
        "incohérence_des_sources": rules.serious_inconsistency,
        "paires_exclues": f"≤ {rules.excluded_bond_separation} liaisons ; "
        + rules.excluded_bond_separation_source,
        "liaisons_H": f"au-delà de {rules.hbond_limit:g} Å ({rules.salt_link_limit:g} Å pour "
        f"un pont salin) ; {rules.hbond_source}",
        "écarts_des_rayons": " | ".join(rules.radii_deviations),
        "limitation": OVERLAP_LIMITATION,
        "paires_jugées": str(report.judged_pairs),
        "chevauchements": str(len(report.serious)),
        "paires": _join(pair.describe() for pair in report.serious) or "aucune",
        "pire_paire": report.worst.describe() if report.worst else "aucune",
        "hors_du_peptide": outside_text,
    }
    if report.problems:
        # R5 : sur un graphe incomplet, comptes et paires ne veulent rien dire ; le message
        # nomme les atomes ou les sites en cause.
        insignificant = "non significatif (topologie incomplète)"
        return CheckResult(
            CLASHES_INTRACHAIN,
            Status.FAIL,
            "topologie incomplète, chevauchements non jugés ; atomes ou sites en cause : "
            + _join(report.problems),
            checklist_item=_CLASHES_ITEM,
            details={
                **details,
                "paires_jugées": insignificant,
                "chevauchements": insignificant,
                "paires": insignificant,
                "pire_paire": insignificant,
                "problèmes": _join(report.problems),
            },
        )
    if report.serious:
        return CheckResult(
            CLASHES_INTRACHAIN,
            Status.FAIL,
            f"{len(report.serious)} chevauchement(s) sérieux : "
            + _join(pair.describe() for pair in report.serious)
            + ("" if not outside else " ; " + outside_text),
            checklist_item=_CLASHES_ITEM,
            details=details,
        )
    return CheckResult(
        CLASHES_INTRACHAIN,
        Status.PASS,
        f"aucun chevauchement sérieux sur {report.judged_pairs} paires jugées ; pire paire "
        + details["pire_paire"]
        + " ; "
        + OVERLAP_LIMITATION
        + ("" if not outside else " ; " + outside_text),
        checklist_item=_CLASHES_ITEM,
        details=details,
    )


HYDROGEN_CHECKS: tuple[Check[HydrogenOutput], ...] = (
    Check(
        HYDROGENS,
        "hydrogènes cohérents avec le pH retenu (inventaire, porteurs, longueurs)",
        hydrogens,
        checklist_item=_HYDROGENS_ITEM,
    ),
    Check(
        CLASHES_INTRACHAIN,
        "aucun chevauchement intrachaîne sérieux (Williams 2018, Word 1999a)",
        clashes_intrachain,
        checklist_item=_CLASHES_ITEM,
    ),
)
"""Contrôles de `HydrogenStage` (module 5, M5.1 et M5.3)."""
