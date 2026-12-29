"""Étapes concrètes du pipeline, ajoutées au fil du plan de construction."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import Any

from pepforge.build.hydrogens import HydrogenPlacement, HydrogenPlacer, ResidueSite
from pepforge.config import StructureSelection
from pepforge.core.peptide import Peptide
from pepforge.core.protonation import C_TERMINUS_SITE, N_TERMINUS_SITE, ProtonationResult
from pepforge.core.structure import REVISION_UNDECLARED, STRUCTURE_REVISION, Atom, Structure
from pepforge.exceptions import (
    ConfigurationError,
    ExtractionRefusedError,
    PepForgeError,
    RefusalCategory,
    SelectionRefusedError,
    StructureError,
)
from pepforge.io.altloc_selection import AltlocSelection, select_altlocs
from pepforge.io.junction_geometry import JunctionGeometryStatus
from pepforge.io.peptide_extraction import (
    STRUCTURE_RESIDUES,
    ChainDecisions,
    ExtractionResult,
    Junction,
    analyze_chain,
    extract_chains,
)
from pepforge.io.retrieval import DownloadLimits, RetrievedFile, download_file, load_local_file
from pepforge.io.sequence import SEQUENCE_NOTATION, SequenceNotation, parse_sequence
from pepforge.io.structure import declared_revision, parse_structure
from pepforge.pipeline.aza_substitution import substitute_aza_residues
from pepforge.pipeline.stage import StageContext
from pepforge.report.journal import Journal
from pepforge.residues.hydrogens import CAP_COMPONENTS, residue_roles
from pepforge.residues.library import ResidueLibrary
from pepforge.residues.protonation import (
    IonizableGroupTable,
    assign_protonation,
    load_ionizable_groups,
)


@dataclass
class SequenceInputStage:
    """Étape 1 (mode séquence) : texte → `Peptide`, lu dans le code déclaré au départ.

    Le mode de lecture n'a pas de valeur par défaut : code à une lettre ou code
    à trois lettres, il est choisi par l'utilisateur et inscrit au journal.
    """

    notation: SequenceNotation
    library: ResidueLibrary | None = None
    name: str = "input.sequence"

    def run(self, data: str, context: StageContext) -> Peptide:
        peptide = parse_sequence(data, self.library, notation=self.notation)
        context.journal.record(
            "parse_sequence",
            "lecture de la séquence d'entrée",
            input=data,
            notation=peptide.metadata[SEQUENCE_NOTATION],
            n_terminus=peptide.n_terminus.key,
            c_terminus=peptide.c_terminus.key,
            length=len(peptide),
        )
        # Substitution aza-β³ déclarée dans `build` (étape 11B) : appliquée ici, avant la
        # protonation, parce qu'elle change la charge nette que le module 2 recalcule. Sans
        # déclaration, le peptide est rendu tel quel.
        return substitute_aza_residues(peptide, context.config.build, context.journal)


def impose_protonation_states(
    peptide: Peptide, imposed: Mapping[str, str], journal: Journal | None
) -> Peptide:
    """États de protonation imposés par la configuration, appliqués au peptide.

    Fonction de module, et non une méthode de `ProtonationStage`, parce que la **construction
    de référence** de l'étape 11B (`pepforge.pipeline.aza_checks`) doit protoner le peptide tout
    standard exactement comme le pipeline protone le peptide substitué : une seconde règle,
    recopiée, ferait de l'écart entre les deux constructions un écart de protonation, que les
    trois contrôles de la substitution attribueraient au résidu aza.

    `journal` à `None` applique les mêmes états sans journaliser : la construction de référence
    ne produit aucune entrée de journal, les siennes feraient double emploi avec celles de
    l'étape de protonation, qui portent les états réellement retenus.
    """
    for site, state in imposed.items():
        if not isinstance(state, str):
            raise ConfigurationError(f"`protonation[{site}]` : clé d'état attendue")
        if site == N_TERMINUS_SITE:
            peptide = peptide.with_n_terminus_protonation(state)
        elif site == C_TERMINUS_SITE:
            peptide = peptide.with_c_terminus_protonation(state)
        elif site.isdigit() and 1 <= int(site) <= len(peptide):
            peptide = peptide.with_protonation(int(site), state)
        else:
            raise ConfigurationError(
                f"`protonation` : site {site!r} invalide (attendu « N », « C » ou une "
                f"position de 1 à {len(peptide)})"
            )
        if journal is not None:
            journal.record(
                "impose_protonation", "état imposé par la configuration", site=site, state=state
            )
    return peptide


@dataclass
class ProtonationStage:
    """Étape 2 : `Peptide` + pH de la configuration → `ProtonationResult`.

    Le pH vient de `PrepConfig.ph`, sans valeur par défaut. Les états imposés
    dans `PrepConfig.protonation` sont appliqués d'abord, puis chaque groupe
    ionisable reçoit son état (`pepforge.residues.protonation`). Chaque choix
    est journalisé avec son pKa et la source de ce pKa.
    """

    table: IonizableGroupTable | None = None
    name: str = "normalize.protonation"

    def run(self, data: Peptide, context: StageContext) -> ProtonationResult:
        config = context.config
        if config.ph is None:
            raise ConfigurationError(
                "pH de référence absent de la configuration (`ph`) : il est nécessaire pour "
                "choisir les états de protonation, et n'a pas de valeur par défaut"
            )
        table = self.table or load_ionizable_groups()
        peptide = impose_protonation_states(data, config.protonation, context.journal)
        result = assign_protonation(peptide, config.ph, table)
        for assignment in result.assignments:
            context.journal.record(
                "assign_protonation",
                "état imposé par la configuration ou l'entrée"
                if assignment.imposed
                else f"forme majoritaire au pH (forme {assignment.form.label})",
                site=assignment.site,
                residue=assignment.residue,
                group=assignment.group,
                state=assignment.state,
                charge=assignment.charge,
                ph=result.ph,
                pka=assignment.pka,
                pka_source=table.sources[assignment.pka_source],
            )
        context.journal.record(
            "net_charge",
            "charge nette des états retenus et charge moyenne au pH",
            net_charge=result.net_charge,
            theoretical_net_charge=round(result.theoretical_net_charge, 4),
            ph=result.ph,
            data=result.data_source,
        )
        return result


# --- Étape B2 : entrée par une structure, sélection déclarée dans la configuration ---------

_URL_SCHEMES = ("https://", "http://")


def retrieve_input_structure(source: str, limits: DownloadLimits | None = None) -> RetrievedFile:
    """Fichier désigné par `PrepConfig.input_structure` : URL (téléchargement contrôlé) ou
    chemin local. Une adresse `http://` reste refusée sans `limits.allow_http`."""
    if source.startswith(_URL_SCHEMES):
        return download_file(source, limits)
    if limits is None:
        return load_local_file(source)
    return load_local_file(source, max_bytes=limits.max_bytes)


def _revision_note(expected: str, found: str) -> str:
    if expected == found == REVISION_UNDECLARED:
        return "révision non déclarée (ni dans la configuration ni dans le fichier)"
    if expected == found:
        return f"révision inchangée ({found})"
    return f"révision changée (configuration : {expected} ; fichier : {found})"


def unassessed_junctions(junctions: Iterable[Junction]) -> list[str]:
    """Jonctions dont au moins une mesure est `not_assessable` (aucune référence publiée),
    hors groupes terminaux, qui relèvent du contrôle des extrémités (module 4, M4.2)."""
    labels: list[str] = []
    for junction in junctions:
        geometry = junction.geometry
        if geometry is None or geometry.status is JunctionGeometryStatus.TERMINAL_CAP:
            continue
        if geometry.not_assessable_measures and junction.label() not in labels:
            labels.append(junction.label())
    return labels


@dataclass(frozen=True)
class StructureInput:
    """Sortie de `StructureInputStage` : structure sélectionnée, provenance et extraction."""

    structure: Structure
    """Structure après le choix des conformations alternatives (chaînes sélectionnées)."""

    selection: AltlocSelection
    results: dict[str, ExtractionResult]
    """Chaîne → peptide(s) et rapport d'extraction, dans l'ordre de `chains`."""

    before_selection: dict[str, dict[str, Any]] = field(default_factory=dict)
    """Chaîne à conformations alternatives → statut géométrique des jonctions **avant** la
    sélection (hors `normal`) : le statut d'origine reste lisible dans le rapport."""

    accepted_not_assessable: Mapping[str, str] = field(default_factory=dict)
    """Jonctions non jugées acceptées par décision explicite, avec leur justification
    (`structure_selection.accept_not_assessable`), lues par `structure.junction_assessment`."""

    @property
    def peptides(self) -> tuple[Peptide, ...]:
        return tuple(p for result in self.results.values() for p in result.peptides)


class SelectedExtractionRefusedError(ExtractionRefusedError):
    """Refus d'extraction **après** une sélection réussie (module 4, M4.4 ; carte de Firas du
    3 décembre 2026, 13 h 55 UTC).

    Porte les atomes de la structure sélectionnée et les chaînes de la sélection, pour que
    `structure.altlocs_resolved` juge la sélection, dont le résultat est connu, avant que le
    refus d'extraction ne soit relevé tel quel. Message et rapport sont ceux du refus
    d'origine (`__cause__`).
    """

    def __init__(
        self, message: str, report: object, atoms: tuple[Atom, ...], chains: tuple[str, ...]
    ) -> None:
        super().__init__(message, report)
        self.atoms = atoms
        self.chains = chains

    def __reduce__(self) -> tuple[Any, ...]:
        return (type(self), (str(self), self.report, self.atoms, self.chains))


@dataclass
class StructureInputStage:
    """Étape 1 (mode structure) : fichier + `structure_selection` → peptide(s) extrait(s).

    Dans l'ordre, chaque écart étant un refus nommé (`SelectionRefusedError`) :

    1. bloc `structure_selection` complet (`missing_decisions()` vide) ;
    2. empreinte SHA-256 du contenu, après décompression (celle d'un `.gz` n'est que
       journalisée) ; un écart dit si la révision a changé ;
    3. modèle déclaré, lu tel quel (jamais de premier modèle par défaut), puis révision ;
    4. statut des jonctions avant la sélection, inscrit au journal pour les chaînes
       sélectionnées qui ont des conformations alternatives ;
    5. choix des altlocs (`pepforge.io.altloc_selection`), filtre journalisé ;
    6. extraction existante, avec les décisions par chaîne du bloc ; un refus d'extraction
       est relevé en `SelectedExtractionRefusedError`, qui porte la sélection (M4.4).

    `data` est le fichier déjà obtenu, ou `None` pour l'obtenir depuis
    `PrepConfig.input_structure` : la préparation se relance depuis le seul YAML.
    """

    limits: DownloadLimits | None = None
    name: str = "input.structure"

    def run(self, data: RetrievedFile | None, context: StageContext) -> StructureInput:
        config = context.config
        selection = config.structure_selection
        if config.input_structure is None or selection is None:
            raise ConfigurationError(
                "Entrée par structure : `input_structure` et `structure_selection` sont "
                "obligatoires (décisions manquantes : "
                + "; ".join(config.missing_decisions())
                + ")"
            )
        missing = selection.missing_decisions()
        if missing:
            raise ConfigurationError("Bloc `structure_selection` incomplet : " + "; ".join(missing))
        retrieved = data or retrieve_input_structure(config.input_structure, self.limits)
        self._check_fingerprint(retrieved, selection)
        structure = parse_structure(retrieved, journal=context.journal, model=selection.model)
        found = structure.metadata[STRUCTURE_REVISION]
        if found != selection.revision:
            raise SelectionRefusedError(
                f"{retrieved.origin} : même SHA-256, mais révision déclarée "
                f"{selection.revision!r} et révision du fichier {found!r} : configuration "
                "à corriger",
                ("révision différente",),
                (RefusalCategory.REVISION,),
            )
        before = self._before_selection(structure, selection, context)
        chosen = select_altlocs(
            structure,
            selection.chains,
            selection.altlocs,
            selection.mixed_conformations,
            journal=context.journal,
        )
        try:
            results = extract_chains(
                chosen.structure,
                selection.chains,
                journal=context.journal,
                decisions=ChainDecisions.from_dict(selection.decisions),
            )
        except ExtractionRefusedError as error:
            raise SelectedExtractionRefusedError(
                str(error), error.report, tuple(chosen.structure.atoms), tuple(selection.chains)
            ) from error
        self._check_not_assessable_decisions(results, selection, context)
        context.journal.record(
            "structure_input",
            "entrée par une structure, selon la sélection déclarée dans la configuration",
            source=retrieved.origin,
            sha256=retrieved.content_sha256,
            received_sha256=retrieved.sha256,
            revision=found,
            model=selection.model,
            chains=list(selection.chains),
            altloc_choices=dict(chosen.choices),
            mixed_conformations=list(chosen.mixed_conformations),
            peptides=sum(len(r.peptides) for r in results.values()),
        )
        return StructureInput(
            chosen.structure, chosen, results, before, dict(selection.accept_not_assessable)
        )

    @staticmethod
    def _check_not_assessable_decisions(
        results: Mapping[str, ExtractionResult],
        selection: StructureSelection,
        context: StageContext,
    ) -> None:
        """Une décision `accept_not_assessable` doit viser une jonction réellement non
        jugée des chaînes analysées (toutes les jonctions du rapport d'extraction, celles
        que juge `structure.junction_assessment`) : sinon elle est sans objet, et refusée."""
        if not selection.accept_not_assessable:
            return
        unassessed = set(
            unassessed_junctions(j for r in results.values() for j in r.report.junctions)
        )
        pointless = sorted(set(selection.accept_not_assessable) - unassessed)
        if pointless:
            raise ConfigurationError(
                f"`accept_not_assessable` : {pointless} ne sont pas des jonctions non jugées "
                "des chaînes analysées ; décision sans objet"
            )
        context.journal.record(
            "accept_not_assessable",
            "jonction sans référence publiée acceptée par décision explicite, statut inchangé",
            junctions=dict(selection.accept_not_assessable),
        )

    @staticmethod
    def _check_fingerprint(retrieved: RetrievedFile, selection: StructureSelection) -> None:
        # Contrôle sur le contenu décompressé, jamais sur les octets d'un .gz (Firas,
        # 1er décembre 2026) : un même contenu recompressé autrement est le même fichier.
        if retrieved.content_sha256 == selection.sha256:
            return
        assert selection.revision is not None
        try:
            note = _revision_note(selection.revision, declared_revision(retrieved))
        except PepForgeError as exc:
            note = f"révision illisible ({exc})"
        raise SelectionRefusedError(
            f"{retrieved.origin} : SHA-256 du contenu différent (configuration : "
            f"{selection.sha256} ; fichier : {retrieved.content_sha256}) ; {note}",
            ("SHA-256 différent",),
            (RefusalCategory.FINGERPRINT,),
        )

    @staticmethod
    def _before_selection(
        structure: Structure, selection: StructureSelection, context: StageContext
    ) -> dict[str, dict[str, Any]]:
        before: dict[str, dict[str, Any]] = {}
        for chain in selection.chains:
            if not any(a.alt_loc for a in structure.atoms if a.chain_id == chain):
                continue
            try:
                report = analyze_chain(structure, chain)
            except PepForgeError as exc:
                before[chain] = {"analysis_refused": str(exc)}
                continue
            before[chain] = {
                j.label(): j.geometry_status.value
                for j in report.junctions
                if j.geometry_status is not None and j.geometry_status.value != "normal"
            }
        if before:
            context.journal.record(
                "structure_selection_before",
                "statut des jonctions avant le choix des conformations alternatives",
                junctions=before,
            )
        return before


# --- Module 5, M5.1 : hydrogènes ---------------------------------------------------------


@dataclass(frozen=True)
class HydrogenInput:
    """Entrée de `HydrogenStage` : structure sélectionnée et protonation de son peptide."""

    structure_input: StructureInput
    protonation: ProtonationResult


@dataclass(frozen=True)
class HydrogenOutput:
    """Sortie de `HydrogenStage` : structure hydrogénée, sites et compte rendu par résidu."""

    structure: Structure
    sites: tuple[ResidueSite, ...]
    placement: HydrogenPlacement
    protonation: ProtonationResult


def hydrogen_sites(
    structure_input: StructureInput, protonation: ProtonationResult
) -> tuple[ResidueSite, ...]:
    """Résidus du peptide extrait, groupes terminaux compris, avec leur rôle.

    Un seul peptide par préparation : plusieurs peptides (complexe, chaîne scindée) relèvent
    de l'étape 12 (limitation du module 4). Le peptide protoné doit être celui de la structure.
    """
    peptides = structure_input.peptides
    if len(peptides) != 1:
        raise ConfigurationError(
            f"hydrogènes : {len(peptides)} peptides extraits ; un seul par préparation avant "
            "l'étape 12"
        )
    peptide = peptides[0]
    protonated = protonation.peptide
    same = (
        [r.code for r in protonated.residues] == [r.code for r in peptide.residues]
        and protonated.n_terminus.key == peptide.n_terminus.key
        and protonated.c_terminus.key == peptide.c_terminus.key
        and protonated.links == peptide.links
    )
    if not same:
        raise ConfigurationError(
            "hydrogènes : la protonation ne porte pas sur le peptide extrait de la structure "
            "(résidus, extrémités ou liaisons différents)"
        )
    labels = peptide.metadata[STRUCTURE_RESIDUES].split(",")
    chain_residues = next(iter(structure_input.results.values())).report.residues
    roles = residue_roles(protonation)
    first_index = chain_residues.index(labels[0])
    last_index = chain_residues.index(labels[-1])
    site_labels = list(labels)
    if peptide.n_terminus.key in CAP_COMPONENTS:
        if first_index == 0:
            raise StructureError(
                f"{labels[0]} : groupe terminal {peptide.n_terminus.key} déclaré, "
                "absent de la chaîne"
            )
        site_labels.insert(0, chain_residues[first_index - 1])
    if peptide.c_terminus.key in CAP_COMPONENTS:
        if last_index + 1 >= len(chain_residues):
            raise StructureError(
                f"{labels[-1]} : groupe terminal {peptide.c_terminus.key} déclaré, "
                "absent de la chaîne"
            )
        site_labels.append(chain_residues[last_index + 1])
    sites: list[ResidueSite] = []
    for index, (label, role) in enumerate(zip(site_labels, roles, strict=True)):
        if role.cap:
            _check_cap(structure_input.structure, label, role.comp_id)
        previous = site_labels[index - 1] if index > 0 else None
        sites.append(ResidueSite(label, role, previous))
    return tuple(sites)


def _check_cap(structure: Structure, label: str, comp_id: str) -> None:
    names = {a.residue_name for a in structure.atoms if a.residue_id.label() == label}
    if names != {comp_id}:
        raise StructureError(f"{label} : groupe terminal attendu {comp_id}, lu {sorted(names)}")


@dataclass
class HydrogenStage:
    """Étape 5 (M5.1) : hydrogènes du peptide selon la protonation du module 2.

    Les hydrogènes du fichier sont retirés puis replacés (Q-M5-5), et l'écart est rapporté
    par résidu ; convention « noyau » (Q-M5.0-1). Un état refusé (Arg neutre), une extrémité
    sans état chimique décidé ou un composant hors CCD versionné lèvent une erreur nommée.
    """

    name: str = "build.hydrogens"

    def run(self, data: HydrogenInput, context: StageContext) -> HydrogenOutput:
        try:
            sites = hydrogen_sites(data.structure_input, data.protonation)
            placement = HydrogenPlacer(sites).place(data.structure_input.structure, context.journal)
        except PepForgeError as error:
            context.journal.record(
                "hydrogens_refused",
                "hydrogènes non placés",
                error=str(error),
                error_type=type(error).__name__,
            )
            raise
        return HydrogenOutput(placement.structure, sites, placement, data.protonation)
