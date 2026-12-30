"""Étape de construction 3D en voie séquence, et les cinq contrôles de structure (étape 10).

Jusqu'à M10.1, le constructeur 3D (`pepforge.build.PeptideBuilder`) n'était appelé que
directement, hors du pipeline : aucune étape ne produisait les contrôles `structure.*`, qui
n'existaient que pour une structure importée (`StructureInputStage` et `HydrogenStage`). En voie
séquence, l'audit les rendait donc tous « demandé mais non exécuté », et **le niveau 0 n'était
atteint par aucune préparation** (relevé de M10.0, section 4 ; arbitrage de Firas du 23 décembre
2026, Q-M10.0-1 (a)).

`BuildStage` est cette étape : elle lit ses décisions dans le bloc `build` de la configuration
(jamais elle ne les choisit), construit le peptide, et laisse `run_stage` juger les cinq
contrôles applicables en voie séquence :

- `structure.missing_heavy_atoms` et `structure.chirality`, fonctions pures sur les résidus
  observés, appelées telles quelles sur la construction ;
- `structure.terminal_caps`, par le cœur commun aux deux voies (`judge_peptide_ends`), avec les
  extrémités du `Peptide` et la jonction **mesurée** entre chaque groupe terminal et le
  squelette ;
- `structure.hydrogens` et `structure.clashes_intrachain`, les deux contrôles de `HydrogenStage`
  (M5.1 et M5.3), jugés sur la construction, qui porte les quatre champs de `HydrogenOutput`.

Aucun contrôle n'est réécrit : ce sont les mêmes fonctions, avec les mêmes données versionnées
(CCD, rayons de Williams 2018, longueurs de reduce). Seule la façon d'obtenir leur sujet change,
et c'est là que les deux voies diffèrent, d'une différence écrite : la voie structure 3D tire la
déclaration des extrémités du **nom** du résidu, la voie séquence du `Peptide`.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

from pepforge.build.aza import AzaResidue, aza_by_position
from pepforge.build.peptide_builder import BuiltPeptide, PeptideBuilder
from pepforge.build.rotamers import CCD_IDEAL, DECLARED, RULE, RotamerPolicy
from pepforge.checks.base import Check, CheckResult
from pepforge.config import BuildSpec
from pepforge.core.peptide import Peptide, Residue
from pepforge.core.protonation import ProtonationResult
from pepforge.core.residue_template import ResidueTemplate
from pepforge.core.structure import Atom, ResidueId
from pepforge.exceptions import ConfigurationError, PepForgeError
from pepforge.io.peptide_extraction import Junction, junction_between
from pepforge.pipeline.aza_checks import AZA_CHECKS, AzaSubject
from pepforge.pipeline.aza_substitution import declared_aza_residues, parse_label
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import HydrogenOutput, impose_protonation_states
from pepforge.pipeline.structure_checks import (
    C_SIDE,
    CHIRALITY,
    CLASHES_INTRACHAIN,
    HYDROGENS,
    MISSING_HEAVY_ATOMS,
    N_SIDE,
    TERMINAL_CAPS,
    ObservedResidue,
    PeptideEnds,
    chirality,
    clashes_intrachain,
    hydrogens,
    judge_peptide_ends,
    missing_heavy_atoms,
    observed_residues,
)
from pepforge.report.journal import Journal
from pepforge.residues.protonation import assign_protonation, load_ionizable_groups

ROTAMERS_ABSENT = (
    "politique de rotamères demandée sans décision : `build.rotamers` absente de la "
    "configuration ; elle n'est jamais complétée par défaut (Q-M5R-4), et `BuildStage` l'exige "
    "avant la construction"
)
"""Garde de `_policy` : décision absente alors que `missing_decisions` ne l'a pas signalée."""

CONFORMATION_ABSENT = (
    "conformation de départ absente au moment de construire : `build.conformation` manque alors "
    "que le contrôle des décisions de construction ne l'a pas signalée ; aucune conformation "
    "n'est choisie par défaut"
)
"""Garde de `BuildStage.run`, derrière celle des décisions manquantes (« décision(s)
manquante(s) »), dont le message reste distinct pour que les deux se distinguent."""


@dataclass(frozen=True)
class BuildInput:
    """Entrée de l'étape de construction : le peptide lu et sa protonation (module 2)."""

    peptide: Peptide
    protonation: ProtonationResult


@dataclass(frozen=True)
class BuildOutput:
    """Sortie de l'étape de construction : le peptide construit et le peptide d'origine.

    `BuiltPeptide` porte quatre des champs de `HydrogenOutput` parmi ses sept (structure, sites,
    placement, protonation) : `hydrogen_output()` les reprend, sans rien recalculer, pour les
    deux contrôles de `HydrogenStage`.
    """

    built: BuiltPeptide
    peptide: Peptide
    aza: Mapping[int, AzaResidue] = field(default_factory=dict)
    """Résidus aza-β³ déclarés, par position ; vide sans substitution (étape 11B)."""

    reference: BuiltPeptide | None = None
    """Construction de référence : le **peptide tout standard**, mêmes décisions de construction.

    Ce n'est pas une seconde structure livrée — rien ne l'écrit, et la correction de fond du
    28 décembre 2026 visait un couple avant/après greffage du *même* peptide, qui n'existe pas
    puisqu'il n'y a pas de greffage. C'est un autre peptide, construit pour que les trois parties
    du critère 2 aient un point de comparaison : sans lui, « amont inchangé » et « aval déplacé
    rigidement » n'ont aucun sens. `None` sans substitution, ou quand sa construction a été
    refusée, et `reference_refusal` dit alors pourquoi.
    """

    reference_refusal: str | None = None
    """Motif du refus de la construction de référence, nommé ; `None` si elle a réussi.

    Les trois contrôles rendent alors `FAIL` « non exécuté » en le citant : un refus de la
    référence n'est jamais pris pour un refus de la construction substituée, ni passé sous
    silence.
    """

    def hydrogen_output(self) -> HydrogenOutput:
        return HydrogenOutput(
            self.built.structure, self.built.sites, self.built.placement, self.built.protonation
        )

    def residue_labels(self) -> list[str]:
        """Étiquettes des résidus, dans l'ordre du constructeur (groupes terminaux compris)."""
        return [site.label for site in self.built.sites]

    def residues(self) -> list[ObservedResidue]:
        """Résidus avec leurs atomes, dans l'ordre, comme les attendent les contrôles purs."""
        return observed_residues(self.built.structure.atoms, self.residue_labels())

    def templates(self) -> dict[str, ResidueTemplate]:
        """Templates déclarés, par code de résidu, pour `structure.chirality` (décision 2 de
        Firas du 30 décembre 2026).

        Vide sans substitution, ce qui vaut « aucun template » : le contrôle se comporte alors
        exactement comme avant. Le code est celui que portent les atomes de la structure, donc
        la clé du dictionnaire est bien celle que le contrôle cherche.
        """
        return {residue.template.code: residue.template for residue in self.aza.values()}


def _policy(spec: BuildSpec) -> RotamerPolicy:
    """Politique de rotamères lue dans la configuration, jamais choisie ni complétée.

    Construite par `RotamerPolicy` lui-même, avec les rotamères déclarés, pour que ses deux
    gardes s'appliquent toujours : politique inconnue, et rotamère déclaré sous une autre
    politique que `declared`, refusé au lieu d'être ignoré en silence (revue de M10.1). Le
    refus est relevé ici sous le nom de la clé de la configuration.
    """
    if spec.rotamers is None:
        # Garde nommée, pas un `assert` (décision de Firas du 24 décembre 2026, règle 5) :
        # `BuildStage.run` exige déjà la décision, mais un `assert` disparaît sous `python -O`.
        raise ConfigurationError(ROTAMERS_ABSENT)
    try:
        return RotamerPolicy(spec.rotamers, MappingProxyType(dict(spec.declared_rotamers)))
    except ConfigurationError as error:
        raise ConfigurationError(
            f"`build.rotamers` = {spec.rotamers!r}, `build.declared_rotamers` = "
            f"{dict(spec.declared_rotamers)} : {error} (politiques admises : {DECLARED}, "
            f"{RULE}, {CCD_IDEAL})"
        ) from error


@dataclass
class BuildStage:
    """Construction 3D du peptide en voie séquence (étape 5 et 5R), dans le pipeline.

    Les trois décisions de construction sont lues dans `PrepConfig.build` : une conformation ou
    une politique de rotamères absente est refusée par `ConfigurationError` qui **nomme la clé
    manquante**, jamais par une exception Python anonyme (règle de M5.2.1).
    """

    name: str = "build.construct"

    def run(self, data: BuildInput, context: StageContext) -> BuildOutput:
        spec = context.config.build
        missing = spec.missing_decisions()
        if missing:
            keys = ", ".join(f"`build.{key}`" for key in BuildSpec.LABELS)
            raise ConfigurationError(
                "construction impossible : décision(s) manquante(s) dans la configuration — "
                f"{', '.join(missing)} ({keys}, sans valeur par défaut)"
            )
        conformation = spec.conformation
        if conformation is None:
            # Garde nommée, pas un `assert` (décision de Firas du 24 décembre 2026, règle 5).
            raise ConfigurationError(CONFORMATION_ABSENT)
        builder = PeptideBuilder(
            conformation,
            data.protonation,
            proline_puckers=dict(spec.proline_puckers) or None,
            rotamers=_policy(spec),
            aza_residues=aza_by_position(declared_aza_residues(spec)),
        )
        try:
            built = builder.construct(data.peptide, context.journal)
        except PepForgeError as error:
            # Le constructeur a déjà journalisé le refus avec son motif et ses chevauchements
            # (`build_refused`) : l'étape n'ajoute que les décisions lues dans la configuration,
            # sous une action distincte, pour ne pas donner deux entrées du même nom.
            context.journal.record(
                "build_stage_refused",
                "construction refusée : décisions lues dans la configuration",
                error_type=type(error).__name__,
                conformation=str(spec.conformation),
                rotamers=str(spec.rotamers),
                proline_puckers=dict(spec.proline_puckers),
                aza_substitutions=dict(spec.aza_substitutions),
                aza_torsions={k: list(v) for k, v in spec.aza_torsions.items()},
                aza_invertomers=dict(spec.aza_invertomers),
            )
            raise
        aza = aza_by_position(declared_aza_residues(spec))
        if not aza:
            return BuildOutput(built, data.peptide)
        reference, refusal = self._reference(data, context, builder, aza)
        return BuildOutput(built, data.peptide, aza, reference, refusal)

    @staticmethod
    def _reference(
        data: BuildInput,
        context: StageContext,
        builder: PeptideBuilder,
        aza: Mapping[int, AzaResidue],
    ) -> tuple[BuiltPeptide | None, str | None]:
        """Construction de référence : le peptide tout standard, mêmes décisions.

        Le peptide de référence est obtenu en **dé-substituant** : l'étiquette déclarée dans
        `build.aza_substitutions` porte le code du résidu remplacé, et c'est la seule source de
        ce code — le constructeur a déjà vérifié qu'il est bien celui que la séquence portait à
        cette position. Sa protonation est recalculée au même pH, avec les mêmes états imposés et
        par la même fonction que le pipeline (`impose_protonation_states`), sans journaliser :
        une seconde règle de protonation ferait de l'écart entre les deux constructions un écart
        de protonation, que les contrôles attribueraient au résidu aza.

        Un refus de la référence est **rendu, jamais levé** : il n'est pas un refus de la
        construction demandée, qui a réussi. Les trois contrôles le citent dans leur `FAIL`
        « non exécuté ».
        """
        ph = context.config.ph
        if ph is None:  # Déjà refusé par l'étape de protonation ; garde nommée, pas un `assert`.
            raise ConfigurationError(
                "construction de référence impossible : pH absent de la configuration (`ph`)"
            )
        reference_peptide = data.peptide
        for label, _code in sorted(context.config.build.aza_substitutions.items()):
            replaced, position = parse_label(label, "aza_substitutions")
            reference_peptide = reference_peptide.mutate(position, Residue(code=replaced))
        try:
            protonation = assign_protonation(
                impose_protonation_states(
                    reference_peptide, context.config.protonation, journal=None
                ),
                ph,
                load_ionizable_groups(),
            )
            standard = PeptideBuilder(
                builder.conformation,
                protonation,
                proline_puckers=dict(context.config.build.proline_puckers) or None,
                rotamers=_policy(context.config.build),
            )
            built = standard.construct(reference_peptide, Journal())
        except PepForgeError as error:
            motif = f"{type(error).__name__} : {error}"
            # Impasse connue, nommée au lieu d'être laissée à deviner (revue n° 36 de M11B.1) :
            # une décision par résidu (rotamère déclaré, pucker) ne peut être portée ni par la
            # configuration du peptide substitué — le résidu remplacé n'y est plus, et le garde
            # de `BuildSpec` refuse une étiquette orpheline — ni par la référence, qui le
            # restaure et n'a alors aucune décision pour lui. Les trois parties du critère 2
            # sont donc hors d'atteinte pour une substitution qui retire un résidu à rotamère ou
            # une proline. Lever l'impasse demande une déclaration propre à la construction de
            # référence : décision de périmètre, elle revient à Firas.
            spec = context.config.build
            if spec.declared_rotamers or spec.proline_puckers:
                motif += (
                    " ; cause connue : le résidu restauré par la référence n'a aucune décision "
                    "par résidu (rotamère déclaré ou pucker), et il ne peut pas en avoir, "
                    "puisque la configuration du peptide substitué refuse une étiquette qui ne "
                    "nomme aucun de ses résidus — limitation déclarée de M11B.1"
                )
            context.journal.record(
                "aza_reference_refused",
                "construction de référence refusée : les trois parties du critère 2 n'ont aucun "
                "point de comparaison et sont rapportées « non exécutées »",
                error_type=type(error).__name__,
                cause=str(error),
                reference_sequence=reference_peptide.three_letter_sequence,
            )
            return None, motif
        context.journal.record(
            "aza_reference_built",
            "construction de référence du peptide tout standard, pour mesurer l'empreinte de la "
            "substitution ; aucun fichier n'en est écrit",
            reference_sequence=reference_peptide.three_letter_sequence,
            net_charge=protonation.net_charge,
            atoms=len(built.structure.atoms),
        )
        return built, None


def _residue_atoms(output: BuildOutput) -> dict[str, tuple[ResidueId, list[Atom]]]:
    """Étiquette → (identifiant du résidu, ses atomes), pour mesurer une jonction."""
    grouped: dict[str, tuple[ResidueId, list[Atom]]] = {}
    for atom in output.built.structure.atoms:
        label = atom.residue_id.label()
        entry = grouped.get(label)
        if entry is None:
            grouped[label] = (atom.residue_id, [atom])
        else:
            entry[1].append(atom)
    return grouped


def built_ends(output: BuildOutput) -> PeptideEnds:
    """Extrémités du peptide construit, dans la forme qu'attend `judge_peptide_ends`.

    Le groupe terminal est reconnu par le rôle que le constructeur lui a donné (`ResidueRole.cap`,
    vrai pour ACE, NH2 et NME), jamais par son nom. La jonction entre le groupe et le squelette
    est **mesurée** sur les coordonnées construites, par le même code que l'extraction
    (`junction_between`) : rien n'est supposé lié.
    """
    sites = output.built.sites
    body = [site.label for site in sites if not site.role.cap]
    if not body:
        raise ConfigurationError(
            "construction sans résidu de squelette : aucune extrémité à juger "
            f"({len(sites)} groupe(s) terminal(aux) seulement)"
        )
    labels = [site.label for site in sites]
    first, last = labels.index(body[0]), labels.index(body[-1])
    n_cap = labels[first - 1] if first > 0 and sites[first - 1].role.cap else None
    c_cap = labels[last + 1] if last + 1 < len(labels) and sites[last + 1].role.cap else None
    atoms = _residue_atoms(output)
    n_junction: Junction | None = (
        junction_between(atoms[n_cap], atoms[body[0]]) if n_cap is not None else None
    )
    c_junction: Junction | None = (
        junction_between(atoms[body[-1]], atoms[c_cap]) if c_cap is not None else None
    )
    peptide = output.peptide
    return PeptideEnds(
        peptide,
        f"{body[0]}…{body[-1]}",
        (
            (N_SIDE, peptide.n_terminus.key, n_cap, n_junction),
            (C_SIDE, peptide.c_terminus.key, c_cap, c_junction),
        ),
    )


def built_terminal_caps(output: BuildOutput) -> CheckResult:
    """`structure.terminal_caps` en voie séquence (étape 10, M10.1).

    La déclaration vient du `Peptide`, pas du nom du résidu : `declaration_from_name=False`,
    donc des atomes conformes sous un nom discordant sont un avertissement, le `FAIL` étant
    réservé à la voie structure 3D, où le nom **est** la déclaration (Q-M42b-2). Les deux
    coïncident ici par construction, puisque c'est le constructeur qui nomme le groupe d'après
    l'extrémité du peptide ; un écart signalerait une incohérence interne, à relire.
    """
    return judge_peptide_ends(
        output.built.structure.atoms,
        [built_ends(output)],
        declaration_from_name=False,
    )


BUILD_CHECKS: tuple[Check[BuildOutput], ...] = (
    Check(
        MISSING_HEAVY_ATOMS,
        "atomes lourds du CCD versionné présents, hors atomes partants",
        lambda output: missing_heavy_atoms(output.residues()),
        checklist_item="structure.missing_atoms",
    ),
    Check(
        TERMINAL_CAPS,
        "groupes terminaux construits jugés sur leurs atomes lourds et leur liaison",
        built_terminal_caps,
        checklist_item="structure.termini",
    ),
    Check(
        CHIRALITY,
        "centres R/S conformes au CCD (signe du volume orienté)",
        lambda output: chirality(output.residues(), templates=output.templates()),
        checklist_item="structure.stereochemistry",
    ),
    Check(
        HYDROGENS,
        "hydrogènes cohérents avec le pH retenu (inventaire, porteurs, longueurs)",
        lambda output: hydrogens(output.hydrogen_output()),
        checklist_item="structure.hydrogens_ph",
    ),
    Check(
        CLASHES_INTRACHAIN,
        "aucun chevauchement intrachaîne sérieux (Williams 2018, Word 1999a)",
        lambda output: clashes_intrachain(output.hydrogen_output()),
        checklist_item="structure.clashes",
    ),
)
"""Les cinq contrôles `structure.*` applicables en voie séquence, jugés par `BuildStage`.

Ce sont les cinq que l'audit rendait « demandé mais non exécuté » avant M10.1. Les deux autres
contrôles de structure n'y sont pas, et l'audit les rend « non applicable » en voie séquence :
`structure.junction_assessment` et `structure.altlocs_resolved` jugent ce qu'un fichier déclare,
qu'une séquence ne porte pas.
"""


def build_checks_for(spec: BuildSpec) -> tuple[Check[BuildOutput], ...]:
    """Contrôles de l'étape de construction, selon qu'une substitution aza-β³ est déclarée.

    Les quatre contrôles de 11B ne sont joints que lorsqu'il y a une substitution : un contrôle
    d'étape ne peut pas rendre « non applicable » (`run_stage` le refuse), et les rendre sur une
    préparation sans substitution exigerait d'inventer un état. Sans substitution, la liste est
    exactement celle de M10.1, inchangée.
    """
    if not spec.aza_substitutions:
        return BUILD_CHECKS
    # Reconstruit champ par champ, le typage n'autorisant pas `dataclasses.replace` à changer
    # le paramètre de type du `Check`. Le risque relevé à la revue n° 36 de M11B.1 — un champ
    # ajouté à `Check` serait perdu ici en silence — est fermé par
    # `test_k_the_check_contract_has_exactly_the_fields_this_module_copies`, qui échoue dès que
    # `Check` en gagne un.
    aza: tuple[Check[BuildOutput], ...] = tuple(
        Check(
            check.check_id,
            check.description,
            _as_aza(check.function),
            checklist_item=check.checklist_item,
        )
        for check in AZA_CHECKS
    )
    return BUILD_CHECKS + aza


def _as_aza(
    function: Callable[[AzaSubject], CheckResult],
) -> Callable[[BuildOutput], CheckResult]:
    """`BuildOutput` satisfait `AzaSubject` ; cette fonction ne fait que le dire au typage."""
    return function
