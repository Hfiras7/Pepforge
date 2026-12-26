"""Exceptions dédiées de PepForge.

Règle du projet : une erreur de chimie ou de paramétrage lève toujours une
exception explicite, jamais un avertissement silencieux.
"""

from enum import StrEnum


class PepForgeError(Exception):
    """Classe de base de toutes les erreurs PepForge."""


class SequenceParseError(PepForgeError):
    """La séquence fournie ne peut pas être interprétée."""


class UnknownResidueError(PepForgeError):
    """Un résidu n'existe pas dans la bibliothèque chargée."""


class UnknownTerminusError(PepForgeError):
    """Une extrémité N- ou C-terminale n'est pas reconnue."""


class PeptideModelError(PepForgeError):
    """La représentation du peptide est incohérente.

    Position hors bornes, liaison d'un résidu à lui-même, liaison ou
    modification déclarée deux fois, clé interne mal formée, ou opération qui
    ferait disparaître en silence une liaison ou une modification déclarée.
    """


class UnsupportedFeatureError(PepForgeError):
    """Une déclaration du peptide n'est pas encore prise en charge par l'étape.

    Levée par une étape qui reçoit une déclaration (modification de chaîne
    latérale, liaison non linéaire) qu'elle ne sait pas traiter : le peptide
    est refusé plutôt que traité sans elle, ce qui serait une erreur silencieuse.
    """


class BuildRefusedError(UnsupportedFeatureError):
    """Le constructeur 3D refuse un peptide qu'il ne sait pas construire sans inventer.

    `refusal` est un identifiant stable du motif (`proline_ring_no_closure`,
    `disulfide_not_built`...) ; le message commence par le libellé nommé du refus
    (module 5, M5.2.2 : « Pro : φ hors de la plage de fermeture du cycle », par exemple).
    """

    def __init__(
        self,
        message: str,
        refusal: str,
        overlaps: tuple[str, ...] = (),
        *,
        overlaps_computed: bool = False,
        overlaps_error: str | None = None,
    ) -> None:
        super().__init__(message)
        self.refusal = refusal
        self.overlaps = overlaps
        """Refus de la garde de contact (M5.3, Q-M5.3-6) : chevauchements que
        `structure.clashes_intrachain` aurait trouvés sur le peptide construit sans garde."""
        self.overlaps_computed = overlaps_computed
        """Vrai seulement si ce diagnostic a été calculé (M5.3b, R2) : une liste `overlaps`
        vide ne dit « aucun chevauchement » que si ce champ est vrai."""
        self.overlaps_error = overlaps_error
        """Nom du type de l'exception qui a empêché le diagnostic, sinon `None` ; le message
        de l'exception reste dans le texte du refus (décision de Firas, 5 décembre 2026)."""

    def __reduce__(self) -> tuple[object, ...]:
        return (
            _rebuild_build_refused,
            (
                type(self),
                str(self),
                self.refusal,
                self.overlaps,
                self.overlaps_computed,
                self.overlaps_error,
            ),
        )


def _rebuild_build_refused(
    cls: type[BuildRefusedError],
    message: str,
    refusal: str,
    overlaps: tuple[str, ...],
    overlaps_computed: bool,
    overlaps_error: str | None,
) -> BuildRefusedError:
    """Reconstruction après pickle, champs nommés compris."""
    return cls(
        message,
        refusal,
        overlaps,
        overlaps_computed=overlaps_computed,
        overlaps_error=overlaps_error,
    )


class ChemistryError(PepForgeError):
    """Incohérence chimique (valence, stéréochimie, charge nette inattendue...)."""


class FragmentChemistryError(ChemistryError):
    """La chimie d'un fragment lu (SMILES, MOL/SDF) est incohérente.

    Levée par `io.fragment` quand la bibliothèque de lecture refuse le fragment
    (valence impossible, cycle aromatique non kékulisable) ou quand ce qui est lu
    contredit la déclaration de l'appelant (charge nette, centre stéréogène).
    Le message reprend tel quel le motif rendu par la bibliothèque, avec sa
    version, et ne tente aucun rattrapage.
    """


class FragmentFormatError(PepForgeError):
    """Le texte ou le fichier d'un fragment n'est pas lisible dans le format déclaré.

    Chaîne SMILES mal formée, bloc MOL illisible, fichier `.sdf` à plusieurs
    enregistrements (aucun n'est choisi à la place de l'utilisateur), extension
    non reconnue. Le motif rendu par la bibliothèque de lecture est repris tel quel.
    """


class FragmentPerceptionError(FragmentChemistryError):
    """Un fragment lu demande une perception que PepForge n'accepte pas en silence.

    Hydrogène implicite, aromaticité perçue, stéréochimie déduite d'une structure
    2D : chacune est relevée et soumise à une déclaration explicite de l'appelant
    (`io.fragment`). Sans cette déclaration, la lecture est refusée plutôt
    qu'acceptée avec une hypothèse.
    """


class ResidueNameTooLongError(PepForgeError):
    """Un nom de résidu dépasse la longueur que les fichiers écrits peuvent porter.

    Mesure de M11.0 sur le psfgen figé : un nom plus long est accepté par
    `writepsf`, mais `writepdb` le **tronque silencieusement** à quatre
    caractères (code 0, aucun avertissement). L'écriture refuse donc le nom au
    lieu de produire deux fichiers discordants (prévention) ; la relecture
    compare les deux fichiers (détection).
    """


class MissingParameterError(PepForgeError):
    """Un paramètre de champ de force est absent pour un résidu ou un fragment."""


class ReferenceDataError(PepForgeError):
    """Une donnée chimique de référence manque, est mal formée ou n'a pas de source.

    Par exemple un pKa à `null` dans `ionizable_groups.yaml`, un pKa dont la
    source n'est pas déclarée, un résidu non standard dont les groupes
    ionisables ne sont pas décrits, ou une extrémité que le fichier ne classe
    ni ionisable ni non ionisable. La donnée n'est jamais supposée : le fichier
    ou le peptide est refusé.
    """


class ConfigurationError(PepForgeError):
    """La configuration de préparation est incomplète ou incohérente."""


class WaterBoxError(ConfigurationError):
    """Boîte d'eau déclarée illisible, d'empreinte différente ou de contenu non conforme
    (étape 8) : la boîte est refusée, jamais remplacée."""


class SolvationRefusedError(PepForgeError):
    """L'étape de solvatation refuse un système qu'elle ne sait pas construire sans inventer
    (étape 8, M8.1).

    `refusal` est un identifiant stable du motif (`not_neutralized`, `box_not_contained`,
    `not_enough_ion_sites`...) ; le message commence par son libellé nommé.
    """

    def __init__(self, message: str, refusal: str) -> None:
        super().__init__(message)
        self.refusal = refusal

    def __reduce__(self) -> tuple[object, ...]:
        return (type(self), (str(self), self.refusal))


class ExternalToolError(PepForgeError):
    """Un exécutable externe (tleap, antechamber, gmx, psfgen...) a échoué."""


class StructureError(PepForgeError):
    """Structure 3D incohérente (atomes manquants, chevauchements, chaîne rompue...)."""


class StructureFormatError(StructureError):
    """Un fichier de structure est mal formé, d'un format non reconnu, ou lu de façon incomplète.

    Exemples : coordonnée illisible ou non finie, format annoncé par l'extension
    différent du contenu, nombre d'atomes lus différent du nombre d'atomes du
    fichier, modèle non choisi dans un fichier multi-modèles.
    """


class TerminusPositionError(StructureFormatError):
    """Position d'une extrémité ionisable introuvable ou hors de place dans un `.psf` relu.

    `GroupAssignment.site` vaut `N` ou `C` pour une extrémité : sa position est **lue** sur la
    ligne `REMARKS patch` du `.psf` (arbitrage de Firas du 10 décembre 2026, Q-M7.2b.0-3,
    option A), et doit être le premier ou le dernier résidu. Aucune attribution par défaut.
    """


class RetrievalError(StructureError):
    """Un fichier de structure n'a pas pu être obtenu (disque ou URL), ou il est refusé.

    Exemples : fichier absent, schéma d'URL refusé, délai dépassé, taille au-delà
    du plafond, réponse HTML, téléchargement tronqué.
    """


class QualityCheckError(PepForgeError):
    """Un contrôle qualité bloquant a échoué à la sortie d'une étape du pipeline."""

    def __init__(self, stage: str, failures: list[str]) -> None:
        self.stage = stage
        self.failures = failures
        details = "; ".join(failures)
        super().__init__(f"Étape « {stage} » : contrôle(s) en échec : {details}")


class ReportWriteError(PepForgeError):
    """Le rapport de préparation (`rapport.yaml`, `rapport.md`) n'a pas pu s'écrire après une
    étape réussie : disque plein, droits refusés, fichier verrouillé (étape 10, revue de code
    n° 9 de M10.1). La préparation s'arrête ; l'étape reste terminée, et le rapport partiel,
    quand sa seconde tentative s'écrit, nomme l'échec. Une erreur d'entrée-sortie levée par une
    étape elle-même n'en est jamais une : elle reste un défaut, relevé tel quel."""


class ExternalRunFailedError(QualityCheckError):
    """Passage par un outil externe en échec classé (étape 7, arbitrage M7.0 de Firas).

    Porte la catégorie (construite sur une erreur provoquée de M7.0), le code de retour, la
    ligne exacte de la sortie et le chemin du journal. Les fichiers écrits sont conservés,
    marqués « non vérifiés » : ni correction automatique, ni relance, ni repli.
    """

    def __init__(
        self,
        stage: str,
        failures: list[str],
        *,
        category: str | None,
        returncode: int | None,
        line: str | None,
        log: object,
        files: dict[str, object],
    ) -> None:
        super().__init__(stage, failures)
        self.category = category
        self.returncode = returncode
        self.line = line
        self.log = log
        self.files = files


class ExtractionRefusedError(StructureError):
    """L'extraction d'un peptide depuis une chaîne de structure est refusée.

    Porte le rapport d'extraction complet (`report`), pour que le refus soit
    expliqué jonction par jonction et composant par composant.
    """

    def __init__(self, message: str, report: object) -> None:
        super().__init__(message)
        self.report = report


class RefusalCategory(StrEnum):
    """Catégorie typée d'un motif de refus de la sélection (module 4, M4.2b ; Q-M42b-1).

    Lue par `structure.altlocs_resolved` pour traduire un refus en résultat de contrôle,
    sans jamais lire le texte du message : `UNRESOLVED` et `OUTPUT_UNRESOLVED` donnent un
    `FAIL` « altloc ouvert », toute autre catégorie un `FAIL` « non exécuté » avec sa cause.
    """

    UNRESOLVED = "non_résolu"
    """Conformations alternatives sans choix dans une chaîne sélectionnée."""

    MIXED = "mélange"
    """Mélange de conformations non déclaré sur une jonction."""

    LABEL_ABSENT = "étiquette_absente"
    """Étiquette choisie absente d'un résidu (aucun repli)."""

    FINGERPRINT = "empreinte"
    """SHA-256 du contenu différent de celui de la configuration."""

    REVISION = "révision"
    """Même SHA-256, révision déclarée différente de celle du fichier."""

    DECISION = "décision"
    """Décision sans objet (choix ou mélange déclaré qui ne vise rien)."""

    MICROHETEROGENEITY = "microhétérogénéité"
    """Deux noms de résidu à une même position, refusés même avec un choix."""

    OUTPUT_UNRESOLVED = "sortie_non_résolue"
    """Contrôle de sortie de la sélection : altloc ou atome en double restant."""


class SelectionRefusedError(StructureError):
    """La sélection déclarée (`structure_selection`, étape B) ne s'applique pas au fichier.

    Empreinte ou révision différente, conformation alternative non résolue ou absente,
    mélange de conformations non déclaré, décision sans objet, microhétérogénéité. Tous
    les motifs trouvés sont portés par `reasons`, chacun nommé, et `categories` donne la
    catégorie typée de chacun, dans le même ordre (M4.2b) : aucun n'est corrigé ni
    contourné. Un modèle absent est un `StructureFormatError` et une configuration
    incomplète un `ConfigurationError`, levés avant la sélection.
    """

    def __init__(
        self,
        message: str,
        reasons: tuple[str, ...],
        categories: tuple[RefusalCategory, ...],
    ) -> None:
        if len(reasons) != len(categories) or not reasons:
            raise ValueError(
                "SelectionRefusedError : un motif au moins, et une catégorie par motif"
            )
        if not all(isinstance(c, RefusalCategory) for c in categories):
            raise TypeError("SelectionRefusedError : catégories `RefusalCategory` attendues")
        super().__init__(message)
        self.reasons = reasons
        self.categories = categories

    def __reduce__(self) -> str | tuple[object, ...]:
        """Copie et sérialisation (`pickle`, processus parallèles) avec motifs et catégories."""
        return (type(self), (str(self), self.reasons, self.categories))
