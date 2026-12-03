"""Niveaux de vérification demandés, et audit de ce qui a réellement été exécuté.

Ce module répond à une exigence précise : l'utilisateur choisit jusqu'où pousser
la vérification d'une sortie (`ValidationLevel`), et **à chaque contrôle du
niveau demandé qui n'a pas pu être exécuté, l'outil signale une erreur**. C'est
le pendant, à l'échelle du protocole entier, de la règle du module
`pepforge.checks.inventory` : « je n'ai pas pu contrôler » ne se lit jamais
comme « tout va bien ».

Sans ce module, un niveau de validation serait une promesse : l'utilisateur
demanderait le niveau 3, l'outil exécuterait ce qu'il sait faire, et le rapport
ne dirait pas que les profils de torsion n'ont jamais été calculés. Ici, chaque
contrôle du catalogue de `docs/ARCHITECTURE.md` section 18 est déclaré avec son
niveau et son état de disponibilité, et `audit()` compare le catalogue aux
résultats réellement produits.

Le module est pur : il ne lance aucun contrôle et n'appelle aucun outil externe.
Il ne fait que confronter ce qui était demandé à ce qui a été rendu.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field

from pepforge.checks.base import CheckResult, Status
from pepforge.config import ValidationLevel


@dataclass(frozen=True)
class Control:
    """Un contrôle du catalogue de la section 18, avec son niveau et son état."""

    control_id: str
    """Identifiant, identique au `check_id` du résultat qui le satisfait."""

    level: ValidationLevel
    label: str

    available: bool
    """`True` si PepForge sait exécuter ce contrôle aujourd'hui."""

    pending_step: str | None = None
    """Étape de `docs/PLAN-CONSTRUCTION.md` qui le rendra disponible, le cas échéant."""

    checklist_item: str | None = None

    not_verified_fails_from: ValidationLevel | None = None
    """Niveau à partir duquel un résultat « non vérifié » sans décision explicite devient un
    échec dans l'audit (`None` : il reste « non vérifié » à tout niveau)."""

    expected_face: str = field(kw_only=True)
    """Face **attendue** du contrôle : ce contre quoi le résultat produit est comparé, et
    d'où cette attente est tirée (représentation interne, module, donnée sourcée). Obligatoire
    pour chaque contrôle du catalogue (module 4, M4.1) ; une description, jamais une valeur
    numérique de référence."""


UNDECIDED_DETAIL = "non_décidées"
"""Clé des détails d'un résultat « non vérifié » : éléments non jugés **sans** décision
explicite (séparés par « ; »). Vide : chaque élément a sa décision justifiée. Absente : les
décisions ne sont pas vérifiables, et l'audit rend un échec à partir du seuil du contrôle."""

CONTROLS: tuple[Control, ...] = (
    # Niveau 0 : conformité des fichiers. Tous portés par `checks.inventory.compare`,
    # sauf la géométrie, qui demande l'étape de contrôles de structure.
    Control(
        "inventory.residue_sequence",
        ValidationLevel.FILE_CONFORMITY,
        "séquence et ordre des résidus",
        available=True,
        checklist_item="structure.residue_count",
        expected_face=(
            "codes et ordre des résidus du `Peptide` (`checks.inventory.expected_from_peptide`)"
        ),
    ),
    Control(
        "inventory.atom_counts",
        ValidationLevel.FILE_CONFORMITY,
        "nombre d'atomes par résidu",
        available=True,
        checklist_item="structure.missing_atoms",
        expected_face=(
            "nombre d'atomes de chaque résidu d'après le `Peptide` et la bibliothèque de résidus"
        ),
    ),
    Control(
        "inventory.backbone_bonds",
        ValidationLevel.FILE_CONFORMITY,
        "liaisons du squelette, donc absence de rupture de chaîne",
        available=True,
        expected_face=("une liaison C(i)–N(i+1) par paire de résidus consécutifs du `Peptide`"),
    ),
    Control(
        "inventory.n_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité N conforme au patch demandé",
        available=True,
        expected_face=(
            "extrémité N déclarée dans le `Peptide` (clé interne, pas un nom de champ de force)"
        ),
    ),
    Control(
        "inventory.c_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité C conforme au patch demandé",
        available=True,
        expected_face=(
            "extrémité C déclarée dans le `Peptide` (clé interne, pas un nom de champ de force)"
        ),
    ),
    Control(
        "inventory.disulfides",
        ValidationLevel.FILE_CONFORMITY,
        "ponts disulfure effectivement présents",
        available=True,
        checklist_item="structure.links_and_modifications",
        expected_face=("ponts disulfure déclarés dans le `Peptide`"),
    ),
    Control(
        "inventory.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette relue dans le fichier produit",
        available=True,
        checklist_item="parametrisation.net_charge",
        expected_face=(
            "charge nette du `Peptide` calculée par le module 2 (protonation au pH retenu)"
        ),
    ),
    Control(
        "inventory.cmap_terms",
        ValidationLevel.FILE_CONFORMITY,
        "nombre de termes CMAP, aucun omis silencieusement",
        available=True,
        expected_face=(
            "termes CMAP attendus depuis le `Peptide` et le `ParameterSet` (aucun pour un résidu "
            "aza-β³)"
        ),
    ),
    # Module 4 (contrôles de structure), arbitrage de Firas du 2 décembre 2026. Une
    # jonction `not_assessable` (HYP, MSE, N-méthylés, aza-β³ : aucune référence publiée)
    # est « non vérifiée » aux niveaux 0 et 1 ; à partir du niveau 2, elle est un échec,
    # sauf décision explicite et justifiée (`structure_selection.accept_not_assessable`),
    # ou jugement par 11D (`geometry.vs_quantum_fragment`, pas encore disponible).
    Control(
        "structure.junction_assessment",
        ValidationLevel.FILE_CONFORMITY,
        "chaque jonction jugée contre une référence publiée",
        available=True,
        checklist_item="structure.junction_geometry",
        not_verified_fails_from=ValidationLevel.STRUCTURAL_COHERENCE,
        expected_face=(
            "statut de chaque jonction (étape A) contre les références publiées de "
            "`structure_geometry.yaml` ; sans référence (`not_assessable`) : décision justifiée "
            "`accept_not_assessable`, ou jugement par l'étape 11D"
        ),
    ),
    # Déclarés au catalogue en M4.1, écrits en M4.2 : d'ici là, l'audit les rapporte en
    # échec « pas encore implémenté », jamais en silence.
    Control(
        "structure.altlocs_resolved",
        ValidationLevel.FILE_CONFORMITY,
        "conformations alternatives résolues dans les chaînes sélectionnées",
        available=False,
        pending_step="4 (M4.2, contrôles de structure)",
        checklist_item="structure.altlocs",
        expected_face=(
            "aucun indicateur d'altloc dans les chaînes sélectionnées par le bloc "
            "`structure_selection` (étape B)"
        ),
    ),
    Control(
        "structure.missing_heavy_atoms",
        ValidationLevel.FILE_CONFORMITY,
        "aucun atome lourd manquant, d'après le dictionnaire des composants de la wwPDB",
        available=False,
        pending_step="4 (M4.2, contrôles de structure)",
        checklist_item="structure.missing_atoms",
        expected_face=(
            "atomes lourds de chaque composant d'après le dictionnaire des composants de la wwPDB"
            " (CCD versionné), hors atomes partants"
        ),
    ),
    Control(
        "structure.terminal_caps",
        ValidationLevel.FILE_CONFORMITY,
        "extrémités jugées sur les atomes du groupe terminal, pas sur son nom",
        available=False,
        pending_step="4 (M4.2, contrôles de structure)",
        checklist_item="structure.termini",
        expected_face=(
            "groupe terminal déclaré dans le `Peptide`, reconnu par ses atomes lourds (NH2 : un N"
            " seul ; NME : N–C), le nom n'étant qu'un indice"
        ),
    ),
    Control(
        "structure.chirality",
        ValidationLevel.FILE_CONFORMITY,
        "configuration des centres chiraux conforme au dictionnaire des composants",
        available=False,
        pending_step="4 (M4.2, contrôles de structure)",
        checklist_item="structure.stereochemistry",
        expected_face=(
            "configuration R/S de `pdbx_stereo_config` du CCD (Cα des acides aminés chiraux, CB "
            "de THR et d'ILE)"
        ),
    ),
    Control(
        "structure.hydrogens",
        ValidationLevel.FILE_CONFORMITY,
        "hydrogènes présents et cohérents avec le pH retenu",
        available=False,
        pending_step="4 (M4.2, contrôles de structure ; jugés après l'étape 5)",
        checklist_item="structure.hydrogens_ph",
        expected_face=(
            "hydrogènes attendus pour l'état de protonation du module 2 au pH retenu (jugés après"
            " l'étape 5)"
        ),
    ),
    Control(
        "structure.geometry",
        ValidationLevel.FILE_CONFORMITY,
        "aucune coordonnée aberrante ni recouvrement d'atomes",
        available=False,
        pending_step="4 (contrôles de structure)",
        checklist_item="structure.clashes",
        expected_face=(
            "aucune coordonnée aberrante ni chevauchement ; seuil à tirer d'une source publiée "
            "(non vérifié avant l'étape 5)"
        ),
    ),
    # Contrôles de fin de script (règle de travail 5 ; arbitrage Q-M4-6 de Firas). Inscrits
    # au catalogue dès M4.1 avec leur face attendue ; la face produite ne peut être lue
    # qu'avec la topologie écrite à l'étape 7 : d'ici là, l'audit les rapporte en échec
    # « pas encore implémenté (7) », jamais en silence.
    Control(
        "script.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette relue dans les fichiers produits par le script",
        available=False,
        pending_step="7",
        checklist_item="parametrisation.net_charge",
        expected_face=(
            "charge du `Peptide` par le module 2 ; complexe : par chaîne, puis au total"
        ),
    ),
    Control(
        "script.atom_count",
        ValidationLevel.FILE_CONFORMITY,
        "nombre d'atomes relu dans les fichiers produits par le script",
        available=False,
        pending_step="7",
        checklist_item="structure.missing_atoms",
        expected_face=("atomes attendus depuis le `Peptide` et la bibliothèque de résidus"),
    ),
    Control(
        "script.missing_parameters",
        ValidationLevel.FILE_CONFORMITY,
        "aucun paramètre manquant dans les fichiers produits ni dans le journal de l'outil",
        available=False,
        pending_step="7",
        checklist_item="parametrisation.missing_parameters",
        expected_face=(
            "aucun paramètre manquant ; rattaché à `energy.single_point` et à la relecture du "
            "journal de `psfgen`"
        ),
    ),
    Control(
        "script.termini",
        ValidationLevel.FILE_CONFORMITY,
        "extrémités du système produit jugées par leurs atomes, pas par leur nom",
        available=False,
        pending_step="7",
        checklist_item="structure.termini",
        expected_face=(
            "NH2 → amide, NME → N-méthylamide (règle d'atomes lourds) ; noms propres au moteur "
            "fixés à l'étape 6"
        ),
    ),
    # Niveau 1 : cohérence numérique. Demande le moteur installé.
    Control(
        "energy.single_point",
        ValidationLevel.NUMERIC_COHERENCE,
        "énergie en point unique, chargement du système sans paramètre manquant",
        available=False,
        pending_step="7 (topologie pour NAMD)",
        expected_face=(
            "système chargé par le moteur sans paramètre manquant, énergie en point unique finie"
        ),
    ),
    Control(
        "energy.minimization",
        ValidationLevel.NUMERIC_COHERENCE,
        "minimisation courte qui converge",
        available=False,
        pending_step="9 (protocole de simulation)",
        expected_face=("minimisation courte convergée selon le critère du protocole (étape 9)"),
    ),
    Control(
        "geometry.after_minimization",
        ValidationLevel.NUMERIC_COHERENCE,
        "géométrie conservée après minimisation",
        available=False,
        pending_step="9 (protocole de simulation)",
        expected_face=("géométrie de départ conservée après minimisation"),
    ),
    # Niveau 2 : cohérence structurale.
    Control(
        "dynamics.short_stability",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "dynamique courte : liaison N–N stable, ω proche de la planéité",
        available=False,
        pending_step="9 (protocole de simulation)",
        expected_face=(
            "liaison N–N stable et ω proche de la planéité au cours d'une dynamique courte"
        ),
    ),
    Control(
        "geometry.vs_quantum_fragment",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "géométrie du résidu aza comparée au fragment capé optimisé en quantique",
        available=False,
        pending_step="11D (dérivation quantique)",
        expected_face=(
            "géométrie du fragment capé optimisée au niveau de théorie de la bibliothèque (étape "
            "11D)"
        ),
    ),
    # Niveau 3 : cohérence énergétique.
    Control(
        "torsion.profile_vs_quantum",
        ValidationLevel.ENERGETIC_COHERENCE,
        "profils de torsion du champ de force contre quantique, dont N–N",
        available=False,
        pending_step="11D (dérivation quantique)",
        expected_face=("profils de torsion quantiques de la bibliothèque, dont N–N (étape 11D)"),
    ),
    Control(
        "dynamics.replicas_converge",
        ValidationLevel.ENERGETIC_COHERENCE,
        "répliques indépendantes convergeant vers les mêmes populations",
        available=False,
        pending_step="14 (analyses)",
        expected_face=("mêmes populations conformationnelles entre répliques indépendantes"),
    ),
    Control(
        "dynamics.control_peptide",
        ValidationLevel.ENERGETIC_COHERENCE,
        "peptide témoin non modifié, en CHARMM36m pur, mêmes conditions",
        available=False,
        pending_step="14 (analyses)",
        expected_face=(
            "comportement du peptide témoin non modifié, en CHARMM36m pur, dans les mêmes "
            "conditions"
        ),
    ),
    # Niveau 4 : accord expérimental. Hors de l'outil par nature.
    Control(
        "experiment.nmr",
        ValidationLevel.EXPERIMENTAL_AGREEMENT,
        "confrontation aux données RMN du peptide",
        available=False,
        pending_step="hors outil : confrontation manuelle",
        expected_face=("données RMN du peptide (confrontation manuelle)"),
    ),
    Control(
        "experiment.affinity",
        ValidationLevel.EXPERIMENTAL_AGREEMENT,
        "confrontation aux mesures d'affinité et de spécificité du complexe",
        available=False,
        pending_step="hors outil : confrontation manuelle",
        expected_face=("mesures d'affinité et de spécificité du complexe (confrontation manuelle)"),
    ),
)


def requested(level: ValidationLevel) -> tuple[Control, ...]:
    """Contrôles exigés par un niveau, les niveaux inférieurs compris.

    Les niveaux sont cumulatifs : un niveau 3 qui n'aurait pas vérifié la
    conformité des fichiers ne voudrait rien dire.
    """
    return tuple(c for c in CONTROLS if c.level <= level)


def unavailable(level: ValidationLevel) -> tuple[Control, ...]:
    """Contrôles du niveau demandé que PepForge ne sait pas encore exécuter.

    Permet d'avertir l'utilisateur **avant** de lancer une préparation longue,
    plutôt que de le découvrir dans le rapport final.
    """
    return tuple(c for c in requested(level) if not c.available)


def audit(level: ValidationLevel, produced: Iterable[CheckResult]) -> list[CheckResult]:
    """Confronte les contrôles exigés par `level` aux résultats réellement produits.

    Retourne un résultat par contrôle exigé :

    - le résultat produit lui-même, s'il existe ;
    - un `FAIL` « pas encore implémenté » si l'outil ne sait pas le faire ;
    - un `FAIL` « demandé mais non exécuté » sinon, c'est-à-dire quand l'outil
      saurait le faire mais que l'étape ne l'a pas lancé.

    Les deux derniers cas sont le cœur du mécanisme : demander un niveau et ne
    pas l'obtenir est une erreur, pas un silence.

    Un résultat « non vérifié » (`Status.NOT_VERIFIED`) n'est jamais rendu comme
    réussi. Si son contrôle a un `not_verified_fails_from` atteint par `level`, et
    qu'un élément n'a pas de décision explicite (`UNDECIDED_DETAIL`), il devient un
    `FAIL` ; sinon il reste « non vérifié », décisions comprises dans ses détails.
    """
    by_id = {result.check_id: result for result in produced}
    results: list[CheckResult] = []
    for control in requested(level):
        existing = by_id.get(control.control_id)
        if existing is not None:
            results.append(_weigh_not_verified(control, level, existing))
            continue
        if not control.available:
            reason = (
                f"pas encore implémenté dans PepForge ({control.pending_step})"
                if control.pending_step
                else "pas encore implémenté dans PepForge"
            )
        else:
            reason = "demandé mais non exécuté par cette préparation"
        results.append(
            CheckResult(
                check_id=control.control_id,
                status=Status.FAIL,
                message=f"niveau {int(control.level)} — {control.label} : {reason}",
                checklist_item=control.checklist_item,
                details={
                    "niveau_demandé": str(int(level)),
                    "niveau_du_contrôle": str(int(control.level)),
                    "disponible": str(control.available),
                    "face_attendue": control.expected_face,
                },
            )
        )
    return results


def _weigh_not_verified(
    control: Control, level: ValidationLevel, result: CheckResult
) -> CheckResult:
    """Poids d'un résultat « non vérifié » selon le niveau demandé (arbitrage Q-M4-3)."""
    threshold = control.not_verified_fails_from
    if result.status is not Status.NOT_VERIFIED or threshold is None or level < threshold:
        return result
    if UNDECIDED_DETAIL not in result.details:
        # Échec fermé : sans la clé, rien ne prouve que chaque élément a sa décision.
        undecided = f"détail « {UNDECIDED_DETAIL} » absent : décisions non vérifiables"
    else:
        undecided = result.details[UNDECIDED_DETAIL]
        if not undecided:
            return result
    return CheckResult(
        check_id=result.check_id,
        status=Status.FAIL,
        message=(
            f"niveau {int(level)} — {control.label} : non vérifié sans décision explicite "
            f"à partir du niveau {int(threshold)} ({undecided})"
        ),
        checklist_item=result.checklist_item,
        details={
            **result.details,
            "niveau_demandé": str(int(level)),
            "non_vérifié_échoue_dès": str(int(threshold)),
            "face_attendue": control.expected_face,
        },
    )
