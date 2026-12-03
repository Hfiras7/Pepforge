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

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

from pepforge.checks.base import CheckResult, Status
from pepforge.config import INPUT_ROUTE_LABELS, InputRoute, ValidationLevel
from pepforge.exceptions import ConfigurationError

ALL_ROUTES: frozenset[InputRoute] = frozenset(InputRoute)
"""Les trois voies d'entrée : contrôle exigé quelle que soit l'entrée de la préparation."""

STRUCTURE_3D_ONLY: frozenset[InputRoute] = frozenset({InputRoute.STRUCTURE_3D})
"""Voie structure 3D seule : contrôle propre à une structure importée (jonctions, altlocs)."""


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

    routes: frozenset[InputRoute] = field(kw_only=True)
    """Voies d'entrée auxquelles le contrôle s'applique (module 4, M4.2a ; Q-M42-1). Obligatoire,
    sans valeur par défaut : un contrôle qui ne les déclare pas ne se construit pas. Pour une
    autre voie, l'audit le rend « non applicable », jamais réussi ni passé sous silence."""

    def __post_init__(self) -> None:
        if not self.routes or not all(isinstance(r, InputRoute) for r in self.routes):
            raise ValueError(
                f"contrôle {self.control_id!r} : `routes` doit nommer au moins une voie "
                "`InputRoute`"
            )


OUTSIDE_CATALOGUE_NOTE = "hors catalogue, non pris en compte dans le verdict"
"""Mention portée par un `FAIL` hors catalogue placé en tête de l'audit (M4.2a)."""

OUTSIDE_LEVEL_NOTE = "contrôle d'un niveau non demandé, non pris en compte dans le verdict"
"""Mention portée par un `FAIL` d'un contrôle du catalogue au-dessus du niveau demandé."""

OUTSIDE_CATALOGUE_DETAIL = "hors_catalogue"
"""Clé des détails qui marque un `FAIL` placé en tête de l'audit (hors catalogue ou hors du
niveau demandé) ; sa valeur est la mention correspondante."""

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
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=(
            "nombre d'atomes de chaque résidu d'après le `Peptide` et la bibliothèque de résidus"
        ),
    ),
    Control(
        "inventory.backbone_bonds",
        ValidationLevel.FILE_CONFORMITY,
        "liaisons du squelette, donc absence de rupture de chaîne",
        available=True,
        routes=ALL_ROUTES,
        expected_face=("une liaison C(i)–N(i+1) par paire de résidus consécutifs du `Peptide`"),
    ),
    Control(
        "inventory.n_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité N conforme au patch demandé",
        available=True,
        routes=ALL_ROUTES,
        expected_face=(
            "extrémité N déclarée dans le `Peptide` (clé interne, pas un nom de champ de force)"
        ),
    ),
    Control(
        "inventory.c_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité C conforme au patch demandé",
        available=True,
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=("ponts disulfure déclarés dans le `Peptide`"),
    ),
    Control(
        "inventory.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette relue dans le fichier produit",
        available=True,
        checklist_item="parametrisation.net_charge",
        routes=ALL_ROUTES,
        expected_face=(
            "charge nette du `Peptide` calculée par le module 2 (protonation au pH retenu)"
        ),
    ),
    Control(
        "inventory.cmap_terms",
        ValidationLevel.FILE_CONFORMITY,
        "nombre de termes CMAP, aucun omis silencieusement",
        available=True,
        routes=ALL_ROUTES,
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
        routes=STRUCTURE_3D_ONLY,
        expected_face=(
            "statut de chaque jonction (étape A) contre les références publiées de "
            "`structure_geometry.yaml` ; sans référence (`not_assessable`) : décision justifiée "
            "`accept_not_assessable`, ou jugement par l'étape 11D"
        ),
    ),
    # Déclarés au catalogue en M4.1, écrits en M4.2b : d'ici là, l'audit les rapporte en
    # échec « pas encore implémenté », jamais en silence.
    Control(
        "structure.altlocs_resolved",
        ValidationLevel.FILE_CONFORMITY,
        "conformations alternatives résolues dans les chaînes sélectionnées",
        available=False,
        pending_step="4 (M4.2b, contrôles de structure)",
        checklist_item="structure.altlocs",
        routes=STRUCTURE_3D_ONLY,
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
        pending_step="4 (M4.2b, contrôles de structure)",
        checklist_item="structure.missing_atoms",
        routes=ALL_ROUTES,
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
        pending_step="4 (M4.2b, contrôles de structure)",
        checklist_item="structure.termini",
        routes=ALL_ROUTES,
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
        pending_step="4 (M4.2b, contrôles de structure)",
        checklist_item="structure.stereochemistry",
        routes=ALL_ROUTES,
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
        pending_step="4 (M4.2b, contrôles de structure ; jugés après l'étape 5)",
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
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
        pending_step="4 (M4.2b, contrôles de structure)",
        checklist_item="structure.clashes",
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=("atomes attendus depuis le `Peptide` et la bibliothèque de résidus"),
    ),
    Control(
        "script.missing_parameters",
        ValidationLevel.FILE_CONFORMITY,
        "aucun paramètre manquant dans les fichiers produits ni dans le journal de l'outil",
        available=False,
        pending_step="7",
        checklist_item="parametrisation.missing_parameters",
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=("minimisation courte convergée selon le critère du protocole (étape 9)"),
    ),
    Control(
        "geometry.after_minimization",
        ValidationLevel.NUMERIC_COHERENCE,
        "géométrie conservée après minimisation",
        available=False,
        pending_step="9 (protocole de simulation)",
        routes=ALL_ROUTES,
        expected_face=("géométrie de départ conservée après minimisation"),
    ),
    # Niveau 2 : cohérence structurale.
    Control(
        "dynamics.short_stability",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "dynamique courte : liaison N–N stable, ω proche de la planéité",
        available=False,
        pending_step="9 (protocole de simulation)",
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=("profils de torsion quantiques de la bibliothèque, dont N–N (étape 11D)"),
    ),
    Control(
        "dynamics.replicas_converge",
        ValidationLevel.ENERGETIC_COHERENCE,
        "répliques indépendantes convergeant vers les mêmes populations",
        available=False,
        pending_step="14 (analyses)",
        routes=ALL_ROUTES,
        expected_face=("mêmes populations conformationnelles entre répliques indépendantes"),
    ),
    Control(
        "dynamics.control_peptide",
        ValidationLevel.ENERGETIC_COHERENCE,
        "peptide témoin non modifié, en CHARMM36m pur, mêmes conditions",
        available=False,
        pending_step="14 (analyses)",
        routes=ALL_ROUTES,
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
        routes=ALL_ROUTES,
        expected_face=("données RMN du peptide (confrontation manuelle)"),
    ),
    Control(
        "experiment.affinity",
        ValidationLevel.EXPERIMENTAL_AGREEMENT,
        "confrontation aux mesures d'affinité et de spécificité du complexe",
        available=False,
        pending_step="hors outil : confrontation manuelle",
        routes=ALL_ROUTES,
        expected_face=("mesures d'affinité et de spécificité du complexe (confrontation manuelle)"),
    ),
)


def requested(level: ValidationLevel) -> tuple[Control, ...]:
    """Contrôles exigés par un niveau, les niveaux inférieurs compris.

    Les niveaux sont cumulatifs : un niveau 3 qui n'aurait pas vérifié la
    conformité des fichiers ne voudrait rien dire.
    """
    return tuple(c for c in CONTROLS if c.level <= level)


def unavailable(level: ValidationLevel, route: InputRoute | None = None) -> tuple[Control, ...]:
    """Contrôles du niveau demandé que PepForge ne sait pas encore exécuter.

    Permet d'avertir l'utilisateur **avant** de lancer une préparation longue,
    plutôt que de le découvrir dans le rapport final. Avec `route`, seuls les contrôles
    applicables à cette voie sont rendus (ceux que l'audit rendra « non applicable » ne
    sont pas annoncés comme manquants) ; sans elle, tout le catalogue du niveau.
    """
    _check_route(route, allow_none=True)
    return tuple(
        c for c in requested(level) if not c.available and (route is None or route in c.routes)
    )


def audit(
    level: ValidationLevel, produced: Iterable[CheckResult], route: InputRoute
) -> list[CheckResult]:
    """Confronte les contrôles exigés par `level` aux résultats réellement produits.

    `route` est la voie d'entrée de la préparation (`PrepConfig.input_route()`), argument
    obligatoire : l'applicabilité d'un contrôle se lit dans la configuration et dans
    `Control.routes`, jamais dans l'absence d'un résultat.

    Retourne d'abord, **en tête**, chaque `FAIL` produit sous un identifiant absent du
    catalogue (contrôle d'étape tel que `protonation.*`), recopié avec la mention « hors
    catalogue, non pris en compte dans le verdict » (`OUTSIDE_CATALOGUE_DETAIL`) ; puis un
    résultat par contrôle exigé :

    - pour un contrôle qui ne s'applique pas à `route` : `NOT_APPLICABLE` s'il n'a rien
      produit, ou un `FAIL` « incohérent » si un résultat a été produit malgré tout ;
    - le résultat produit lui-même, s'il existe ; un `NOT_APPLICABLE` produit pour un
      contrôle applicable est un `FAIL` « incohérent » (seul l'audit pose cet état) ;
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
    _check_route(route, allow_none=False)
    produced = tuple(produced)
    by_id: dict[str, list[CheckResult]] = {}
    for result in produced:
        by_id.setdefault(result.check_id, []).append(result)
    catalogue = {control.control_id for control in CONTROLS}
    requested_ids = {control.control_id for control in requested(level)}
    # Précision de Firas (3 décembre 2026) : un échec hors catalogue ne décide pas du
    # verdict, mais il ne se perd jamais au milieu du rapport. Même traitement pour un
    # contrôle du catalogue d'un niveau non demandé, et pour un « non applicable » produit
    # hors de l'audit, toujours incohérent.
    results: list[CheckResult] = [
        _heading_failure(result, catalogue)
        for result in produced
        if result.check_id not in requested_ids
        and result.status in (Status.FAIL, Status.NOT_APPLICABLE)
    ]
    for control in requested(level):
        found = by_id.get(control.control_id, [])
        if len(found) > 1:
            # Jamais « le dernier gagne » : deux résultats pour un même contrôle se
            # contredisent peut-être, et aucun n'est choisi en silence.
            statuses = ", ".join(r.status.value for r in found)
            results.append(
                _inconsistent(
                    control,
                    level,
                    route,
                    found[-1],
                    f"{len(found)} résultats produits pour ce contrôle ({statuses})",
                )
            )
            continue
        existing = found[0] if found else None
        if route not in control.routes:
            results.append(_not_applicable(control, level, route, existing))
            continue
        if existing is not None:
            if existing.status is Status.NOT_APPLICABLE:
                results.append(
                    _inconsistent(
                        control,
                        level,
                        route,
                        existing,
                        "« non applicable » rendu par un contrôle d'étape, alors que le "
                        f"contrôle s'applique à la {INPUT_ROUTE_LABELS[route]}",
                    )
                )
                continue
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
                    **_route_details(control, route),
                },
            )
        )
    return results


@dataclass(frozen=True)
class LevelVerdict:
    """Verdict d'un niveau demandé, avec le décompte complet de l'audit.

    Règle (Firas, 3 décembre 2026, précision avant fusion de M4.2a) : **un niveau est atteint
    si et seulement si chaque contrôle applicable à la voie est `PASS` ou `WARN`**. Un
    `NOT_VERIFIED` ou un `FAIL` applicable le rend non atteint, y compris au niveau 0. Un
    contrôle `NOT_APPLICABLE` n'est jamais compté réussi, mais il ne bloque pas le niveau ; son
    nombre est toujours affiché. Un niveau sans aucun contrôle applicable n'est jamais atteint.

    « Niveau non atteint » et « bloqué » sont deux constats distincts. L'**audit est bloqué**
    (`blocked`) quand il compte au moins un `FAIL` parmi les contrôles exigés : contrôle
    échoué, manquant ou pas encore implémenté, résultat incohérent, ou « non vérifié » sans
    décision à partir de son seuil. Une **étape a été arrêtée** par `run_stage` quand un
    `FAIL` a été produit, dans le catalogue ou hors de lui (`stage_failures` compte ces
    derniers). Un `NOT_VERIFIED` qui reste « non vérifié » (niveaux 0 et 1, ou décision
    explicite) rend le niveau non atteint **sans** bloquer ni l'étape ni l'audit.

    Le verdict porte sur les contrôles **du catalogue** exigés par le niveau. Les résultats
    produits sous un autre identifiant (contrôles d'étape tels que `peptide.*` ou
    `protonation.*`) ne le décident pas, mais ne disparaissent pas : ils sont conservés dans
    `outside_catalogue` et comptés dans le message ; un `FAIL` hors catalogue figure en tête
    de l'audit (`OUTSIDE_CATALOGUE_NOTE`). Les résultats d'un contrôle du catalogue au-dessus
    du niveau demandé sont traités de même (`outside_level`, `OUTSIDE_LEVEL_NOTE`).

    `reached`, `blocked` et `counts` sont calculés depuis `results`, jamais stockés à part :
    un verdict ne peut pas contredire ses propres résultats.
    """

    level: ValidationLevel
    route: InputRoute
    results: tuple[CheckResult, ...]
    """Résultats de `audit` pour les contrôles exigés, un par contrôle (sans les `FAIL` hors
    catalogue placés en tête de l'audit, qui sont dans `outside_catalogue`)."""

    outside_catalogue: tuple[CheckResult, ...] = ()
    """Résultats produits dont l'identifiant n'est pas un contrôle du catalogue."""

    outside_level: tuple[CheckResult, ...] = ()
    """Résultats produits pour un contrôle du catalogue d'un niveau non demandé."""

    @property
    def counts(self) -> Mapping[Status, int]:
        """Nombre de résultats par état, les cinq états toujours présents (zéro compris)."""
        tally = Counter(result.status for result in self.results)
        return MappingProxyType({status: tally[status] for status in Status})

    @property
    def applicable(self) -> int:
        """Nombre de contrôles applicables à la voie (tous sauf `NOT_APPLICABLE`)."""
        return len(self.results) - self.counts[Status.NOT_APPLICABLE]

    @property
    def reached(self) -> bool:
        """Niveau atteint : au moins un contrôle applicable, et chacun `PASS` ou `WARN`."""
        counts = self.counts
        return self.applicable > 0 and counts[Status.PASS] + counts[Status.WARN] == (
            self.applicable
        )

    @property
    def blocked(self) -> bool:
        """Audit bloqué : au moins un `FAIL` parmi les contrôles exigés (voir la classe)."""
        return self.counts[Status.FAIL] > 0

    @property
    def stage_failures(self) -> int:
        """`FAIL` produits hors des contrôles exigés (hors catalogue ou hors niveau) : chacun a
        arrêté son étape, sans décider du verdict."""
        others = (*self.outside_catalogue, *self.outside_level)
        return sum(r.status is Status.FAIL for r in others)

    @property
    def message(self) -> str:
        """Verdict lisible : atteint ou non, bloqué ou non, les décomptes séparés (dont
        avertissements, non vérifiés et non applicables), la voie et le hors catalogue."""
        counts = self.counts
        if self.reached:
            verdict = "atteint"
        elif self.blocked:
            verdict = f"non atteint, audit bloqué par {counts[Status.FAIL]} échec(s)"
        elif self.applicable == 0:
            verdict = "non atteint : aucun contrôle applicable"
        elif self.stage_failures:
            verdict = (
                "non atteint, audit sans échec, mais étape arrêtée par "
                f"{self.stage_failures} échec(s) hors verdict"
            )
        else:
            verdict = "non atteint, sans blocage de l'étape ni de l'audit"
        outside_failed = sum(r.status is Status.FAIL for r in self.outside_catalogue)
        outside_other = sum(
            r.status not in (Status.PASS, Status.FAIL) for r in self.outside_catalogue
        )
        return (
            f"niveau {int(self.level)} {verdict} ({INPUT_ROUTE_LABELS[self.route]}) : "
            f"{self.applicable} contrôle(s) applicable(s) dont {counts[Status.PASS]} "
            f"réussi(s), {counts[Status.WARN]} avertissement(s), "
            f"{counts[Status.NOT_VERIFIED]} non vérifié(s), {counts[Status.FAIL]} échec(s) ; "
            f"{counts[Status.NOT_APPLICABLE]} non applicable(s) ; "
            f"{len(self.outside_catalogue)} résultat(s) hors catalogue, non pris en compte, "
            f"dont {outside_failed} échec(s) et {outside_other} autre(s) non réussi(s)"
            + (
                f" ; {len(self.outside_level)} résultat(s) d'un niveau non demandé, non pris "
                "en compte"
                if self.outside_level
                else ""
            )
        )


def level_verdict(
    level: ValidationLevel, produced: Iterable[CheckResult], route: InputRoute
) -> LevelVerdict:
    """Audite `produced` puis rend le verdict du niveau (règle de `LevelVerdict`).

    L'audit est refait ici plutôt que reçu : le verdict ne peut pas porter sur une liste
    tronquée.
    """
    produced = tuple(produced)
    catalogue = {control.control_id for control in CONTROLS}
    requested_ids = {control.control_id for control in requested(level)}
    return LevelVerdict(
        level=level,
        route=route,
        results=tuple(r for r in audit(level, produced, route) if r.check_id in requested_ids),
        outside_catalogue=tuple(r for r in produced if r.check_id not in catalogue),
        outside_level=tuple(
            r for r in produced if r.check_id in catalogue and r.check_id not in requested_ids
        ),
    )


def _heading_failure(result: CheckResult, catalogue: set[str]) -> CheckResult:
    """`FAIL` placé en tête de l'audit pour un résultat qui ne décide pas du verdict."""
    note = OUTSIDE_CATALOGUE_NOTE if result.check_id not in catalogue else OUTSIDE_LEVEL_NOTE
    message = result.message
    if result.status is Status.NOT_APPLICABLE:
        message = f"incohérent, « non applicable » rendu hors de l'audit : {message}"
    return CheckResult(
        check_id=result.check_id,
        status=Status.FAIL,
        message=f"{message} — {note}",
        checklist_item=result.checklist_item,
        details={
            **result.details,
            OUTSIDE_CATALOGUE_DETAIL: note,
            "statut_produit": result.status.value,
        },
    )


def _check_route(route: object, *, allow_none: bool) -> None:
    """Refuse une voie absente (configuration sans entrée) ou qui n'est pas une `InputRoute`."""
    if route is None:
        if allow_none:
            return
        raise ConfigurationError(
            "voie d'entrée absente : la configuration ne donne ni séquence ni structure 3D, "
            "l'audit ne peut pas dire quels contrôles s'appliquent"
        )
    if not isinstance(route, InputRoute):
        raise TypeError(f"`route` doit être une `InputRoute`, pas {route!r}")


def _route_details(control: Control, route: InputRoute) -> dict[str, str]:
    """Détails communs : voie de la préparation et voies d'application du contrôle."""
    return {
        "voie": route.value,
        "voies_du_contrôle": ", ".join(r.value for r in InputRoute if r in control.routes),
    }


def _not_applicable(
    control: Control, level: ValidationLevel, route: InputRoute, existing: CheckResult | None
) -> CheckResult:
    """Contrôle hors de la voie : « non applicable », ou « incohérent » s'il a produit."""
    if existing is not None:
        return _inconsistent(
            control,
            level,
            route,
            existing,
            f"résultat produit alors que le contrôle ne s'applique pas à la "
            f"{INPUT_ROUTE_LABELS[route]}",
        )
    return CheckResult(
        check_id=control.control_id,
        status=Status.NOT_APPLICABLE,
        message=(
            f"niveau {int(control.level)} — {control.label} : non applicable "
            f"({INPUT_ROUTE_LABELS[route]})"
        ),
        checklist_item=control.checklist_item,
        details={
            "niveau_demandé": str(int(level)),
            "niveau_du_contrôle": str(int(control.level)),
            "face_attendue": control.expected_face,
            **_route_details(control, route),
        },
    )


def _inconsistent(
    control: Control,
    level: ValidationLevel,
    route: InputRoute,
    existing: CheckResult,
    reason: str,
) -> CheckResult:
    """`FAIL` « incohérent » : le résultat produit contredit l'applicabilité du catalogue."""
    return CheckResult(
        check_id=control.control_id,
        status=Status.FAIL,
        message=f"niveau {int(control.level)} — {control.label} : incohérent, {reason}",
        checklist_item=control.checklist_item,
        details={
            "niveau_demandé": str(int(level)),
            "niveau_du_contrôle": str(int(control.level)),
            "face_attendue": control.expected_face,
            "statut_produit": existing.status.value,
            "message_produit": existing.message,
            **_route_details(control, route),
        },
    )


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
