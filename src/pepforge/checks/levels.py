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
from pepforge.config import (
    INPUT_ROUTE_LABELS,
    SIMULATION_GOAL_LABELS,
    InputRoute,
    SimulationGoal,
    ValidationLevel,
)
from pepforge.exceptions import ConfigurationError

ALL_ROUTES: frozenset[InputRoute] = frozenset(InputRoute)
"""Les trois voies d'entrée : contrôle exigé quelle que soit l'entrée de la préparation."""

STRUCTURE_3D_ONLY: frozenset[InputRoute] = frozenset({InputRoute.STRUCTURE_3D})
"""Voie structure 3D seule : contrôle propre à une structure importée (jonctions, altlocs)."""

ALL_GOALS: frozenset[SimulationGoal] = frozenset(SimulationGoal)
"""Les deux objectifs : contrôle exigé pour un peptide libre comme pour un complexe."""

COMPLEX_ONLY: frozenset[SimulationGoal] = frozenset({SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX})
"""Complexe peptide–récepteur seul (interface peptide–récepteur, affinité)."""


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

    goals: frozenset[SimulationGoal] = field(kw_only=True)
    """Objectifs de simulation auxquels le contrôle s'applique (module 4, M4.2b ; Q-M42b-8),
    sur le modèle de `routes` : obligatoire, sans valeur par défaut. L'objectif est lu dans la
    configuration (`PrepConfig.goal`), jamais déduit ; pour un autre objectif, l'audit rend le
    contrôle « non applicable »."""

    required_option: str | None = field(default=None, kw_only=True)
    """Option de la préparation sans laquelle PepForge n'exécute pas ce contrôle (M7.2a,
    arbitrage de Firas du 15 décembre 2026 : `energy.single_point` demande l'option psfgen et
    NAMD). `unavailable` l'annonce tant que l'option n'est pas déclarée active ; l'audit la
    nomme dans le `FAIL` « demandé mais non exécuté ». `None` : aucune option."""

    def __post_init__(self) -> None:
        if not self.routes or not all(isinstance(r, InputRoute) for r in self.routes):
            raise ValueError(
                f"contrôle {self.control_id!r} : `routes` doit nommer au moins une voie "
                "`InputRoute`"
            )
        if not self.goals or not all(isinstance(g, SimulationGoal) for g in self.goals):
            raise ValueError(
                f"contrôle {self.control_id!r} : `goals` doit nommer au moins un objectif "
                "`SimulationGoal`"
            )

    def needs(self, enabled_options: frozenset[str]) -> bool:
        """Vrai si le contrôle demande une option absente de `enabled_options`."""
        return self.required_option is not None and self.required_option not in enabled_options

    def applies_to(self, route: InputRoute, goal: SimulationGoal) -> bool:
        """Vrai si le contrôle s'applique à cette voie **et** à cet objectif."""
        return route in self.routes and goal in self.goals


OUTSIDE_CATALOGUE_NOTE = "hors catalogue, non pris en compte dans le verdict"
"""Mention portée par un `FAIL` hors catalogue placé en tête de l'audit (M4.2a)."""

OUTSIDE_LEVEL_NOTE = "contrôle d'un niveau non demandé, non pris en compte dans le verdict"
"""Mention portée par un `FAIL` d'un contrôle du catalogue au-dessus du niveau demandé."""

OUTSIDE_CATALOGUE_DETAIL = "hors_catalogue"
"""Clé des détails qui marque un `FAIL` placé en tête de l'audit (hors catalogue ou hors du
niveau demandé) ; sa valeur est la mention correspondante."""

AWAITING_STEP_DETAIL = "en_attente_de_l_étape"
"""Clé des détails d'un résultat « non vérifié » qui ne peut être jugé qu'à une étape
ultérieure du plan (valeur : le numéro de l'étape, par exemple « 5 »). Le message du verdict
de niveau le dit explicitement (« non atteint avant l'étape 5, comportement attendu »)."""

NAMD_OPTION = "option psfgen et NAMD"
"""Option de `energy.single_point` (M7.2a) : NAMD n'est lancé qu'avec elle (`NamdToolchain`
portant `namd3`, arbitrage de Firas du 9 décembre 2026, Q-M7.0-7), jamais par défaut."""

EQUILIBRATION_OUTPUTS = "sorties d'équilibration déclarées"
"""Option des contrôles `dynamics.*` et `equilibration.*` (étape 9, M9.2) : ils jugent les
sorties d'une équilibration lancée hors de PepForge (arbitrage Q-M9-1 (A)), déclarées par
`pepforge analyse-equilibration`, jamais supposées."""

UNDECIDED_DETAIL = "non_décidées"
"""Clé des détails d'un résultat « non vérifié » : éléments non jugés **sans** décision
explicite (séparés par « ; »). Vide : chaque élément a sa décision justifiée. Absente : les
décisions ne sont pas vérifiables, et l'audit rend un échec à partir du seuil du contrôle."""

CONTROLS: tuple[Control, ...] = (
    # Niveau 0 : conformité des fichiers. Comparaisons de `checks.inventory.compare` entre
    # l'inventaire attendu et l'inventaire relu dans le `.psf` produit, jugées par l'étape de
    # topologie NAMD (`pipeline.topology_checks`, M7.2b). Recouvrement avec les `script.*`
    # réglé par Firas le 10 décembre 2026 (Q-M7.2b.0-1, option A) : les deux familles sont
    # gardées, faces attendues de sources distinctes ; un même défaut peut faire échouer
    # plusieurs contrôles. Sans `.psf` relu : `FAIL` « non exécuté » (Q-M7.2b.0-2).
    Control(
        "inventory.residue_sequence",
        ValidationLevel.FILE_CONFORMITY,
        "séquence et ordre des résidus",
        available=True,
        checklist_item="structure.residue_count",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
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
        goals=ALL_GOALS,
        expected_face=(
            "nombre d'atomes de chaque résidu d'après le `Peptide` et la topologie attendue du "
            "`.rtf` (M7.1)"
        ),
    ),
    Control(
        "inventory.backbone_bonds",
        ValidationLevel.FILE_CONFORMITY,
        "liaisons du squelette, donc absence de rupture de chaîne",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=("une liaison C(i)–N(i+1) par paire de résidus consécutifs du `Peptide`"),
    ),
    Control(
        "inventory.n_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité N conforme au patch demandé",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "extrémité N déclarée dans le `Peptide` (clé interne, pas un nom de champ de force), "
            "comparée au patch relu sur la ligne REMARKS du `.psf`"
        ),
    ),
    Control(
        "inventory.c_terminus",
        ValidationLevel.FILE_CONFORMITY,
        "extrémité C conforme au patch demandé",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "extrémité C déclarée dans le `Peptide` (clé interne, pas un nom de champ de force), "
            "comparée au patch relu sur la ligne REMARKS du `.psf`"
        ),
    ),
    Control(
        "inventory.disulfides",
        ValidationLevel.FILE_CONFORMITY,
        "ponts disulfure effectivement présents",
        available=True,
        checklist_item="structure.links_and_modifications",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=("ponts disulfure déclarés dans le `Peptide`"),
    ),
    Control(
        "inventory.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette relue dans le fichier produit",
        available=True,
        checklist_item="parametrisation.net_charge",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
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
        goals=ALL_GOALS,
        expected_face=(
            "termes CMAP attendus depuis le `Peptide` et le `ParameterSet` (topologie attendue du "
            "`.rtf`, M7.1 ; aucun pour un résidu aza-β³)"
        ),
    ),
    # Module 4, M4.4 (Q-M44-1 de Firas, 3 décembre 2026) : contrôles d'étape de l'entrée
    # (`checks.peptide_checks`) et de la protonation (`checks.protonation_checks`), au
    # niveau 0, toutes voies et tous objectifs : leur résultat décide désormais du verdict.
    Control(
        "peptide.non_empty",
        ValidationLevel.FILE_CONFORMITY,
        "le peptide contient au moins un résidu",
        available=True,
        checklist_item="structure.residue_count",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "au moins un résidu dans le `Peptide` lu à l'entrée (séquence ou structure)"
        ),
    ),
    Control(
        "peptide.termini_declared",
        ValidationLevel.FILE_CONFORMITY,
        "les deux extrémités sont déclarées explicitement",
        available=True,
        checklist_item="structure.termini",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "extrémités N et C déclarées dans l'entrée ; une valeur par défaut appliquée est un "
            "avertissement (`n_terminus_source`, `c_terminus_source`)"
        ),
    ),
    Control(
        "peptide.links_chemistry",
        ValidationLevel.FILE_CONFORMITY,
        "les liaisons déclarées sont chimiquement possibles et vérifiables",
        available=True,
        checklist_item="structure.links_and_modifications",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "pont disulfure entre deux thiols de Cys, cyclisation tête-queue entre amine et "
            "carboxyle libres, chaque position dans le `Peptide`"
        ),
    ),
    Control(
        "peptide.modifications_verifiable",
        ValidationLevel.FILE_CONFORMITY,
        "les modifications de chaîne latérale déclarées sont vérifiables",
        available=True,
        checklist_item="structure.links_and_modifications",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "aucune modification de chaîne latérale tant qu'aucune bibliothèque de modifications "
            "n'est chargée"
        ),
    ),
    Control(
        "protonation.states_recorded",
        ValidationLevel.FILE_CONFORMITY,
        "chaque état décidé est porté par le peptide, et aucun autre",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "un état par groupe ionisable décidé par le module 2, porté par le `Peptide` protoné"
        ),
    ),
    Control(
        "protonation.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette entière, égale à la somme des charges des états",
        available=True,
        checklist_item="parametrisation.net_charge",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "somme des charges formelles des états retenus par le module 2 (charges de "
            "`ionizable_groups.yaml`)"
        ),
    ),
    Control(
        "protonation.sources",
        ValidationLevel.FILE_CONFORMITY,
        "chaque pKa cite sa source",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "source de chaque pKa et référence du jeu de données (`ionizable_groups.yaml`)"
        ),
    ),
    Control(
        "protonation.deduced_states_follow_ph",
        ValidationLevel.FILE_CONFORMITY,
        "un état non imposé est la forme majoritaire au pH",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "forme majoritaire au pH lu dans la configuration, d'après le pKa sourcé de chaque "
            "groupe"
        ),
    ),
    Control(
        "protonation.near_pka",
        ValidationLevel.FILE_CONFORMITY,
        "aucun pKa trop proche du pH",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "écart |pH − pKa| au moins égal à la fenêtre d'alerte du module 2 ; sinon "
            "avertissement (état à relire)"
        ),
    ),
    Control(
        "protonation.imposed_minority",
        ValidationLevel.FILE_CONFORMITY,
        "un état imposé est la forme majoritaire au pH",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "état imposé de forme majoritaire au pH ; sinon avertissement (choix à justifier dans "
            "la configuration)"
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
        goals=ALL_GOALS,
        expected_face=(
            "statut de chaque jonction (étape A) contre les références publiées de "
            "`structure_geometry.yaml` ; sans référence (`not_assessable`) : décision justifiée "
            "`accept_not_assessable`, ou jugement par l'étape 11D"
        ),
    ),
    # Contrôles de structure, déclarés en M4.1 et écrits en M4.2b (pipeline/structure_checks.py,
    # qui lit le CCD versionné et l'extraction). Pour la voie séquence, aucune structure
    # n'existe avant l'étape 5 : l'audit rend « demandé mais non exécuté », jamais « non
    # applicable ».
    Control(
        "structure.altlocs_resolved",
        ValidationLevel.FILE_CONFORMITY,
        "conformations alternatives résolues dans les chaînes sélectionnées",
        available=True,
        checklist_item="structure.altlocs",
        routes=STRUCTURE_3D_ONLY,
        goals=ALL_GOALS,
        expected_face=(
            "aucun indicateur d'altloc ni atome en double dans les chaînes sélectionnées par le "
            "bloc `structure_selection` (étape B), relu sur la sortie ; un refus de B « non "
            "résolu » est un altloc ouvert, tout autre refus un contrôle non exécuté"
        ),
    ),
    Control(
        "structure.missing_heavy_atoms",
        ValidationLevel.FILE_CONFORMITY,
        "aucun atome lourd manquant, d'après le dictionnaire des composants de la wwPDB",
        available=True,
        checklist_item="structure.missing_atoms",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "atomes lourds de chaque composant d'après le dictionnaire des composants de la wwPDB"
            " (CCD versionné, 25 composants), hors atomes partants ; composant absent du CCD "
            "versionné : non vérifié"
        ),
    ),
    Control(
        "structure.terminal_caps",
        ValidationLevel.FILE_CONFORMITY,
        "extrémités jugées sur les atomes du groupe terminal, pas sur son nom",
        available=True,
        checklist_item="structure.termini",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "groupe terminal déclaré dans le `Peptide`, reconnu par ses atomes lourds (NH2 : un N"
            " seul ; NME : N et C liés ; ACE : C, O et CH3, le C lié à O et à CH3), lié au "
            "résidu voisin par la jonction de l'extraction ; le nom n'est qu'un indice. Règle "
            "(Q-M42b-2) : en voie structure 3D, la déclaration vient du nom, donc atomes non "
            "conformes à la déclaration = FAIL, quel que soit le nom ; WARN réservé à une "
            "déclaration d'une autre source (atomes conformes, nom discordant)"
        ),
    ),
    Control(
        "structure.chirality",
        ValidationLevel.FILE_CONFORMITY,
        "configuration des centres chiraux conforme au dictionnaire des composants",
        available=True,
        checklist_item="structure.stereochemistry",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "configuration R/S de `pdbx_stereo_config` du CCD (Cα des acides aminés chiraux, CB "
            "de THR et d'ILE, CG de HYP), par le signe du volume orienté des coordonnées "
            "idéales ; signe seul, borne de planéité à déterminer"
        ),
    ),
    Control(
        "structure.hydrogens",
        ValidationLevel.FILE_CONFORMITY,
        "hydrogènes présents et cohérents avec le pH retenu",
        available=True,
        checklist_item="structure.hydrogens_ph",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "hydrogènes attendus pour l'état de protonation du module 2 au pH retenu ; non "
            "vérifié avant l'étape 5, qui fixe la correspondance noms d'hydrogènes / états"
        ),
    ),
    # `structure.geometry` (« aucune coordonnée aberrante ni recouvrement ») est retiré en
    # M4.2b (Q-M42b-7) : la partie recouvrement devient `structure.clashes_intrachain`, la
    # partie « coordonnée aberrante » est inscrite au plan « à définir avec une source ».
    Control(
        "structure.clashes_intrachain",
        ValidationLevel.FILE_CONFORMITY,
        "aucun chevauchement entre atomes non liés d'une même chaîne",
        available=True,
        checklist_item="structure.clashes",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "aucun chevauchement sérieux (≥ 0,4 Å, Word et al. 1999a p. 1718 ; liaison H "
            "au-delà de 0,6 Å, 0,8 Å pour un pont salin, p. 1715) entre atomes d'une chaîne "
            "séparés par plus de trois liaisons, hydrogènes explicites, rayons de Williams et "
            "al. 2018 (tableau II, colonne noyau) ; jugé par l'étape des hydrogènes (M5.3), "
            "non vérifié sans elle"
        ),
    ),
    Control(
        "structure.clashes_interface",
        ValidationLevel.FILE_CONFORMITY,
        "aucun chevauchement entre le peptide et le récepteur",
        available=False,
        pending_step="12",
        checklist_item="structure.clashes",
        routes=ALL_ROUTES,
        goals=COMPLEX_ONLY,
        expected_face=(
            "aucun recouvrement > 0,4 Å entre le peptide et le récepteur (Chen et al. 2010) ; "
            "rayons de van der Waals à déterminer"
        ),
    ),
    # Contrôles de fin de script (règle de travail 5 ; arbitrage Q-M4-6 de Firas). Inscrits
    # au catalogue dès M4.1 avec leur face attendue ; face produite relue dans le `.psf` par
    # l'étape de topologie NAMD depuis M7.2b (`pipeline.topology_checks`).
    Control(
        "script.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "charge nette relue dans les fichiers produits par le script",
        available=True,
        checklist_item="parametrisation.net_charge",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "charge du `Peptide` par le module 2 au pH lu dans la configuration, détaillée par "
            "groupe ionisable et par extrémité ; complexe : par chaîne, puis au total"
        ),
    ),
    Control(
        "script.atom_count",
        ValidationLevel.FILE_CONFORMITY,
        "nombre d'atomes relu dans les fichiers produits par le script",
        available=True,
        checklist_item="structure.missing_atoms",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "atomes lourds attendus depuis le `Peptide` et le CCD versionné : atomes lourds non "
            "partants de chaque résidu, atomes partants lourds de l'acide C-terminal libre (OXT), "
            "atomes lourds du groupe terminal déclaré (ACE, NH2, NME) ; nombre total d'atomes "
            "depuis la topologie attendue du `.rtf` (M7.1)"
        ),
    ),
    Control(
        "script.missing_parameters",
        ValidationLevel.FILE_CONFORMITY,
        "aucun terme du fichier produit sans entrée dans le fichier de paramètres",
        available=True,
        checklist_item="parametrisation.missing_parameters",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "aucun paramètre manquant : chaque terme du `.psf` a une entrée du `.prm` (exacte ou à "
            "joker seulement ; l'entrée retenue par NAMD n'est pas jugée), chaque type une ligne "
            "NONBONDED ; verdict de "
            "NAMD ajouté en M7.2a (`energy.single_point`)"
        ),
    ),
    Control(
        "script.termini",
        ValidationLevel.FILE_CONFORMITY,
        "extrémités du système produit jugées par leurs atomes, pas par leur nom",
        available=True,
        checklist_item="structure.termini",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "atomes lourds et liaisons de chaque extrémité depuis le CCD versionné (ACE → "
            "acétyle, NH2 → amide, NME → N-méthylamide, OXT → acide libre), jamais le nom d'un "
            "résidu ; noms propres au moteur fixés à l'étape 6"
        ),
    ),
    # Niveau 0 : système solvaté (étape 8, M8.1 ; Q-M8-9 de Firas, 16 décembre 2026 :
    # « solvation.* niveau 0 »). Jugés par `pipeline.solvation_checks` sur le `.psf`, le `.pdb`
    # et `cellule.namd` relus. Sans `.psf` solvaté (option psfgen désactivée, boîte d'eau non
    # désignée) : `FAIL` « non exécuté », jamais `NOT_VERIFIED`.
    Control(
        "solvation.inventory",
        ValidationLevel.FILE_CONFORMITY,
        "inventaire du système solvaté : soluté inchangé, eaux, ions, segments, termes",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "section du soluté identique au .psf du soluté relu ; une eau TIP3 (OH2, H1, H2, "
            "types et charges du RESI TIP3 dérivé du .str figé) par eau placée, 3 liaisons et 1 "
            "angle chacune ; ions placés, RESI dérivés ; segments W001… de 9 999 eaux au plus, "
            "numérotation redémarrée (Q-M8.0-9), PSF EXT refusé"
        ),
    ),
    Control(
        "solvation.net_charge",
        ValidationLevel.FILE_CONFORMITY,
        "système solvaté neutre",
        available=True,
        checklist_item="solvated.neutral",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "charge nette 0 relue sur le .psf solvaté (tolérance CHARGE_TOLERANCE) ; non "
            "neutralisé refusé jusqu'à l'étape 9 (Q-M8-10)"
        ),
    ),
    Control(
        "solvation.ion_count",
        ValidationLevel.FILE_CONFORMITY,
        "nombre d'ions conforme à la concentration visée et à la neutralisation",
        available=True,
        checklist_item="solvated.salt",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "n = c × N_A × (V_cellule − V_soluté) arrondi au plus proche, V_cellule du côté relu "
            "dans cellule.namd, sel ajouté après neutralisation par la charge du soluté relue "
            "(Q-M8-6 (a), Q-M8.0-2)"
        ),
    ),
    Control(
        "solvation.box_margin",
        ValidationLevel.FILE_CONFORMITY,
        "cellule cubique à la marge déclarée, plus grande que deux fois pairlistdist",
        available=True,
        checklist_item="solvated.margin",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "côté relu = étendue du soluté + 2 × marge (règle provisoire, Q-M8.0-1), centre de "
            "la boîte englobante (Q-M8.0-14), écart soluté–image ≥ 2 × marge, côté > 2 × "
            "pairlistdist (garde Q-M8.0-3)"
        ),
    ),
    Control(
        "solvation.clashes",
        ValidationLevel.FILE_CONFORMITY,
        "aucun chevauchement sérieux après solvatation",
        available=True,
        checklist_item="solvated.clashes",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "règle de M5.3 sur toutes les paires soluté–eau et eau–eau, images comprises, paires "
            "H…O entre eaux non jugées (lecture V2, Q-M8.0-11) ; ions jugés par leurs seules "
            "distances de placement (Q-M8.0-6 (c), Q-M8.0-8)"
        ),
    ),
    Control(
        "solvation.coordinates",
        ValidationLevel.FILE_CONFORMITY,
        "coordonnées du système solvaté posées et conformes",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "occupation 1.00 partout, aucune coordonnée répétée, soluté non déplacé ; géométrie "
            "de chaque eau relue sur le .pdb (O–H, H–O–H du .str figé) à la tolérance déduite de "
            "l'écriture à 3 décimales (Q-M8.0-14)"
        ),
    ),
    Control(
        "solvation.nbfix",
        ValidationLevel.FILE_CONFORMITY,
        "NBFIX de l'eau et des ions actifs dans les paramètres chargés",
        available=True,
        checklist_item="parametrisation.missing_parameters",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "chaque NBFIX du bloc 2 de toppar_water_ions.str dont les deux types sont dans le "
            ".psf relu porte les mêmes valeurs dans par_all36m_prot.prm ou les paramètres "
            "dérivés (Q-M8.0-5 (b))"
        ),
    ),
    # Protocole NAMD (étape 9, M9.1) : configurations écrites relues, « attendu contre produit »
    # (cadrage de l'étape 9, sections 2.1 et 2.3 ; arbitrage de Firas du 21 décembre 2026).
    Control(
        "protocol.files",
        ValidationLevel.FILE_CONFORMITY,
        "configurations du protocole conformes au ProtocolSpec et aux réglages sourcés",
        available=True,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "mots-clés de chaque phase recalculés depuis le ProtocolSpec et "
            "`engines/data/namd_protocol.yaml`, comparés terme à terme à chaque `.namd` relu ; "
            "copies (.psf, .pdb, .prm) à leur SHA-256 ; scripts de pilotage qui lancent chaque "
            "phase dans l'ordre puis `pepforge check-run`, et `pepforge analyse-equilibration` "
            "après la NPT de chaque réplique (Q-M9.3-2), arrêt au premier échec ; contenu "
            "comparé octet pour octet"
        ),
    ),
    Control(
        "protocol.timestep_constraints",
        ValidationLevel.FILE_CONFORMITY,
        "pas d'intégration cohérent avec les contraintes des liaisons H",
        available=True,
        checklist_item="protocol.timestep",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "dans chaque dynamique relue : rigidBonds all, timestep ≤ borne de "
            "`engines/data/namd_protocol.yaml` (2 fs, guide p. 88 ; Q-M9.3-1), "
            "useGroupPressure yes sous piston (guide p. 95)"
        ),
    ),
    Control(
        "protocol.long_range_electrostatics",
        ValidationLevel.FILE_CONFORMITY,
        "électrostatique longue portée explicite, coupures déclarées",
        available=True,
        checklist_item="protocol.electrostatics",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "dans chaque configuration relue : PME yes, PMEGridSpacing et PMEInterpOrder écrits, "
            "switchdist < cutoff ≤ pairlistdist, cellule périodique (cellBasisVector ou "
            "extendedSystem), côté de départ > 2 × pairlistdist (garde Q-M8.0-3)"
        ),
    ),
    Control(
        "protocol.replicas",
        ValidationLevel.FILE_CONFORMITY,
        "plusieurs répliques indépendantes, graines distinctes",
        available=True,
        checklist_item="protocol.replicas",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "au moins deux répliques (checklist 04, Q-M9-14) ; une graine par réplique et par "
            "phase dès la NVT (Q-M9-20 (a)), relue dans chaque configuration, toutes distinctes "
            "et égales au ProtocolSpec"
        ),
    ),
    # Niveau 1 : cohérence numérique. Demande le moteur installé.
    Control(
        "energy.single_point",
        ValidationLevel.NUMERIC_COHERENCE,
        "énergie en point unique, chargement du système sans paramètre manquant",
        available=True,
        required_option=NAMD_OPTION,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "NAMD 3.0.3 en point unique dans le vide (réglages de "
            "`engines/data/namd_single_point.yaml`, M7.2a) sans échec classé ; six comptes du "
            "bloc STRUCTURE SUMMARY égaux à la topologie attendue du `.rtf` (M7.1), TOTAL CHARGE "
            "égale à la charge relue sur le `.psf` (tolérance CHARGE_TOLERANCE), colonnes de la "
            "ligne ENERGY: finies ; aucune borne sur une énergie"
        ),
    ),
    Control(
        "energy.single_point_pme",
        ValidationLevel.NUMERIC_COHERENCE,
        "énergie en point unique PME du système solvaté, chargement sans paramètre manquant",
        available=True,
        required_option=NAMD_OPTION,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "point unique PME du protocole (étape 9, `point_unique.namd`, +p1) sans échec classé "
            "hors exception TIP3 de l'étape 8 ; six comptes du bloc STRUCTURE SUMMARY égaux au "
            "`.psf` relu (BONDS moins les eaux), TOTAL CHARGE égale à la charge du `.psf`, ordre "
            "PME imprimé égal au ProtocolSpec, colonnes de la ligne ENERGY: finies ; aucune borne "
            "sur une énergie"
        ),
    ),
    Control(
        "energy.minimization",
        ValidationLevel.NUMERIC_COHERENCE,
        "minimisation courte qui converge",
        available=True,
        required_option=NAMD_OPTION,
        checklist_item="protocol.minimization",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "règle de construction de Firas, à sourcer (21 décembre 2026, Q-M9-26) : minimize "
            "du ProtocolSpec, aucun échec classé, énergies finies à chaque pas, potentiel final "
            "inférieur à l'initial, baisse des 1 000 derniers pas < 1 % de la baisse totale "
            "(`engines/data/namd_protocol.yaml`) ; REDUCING GRADIENT rapporté sans verdict"
        ),
    ),
    # Niveau 2 : géométrie après la minimisation lancée par PepForge (étape 9, M9.3.1 ;
    # arbitrage Q-M9.3-9 (a) de Firas du 22 décembre 2026, jugé par ProtocolStage).
    Control(
        "geometry.after_minimization",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "géométrie conservée après minimisation",
        available=True,
        required_option=NAMD_OPTION,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "définition de Firas (document M9.1, section 8) sur le .pdb d'entrée et le .coor de "
            "la minimisation (+p1), segment du peptide : signe du volume orienté inchangé pour "
            "chaque centre R/S du CCD versionné (Cα, Cβ de Thr et d'Ile) ; classe cis/trans "
            "inchangée (frontière relue dans amide_cis.yaml) pour ω entre résidus, ω de "
            "l'acétyle et du N-méthylamide, et HT1 cis à O de l'amide C-terminal "
            "(`engines/data/amide_bonds.yaml`, Q-M9.3-10) ; déplacement maximal et RMSD des "
            "atomes lourds, sans superposition (Q-M9.3-11), rapportés sans verdict"
        ),
    ),
    # Niveau 2 : sorties de l'équilibration lancée hors de PepForge (étape 9, M9.2).
    Control(
        "dynamics.run_logs",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "journaux des phases dynamiques sans échec, valeurs relues conformes",
        available=True,
        required_option=EQUILIBRATION_OUTPUTS,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "chaque journal NVT et NPT de la réplique : bannière figée, code 0, aucune ligne "
            "signalée hors exception TIP3, graine, température, contraintes, pas et ordre PME "
            "imprimés égaux à la configuration (Q-M9-28), sorties de reprise présentes ; "
            "résumés de liste de paires comptés et rapportés sans verdict (Q-M9-21 (c))"
        ),
    ),
    Control(
        "equilibration.stability",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "température, volume et énergie stables en fin de NPT",
        available=True,
        required_option=EQUILIBRATION_OUTPUTS,
        checklist_item="protocol.stability",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "règle de construction de Firas, à sourcer (Q-M9-13) : NPT en 5 blocs égaux, "
            "|bloc 5 − bloc 4| < 3 erreurs-types combinées sur TEMP, VOLUME et POTENTIAL ; "
            "pression et densité rapportées sans verdict"
        ),
    ),
    Control(
        "equilibration.tiling_erased",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "ordre artificiel du pavage effacé en fin de NVT",
        available=True,
        required_option=EQUILIBRATION_OUTPUTS,
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "règle de construction de Firas, à sourcer (Q-M9-13) : f(0,1 Å) < 0,01 sur la "
            "dernière image de la NVT, période du pavage déclarée × L(t)/L0"
        ),
    ),
    Control(
        "equilibration.box_margin",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "marge de boîte tenue sur la trajectoire",
        available=True,
        required_option=EQUILIBRATION_OUTPUTS,
        checklist_item="solvated.margin",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=(
            "distance peptide–images > cutoff sur chaque image NVT et NPT (Q-M9-12 (a)) ; images "
            "sous 8 Å comptées et rapportées (Huang 2017 suppl. p. 43) ; côté > 2 × "
            "pairlistdist et côté / patchs > PATCH DIMENSION sur chaque ligne du .xst "
            "(interprétation du guide p. 197, Q-M9-22)"
        ),
    ),
    # Niveau 2 : cohérence structurale.
    Control(
        "dynamics.short_stability",
        ValidationLevel.STRUCTURAL_COHERENCE,
        "dynamique courte : liaison N–N stable, ω proche de la planéité",
        available=False,
        # Renvoyé à l'étape 11 (arbitrage Q-M9.3-15 (a) de Firas, 22 décembre 2026) : la liaison
        # N–N n'existe que dans un résidu aza-β³. Seule la classe cis/trans de ω après la
        # minimisation est jugée à l'étape 9 (`geometry.after_minimization`).
        pending_step="11 (aza-β³)",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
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
        goals=ALL_GOALS,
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
        goals=ALL_GOALS,
        expected_face=("profils de torsion quantiques de la bibliothèque, dont N–N (étape 11D)"),
    ),
    Control(
        "dynamics.replicas_converge",
        ValidationLevel.ENERGETIC_COHERENCE,
        "répliques indépendantes convergeant vers les mêmes populations",
        available=False,
        pending_step="14 (analyses)",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
        expected_face=("mêmes populations conformationnelles entre répliques indépendantes"),
    ),
    Control(
        "dynamics.control_peptide",
        ValidationLevel.ENERGETIC_COHERENCE,
        "peptide témoin non modifié, en CHARMM36m pur, mêmes conditions",
        available=False,
        pending_step="14 (analyses)",
        routes=ALL_ROUTES,
        goals=ALL_GOALS,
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
        goals=ALL_GOALS,
        expected_face=("données RMN du peptide (confrontation manuelle)"),
    ),
    Control(
        "experiment.affinity",
        ValidationLevel.EXPERIMENTAL_AGREEMENT,
        "confrontation aux mesures d'affinité et de spécificité du complexe",
        available=False,
        pending_step="hors outil : confrontation manuelle",
        routes=ALL_ROUTES,
        goals=COMPLEX_ONLY,
        expected_face=("mesures d'affinité et de spécificité du complexe (confrontation manuelle)"),
    ),
)


def requested(level: ValidationLevel) -> tuple[Control, ...]:
    """Contrôles exigés par un niveau, les niveaux inférieurs compris.

    Les niveaux sont cumulatifs : un niveau 3 qui n'aurait pas vérifié la
    conformité des fichiers ne voudrait rien dire.
    """
    return tuple(c for c in CONTROLS if c.level <= level)


def unavailable(
    level: ValidationLevel,
    route: InputRoute | None = None,
    goal: SimulationGoal | None = None,
    *,
    enabled_options: frozenset[str] = frozenset(),
) -> tuple[Control, ...]:
    """Contrôles du niveau demandé que PepForge ne sait pas encore exécuter, ou qu'il
    n'exécutera pas faute d'une option (`Control.required_option`).

    Permet d'avertir l'utilisateur **avant** de lancer une préparation longue,
    plutôt que de le découvrir dans le rapport final. Avec `route` (ou `goal`), seuls les
    contrôles applicables à cette voie (ou à cet objectif) sont rendus : ceux que l'audit
    rendra « non applicable » ne sont pas annoncés comme manquants. Sans eux, tout le
    catalogue du niveau.

    `enabled_options` nomme les options déclarées actives (`NAMD_OPTION`). Sans elle,
    `energy.single_point` est annoncé : il demande l'option psfgen et NAMD (arbitrage de Firas
    du 15 décembre 2026), et l'audit le rendrait « demandé mais non exécuté ».
    """
    _check_route(route, allow_none=True)
    _check_goal(goal, allow_none=True)
    return tuple(
        c
        for c in requested(level)
        if (not c.available or c.needs(enabled_options))
        and (route is None or route in c.routes)
        and (goal is None or goal in c.goals)
    )


def audit(
    level: ValidationLevel,
    produced: Iterable[CheckResult],
    route: InputRoute,
    goal: SimulationGoal,
) -> list[CheckResult]:
    """Confronte les contrôles exigés par `level` aux résultats réellement produits.

    `route` est la voie d'entrée de la préparation (`PrepConfig.input_route()`), argument
    obligatoire, comme `goal`, l'objectif de simulation lu dans `PrepConfig.goal` (M4.2b) :
    l'applicabilité d'un contrôle se lit dans la configuration, `Control.routes` et
    `Control.goals`, jamais dans l'absence d'un résultat.

    Retourne d'abord, **en tête**, chaque `FAIL` produit sous un identifiant absent du
    catalogue (aucun contrôle de PepForge depuis M4.4, où `peptide.*` et `protonation.*`
    y sont entrés ; un identifiant inconnu le serait), recopié avec la mention « hors
    catalogue, non pris en compte dans le verdict » (`OUTSIDE_CATALOGUE_DETAIL`) ; puis un
    résultat par contrôle exigé :

    - pour un contrôle qui ne s'applique pas à `route` ou à `goal` : `NOT_APPLICABLE` s'il n'a rien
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
    _check_goal(goal, allow_none=False)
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
                    goal,
                    found[-1],
                    f"{len(found)} résultats produits pour ce contrôle ({statuses})",
                )
            )
            continue
        existing = found[0] if found else None
        if not control.applies_to(route, goal):
            results.append(_not_applicable(control, level, route, goal, existing))
            continue
        if existing is not None:
            if existing.status is Status.NOT_APPLICABLE:
                results.append(
                    _inconsistent(
                        control,
                        level,
                        route,
                        goal,
                        existing,
                        "« non applicable » rendu par un contrôle d'étape, alors que le "
                        f"contrôle s'applique à la {INPUT_ROUTE_LABELS[route]} et à "
                        f"l'objectif {SIMULATION_GOAL_LABELS[goal]}",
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
        elif control.required_option is not None:
            reason = (
                "demandé mais non exécuté par cette préparation "
                f"(demande l'{control.required_option})"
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
                    **_route_details(control, route, goal),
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
    produits sous un autre identifiant (aucun contrôle de PepForge depuis M4.4, où
    `peptide.*` et `protonation.*` sont entrés au catalogue) ne le décident pas, mais ne
    disparaissent pas : ils sont conservés dans
    `outside_catalogue` et comptés dans le message ; un `FAIL` hors catalogue figure en tête
    de l'audit (`OUTSIDE_CATALOGUE_NOTE`). Les résultats d'un contrôle du catalogue au-dessus
    du niveau demandé sont traités de même (`outside_level`, `OUTSIDE_LEVEL_NOTE`).

    `reached`, `blocked` et `counts` sont calculés depuis `results`, jamais stockés à part :
    un verdict ne peut pas contredire ses propres résultats.

    L'applicabilité suit la voie **et** l'objectif lu dans la configuration (M4.2b,
    Q-M42b-8). Un « non vérifié » qui attend une étape ultérieure (`AWAITING_STEP_DETAIL`)
    est nommé dans le message : « non atteint avant l'étape 5, comportement attendu ».
    """

    level: ValidationLevel
    route: InputRoute
    goal: SimulationGoal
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
        # Le « comportement attendu » n'est dit que si rien d'autre n'empêche le niveau :
        # jamais à côté d'un échec de l'audit ou d'une étape arrêtée.
        awaiting = (
            self.awaiting_steps
            if not self.reached and not self.blocked and not self.stage_failures
            else {}
        )
        outside_failed = sum(r.status is Status.FAIL for r in self.outside_catalogue)
        outside_other = sum(
            r.status not in (Status.PASS, Status.FAIL) for r in self.outside_catalogue
        )
        return (
            f"niveau {int(self.level)} {verdict} ({INPUT_ROUTE_LABELS[self.route]}, "
            f"{SIMULATION_GOAL_LABELS[self.goal]}) : "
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
            + "".join(
                f" ; non atteint avant l'étape {step}, comportement attendu : "
                f"{', '.join(ids)} non vérifié(s) jusqu'à cette étape"
                for step, ids in awaiting.items()
            )
        )

    @property
    def awaiting_steps(self) -> dict[str, tuple[str, ...]]:
        """Étape du plan → contrôles « non vérifiés » qui ne peuvent être jugés qu'à cette
        étape (`AWAITING_STEP_DETAIL`), dans l'ordre de l'audit."""
        steps: dict[str, list[str]] = {}
        for result in self.results:
            step = result.details.get(AWAITING_STEP_DETAIL)
            if result.status is Status.NOT_VERIFIED and step:
                steps.setdefault(step, []).append(result.check_id)
        return {step: tuple(ids) for step, ids in steps.items()}


def level_verdict(
    level: ValidationLevel,
    produced: Iterable[CheckResult],
    route: InputRoute,
    goal: SimulationGoal,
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
        goal=goal,
        results=tuple(
            r for r in audit(level, produced, route, goal) if r.check_id in requested_ids
        ),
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


def _check_goal(goal: object, *, allow_none: bool) -> None:
    """Refuse un objectif absent de la configuration ou qui n'est pas un `SimulationGoal` :
    il est lu dans `PrepConfig.goal`, jamais déduit (M4.2b, Q-M42b-8)."""
    if goal is None:
        if allow_none:
            return
        raise ConfigurationError(
            "objectif absent (`goal` : peptide libre ou complexe peptide–récepteur) : l'audit "
            "ne peut pas dire quels contrôles s'appliquent, et ne le déduit jamais"
        )
    if not isinstance(goal, SimulationGoal):
        raise TypeError(f"`goal` doit être un `SimulationGoal`, pas {goal!r}")


def _route_details(control: Control, route: InputRoute, goal: SimulationGoal) -> dict[str, str]:
    """Détails communs : voie et objectif de la préparation, et ceux du contrôle."""
    return {
        "voie": route.value,
        "voies_du_contrôle": ", ".join(r.value for r in InputRoute if r in control.routes),
        "objectif": goal.value,
        "objectifs_du_contrôle": ", ".join(g.value for g in SimulationGoal if g in control.goals),
    }


def _not_applicable(
    control: Control,
    level: ValidationLevel,
    route: InputRoute,
    goal: SimulationGoal,
    existing: CheckResult | None,
) -> CheckResult:
    """Contrôle hors de la voie ou de l'objectif : « non applicable », ou « incohérent »
    s'il a produit."""
    outside: list[str] = []
    reach: list[str] = []
    if route not in control.routes:
        outside.append(INPUT_ROUTE_LABELS[route])
        reach.append(f"à la {INPUT_ROUTE_LABELS[route]}")
    if goal not in control.goals:
        outside.append(f"objectif {SIMULATION_GOAL_LABELS[goal]}")
        reach.append(f"à l'objectif {SIMULATION_GOAL_LABELS[goal]}")
    where = " ; ".join(outside)
    if existing is not None:
        return _inconsistent(
            control,
            level,
            route,
            goal,
            existing,
            "résultat produit alors que le contrôle ne s'applique pas " + " ni ".join(reach),
        )
    return CheckResult(
        check_id=control.control_id,
        status=Status.NOT_APPLICABLE,
        message=(f"niveau {int(control.level)} — {control.label} : non applicable ({where})"),
        checklist_item=control.checklist_item,
        details={
            "niveau_demandé": str(int(level)),
            "niveau_du_contrôle": str(int(control.level)),
            "face_attendue": control.expected_face,
            **_route_details(control, route, goal),
        },
    )


def _inconsistent(
    control: Control,
    level: ValidationLevel,
    route: InputRoute,
    goal: SimulationGoal,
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
            **_route_details(control, route, goal),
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
