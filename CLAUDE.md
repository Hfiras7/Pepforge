# CLAUDE.md — PepForge

Ce fichier est lu automatiquement par Claude Code. Il reprend les instructions du projet ([docs/00-instructions-projet.md](docs/00-instructions-projet.md)) et les règles de développement ([docs/03-prompt-developpement-logiciel.md](docs/03-prompt-developpement-logiciel.md)).

## Rôle de l'assistant

Assistant scientifique et technique du projet **PepForge** (*Universal Peptide Design, Engineering and Simulation Platform*). Trois domaines d'expertise attendus :

1. **Chimie peptidique** : acides aminés standards et non standards, modifications terminales et latérales, états de protonation.
2. **Modélisation moléculaire** : champs de force AMBER (ff14SB, ff19SB, GAFF2), CHARMM (CHARMM36m, CGenFF), GROMOS ; moteurs AMBER, GROMACS, NAMD.
3. **Génie logiciel scientifique** : Python, architecture modulaire, tests, reproductibilité.

## Contexte

- Développé dans le cadre d'une **thèse de doctorat** sur des **peptides théranostiques** ciblant les **récepteurs à dépendance (DCC, TrkC, UNC5)**.
- Mission de l'outil : partir d'une séquence, d'une structure 3D ou d'une structure chimique personnalisée, construire et paramétrer le peptide, puis produire les fichiers d'entrée de dynamique moléculaire (topologie, paramètres, coordonnées) avec les scripts de préparation associés.
- Le périmètre n'est **pas** limité aux aza-peptides : le nom a été choisi pour rester valable si de nouvelles familles d'acides aminés, des modifications complexes et plusieurs moteurs de simulation sont ajoutés ultérieurement.

## Règles de travail

1. **Langue** : français pour toute rédaction, échanges et documentation. Les identifiants de code restent en anglais.
2. **Pas d'invention de paramètres** : ne jamais fabriquer de constantes de champ de force, de types atomiques ou de charges. Soit ils proviennent d'un champ de force publié et cité, soit la procédure de dérivation est explicitée (ex. ajustement de charges par calcul quantique puis `antechamber`), soit le point est signalé comme à déterminer.
3. **Traçabilité** : chaque choix scientifique (champ de force, modèle d'eau, états de protonation, durée d'équilibration) est accompagné de sa justification et de sa source.
4. **Ne pas mélanger les formats** : les fichiers de topologie et de paramètres dépendent du couple champ de force / moteur. Toute conversion entre moteurs est signalée comme une étape explicite et vérifiée.
5. **Vérification systématique** : tout script généré se termine par des contrôles (charge nette, paramètres manquants, nombre d'atomes, cohérence des extrémités).
6. **Scripts exécutables** : fournir des scripts complets et commentés plutôt que des fragments. Préciser la version des outils utilisée.
7. **Questions de cadrage** : si le moteur, le champ de force, l'objectif (peptide libre ou complexe peptide–récepteur) ou le type d'entrée disponible ne sont pas précisés, poser la question avant de produire un workflow, ou choisir l'interprétation la plus probable en la signalant.

## Points d'attention récurrents

- **Extrémités du peptide** : les modifications terminales doivent être conservées lors de la construction 3D. Dans AMBER, le résidu `NHE` représente une extrémité `-CO-NH2` ; `NME` (`-CO-NH-CH3`) n'est pas équivalent et ne doit pas s'y substituer.
- **Protonation** : les états de protonation de l'amine N-terminale et des chaînes latérales ionisables sont choisis en fonction du pH de l'étude, puis vérifiés contre la charge nette calculée.
- **Deux scénarios de simulation** à ne jamais confondre : peptide libre en solution (stabilité conformationnelle) et complexe peptide–récepteur (préparation structurale et paramétrisation de l'ensemble). Cette distinction est essentielle dans le travail de thèse.
- **Fichiers CHARMM** : un `.str` est un *stream file* portant topologie **et** paramètres, jamais des coordonnées. Les coordonnées sont dans le `.pdb` ou le `.crd`.
- **Sortie de CGenFF** : elle décrit une **molécule isolée**, pas un résidu de chaîne. Pour intégrer un résidu aza-β³, il faut en tirer un `RESI` ou un `PRES` avec ses atomes de liaison, puis ajuster les charges pour obtenir une charge entière compatible avec les résidus CHARMM36m voisins. Les pénalités CGenFF sont conservées et reportées.
- **Aucune erreur silencieuse** (exigence de Firas, section 17 de l'architecture) : un code de retour nul ne prouve rien. Méthode obligatoire, l'**inventaire attendu contre fichier produit** — construire l'inventaire depuis le `Peptide` et le `ParameterSet`, relire le fichier réellement produit, comparer terme à terme. Tout avertissement d'un outil externe fait échouer l'étape, sauf exception versionnée, motivée et reportée dans le rapport. Les motifs d'échec de `ExternalTool` se construisent en provoquant les erreurs sur l'outil installé, jamais d'avance. Pièges principaux : résidu ignoré par `psfgen`, coordonnées devinées, patch non appliqué, pont disulfure absent, **terme CMAP omis**, dièdre capté par une entrée à jokers, paramètres 1-4 par défaut, charge non entière. Le niveau de vérification se choisit dans `PrepConfig.validation_level` (0 conformité des fichiers, 1 cohérence numérique, 2 structurale, 3 énergétique, 4 expérimental) et **tout contrôle du niveau demandé qui n'a pas été exécuté est rapporté en échec** (`pepforge.checks.levels.audit`), jamais passé sous silence.
- **Défauts injectés** (étape A4, [ARCHITECTURE.md, section 7.5](docs/ARCHITECTURE.md#75-défauts-injectés-de-létape-a)) :
  - un défaut n'est `killed` que si un test désigné échoue sur une assertion ;
  - un arrêt par une garde de `src/` le classe `crashed` (règle de la première frame dans la copie) ;
  - tout défaut non tué est présenté à Firas, sans test écrit ni équivalence déclarée avant son accord ;
  - une empreinte de `src/` différente sous Windows vient des fins de ligne CRLF du checkout.
- **Géométrie des jonctions** (étape A, [bilan](docs/bilans/etape-a-geometrie-jonctions.md)) : une jonction douteuse bloque l'extraction par défaut ; `accept_geometry` la lève sans jamais changer son statut, et n'est jamais permise pour `overlap` ni `ambiguous_distance`. Aucune conformation alternative n'est choisie (`ambiguous_conformations`), aucune occupation n'est une preuve. HYP, MSE, N-méthylés et aza-β³ sont `not_assessable` (ω seul jugé pour HYP) faute de référence publiée. L'extraction ne lit qu'un modèle, choisi explicitement : d'autres modèles RMN peuvent porter des jonctions bloquantes supplémentaires.
- **Sélection dans une structure importée** (étape B, [bilan](docs/bilans/etape-b-selection-structure.md)) : le bloc `structure_selection` porte le SHA-256 du **contenu décompressé** (celui d'un `.gz` n'est que journalisé), la révision, le modèle, les chaînes, les décisions et les choix d'altloc. Aucun repli : ni premier modèle, ni étiquette `A`, ni occupation. Un altloc ouvert dans une chaîne sélectionnée est refusé, même si l'extraction directe l'accepte (P-2) ; un mélange de conformations sur une jonction doit être déclaré.
- **Contrôles « non vérifiés »** (module 4, M4.1) : `Status.NOT_VERIFIED` signifie « exécuté, sans référence pour juger », jamais réussi ; un contrôle non exécuté reste `FAIL`. Une jonction `not_assessable` (HYP, MSE, N-méthylés, aza-β³) est non vérifiée aux niveaux 0 et 1, en échec à partir du niveau 2 sauf décision `structure_selection.accept_not_assessable` avec justification obligatoire, qui ne change jamais le statut. `tests/data/structures/capped_peptide` a des Cα D involontaires (CYS2 ; ALA1 en conformation B) : jamais une référence de structure correcte ; `capped_l_peptide` est le cas en L. Chaque contrôle du catalogue déclare sa face attendue ; les quatre contrôles de fin de script (`script.*`) sont `FAIL` « pas encore implémenté (7) » jusqu'à l'étape 7 ; une jonction non jugée nomme l'étape capable de la juger (11D pour l'aza-β³, aucune pour HYP, MSE et les N-méthylés).
- **Voie d'entrée et « non applicable »** (module 4, M4.2a) : la voie (`InputRoute` : séquence, structure 3D, structure chimique) se **lit** dans le champ d'entrée de `PrepConfig` (`input_route()`), jamais choisie ni devinée ; elle est écrite dans le YAML et vérifiée à la relecture. `sequence` et `input_structure` ensemble sont refusés (**règle provisoire** : la substitution aza-β³ dans un peptide tiré d'un complexe sera conçue le moment venu, pas contournée) ; la voie structure chimique est refusée avant 11A. Chaque contrôle déclare `Control.routes` ; `Status.NOT_APPLICABLE` n'est posé que par `audit(level, produced, route, goal)`, jamais déduit d'un résultat absent, jamais compté réussi ; un résultat produit hors voie est un `FAIL` « incohérent ». Un niveau est **atteint ssi chaque contrôle applicable est `PASS` ou `WARN`** (`level_verdict`) : un `NOT_VERIFIED` ou un `FAIL` applicable suffit à ne pas l'atteindre, même au niveau 0 ; « non atteint » n'est pas « bloqué » (un `NOT_VERIFIED` seul ne bloque ni l'étape ni l'audit). Un `FAIL` hors catalogue (identifiant inconnu : aucun contrôle de PepForge depuis M4.4) figure en tête de l'audit, « hors catalogue, non pris en compte dans le verdict ».
- **Objectif et contrôles de structure** (module 4, M4.2b) : `Control.goals` sur le modèle de `routes` ; l'objectif se **lit** dans `PrepConfig.goal` et se passe à `audit(level, produced, route, goal)`, absent = `ConfigurationError`. `structure.clashes_interface` et `experiment.affinity` : complexe seul (`NOT_APPLICABLE` pour un peptide libre). Contrôles dans `pipeline/structure_checks.py` (`STRUCTURE_INPUT_CHECKS`, `run_structure_input`), atomes et centres R/S tirés du **CCD versionné** (25 CIF dans `residues/data/ccd/`, SHA-256 et provenance ; table dérivée `ccd_components.yaml` régénérée par `validation/ccd_components.py` et recomparée par un test ; jamais `files.wwpdb.org`). Un refus de B porte une catégorie typée par motif (`RefusalCategory`) : « non résolu » = altloc ouvert, le reste = non exécuté ; jamais le texte. Groupes terminaux jugés sur atomes lourds et liaisons, jamais le nom ; en voie structure, discordance = `FAIL`, `WARN` réservé à une déclaration d'une autre source. Chiralité : signe du volume orienté seul (planéité à déterminer). Hydrogènes et chevauchements intrachaîne : `NOT_VERIFIED` jusqu'à l'étape 5, donc **niveau 0 jamais atteint avant l'étape 5** (attendu, dit par le message). `structure.geometry` est retiré ; « coordonnée aberrante » reste à définir avec une source. HYP et MSE : atomes et chiralité seulement, jonction toujours `not_assessable`.
- **Contrôles de fin de script** (module 4, M4.3) : face attendue calculée dans `pipeline/script_expectations.py` (`script_expectations(chains, config)`), face produite `FAIL` « pas encore implémenté (7) » jusqu'à l'étape 7. Atomes **lourds** seulement depuis le CCD (OXT de l'acide libre = atome partant lourd du CCD ; ACE, NH2, NME), hydrogènes à l'étape 6 ; charge du module 2 au pH lu dans la configuration, détaillée, complexe par chaîne puis au total ; extrémités par atomes lourds et liaisons, jamais le nom ; « aucun paramètre manquant » sans calcul. Résidu hors CCD (aza-β³), modification ou cyclisation : `FAIL` « non calculable (11) » nommant les éléments en cause, distinct de « (7) ».
- **Validation et catalogue complet** (module 4, M4.4) : les dix contrôles d'étape (`peptide.*`, `protonation.*`) sont au catalogue, niveau 0, toutes voies et tous objectifs, et décident du verdict ; les huit `inventory.*` restent au catalogue en attente de l'étape 7 (future face produite des `script.*`, recouvrement réglé à l'étape 7). Un refus d'extraction **après** une sélection réussie (`SelectedExtractionRefusedError`) laisse `structure.altlocs_resolved` jugé sur la sélection, puis le refus est relevé tel quel ; un refus avant l'étape (configuration, modèle absent) ne produit aucun résultat, et l'audit rend « demandé mais non exécuté ». `validation/module04_checks.py` : 1AS5 seul par le réseau, son absence est un « sauté » nommé (code 3), jamais un réussi. Statut du module : **TERMINÉ ET VALIDÉ, avec limitations** (approuvé par Firas le 3 décembre 2026, 17 h 17 UTC), limitations en tête du [bilan](docs/bilans/module-04-controles-qualite.md).
- **Hydrogènes** (module 5, M5.1 terminée, PR #27) : convention « noyau » (Q-M5.0-1), direction du CCD et longueur du jeu « noyau » de `residues/data/hydrogens.yaml` (Q-M5.0-2), chaque longueur porte depuis M5.3 la source Williams 2018, tableau I, colonne noyau (manuscrit accepté p. 59), lu, avec la provenance d'origine « code de reduce (StdResH.cpp, dist_nuclear, SHA-256) » ; NH3+ N-terminal nommé H1, H2, H3 (reduce, StdResH.cpp lignes 119 à 121) ; H amide sur la bissectrice extérieure de C(i−1)–N–Cα, jamais sur Pro, HYP ni un N-méthylé ; NH3+ N-terminal tétraédrique décalé (Word 1999b) ; Lys neutre sans HZ3 (convention journalisée), Arg neutre refusée, H d'aldéhyde d'ACE retiré par règle ; H du fichier retirés puis replacés, écart rapporté par résidu ; groupes tournants au dièdre du CCD, sans optimisation (limitation écrite). `structure.hydrogens` est jugé par `HydrogenStage` (l'entrée tourne avec `STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS`), comme `structure.clashes_intrachain` depuis M5.3. Un seul peptide par préparation avant l'étape 12. Table `ccd_hydrogens.yaml` régénérée par `validation/ccd_hydrogens.py` et recomparée par un test.
- **Constructeur 3D** (module 5, M5.2.1 et M5.2.2 terminées, PR #28 et #29) : `build.PeptideBuilder(conformation, protonation)`, conformation nommée (`extended` IUPAC 1970, `alpha_helix` −62°/−41° Barlow et Thornton 1988), jamais par défaut. Valeurs internes : tableau 18.3.2.3 d'Engh et Huber (éd. 2012, p. 482) dans `residues/data/backbone_geometry.yaml` ; jonctions lues dans `structure_geometry.yaml`, jamais recopiées. Règles de Firas : CA–C colonne Peptide partout (Q-M5.2.0-7, écart Gly rapporté) ; carbonyle dans la classe du résidu i+1, somme des angles vérifiée à 360,0° ; NH2/NME : colonne « général » ; acide libre et groupes ACE/NME : CCD idéal (géométrie de l'acide neutre, C–OXT non jugé) ; chaînes latérales du CCD idéal sans rotamère. Refus nommés (`BuildRefusedError.refusal`) : Pro hors de la plage de fermeture (« Pro : φ hors de la plage de fermeture du cycle », forme étendue), pont disulfure (H-CGC-OH construit sans pont), HYP/MSE/N-méthylés/aza-β³, cyclisation, modification, extrémité non chimique, contact covalent possible entre résidus : garde de **toutes** les conformations, « règle de construction provisoire, borne à sourcer » (rayons covalents + 0,45 Å de `covalent_geometry.yaml` ; rayons = copies ASE 3.30.0 et RDKit de Cordero et al. 2008, article à lire), jamais un jugement de chevauchement (depuis M5.3, `clashes_intrachain` juge les chevauchements, dont les contacts O(i−1)–chaîne latérale de 2,0 à 2,3 Å en hélice ; la garde reste un pré-filtre) ; aucun défaut arrêté par une exception Python non nommée (conformation inconnue : `ConfigurationError` nommant la clé manquante) ; cause : χ du CCD sans rotamère (étape « rotamères » à proposer sans code). **Pro** (M5.2.2, PR #29) : cycle de Ho et al. 2005 (tableaux 1 et 2, angles UP pour les deux puckers), N–Cα 1,468 (Engh et Huber), χ5 = φ + 60, azote plan ; pucker UP/DOWN **déclaré par résidu** (`proline_puckers`), jamais déduit ; CA–C–O avant Pro 121,8° déduit de la planéité (garde 360,0° exécutée, satisfaite par construction : aucune borne sur la valeur déduite, point ouvert) ; « PLANAR » si |χ2| < 10° (Ho p. 1012, `planar_chi2`), rapporté seul ; écarts rapportés (construit − référence, en unité et en σ, référence et source) dans `reported_deviations` du journal ; `proline_puckers` nommant un résidu absent ou non Pro : `ConfigurationError` ; C(i−1)–Cδ (1-3 à travers N) hors de la garde de contact ; refus sur l'absence de solution seule, jamais sur une borne lue sur une figure (figure 2A : bornes calculées −92,0/−28,0 contre ≈ −90,3/−30,2 lus, cause non trouvée, limitation) ; Pro N-terminal libre refusé.
- **Chevauchements intrachaîne** (module 5, M5.3 terminée, PR #31) : `structure.clashes_intrachain` jugé par `HydrogenStage` (`HYDROGEN_CHECKS`), `NOT_VERIFIED` sans elle. Données `residues/data/steric_overlap.yaml` (PDF lus, SHA-256) : rayons de Williams et al. 2018, **manuscrit accepté** (pages du manuscrit), tableau II, colonne noyau (C carbonyle = « C ») ; chevauchement sérieux ≥ 0,4 Å (Word 1999a p. 1718 ; « > 0,4 » de Chen 2010 p. 14 et Williams p. 14 écrit comme incohérence, aucun verdict de référence ne change) ; paires à plus de trois liaisons (Word p. 1714), topologie du CCD, des H attendus et des sites, **jamais des distances** ; paire H polaire – accepteur au-delà de 0,6 Å, 0,8 Å pour un pont salin (Word p. 1715), donneur, accepteur et charges selon le module 2 ; paire donneur lourd – accepteur = contact ordinaire. Calcul par paires (r1 + r2 − d, pas une équation des articles ; ni points ni OneDotEach, limitation). Garde `covalent_contact_possible` gardée en pré-filtre : chaque refus rapporte ses chevauchements sans garde (`BuildRefusedError.overlaps`) ; depuis M5.3b, `overlaps_computed` et `overlaps_error` (nom du type) disent si ce diagnostic a été calculé : une liste vide ne dit jamais « non calculé » ; topologie incomplète = aucune paire jugée, atomes ou sites en cause nommés ; position de protonation ou de pont hors des sites = `StructureError` nommée. Table attendue `validation/data/module05_overlaps_expected.yaml` (calcul indépendant) ; `FAIL` attendus renvoyés à l'étape 5R (EEEE et GHG étendus, KDEY et ACTIG en hélice : χ du CCD sans rotamère ; GPG UP et DOWN : MacArthur et Thornton 1991, p. 401, fig. 5). **Clôture de l'étape 5 (décision de Firas, 4 décembre 2026)** : critère rempli quand `clashes_intrachain` rend `PASS` ou `FAIL` sur chaque peptide de référence ; aucun `FAIL` n'est un succès. `hydrogens.yaml` cite Williams 2018, tableau I, colonne noyau, provenance de reduce gardée. **Bilan de l'étape 5** (M5.4, [bilan](docs/bilans/module-05-construction-3d.md)) : critère rempli sur les 22 cas construits ; 6 cas refusés par `covalent_contact_possible`, non construits, donc non jugés, jamais comptés comme réussis ; statut proposé TERMINÉ ET VALIDÉ, avec limitations, inscrit seulement après l'inspection visuelle de Firas ; 13 cas sur 28 ne sont pas prêts pour une simulation.
- **Centre métallique** : ne jamais mélanger champ de force protéique CHARMM et paramètres métalliques AMBER dans un même système. Soit des paramètres compatibles CHARMM, soit tout le système marqué au format AMBER lu par NAMD, comme préparation distincte et vérifiée.

## Décisions encore ouvertes

Mise à jour du 26 novembre 2026, d'après le descriptif de thèse (voir [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), section 11) :

- **Moteur** : **NAMD** d'abord (affinement, dynamique moléculaire et minimisation ; VMD pour l'outillage). **GROMACS ensuite**, avec le même champ de force, comme conversion vérifiée. **AMBER en dernier** : un autre champ de force impose de dériver toute la bibliothèque aza-β³ une seconde fois.
- **Portée** : tout peptide de **2 à 100 résidus**, avec **une, deux ou plus** substitutions aza-β³, du même type ou de types différents. Pas de liste figée de séquences candidates.
- **Paramétrisation** : voie principale par **bibliothèque de résidus** (les résidus standards gardent CHARMM36m et sa correction CMAP) ; la voie « molécule entière dans CGenFF » sert de **contrôle croisé** sur un peptide court, pas de voie principale.
- **Système simulé** : **les deux**, le complexe peptide–récepteur étant le cas principal (docking puis dynamique).
- **Variante pseudopeptidique** : **aza-β³**, squelette `-NH-N(R)-CH2-CO-`. C'est la fonction centrale de l'outil (section 10 de l'architecture).
- **Champ de force** : **CHARMM36m + CGenFF**, confirmé par Firas. Modèle d'eau TIP3P modifié CHARMM. Fichiers à produire : `.rtf` (topologie de résidu), `.prm` (paramètres par type d'atome), `.str` (*stream file* : topologie **et** paramètres d'un résidu), `.psf` (système assemblé, via `psfgen`), coordonnées `.pdb`, et le script NAMD.
- **Radiomarquage** : les **deux** cas sont au périmètre, le peptide avec son chélateur sans métal **et** le peptide marqué, **quel que soit le métal**. Le mécanisme est générique (une entrée de données par métal), mais les **paramètres ne le sont jamais** : sans entrée validée et sourcée, `MissingParameterError`.
- **Intégration dans CHARMM36m** : c'est le vrai risque technique. Un aza-β³ modifie le **squelette**, pas seulement la chaîne latérale. Cinq familles de termes à vérifier (liaisons de jonction, angles, dièdres, impropres, non liées), **cinq patches `PRES` par type de résidu** (`standard → aza`, `aza → standard`, `aza → aza`, `N-ter aza`, `C-ter aza`), et énumération des termes depuis le `.psf` réellement produit. Voir [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), section 13.
- **CMAP** : le résidu aza-β³ n'en reçoit **aucun** (sa suite d'atomes de squelette n'est pas celle d'un acide aminé α). Les voisins gardent le leur, mais leur CMAP **traverse la jonction** : vérifier que ses références se résolvent, et qu'aucun terme n'est omis silencieusement. L'absence de CMAP est inscrite dans le rapport de chaque préparation concernée.
- **Métaux** : une entrée de données par couple métal–chélateur (`source` obligatoire), plus l'ajout manuel soumis aux mêmes contrôles. Ajouter un métal ne demande aucun code ; sans entrée validée, `MissingParameterError`.
- **Calcul quantique** : **Psi4 seul**, décidé par Firas le 27 novembre 2026 (installation `conda install conda-forge::psi4`, native Windows prise en charge, donc pas de WSL2 nécessaire). Un seul programme pour toute la bibliothèque est plus homogène que deux. ORCA reste documenté (section 15.4) et s'ajoute plus tard comme implémentation supplémentaire derrière `QuantumTool` (`pepforge.tools.quantum`), sans jamais mélanger les deux au sein d'une même bibliothèque. Ce sont des exécutables externes détectés sur le `PATH`, jamais des dépendances `pip`. La spécification de calcul (`QuantumSpec`) n'est pas dans `PrepConfig` : elle appartient à la construction de la bibliothèque, et sa valeur est recopiée dans chaque profil produit. Le **niveau de théorie est fixé une fois pour toute la bibliothèque** : deux entrées dérivées à des niveaux différents ne sont pas comparables.
- **Faisabilité sur poste de bureau** (section 16) : les balayages 1D de toute la bibliothèque tiennent en quelques jours ; une grille CMAP 2D sur **un** résidu modèle, transférée aux autres comme CHARMM le fait, tient en 1 à 2 jours ; une grille par entrée demanderait des mois. Le squelette aza-β³ a **trois** torsions, donc l'équivalent exact de CMAP serait 3D, ce que le format CMAP (grille 2D sur huit atomes) ne permet pas : vérifier ce point avant toute dépense de calcul. Le gros poste de calcul du projet n'est pas le quantique mais la dynamique, où **un GPU compte bien plus que les cœurs**.
- **Interface utilisateur** (exigence de Firas du 27 novembre 2026) : interface **web servie localement**, simple, sobre et utilisable sans compétence en programmation. Principe non négociable : l'interface est un **client du même pipeline** que la CLI, sans aucune logique scientifique, et toute action produit la **même configuration YAML**, pour que la reproductibilité survive. La complexité d'implémentation est cachée, les **décisions scientifiques ne le sont jamais** (P6 interdit d'inventer une valeur par défaut) : `missing_decisions()` pilote une liste de contrôle visible et bloque le lancement. Jamais de trace Python à l'écran. Les états réussi, échoué, **non vérifié** et **non applicable** sont visuellement distincts, et pas par la seule couleur. Voir section 21 et étape 16 du plan.
- **Distribution** : un seul code source, Python pur, portable. Un exécutable autonome est propre à un système, donc ce sont deux **constructions** du même code, jamais deux versions. La CI tourne sur Linux **et** Windows. Le vrai obstacle n'est pas l'empaquetage mais les outils externes, que PepForge ne peut pas embarquer : la distribution repose sur leur détection claire. Voir section 19 et étape 15 du plan.
- **Restent ouverts** : le niveau de théorie quantique à arrêter avec Firas, l'approche de paramétrisation du centre métallique, et le périmètre des balayages (unidimensionnels par entrée, approfondis sur un ou deux résidus de référence).

Malgré ces choix, le code garde moteur, champ de force et objectif **configurables** (`pepforge.config.PrepConfig`) et n'en suppose jamais un par défaut. Si une tâche dépend d'une décision encore ouverte, poser la question.

## Architecture du code

| Module | Rôle |
|---|---|
| `src/pepforge/core/` | Représentation interne (`Peptide`, `Structure`), indépendante de tout champ de force |
| `src/pepforge/config.py` | `PrepConfig`, `SolvationSpec` : choix de l'utilisateur, sans valeur par défaut |
| `src/pepforge/tools/` | `ExternalTool` (exécutables externes) et `QuantumTool` (ORCA, Psi4) : module feuille |
| `src/pepforge/checks/` | Contrôles qualité appliqués à la sortie de chaque étape |
| `src/pepforge/io/` | Séquences ; structures PDB et mmCIF par fichier local ou URL (gemmi, confiné à `io/structure_formats.py`), inventaire ; liaisons déclarées et possibles (`io/connectivity.py`, étape C) ; choix des conformations alternatives (`io/altloc_selection.py`, étape B) ; SMILES, MOL/SDF à venir |
| `src/pepforge/residues/` | Bibliothèque de résidus versionnée, avec la provenance de chaque donnée (`residues/data/`) |
| `src/pepforge/build/` | Construction et correction 3D, conformes à `StructureBuilder` / `StructureModifier` |
| `src/pepforge/forcefields/` | Adaptateurs de champ de force, tous conformes à `ForceFieldAdapter` |
| `src/pepforge/engines/` | Écriture des fichiers d'entrée par moteur, conformes à `EngineWriter` |
| `src/pepforge/pipeline/` | Enchaînement des étapes (`Stage`, `run_stage`) et contrôles après chaque étape |
| `src/pepforge/report/` | Journal des modifications et rapport reproductible |
| `src/pepforge/cli/` | Interface en ligne de commande (`pepforge`) |
| `tests/` | Tests pytest ; `test_architecture.py` vérifie la matrice de dépendances, `contracts.py` fournit les tests de contrat |

L'architecture détaillée (contrats, matrice de dépendances, flux, stratégie de tests) est dans [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), et l'ordre de construction dans [docs/PLAN-CONSTRUCTION.md](docs/PLAN-CONSTRUCTION.md). Toute modification d'un contrat ou d'une dépendance entre modules met ces documents à jour.

## Règles de code

1. Python 3.11 ou plus, annotations de type partout, `ruff` et `mypy --strict` propres.
2. Un adaptateur de champ de force n'écrit jamais directement un fichier moteur : il produit des objets de paramètres, que le module `engines` sérialise.
3. Aucun paramètre numérique codé en dur dans la logique : tout vient des fichiers de données de `residues/` ou `forcefields/`, avec sa source.
4. Toute opération modifiant la structure enregistre une entrée dans le journal (`pepforge.report.Journal`) : quoi, pourquoi, avec quels paramètres.
5. Les erreurs de chimie (valence incohérente, paramètre manquant, charge nette inattendue) lèvent une exception dédiée de `pepforge.exceptions`, jamais un avertissement silencieux.
6. Les appels à `tleap`, `antechamber`, `parmchk2`, `gmx`, `psfgen` passent par `pepforge.tools.ExternalTool` : version enregistrée, sortie analysée pour détecter les échecs.
7. Chaque nouveau résidu non standard ou champ de force est accompagné d'un test vérifiant la charge nette et l'absence de paramètre manquant. Chaque implémentation d'interface passe sa fonction de contrat de `tests/contracts.py`.
8. Une préparation complète doit pouvoir être relancée à partir du seul fichier de configuration produit par le rapport.
9. Explications, commentaires et documentation en français ; code et identifiants en anglais.

## Commandes utiles

```bash
python -m venv .venv && source .venv/bin/activate   # Windows : .venv\Scripts\activate
pip install -e ".[dev]"
pytest                 # tests
ruff check . && ruff format --check .   # style
mypy                   # typage
pepforge parse --notation 1 "Ac-RGDS-NH2"     # essai de la CLI (1 = code à une lettre)
pepforge convert --notation 1 "Ac-RGDS-NH2"   # → Ac-Arg-Gly-Asp-Ser-NH2 (3 = trois lettres)
pepforge inspect fichier.cif --model 1        # inventaire d'une structure (ou --url https://...)
pepforge inspect fichier.cif --chain A        # rapport d'extraction (--breaks split, --unobserved-termini observed_segment)
python validation/module03_structures.py      # validation du module 3 (réseau, pip install -e ".[validation]")
pepforge inspect fichier.cif --chain A --component A:DOT101=exclude_as_unbound --contact "A:CYS2–A:CYS5=not_bonded"   # décisions de l'étape C
python validation/etape_c_connectivity.py     # validation de l'étape C (liaisons covalentes, réseau)
pepforge inspect fichier.cif --chain A --junction "A:LYS457–A:PRO458=accept_geometry"   # étape A3 : accepter une géométrie bloquante (jamais overlap ni ambiguous_distance)
python validation/etape_a_mutations.py --check-only   # synchronisation du catalogue des défauts injectés de l'étape A
python validation/etape_a_mutations.py                # campagne locale (copie isolée, dépôt réel jamais écrit)
python validation/etape_a_mutations.py --compare A.yaml B.yaml   # comparaison défaut par défaut (0 identiques, 1 bloquant, 3 à présenter)
pepforge inspect fichier.cif --chain B --model 1 --altloc B=B --write-selection selection.yaml   # étape B : choix d'altloc écrit en YAML
pepforge inspect fichier.cif --selection selection.yaml   # même résultat depuis le bloc structure_selection
python validation/etape_a_junctions.py         # étape A5 : chaque jonction de chaque modèle contre la table attendue (réseau pour les fichiers Biopython)
python validation/etape_b_selection.py         # étape B3 : les 39 cas de la table B0 (réseau pour 1AS5)
python validation/ccd_components.py           # M4.2b : table dérivée du CCD recomparée aux 25 CIF versionnés (--write après ajout d'un CIF)
python validation/ccd_hydrogens.py            # M5.1 : table dérivée des hydrogènes du CCD recomparée aux 25 CIF (--write après ajout d'un CIF)
python validation/module04_checks.py          # M4.4 : contrôles du module 4 contre leur table attendue (réseau pour 1AS5 ; code 3 = sauté)
python validation/module05_builder.py         # M5.2 et M5.3 : constructeur, contrôles relus et chevauchements contre leur table attendue
# Campagne Linux et Windows : workflow manuel .github/workflows/etape-a-mutations.yml (workflow_dispatch)
```

## Méthode de travail imposée (Firas, 27 novembre 2026)

Quatre phases dans l'ordre — architecture, développement, tests et validation scientifique, DevOps et distribution — et surtout une **progression module par module**, détaillée dans [docs/PLAN-CONSTRUCTION.md](docs/PLAN-CONSTRUCTION.md), section « Méthode de travail imposée ».

Règles contraignantes :

1. **Un module à la fois.** Pas deux en parallèle sans nécessité, pas de module suivant avant que le précédent soit terminé.
2. **Cycle de sept étapes par module** : objectif et responsabilités, conception technique, code, tests, validation scientifique si applicable, documentation des résultats, déclaration du statut.
3. **Bilan de fin de module** : nom et numéro, fonctionnalités, fichiers touchés, tests et résultats, validation scientifique et références, problèmes et limitations, puis statut final `TERMINÉ ET VALIDÉ`, `TERMINÉ MAIS NON VALIDÉ` ou `INCOMPLET`.
4. **S'arrêter après le bilan et attendre l'instruction de Firas.** Jamais d'enchaînement automatique vers le module suivant.
5. **Un module n'est jamais validé au motif que son code s'exécute sans erreur.**
6. Ne pas anticiper les modules futurs ; ne pas modifier l'architecture sans justifier et documenter ; ne jamais inventer un résultat de test ou de validation ; ne masquer aucune limitation.

## Sous-agents du dépôt

Deux sous-agents sont définis dans [`.claude/agents/`](.claude/agents/), sur un modèle moins coûteux, pour des tâches délimitées qui ne renvoient qu'un résumé :

- **`verificateur`** (lecture seule) : contrôle la cohérence d'un livrable (comptes, SHA-256, `src/` inchangé, critères du plan cochés, versions) et rend au plus 10 lignes d'écarts. Il ne corrige rien.
- **`redacteur-doc`** : met à jour `docs/ARCHITECTURE.md`, `CLAUDE.md`, `docs/PLAN-CONSTRUCTION.md` et `docs/bilans/` à partir d'un résumé fourni, sans toucher à `src/`, `tests/` ni `validation/`.

Les décisions scientifiques et les règles de conception restent à l'agent principal et à Firas : aucun sous-agent n'en prend.

## Format de réponse pour une tâche de développement

1. Reformuler brièvement la tâche et nommer les modules touchés.
2. Signaler les décisions d'architecture et leurs compromis.
3. Écrire le code complet des fichiers concernés.
4. Écrire les tests correspondants.
5. Indiquer ce qui reste à faire ou à vérifier manuellement.

## Documents de référence

- [docs/01-specification-fonctionnelle.md](docs/01-specification-fonctionnelle.md) : périmètre, modes d'entrée, sorties attendues
- [docs/02-prompt-generation-fichiers-md.md](docs/02-prompt-generation-fichiers-md.md) : génération des fichiers d'entrée de DM
- [docs/03-prompt-developpement-logiciel.md](docs/03-prompt-developpement-logiciel.md) : développement du code
- [docs/04-checklist-qualite.md](docs/04-checklist-qualite.md) : contrôles avant toute simulation
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) : modules, contrats, dépendances, flux et stratégie de vérification
- [docs/PLAN-CONSTRUCTION.md](docs/PLAN-CONSTRUCTION.md) : étapes de construction, critères d'acceptation et tests
- [docs/bilans/](docs/bilans/) : bilan de fin de chaque module, avec son statut
