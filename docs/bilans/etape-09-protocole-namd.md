# Bilan de l'étape 9 : protocole de simulation NAMD du peptide libre

> Bilan ouvert à la sous-étape M9.3.2 (23 décembre 2026, branche `claude/project-thread-izapqg` repartie de `main` à `b71989b`), documents seuls (arbitrage du cadrage M9.3.2 par Firas, 23 décembre 2026, 00 h 15 UTC). M9.1 et M9.2 fusionnées par la PR #54 le 22 décembre 2026 (11 h 58 UTC) : commit `763626e`, parents `451d4fe` et `bc9ebbb`, arbre identique à `bc9ebbb`. M9.3.1 fusionnée par la PR #55 le 23 décembre 2026 (00 h 16 UTC, fusion accordée par Firas à 00 h 15 UTC) : commit `b71989bb2d858291fae75d053d480b528767a699`, parents `763626e` et `4f464ef`, arbre identique à `4f464ef` (`695f6685…`), CI 5/5 sur `4f464ef`. Arbitrages de Firas : cadrage de l'étape (Q-M9-1 à 18, 21 décembre 2026, 10 h 59 UTC), M9.0 (Q-M9-19 à 30, 21 décembre, 12 h 27 UTC), revue de M9.1 (Q-M9-31 à 33, 22 décembre, 08 h 57 et 11 h 37 UTC), cadrage M9.3 (Q-M9.3-1 à 15, 22 décembre, 12 h 33 UTC), M9.3.0 (Q-M9.3.0-1 à 3, 13 h 00 UTC), campagne de M9.3.1 (14 h 52 et 21 h 59 UTC), cadrage M9.3.2 (Q-M9.3.2-1 à 5, 23 décembre, 00 h 15 UTC).

Le bilan porte sur le protocole NAMD du **peptide libre** (le complexe est l'étape 12), appliqué aux douze systèmes solvatés de l'étape 8, avec le `ProtocolSpec` **de test** (`tests/protocol_test_spec.py`, `purpose: test`). Aucune valeur de ce bilan ne vaut pour une étude, aucune configuration d'étude n'a été écrite, et aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut : INCOMPLET** (décision de Firas du 23 décembre 2026, Q-M9.3-14 (a) ; section 8). La section 9 reste vide jusqu'à sa revue.

## Limitations

Les dix limitations du [document M9.1](../etape-09/m9.1/M9.1-protocole.md) (section 7), mises à jour, puis les nouvelles de M9.3.1 et du cadrage M9.3.2. La limitation 6 de M9.1 (`geometry.after_minimization` non implémenté) est levée par M9.3.1 et sort de la liste.

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | **Règles de construction de Firas, à sourcer** : minimisation (Q-M9-26 (b)), effacement du pavage et stabilité (Q-M9-13) (M9.1, 1) | dépôt d'une source |
| 2 | **Erreur-type de la règle de stabilité** calculée sur des valeurs supposées indépendantes, donc sous-estimée : seuil trop serré ; l'échec du cas 1 de M9.0 ne dépasse le seuil que de 1,8 % (48,63 contre 47,76). Table des niveaux de la méthode des blocs rapportée à côté, sans verdict (Q-M9.3-8 (a)) ; méthode décrite sans citation tant que sa référence n'est pas déposée (M9.1, 2) | dépôt de la référence ; durées d'étude |
| 3 | **Motif de violation de marge non provoqué** (Q-M9-27 (b)), après l'essai de M9.0 et celui de M9.1 (M9.1, 3) | aucune prévue |
| 4 | **Valeurs d'étude en attente** : `PMEInterpOrder` (`ewald.doc`, Q-M9-25), température, pression et sel (conditions RMN), durées et répliques (débit et budget, critère 2), contraintes de position (job Solution Builder, Q-M9-6) ; aucune configuration d'étude n'est écrite (M9.1, 4) | éléments de Firas |
| 5 | **Production d'étude bloquée** (`nbxmod 5`, Q-M9-16) (M9.1, 5) | documentation de CHARMM |
| 6 | **Windows** : bannière Win64 non relevée, donc tout `pepforge check-run` sous Windows échoue ; débit non mesuré ; `lancer.ps1` jamais exécuté (M9.1, 7, complétée) | bannière, puis exécution chez Firas |
| 7 | **Reproductibilité** octet pour octet à `+p1` et pour le point unique seulement (guide p. 87-88, Q-M9-30) ; avec `FFTWEstimate yes`, cinq validations complètes donnent les mêmes colonnes ENERGY du point unique, cause des écarts sans ce réglage non établie (Q-M9-33) (M9.1, 8) | aucune prévue |
| 8 | **Coût de `equilibration.box_margin`** : réduit par trame en M9.3.1 (0,03 à 0,14 s pour 1 600 atomes au lieu d'environ 4,6 s), toutes les trames jugées ; durée sur une équilibration d'étude non mesurée (M9.1, 9, mise à jour) | durées d'étude |
| 9 | **Minimisation de 10 000 pas non reproductible** : un cas sur douze diffère entre deux passages ; diagnostic du cas 8 : deux suites de valeurs pour les mêmes entrées, aucune cause nommée ; déplacements et RMSD après minimisation tirés d'un seul passage, non figés (M9.1, 10) | aucune prévue |
| 10 | **Cβ de Thr et d'Ile** jugés par le seul test unitaire Ac-TI-NH2 (hélice α, chaînes latérales du CCD idéal, `.psf` reconstitué sans psfgen) ; aucun des 12 cas de validation n'en contient (décision de Firas du 22 décembre 2026, 14 h 52 UTC, point 3) | un peptide de validation avec Thr ou Ile |
| 11 | **Chemins non exécutés de `lancer.sh`** : analyse réelle réussie (exécutée seulement avec un double déclaré) ; arrêt sur un `check-run` en échec (même décision, point 4 ; second chemin inscrit à la demande de Firas du 23 décembre 2026). `lancer.ps1` : limitation 6 | équilibration de durée d'étude |
| 12 | **Condition de signe** de l'arrêt du balayage de `image_distance` gardée dans le code ; équivalence des défauts C11 et C12 « argumentée, non démontrée » : « aucune démonstration écrite pour tous les arrondis intermédiaires » (décision de Firas du 22 décembre 2026) | aucune prévue |
| 13 | **Contrôles de trajectoire** (journaux, stabilité, pavage, marge) exécutés sur des trajectoires d'essai seulement (NPT de M9.0, relevé M9.1, exécution de `lancer.sh`), jamais sur une équilibration d'étude ; marge de `pairlistdist` en attente d'une équilibration réelle (critère 6) | équilibration réelle |
| 14 | **Définition de `geometry.after_minimization`** : règle de Firas, non citée tant que sa source n'est pas déposée | dépôt du PDF |
| 15 | **Niveaux** : pour un peptide libre, niveau 1 atteignable depuis M9.3.1 mais jamais montré atteint, niveau 2 non atteignable avant les étapes 11 et 11D ; pour un complexe, aucun niveau atteignable avant l'étape 12 (`structure.clashes_interface`, niveau 0) (section 3.2) | étapes 10, 11, 11D et 12 |

## 1. Nom et numéro

Étape 9 — Protocole de simulation, peptide libre. Sous-étapes :

| Sous-étape | Contenu | PR | Fusion |
|---|---|---|---|
| Cadrage | Q-M9-1 à 18, sans code ni branche (hors dépôt, `etape-09/cadrage-etape-9.md`) | — | — |
| M9.0 | relevés (erreurs provoquées, NPT d'essai à 14 et 16 Å), table attendue des 12 cas, paquet de mesure du débit pour le poste Windows, sans code (hors dépôt, `etape-09/m9.0/`) ; Q-M9-19 à 30 | — | — |
| M9.1 et M9.2 | protocole, point unique PME, minimisation, lecture des sorties d'équilibration, dix contrôles ; revue Q-M9-31 à 33 ([document](../etape-09/m9.1/M9.1-protocole.md)) | #54 | `763626e` (22 décembre 2026) |
| Cadrage M9.3 | Q-M9.3-1 à 15 (hors dépôt, `etape-09/m9.3/cadrage-M9.3.md`) | — | — |
| M9.3.0 | tables attendues de `geometry.after_minimization` et noms des atomes des groupes terminaux, sans code (hors dépôt, `etape-09/m9.3/m9.3.0/`) ; Q-M9.3.0-1 à 3 | — | — |
| M9.3.1 | `geometry.after_minimization`, borne du pas dans la table, fin des scripts, méthode des blocs sans verdict, marge exacte ([document](../etape-09/m9.3/M9.3.1-geometrie-et-corrections.md)) | #55 | `b71989b` (23 décembre 2026) |
| Cadrage M9.3.2 | Q-M9.3.2-1 à 5 (hors dépôt, `etape-09/m9.3/m9.3.2/cadrage-M9.3.2.md`) | — | — |
| M9.3.2 | ce bilan, documents seuls | cette PR | non fusionnée |

## 2. Fonctionnalités

- **Spécification** : `ProtocolSpec` (`config.py`), 24 décisions sans défaut : `purpose` (`test` ou `study`) et 23 valeurs `{value, source}` à source non vide (Q-M9-17) ; `missing_decisions()` les liste. `PMEInterpOrder` absent : aucune configuration (Q-M9-25).
- **Réglages du moteur** : `engines/data/namd_protocol.yaml` (réglages communs, de dynamique et de pression, chacun avec sa page du guide de NAMD 3.0 ou son arbitrage ; mots-clés exigés, `required_keywords` ; borne du pas avec `rigidBonds all`, `check_bounds`, depuis M9.3.1 ; règles de construction de Firas ; motifs relevés). La table du point unique de M7.2a (`namd_single_point.yaml`) est reprise, sauf `pairlistdist` et `temperature`. Jamais écrits : `margin`, `reassignFreq`, `1-4scaling`.
- **Écriture** (`engines/namd_protocol.py` : `plan_protocol`, `build_phases`, `write_protocol`) : phases `point_unique`, `minimisation`, puis par réplique `nvt_rK`, `npt_rK`, `production_rK` ; une graine par réplique et par phase, plus une graine des phases d'installation (aucune configuration ne dépend de l'horloge) ; copies contrôlées par SHA-256 (dont le `.prm` du toppar figé), manifeste `protocole.yaml` ; scripts `lancer.sh` et `lancer.ps1` (ASCII, CRLF pour Windows) qui lancent chaque phase, puis `pepforge check-run`, appellent `pepforge analyse-equilibration` après la NPT de chaque réplique et s'arrêtent au premier échec ; production d'étude bloquée (Q-M9-16).
- **Lancement** : `ProtocolStage` lance le point unique PME et la minimisation (`namd3 +p1`), seulement avec l'option psfgen et NAMD et à partir du niveau 1 ; au niveau 2, il juge la géométrie de la minimisation qu'il vient de lancer.
- **Lecture** : `engines/namd_log.py` (`read_run_log` : colonnes `ETITLE:`, lignes `ENERGY:`, valeurs « Info: », lignes de liste de paires comptées) ; `engines/namd_trajectory.py` (`read_xst`, `read_dcd`, `read_namdbin` ; coordonnées et cellules non finies refusées à la lecture) ; `engines/psf_inventory.py` (`applied_patches`).
- **Catégories d'échec** (`engines/data/namd_tools.yaml`) : `cell_too_small`, `constraint_failure`, `pme_without_cell`, construites sur les erreurs provoquées de M9.0 ; ligne acceptée « Info: ERROR TOLERANCE : 1e-08 ».
- **Liaisons amide** (`engines/amide_bonds.py`, `engines/data/amide_bonds.yaml`) : les 14 patches que PepForge peut écrire, chacun avec sa ligne `PRES` et, s'il porte une amide, ses quatre atomes et sa ligne `IC` du `.rtf` figé.
- **Contrôles** (`pipeline/protocol_checks.py`, `pipeline/geometry_checks.py`, catalogue `checks/levels.py`) : onze. Niveau 0 : `protocol.files`, `protocol.timestep_constraints`, `protocol.long_range_electrostatics`, `protocol.replicas`. Niveau 1 (option psfgen et NAMD) : `energy.single_point_pme`, `energy.minimization`. Niveau 2 : `geometry.after_minimization` (option psfgen et NAMD) ; `dynamics.run_logs`, `equilibration.stability`, `equilibration.tiling_erased`, `equilibration.box_margin` (option « sorties d'équilibration déclarées »). `dynamics.short_stability` renvoyé à l'étape 11 (Q-M9.3-15 (a)).
- **Ligne de commande** (`cli/main.py`) : `pepforge check-run`, `pepforge analyse-equilibration`.

Fichiers créés ou modifiés par l'étape 9 (de `451d4fe` à `b71989b`, 67 fichiers) :

- `src/pepforge/` (13) : `config.py`, `checks/levels.py`, `cli/main.py`, `engines/amide_bonds.py`, `engines/data/amide_bonds.yaml`, `engines/data/namd_protocol.yaml`, `engines/data/namd_tools.yaml`, `engines/namd_log.py`, `engines/namd_protocol.py`, `engines/namd_trajectory.py`, `engines/psf_inventory.py`, `pipeline/geometry_checks.py`, `pipeline/protocol_checks.py` ;
- `tests/` (41) : `test_namd_protocol.py`, `test_minimization_geometry.py`, `test_engines_namd.py`, `test_namd_single_point.py`, `test_module04_structure_checks.py`, `protocol_test_spec.py`, `box_margin_reference.py`, `data/engines/m8_1/releve_m8_1.py`, `data/engines/m9_0/` (15 fichiers : erreurs provoquées P01, P02 et P06, NPT du cas 10 à 14 et 16 Å, `SHA256SUMS`), `data/engines/m9_1/` (18 fichiers : point unique, minimisations du relevé M9.1 et de M9.3.1 avec le `.coor`, NVT et NPT de la réplique 1 avec leurs `.xst` et `.dcd`, scripts de relevé, `SHA256SUMS`) ;
- `validation/` (7) : `module09_protocol.py`, `geometry_oracle.py`, `data/module09_protocol_expected.yaml` (table de M9.0, archive), `data/module09_protocol_expected_m91.yaml`, `data/module09_geometry_expected.yaml`, `results/module09_protocol.yaml`, `results/module04_checks.yaml` ;
- documentation (5) et `.gitignore` : `CLAUDE.md`, `docs/ARCHITECTURE.md` (section 7.18, catalogue 17.2), `docs/PLAN-CONSTRUCTION.md`, `docs/etape-09/m9.1/M9.1-protocole.md`, `docs/etape-09/m9.3/M9.3.1-geometrie-et-corrections.md`.

## 3. Critères d'acceptation du plan

Textes et états arbitrés par Firas (Q-M9.3-3 à 5, 22 décembre 2026 ; Q-M9.3.2-1 et 2, précisions du critère 5, 23 décembre 2026), sauf l'état du critère 1, décoché après la revue de code de cette PR (section 3.3) :

| # | Critère (résumé) | État | Preuve |
|---|---|---|---|
| 1 | Aucune valeur numérique du protocole dans le code | **non coché**, en attente de la décision de Firas : texte précisé accepté (Q-M9.3.2-1 (b)), mais trois valeurs écrites comme texte dans le code, trouvées à la revue (section 3.3) | relevé par l'arbre syntaxique des dix modules Python modifiés par l'étape 9 (cadrage M9.3.2), complété à la revue ; borne de 2 fs dans `check_bounds` (M9.3.1) |
| 2 | Durées et répliques tirées du débit réel, matériel consigné | **non coché** | budget, simultanées et cœurs non donnés (Q-M9.3-7) ; `resultats.txt` non déposé |
| 3 | Contrôles de la checklist 04, section « Protocole de simulation » | **coché** | `PASS` : `test_protocol_controls_pass_on_written_files` ; `FAIL` : `test_each_control_fails_on_its_own_keyword` (C06 et C07 pour le pas, C08 et C09 pour l'électrostatique, C11 pour les graines), `test_c10_repeated_seeds_between_phases_fail`, `test_plan_refuses_named` (une seule réplique refusée) ; validation des 12 cas (`8e1524a`, 156 sur 156) |
| 4 | Les scripts se terminent par leurs propres contrôles | **non coché** (Q-M9.3.2-2 (b)) | `lancer.sh` exécuté dans le cloud ; `lancer.ps1` et deux chemins de `lancer.sh` non exécutés (limitations 6 et 11) |
| 5 | Système solvaté de l'étape 8 | **coché**, densité réécrite (Q-M9.3-3 (a)) | `energy.single_point_pme`, `equilibration.box_margin`, `equilibration.tiling_erased`, densité rapportée sans verdict, exception TIP3, refus de `neutralize: false` |
| 6 | Marge de `pairlistdist` revue pour la dynamique | **non coché** (Q-M9.3-4 (a)) | en attente d'une équilibration réelle |
| 7 | Minimisation courte qui doit converger | **à part** : « fait, règle à sourcer » (Q-M9.3-5 (a)) | `energy.minimization` ; aucune source déposée ne donne de critère (guide p. 86) |

Décompte : **2 critères cochés** (3, 5), **4 non cochés** (1, 2, 4, 6 ; le 1 en attente de la décision de Firas), **1 à part** (7), ni coché ni compté en échec (même traitement que les jokers, les 1-4 et les NBFIX à l'étape X1). Les textes et notes sont recopiés dans l'étape 9 du plan ; la ligne « Tests » y reçoit : U fait ; V fait pour le point unique PME, la minimisation et `lancer.sh` (tests `external`, NAMD réel) ; `lancer.ps1` non exécuté. La ligne de l'étape X1 qui renvoyait la minimisation à l'étape 9 renvoie maintenant à ce critère 7.

**Critère renvoyé à l'étape 11D** (Q-M9.3.2-5 (a)) : `dynamics.short_stability` (liaison N–N stable et ω proche de la planéité au cours d'une dynamique courte) est inscrit comme critère de l'étape 11D ; à l'étape 9, seule la classe cis/trans de ω après la minimisation est jugée. Le libellé du catalogue reste « 11 (aza-β³) » : ce bilan ne touche pas au code.

### 3.1 Catalogue 17.2 : lignes applicables à l'étape 9

Relevé fait pour ce bilan : chaque ligne avec son test `PASS` et son test `FAIL` (règle 7 du projet, section 17.5).

| Ligne 17.2 | Contrôle réel | Test `PASS` | Test `FAIL` | Compte |
|---|---|---|---|---|
| Protocole : phase relancée avec une configuration modifiée à la main | `pepforge check-run` (mots-clés du manifeste) ; `protocol.files` (attendu recalculé depuis le `ProtocolSpec`) | `test_check_run_on_the_real_releve`, `test_protocol_controls_pass_on_written_files` | `test_check_run_fails_on_modified_config`, `test_protocol_files_fails_on_a_changed_keyword` | fait |
| Protocole : valeur écrite mal lue par NAMD | valeurs relues sur leur ligne « Info: » (`check-run`, `dynamics.run_logs`, `energy.minimization`) | `test_check_run_on_the_real_releve` | `test_check_run_read_back_detects_a_different_seed`, `test_check_run_read_back_detects_target_pressure`, `test_d03_printed_pme_order_is_compared` | fait |
| Protocole : sans graine écrite, graine tirée de l'horloge | graine des phases d'installation écrite dans le point unique et la minimisation, relue | `test_check_run_on_the_real_releve` (point unique du relevé), `test_minimization_seed_written_read_back_and_distinct_q31` (graine attendue dans la minimisation) | `test_revue_single_point_without_a_written_seed_fails` ; graine imprimée différente de la graine écrite (même test Q-M9-31) | fait |
| Protocole : plan FFTW choisi par mesure du temps | `FFTWEstimate yes` écrit (guide p. 59), mot-clé exigé au chargement de la table (`required_keywords`) ; égalité octet pour octet du point unique aux validations | aucun test ne nomme `FFTWEstimate` | aucun : le refus d'un mot-clé exigé renommé n'est testé que sur `FFTWUseWisdom` (`test_b12_renamed_keyword_in_the_table_is_refused`) | **lacune**, voir ci-dessous |
| Protocole : cellule qui rétrécit sous la grille de patchs | garde côté / patchs > PATCH DIMENSION / k sur chaque ligne du `.xst` (Q-M9-22) ; catégorie `cell_too_small` | `test_analyse_equilibration_on_releve` (garde tenue) | catégorie : `test_classify_m9_provoked_failures` (NPT du cas 10 à 16 Å classée `cell_too_small`) ; garde : aucun (`test_box_margin_fails_when_side_below_guard` vise la garde côté > 2 × `pairlistdist`) | **fait pour la catégorie ; lacune pour la garde**, voir ci-dessous |
| Solvatation : marge de boîte insuffisante (ligne de M8.1, `solvation.box_margin`), revérifiée sur la trajectoire à l'étape 9 (critère 5, Q-M8-8) | `equilibration.box_margin` | `test_analyse_equilibration_on_releve` | `test_e05_solute_closer_than_the_cutoff_to_its_image_fails`, `test_e06_image_distance_looks_along_every_axis`, `test_box_margin_fails_when_side_below_guard` | fait |

Section 17.4, minimisation courte qui doit converger : `energy.minimization`, `PASS` dans `test_minimization_boundary_is_strict` et `test_check_run_on_the_real_releve`, `FAIL` dans `test_minimization_rule_q26` et `test_minimization_boundary_is_strict` ; classée à part avec le critère 7.

Compte : **4 lignes faites**, 1 faite pour sa catégorie seulement, 1 sans test. **Deux lacunes trouvées par ce relevé, présentées à Firas sans test écrit** (M9.3.2 ne touche pas au code) :

- **`FFTWEstimate`** : ni test `PASS` ni test `FAIL` ne le nomme, et aucune des deux campagnes de défauts ne le visait.
- **Garde de la grille de patchs** : pas de test `FAIL` ; aucune des deux campagnes ne la visait.

Vérification par défauts injectés sur une copie détachée de `b71989b` (dépôt réel jamais écrit, suite complète par défaut sans `--run-external`, Python 3.13.18, pytest 9.1.1 ; scripts, journaux et résultats hors dépôt, `etape-09/m9.3/m9.3.2/lacunes/`, `LISEZ-MOI.md` SHA-256 `a62de699…4c07`) :

| Défaut | Modification | Suite par défaut | Issue |
|---|---|---|---|
| M0 | aucune (référence) | 2 835 réussis, 24 sautés | référence valide |
| M1 | garde de la grille de patchs neutralisée (`if False` à la place de sa condition, `pipeline/protocol_checks.py`) | aucun échec | **survit** |
| M2 | `FFTWEstimate` retiré des réglages communs **et** des mots-clés exigés (`engines/data/namd_protocol.yaml`) | aucun échec | **survit** |
| M3 | `FFTWEstimate` retiré des réglages communs seulement | 83 échecs : 81 par la `ReferenceDataError` « mot-clé exigé FFTWEstimate absent des réglages écrits (renommé ou retiré) », 2 sur l'assertion de tests qui attendaient un autre refus, atteints par la même garde | arrêté par la garde des mots-clés exigés, comme prévu |

M1 et M2 confirment les deux lacunes ; M3 montre que la garde `required_keywords` attrape le retrait d'un réglage exigé, pas son retrait de la table entière. Contre M2, un garde-fou indirect est possible mais non vérifié par un défaut injecté : la validation compare le point unique à la table M9.1 octet pour octet, avec NAMD réel, et sans `FFTWEstimate` le dernier chiffre imprimé varie d'un lancement à l'autre (Q-M9-33), sans garantie d'écart à chaque passage. Tests possibles, **non écrits** (décision de Firas attendue, règle des défauts injectés) : pour `FFTWEstimate`, un test `PASS` qui le nomme dans les configurations écrites et un test `FAIL` où il est retiré ou mis à `no` ; pour la garde, un test `FAIL` sur un `.xst` synthétique dont une ligne passe sous la garde, avec le message qui la nomme.

### 3.2 Niveaux 1 et 2 (Q-M9.3-9, Q-M9.3-15)

Phrases acceptées par Firas le 23 décembre 2026 telles quelles, avec le complément sur `geometry.vs_quantum_fragment`. Relevé : à `763626e`, le niveau 1 compte quatre contrôles, dont `geometry.after_minimization`, **indisponible** ; à `4f464ef`, il en compte trois, tous disponibles avec l'option psfgen et NAMD. Les 21 commits qui ont modifié `checks/levels.py`, de `8157c19` à `763626e` compris, laissent tous ce contrôle au niveau 1, indisponible.

**Le niveau 1 n'a jamais été atteint avant M9.3.1.** Depuis le 27 novembre 2026 (commit `8157c19`, « Rend le niveau de vérification choisissable et auditable »), le catalogue inscrivait `geometry.after_minimization` au niveau 1, comme contrôle indisponible (« en attente de l'étape 9 »), applicable à toutes les voies et aux deux objectifs. L'audit rend un contrôle indisponible en `FAIL` « pas encore implémenté », et un niveau n'est atteint que si chaque contrôle applicable est `PASS` ou `WARN` (`level_verdict`). Aucun audit du niveau 1, ni d'un niveau supérieur, ne pouvait donc être atteint, quels que soient les autres résultats. Depuis M9.3.1 (`8e1524a`, Q-M9.3-9 (a)), ce contrôle est au niveau 2, disponible avec l'option psfgen et NAMD. Le niveau 1 compte trois contrôles, `energy.single_point`, `energy.single_point_pme` et `energy.minimization`, tous disponibles avec cette option. Il devient donc **atteignable**, quand ces trois contrôles réussissent et que chaque contrôle applicable du niveau 0 réussit aussi (les niveaux sont cumulatifs). Il n'a encore été **montré atteint nulle part** : aucun test ni aucune validation ne calcule le verdict du niveau 1 (seul celui du niveau 0 est calculé, par `validation/module04_checks.py`), et l'enchaînement de toutes les étapes sur une même préparation est l'objet de l'étape 10.

**Le niveau 2 ne peut pas être atteint avant les étapes 11 et 11D.** Deux de ses contrôles restent indisponibles, `dynamics.short_stability` (renvoyé à l'étape 11, Q-M9.3-15 (a)) et `geometry.vs_quantum_fragment` (étape 11D), tous deux applicables à toutes les voies et aux deux objectifs. C'est le comportement attendu.

**Précision ajoutée après la revue de code de cette PR** (constat 1, 23 décembre 2026 ; les deux phrases ci-dessus restent celles que Firas a acceptées) : elles valent pour un **peptide libre**. Pour un complexe peptide–récepteur, `structure.clashes_interface` (niveau 0, complexe seul, indisponible jusqu'à l'étape 12) rend le niveau 0 non atteignable, donc aussi les niveaux 1 et 2, avant l'étape 12 ; les étapes 8 et 9 ne traitent d'ailleurs que le peptide libre.

### 3.3 Critère 1 : constat de la revue de code (23 décembre 2026)

La revue de cette PR (constat 2) a trouvé trois valeurs du protocole écrites comme texte dans `engines/namd_protocol.py`, ni dans le `ProtocolSpec` ni dans une table : `temperature 0` du point unique (l. 506) et de la minimisation (l. 530), avec sa source écrite à côté (`ZERO_TEMPERATURE_SOURCE` : décision de Firas du 15 décembre 2026, option a, gardée pour le point unique et la minimisation par Q-M9-16, écart au guide p. 87 rapporté), et `run 0` du point unique (l. 515). La table du point unique de M7.2a porte bien `temperature 0`, mais le protocole l'exclut de sa reprise (`single_point_settings_excluded`) et réécrit la valeur dans le code. Le relevé du cadrage M9.3.2 ne lisait que les constantes numériques de l'arbre syntaxique et ne voyait pas les nombres écrits comme texte. Un nouveau relevé des textes numériques des dix modules ne trouve rien d'autre qui touche au protocole : `pending_step="12"` (`checks/levels.py`), les notations `"1"` et `"3"` de la CLI, le signe `"0"` d'un volume nul (`pipeline/geometry_checks.py`). Il relève aussi des constantes d'affichage et de format que le texte du critère ne cite pas (longueurs des extraits cités dans les messages, droits du script exécutable, trois axes de l'espace), qui ne sont pas des valeurs du protocole.

Le texte précisé, accepté par Firas, est donc faux sur ces trois valeurs, et le critère est décoché jusqu'à sa décision, pour la raison que le cadrage donnait à propos de l'ancien texte (Q-M9.3.2-1 : « cocher un texte faux, même avec une note, ne dit pas ce qui est fait »). Choix présentés : déplacer ces valeurs dans `namd_protocol.yaml` avec leur source par une PR de code, puis cocher ; ou les accepter comme exceptions nommées dans la note du critère, puis cocher. Ce bilan ne touche pas au code.

## 4. Validation

Aucune validation relancée pour ce bilan (Q-M9.3.2-4 (a)) : `src/` et les scripts de `validation/` sont inchangés de `8e1524a` à `b71989b` (seuls les deux fichiers de résultats ont changé), et les résultats sont cités par leur SHA-256. Une relance ne changerait au plus que des valeurs de minimisation (limitation 9).

| Validation | Résultat | Commit | Remarque |
|---|---|---|---|
| `module09_protocol.py --psfgen … --namd3 … --platform Linux-x86_64-multicore --water-box … --jobs 4` (psfgen, NAMD et boîte de CHARMM-GUI figés, SHA-256 contrôlés) | **156 contrôles réussis sur 156**, aucun sauté (120 de M9.1, plus 3 par cas pour la géométrie), 9 min 11 s | `8e1524a` (arbre propre) | `validation/results/module09_protocol.yaml`, SHA-256 `7a6f90d97a22251a06c76510e3364bec4ed63ee62fccb587e6f5ea0f40dfc3bc` ; point unique PME des ordres 4 et 6 égal à la table M9.1 octet pour octet, sans tolérance ; douze minimisations de 10 000 pas réussies selon la règle ; géométrie `PASS` pour les 12 cas, côté entrée égal à la table M9.3.0 (19 centres, 43 dièdres), côté sortie égal à l'oracle relancé sur le `.coor` du même passage |
| Passages antérieurs de M9.1 | 113 réussis et 7 écarts face à la table de M9.0 (quatre passages identiques, dernier chiffre d'ELECT ou de POTENTIAL), puis **120 sur 120** face à la table M9.1 | `aa84e48` (deux), `0a73a25`, `ad09562`, puis `8ced363` | table M9.1 relevée avec `FFTWEstimate yes` (décision de Firas du 22 décembre 2026, 11 h 37 UTC) ; table de M9.0 gardée comme archive |
| `module04_checks.py` | **248 sur 248** | `8e1524a` | `validation/results/module04_checks.yaml` régénéré (SHA-256 `86b0e3d693c69e48af6de79ccd550aed7a046f724bf4b7ff878671cda9cd1ca1`) : audit du niveau 0 avec les quatre `protocol.*` demandés mais non exécutés |
| `pytest` (suite complète) | **2 835 réussis, 24 sautés nommés** (20 `external`, 4 réservés à Windows) | `3a78c9d` (`src/` égal à `8e1524a`) | `ruff` et `mypy --strict` propres |
| `pytest --run-external` | **20 sur 20** (dont `ProtocolStage` au niveau 2 avec NAMD réel et les deux exécutions de `lancer.sh`) | `8e1524a` | psfgen, NAMD et boîte figés |
| CI | 5/5 (Linux 3.11, 3.12, 3.13 ; Windows 3.11, 3.13) | `4f464ef`, puis `b71989b` (même arbre ; envoi sur `main`, exécution 51206378349) | — |

Données de la validation : `validation/data/module09_protocol_expected_m91.yaml` (SHA-256 `3fe65e2a…44ef`), `validation/data/module09_geometry_expected.yaml` (`a18fb232…f0fb4`), oracle `validation/geometry_oracle.py` (`75ba23d1…1851`). Déplacements maximaux (1,5 à 4,1 Å) et RMSD (1,0 à 2,3 Å) des atomes lourds après minimisation, rapportés sans verdict et tirés d'un seul passage : table de la section 6 du [document M9.3.1](../etape-09/m9.3/M9.3.1-geometrie-et-corrections.md).

## 5. Tests, défauts injectés et revues

**Campagne de M9.1** (hors dépôt, `etape-09/m9.1/defauts/`, rapport `rapport-campagne-M9.1.md`, SHA-256 `6101dde0…f982`) :

| Passage | Code | Défauts | Tués | Arrêtés | Survivants |
|---|---|---|---|---|---|
| 1 | `940bbae` | 68 | 44 | 2 | 22 |
| 2 (après la première revue high) | `abd5619` | 68 | identique au passage 1, défaut par défaut | | |
| 3 (24 tests acceptés, correction de `src/` pour B12) | `aa84e48` | 68 | 61 | 1 | 4 (2 défauts inapplicables après le renommage du champ de graine) |
| 4 (cinq tests corrigés, deux extraits mis à jour) | — | 68 | **68** | 0 | 0 |
| 5 (après la troisième revue high) | `ad09562` | 68 | **68** | 0 | 0 |

Arbitrage de Firas du 22 décembre 2026 : les 24 propositions acceptées, **sans aucune équivalence** (A11 et B12 par assertion de type, B07 par substitution de la fonction de copie, E03, E05, E06, E09 et E10 par des DCD synthétiques). JSON du dernier passage : `passage5-ad09562.json` (`de5b5609…198b`).

**Campagne de M9.3.1** (hors dépôt, `etape-09/m9.3/m9.3.1/defauts/`, rapport `rapport-campagne-M9.3.1.md`, SHA-256 `7164f641…99b6`) :

| Passage | Code | Défauts | Tués | Arrêtés | Survivants |
|---|---|---|---|---|---|
| 1 | `8e1524a` | 67 | 49 (dont C16 et C17 par le test `external`) | 4 (G11, G16, T08, C10) | 14 |
| 2 | `3a78c9d` | 67 | **65** | 0 | 2 (C11 et C12, équivalents « argumentée, non démontrée ») |

Décisions de Firas du 22 décembre 2026 (14 h 52 UTC) : tests pour les 16 autres défauts non tués, équivalence de C11 et C12 avec la condition de signe gardée dans le code ; passage 2 accepté le même jour (21 h 59 UTC), avec la comparaison défaut par défaut (`comparaison-passage1-passage2.md` : les 16 issues changées sont exactement les défauts visés, aucun défaut tué au passage 1 ne l'est plus), la relance enregistrée de la recherche de C11 et C12 (graine 7, 2 000 000 de configurations) et la correction « 3,6·10⁻¹⁵ Å ». JSON du passage 2 : `passage2-3a78c9d.json` (`598636ae…8bc4`) et `passage2-external-3a78c9d.json` (`5b1b3289…f2cc`).

**Revues de code** (`/code-review`, niveau high) : M9.1, trois passages (3 constats corrigés ; 7 constats traités, dont deux corrections de `src/` ; 6 constats, cinq corrigés, le sixième écrit en limitation, le coût de `box_margin`, levé pour le coût par trame en M9.3.1) ; M9.3.1, un passage sur `8e1524a`, aucun constat important, pas de nouvelle revue (`src/` inchangé ensuite) ; M9.3.2 (cette PR), un passage sur `1adc404`, trois constats importants, traités : niveaux restreints au peptide libre (section 3.2), critère 1 décoché (section 3.3), suffixe du SHA-256 de l'archive du toppar corrigé (`c3209e08`, valeur de `forcefields/data/charmm36m.yaml` ; `e10e22` venait des bilans des étapes X1 et 8, corrigés aussi). **Vérificateur** : écarts de rédaction corrigés à chaque présentation (documents M9.1 et M9.3.1, sections 7).

## 6. Paquet d'inspection

Aucun paquet (Q-M9.3.2-3 (b), décision de Firas du 23 décembre 2026) tant que le statut ne dépasse pas `INCOMPLET` : le statut n'en dépend pas, et une inspection faite sur le `ProtocolSpec` de test serait à refaire sur la configuration d'étude, où le paquet sera préparé.

## 7. Références

| Source | Usage | Lecture |
|---|---|---|
| Guide de l'utilisateur de NAMD, « Version 3.0 », 15 juin 2024 (texte déposé, `a1785db3…3398`) | pages citées dans `namd_protocol.yaml` et dans les documents M9.1 et M9.3.1 : format namdbin et fichiers de redémarrage (p. 26 à 28), PME et FFTW (p. 57 à 60), contraintes et pas (p. 69, 88), cellule et repliement (p. 82, 83), minimisation (p. 86), reproductibilité (p. 87-88), thermostat (p. 89-90), pression et piston (p. 95 à 98), marge et listes de paires (p. 196 à 198) | lu (pages citées) |
| Huang J. et al. 2017, supplément (déposé, `03012012…9f53`) | dynamique NAMD de l'ubiquitine (p. 46 : PME, contraintes, thermostat, piston ; écart des 16 Å de `pairlistdist`) ; images sous 8 Å comptées, critère d'analyse (p. 42-43) | lu |
| Lee J. et al., *J. Chem. Theory Comput.* 2016, 12, 405–413 (PDF déposé, `a220e2d9…51a9`) | générateur d'entrées de CHARMM-GUI seulement (décision de Firas) : contraintes et pas (p. 407) | lu |
| Archive CHARMM-GUI déposée par Firas (job 9743015367, SHA-256 `7a01c81a…0acb`) | `step4_equilibration.inp` l. 143 (`minimize 10000`, citée comme pratique du générateur) | relevée |
| Toppar `toppar_c36_feb26` (archive `7d4d21eb…c3209e08`), `top_all36_prot.rtf` | lignes `PRES` et `IC` des 14 patches de `amide_bonds.yaml`, relues par un test | relevé ligne par ligne |
| CCD versionné (`residues/data/ccd/`) | centres R/S (Cα, Cβ de Thr et d'Ile) de `geometry.after_minimization` | — |
| NAMD 3.0.3 multicore Linux-x86_64 (`namd3` `44635739…`), psfgen 2.0 (`46c99e17…`) | outils figés ; relevés de M9.0, M9.1 et M9.3.1 | relevés |

La méthode des blocs et la définition de `geometry.after_minimization` sont décrites sans citation : leurs références, indiquées par Firas, seront citées après le dépôt de leur PDF (règle du 16 décembre 2026).

## 8. Statut final

**INCOMPLET** (décision de Firas du 23 décembre 2026, 00 h 15 UTC ; Q-M9.3-14 (a)). Aucun des éléments attendus de Firas n'a été déposé depuis le 21 décembre 2026. Ce qui manque :

- critère 1 : décision de Firas sur `temperature 0` et `run 0` écrits dans le code (section 3.3) ;
- critère 2 : budget par peptide, simulations simultanées, cœurs (Q-M9.3-7), `resultats.txt` et journaux du débit ;
- aucune configuration d'étude ne peut être écrite : `PMEInterpOrder` attend `ewald.doc` (Q-M9-25) ; température, pression et sel d'étude attendent les conditions RMN ; contraintes de position, le job Solution Builder (Q-M9-6) ;
- production d'étude bloquée (`nbxmod 5`, Q-M9-16, documentation de CHARMM) ;
- critère 4 : bannière Win64, puis exécution de `lancer.ps1` chez Firas ; chemin où l'analyse réelle réussit ; arrêt sur un `check-run` en échec ;
- critère 6 : une équilibration réelle.

L'objectif de l'étape (« scripts de minimisation, d'équilibration et de production ») n'est donc atteint que pour le `ProtocolSpec` de test. Conséquence de méthode : un statut `INCOMPLET` laisse l'étape 9 non terminée, et la règle 1 de la méthode (« pas de module suivant avant que le précédent soit terminé ») n'ouvre pas l'étape suivante sans décision de Firas. Les autres statuts restent ceux de Q-M9.3-14 : `TERMINÉ MAIS NON VALIDÉ` si le critère 2 et la configuration d'étude sont transférés à une étape nommée, `TERMINÉ ET VALIDÉ, avec limitations` avec ses éléments, une configuration d'étude écrite et jugée, et son inspection.

## 9. Revue de Firas

*(vide jusqu'à la revue de Firas)*
