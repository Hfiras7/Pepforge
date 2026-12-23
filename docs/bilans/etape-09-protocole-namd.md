# Bilan de l'étape 9 : protocole de simulation NAMD du peptide libre

> Bilan ouvert à la sous-étape M9.3.2 (23 décembre 2026, branche `claude/project-thread-izapqg` repartie de `main` à `b71989b`), documents seuls (arbitrage du cadrage M9.3.2 par Firas, 23 décembre 2026, 00 h 15 UTC). M9.1 et M9.2 fusionnées par la PR #54 le 22 décembre 2026 (11 h 58 UTC) : commit `763626e`, parents `451d4fe` et `bc9ebbb`, arbre identique à `bc9ebbb`. M9.3.1 fusionnée par la PR #55 le 23 décembre 2026 (00 h 16 UTC, fusion accordée par Firas à 00 h 15 UTC) : commit `b71989bb2d858291fae75d053d480b528767a699`, parents `763626e` et `4f464ef`, arbre identique à `4f464ef` (`695f6685…`), CI 5/5 sur `4f464ef`. M9.3.3 (valeurs des phases d'installation lues dans la table, tests des deux lacunes de la section 3.1 ; consigne de Firas du 23 décembre 2026, 01 h 08 UTC, après la revue de code de ce bilan) fusionnée par la PR #57 le 23 décembre 2026 (08 h 26 UTC, fusion accordée par Firas à 08 h 24 UTC) : commit `3fb7afc113fa2b38ad1bed1323c15d961999fdfa`, parents `b71989b` et `6b0246a`, arbre identique à `6b0246a` (`6d5976c1…`), CI 5/5 sur `6b0246a` et sur `main` ; `main` reporté dans cette branche le même jour (`67fd2ba`). Arbitrages de Firas : cadrage de l'étape (Q-M9-1 à 18, 21 décembre 2026, 10 h 59 UTC), M9.0 (Q-M9-19 à 30, 21 décembre, 12 h 27 UTC), revue de M9.1 (Q-M9-31 à 33, 22 décembre, 08 h 57 et 11 h 37 UTC), cadrage M9.3 (Q-M9.3-1 à 15, 22 décembre, 12 h 33 UTC), M9.3.0 (Q-M9.3.0-1 à 3, 13 h 00 UTC), campagne de M9.3.1 (14 h 52 et 21 h 59 UTC), cadrage M9.3.2 (Q-M9.3.2-1 à 5, 23 décembre, 00 h 15 UTC), critère 1 et lacunes de tests (option A, 01 h 08 UTC), retour sur M9.3.3 (08 h 24 UTC), revue de ce bilan (09 h 45 et 11 h 05 UTC, section 9), changement de statut et transfert vers l'étape 9E (11 h 20 et 11 h 49 UTC, section 10).

Le bilan porte sur le protocole NAMD du **peptide libre** (le complexe est l'étape 12), appliqué aux douze systèmes solvatés de l'étape 8, avec le `ProtocolSpec` **de test** (`tests/protocol_test_spec.py`, `purpose: test`). Aucune valeur de ce bilan ne vaut pour une étude, aucune configuration d'étude n'a été écrite, et aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut : TERMINÉ MAIS NON VALIDÉ** (décision de Firas du 23 décembre 2026, 11 h 20 UTC, Q-M9.3-14 (b) : critère 2 et configuration d'étude transférés à l'étape 9E ; critères 4 et 6 non cochés, en attente d'une exécution réelle ; sections 8 à 10).

## Limitations

Les dix limitations du [document M9.1](../etape-09/m9.1/M9.1-protocole.md) (section 7), mises à jour, puis les nouvelles de M9.3.1 et du cadrage M9.3.2. La limitation 6 de M9.1 (`geometry.after_minimization` non implémenté) est levée par M9.3.1 et sort de la liste.

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | **Règles de construction de Firas, à sourcer** : minimisation (Q-M9-26 (b)), effacement du pavage et stabilité (Q-M9-13) (M9.1, 1) | dépôt d'une source |
| 2 | **Erreur-type de la règle de stabilité** calculée sur des valeurs supposées indépendantes, donc sous-estimée : seuil trop serré ; l'échec du cas 1 de M9.0 ne dépasse le seuil que de 1,8 % (48,63 contre 47,76). Table des niveaux de la méthode des blocs rapportée à côté, sans verdict (Q-M9.3-8 (a)) ; méthode décrite sans citation tant que sa référence n'est pas déposée (M9.1, 2) | dépôt de la référence ; durées d'étude |
| 3 | **Motif de violation de marge non provoqué** (Q-M9-27 (b)), après l'essai de M9.0 et celui de M9.1 (M9.1, 3) | aucune prévue |
| 4 | **Valeurs d'étude en attente** : `PMEInterpOrder` (`ewald.doc`, Q-M9-25), température, pression et sel (conditions RMN), durées et répliques (débit et budget, critère 2), contraintes de position (job Solution Builder, Q-M9-6) ; aucune configuration d'étude n'est écrite (M9.1, 4) | étape 9E (éléments de Firas) |
| 5 | **Production d'étude bloquée** (`nbxmod 5`, Q-M9-16) (M9.1, 5) | étape 9E (documentation de CHARMM) |
| 6 | **Windows** : bannière Win64 non relevée, donc tout `pepforge check-run` sous Windows échoue ; débit non mesuré ; `lancer.ps1` jamais exécuté (M9.1, 7, complétée) | étape 9E pour la bannière (journaux du paquet de débit v2), puis exécution de `lancer.ps1` chez Firas |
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
| M9.3.2 | ce bilan, documents seuls ; revue de Firas (section 9) | #56 | `b600399` (23 décembre 2026) |
| M9.3.3 | valeurs des phases d'installation (`temperature 0`, `run 0`) lues dans `namd_protocol.yaml`, tests des deux lacunes de la section 3.1, petite campagne de défauts (consigne de Firas du 23 décembre 2026, 01 h 08 UTC, après la revue de code de ce bilan ; [document](../etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md)) | #57 | `3fb7afc` (23 décembre 2026) |
| Cadrage du transfert | étape d'accueil, critères transférés, statut ; Q-T1 à Q-T4 (hors dépôt, `etape-10/cadrage-etape-10.md`, partie A) | — | — |
| Transfert vers l'étape 9E | statut `TERMINÉ MAIS NON VALIDÉ`, section 10, étape 9E inscrite au plan, documents seuls | #PRNUM | fusion accordée par Firas le 23 décembre 2026 (11 h 49 UTC), après la revue de code, le vérificateur et la CI |

## 2. Fonctionnalités

- **Spécification** : `ProtocolSpec` (`config.py`), 24 décisions sans défaut : `purpose` (`test` ou `study`) et 23 valeurs `{value, source}` à source non vide (Q-M9-17) ; `missing_decisions()` les liste. `PMEInterpOrder` absent : aucune configuration (Q-M9-25).
- **Réglages du moteur** : `engines/data/namd_protocol.yaml` (réglages communs, de dynamique et de pression, chacun avec sa page du guide de NAMD 3.0 ou son arbitrage ; mots-clés exigés, `required_keywords` ; borne du pas avec `rigidBonds all`, `check_bounds`, depuis M9.3.1 ; valeurs des phases d'installation, `setup_phases`, depuis M9.3.3 : `temperature 0` du point unique et de la minimisation, `run 0` du point unique, chacune exigée au chargement avec sa valeur et sa source ; règles de construction de Firas ; motifs relevés). La table du point unique de M7.2a (`namd_single_point.yaml`) est reprise, sauf `pairlistdist` et `temperature`. Jamais écrits : `margin`, `reassignFreq`, `1-4scaling`.
- **Écriture** (`engines/namd_protocol.py` : `plan_protocol`, `build_phases`, `write_protocol`) : phases `point_unique`, `minimisation`, puis par réplique `nvt_rK`, `npt_rK`, `production_rK` ; une graine par réplique et par phase, plus une graine des phases d'installation (aucune configuration ne dépend de l'horloge) ; copies contrôlées par SHA-256 (dont le `.prm` du toppar figé), manifeste `protocole.yaml` ; scripts `lancer.sh` et `lancer.ps1` (ASCII, CRLF pour Windows) qui lancent chaque phase, puis `pepforge check-run`, appellent `pepforge analyse-equilibration` après la NPT de chaque réplique et s'arrêtent au premier échec ; production d'étude bloquée (Q-M9-16).
- **Lancement** : `ProtocolStage` lance le point unique PME et la minimisation (`namd3 +p1`), seulement avec l'option psfgen et NAMD et à partir du niveau 1 ; au niveau 2, il juge la géométrie de la minimisation qu'il vient de lancer.
- **Lecture** : `engines/namd_log.py` (`read_run_log` : colonnes `ETITLE:`, lignes `ENERGY:`, valeurs « Info: », lignes de liste de paires comptées) ; `engines/namd_trajectory.py` (`read_xst`, `read_dcd`, `read_namdbin` ; coordonnées et cellules non finies refusées à la lecture) ; `engines/psf_inventory.py` (`applied_patches`).
- **Catégories d'échec** (`engines/data/namd_tools.yaml`) : `cell_too_small`, `constraint_failure`, `pme_without_cell`, construites sur les erreurs provoquées de M9.0 ; ligne acceptée « Info: ERROR TOLERANCE : 1e-08 ».
- **Liaisons amide** (`engines/amide_bonds.py`, `engines/data/amide_bonds.yaml`) : les 14 patches que PepForge peut écrire, chacun avec sa ligne `PRES` et, s'il porte une amide, ses quatre atomes et sa ligne `IC` du `.rtf` figé.
- **Contrôles** (`pipeline/protocol_checks.py`, `pipeline/geometry_checks.py`, catalogue `checks/levels.py`) : onze. Niveau 0 : `protocol.files`, `protocol.timestep_constraints`, `protocol.long_range_electrostatics`, `protocol.replicas`. Niveau 1 (option psfgen et NAMD) : `energy.single_point_pme`, `energy.minimization`. Niveau 2 : `geometry.after_minimization` (option psfgen et NAMD) ; `dynamics.run_logs`, `equilibration.stability`, `equilibration.tiling_erased`, `equilibration.box_margin` (option « sorties d'équilibration déclarées »). `dynamics.short_stability` renvoyé à l'étape 11 (Q-M9.3-15 (a)).
- **Ligne de commande** (`cli/main.py`) : `pepforge check-run`, `pepforge analyse-equilibration`.

Fichiers créés ou modifiés par l'étape 9 (de `451d4fe` à `3fb7afc`, 68 fichiers) :

- `src/pepforge/` (13) : `config.py`, `checks/levels.py`, `cli/main.py`, `engines/amide_bonds.py`, `engines/data/amide_bonds.yaml`, `engines/data/namd_protocol.yaml`, `engines/data/namd_tools.yaml`, `engines/namd_log.py`, `engines/namd_protocol.py`, `engines/namd_trajectory.py`, `engines/psf_inventory.py`, `pipeline/geometry_checks.py`, `pipeline/protocol_checks.py` ;
- `tests/` (41) : `test_namd_protocol.py`, `test_minimization_geometry.py`, `test_engines_namd.py`, `test_namd_single_point.py`, `test_module04_structure_checks.py`, `protocol_test_spec.py`, `box_margin_reference.py`, `data/engines/m8_1/releve_m8_1.py`, `data/engines/m9_0/` (15 fichiers : erreurs provoquées P01, P02 et P06, NPT du cas 10 à 14 et 16 Å, `SHA256SUMS`), `data/engines/m9_1/` (18 fichiers : point unique, minimisations du relevé M9.1 et de M9.3.1 avec le `.coor`, NVT et NPT de la réplique 1 avec leurs `.xst` et `.dcd`, scripts de relevé, `SHA256SUMS`) ;
- `validation/` (7) : `module09_protocol.py`, `geometry_oracle.py`, `data/module09_protocol_expected.yaml` (table de M9.0, archive), `data/module09_protocol_expected_m91.yaml`, `data/module09_geometry_expected.yaml`, `results/module09_protocol.yaml`, `results/module04_checks.yaml` ;
- documentation (6) et `.gitignore` : `CLAUDE.md`, `docs/ARCHITECTURE.md` (section 7.18, catalogue 17.2), `docs/PLAN-CONSTRUCTION.md`, `docs/etape-09/m9.1/M9.1-protocole.md`, `docs/etape-09/m9.3/M9.3.1-geometrie-et-corrections.md`, `docs/etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md`.

## 3. Critères d'acceptation du plan

Textes et états arbitrés par Firas (Q-M9.3-3 à 5, 22 décembre 2026 ; Q-M9.3.2-1 et 2, précisions du critère 5, 23 décembre 2026) ; critère 1 décoché après la revue de code de cette PR, puis coché après M9.3.3, sur consigne de Firas (section 3.3) ; critère 2 transféré à l'étape 9E (décision de Firas du 23 décembre 2026, 11 h 20 UTC, et son arbitrage de 11 h 49 UTC, Q-T1 (a) ; section 10) :

| # | Critère (résumé) | État | Preuve |
|---|---|---|---|
| 1 | Aucune valeur numérique du protocole dans le code | **coché** après M9.3.3 (PR #57, `3fb7afc`), texte précisé (Q-M9.3.2-1 (b)) : décoché à la revue de cette PR pour trois valeurs écrites comme texte dans le code, depuis lues dans la table (section 3.3) | relevé par l'arbre syntaxique des dix modules Python modifiés par l'étape 9 (cadrage M9.3.2), complété à la revue ; borne de 2 fs dans `check_bounds` (M9.3.1) ; `temperature 0` et `run 0` dans `setup_phases` (M9.3.3) : `test_setup_values_are_read_from_the_table_with_their_source`, `test_setup_values_written_follow_the_table`, refus au chargement par `test_setup_entry_missing_or_malformed_is_refused_at_load` (13 cas) |
| 2 | Durées et répliques tirées du débit réel, matériel consigné | **non coché à l'étape 9, transféré à l'étape 9E** (section 10) | budget, simultanées et cœurs non donnés (Q-M9.3-7) ; `resultats.txt` non déposé ; règle de validité de la mesure du paquet de débit v2 écrite à l'étape 9E (Q-T4) |
| 3 | Contrôles de la checklist 04, section « Protocole de simulation » | **coché** | `PASS` : `test_protocol_controls_pass_on_written_files` ; `FAIL` : `test_each_control_fails_on_its_own_keyword` (C06 et C07 pour le pas, C08 et C09 pour l'électrostatique, C11 pour les graines), `test_c10_repeated_seeds_between_phases_fail`, `test_plan_refuses_named` (une seule réplique refusée) ; validation des 12 cas (`8e1524a`, 156 sur 156) |
| 4 | Les scripts se terminent par leurs propres contrôles | **non coché** (Q-M9.3.2-2 (b)) | `lancer.sh` exécuté dans le cloud ; `lancer.ps1` et deux chemins de `lancer.sh` non exécutés (limitations 6 et 11) |
| 5 | Système solvaté de l'étape 8 | **coché**, densité réécrite (Q-M9.3-3 (a)) | `energy.single_point_pme`, `equilibration.box_margin`, `equilibration.tiling_erased`, densité rapportée sans verdict, exception TIP3, refus de `neutralize: false` |
| 6 | Marge de `pairlistdist` revue pour la dynamique | **non coché** (Q-M9.3-4 (a)) | en attente d'une équilibration réelle |
| 7 | Minimisation courte qui doit converger | **à part** : « fait, règle à sourcer » (Q-M9.3-5 (a)) | `energy.minimization` ; aucune source déposée ne donne de critère (guide p. 86) |

Décompte : **3 critères cochés** (1, 3, 5), **2 non cochés** (4, 6), **1 à part** (7), ni coché ni compté en échec, et **1 transféré** (2, à l'étape 9E, depuis le 23 décembre 2026 ; jusque-là, 3 non cochés : 2, 4 et 6) (même traitement que les jokers, les 1-4 et les NBFIX à l'étape X1). Les textes et notes sont recopiés dans l'étape 9 du plan ; la ligne « Tests » y reçoit : U fait ; V fait pour le point unique PME, la minimisation et `lancer.sh` (tests `external`, NAMD réel) ; `lancer.ps1` non exécuté. La ligne de l'étape X1 qui renvoyait la minimisation à l'étape 9 renvoie maintenant à ce critère 7.

**Critère renvoyé à l'étape 11D** (Q-M9.3.2-5 (a)) : `dynamics.short_stability` (liaison N–N stable et ω proche de la planéité au cours d'une dynamique courte) est inscrit comme critère de l'étape 11D ; à l'étape 9, seule la classe cis/trans de ω après la minimisation est jugée. Le libellé du catalogue reste « 11 (aza-β³) » : ce bilan ne touche pas au code.

### 3.1 Catalogue 17.2 : lignes applicables à l'étape 9

Relevé fait pour ce bilan : chaque ligne avec son test `PASS` et son test `FAIL` (règle 7 du projet, section 17.5).

| Ligne 17.2 | Contrôle réel | Test `PASS` | Test `FAIL` | Compte |
|---|---|---|---|---|
| Protocole : phase relancée avec une configuration modifiée à la main | `pepforge check-run` (mots-clés du manifeste) ; `protocol.files` (attendu recalculé depuis le `ProtocolSpec`) | `test_check_run_on_the_real_releve`, `test_protocol_controls_pass_on_written_files` | `test_check_run_fails_on_modified_config`, `test_protocol_files_fails_on_a_changed_keyword` | fait |
| Protocole : valeur écrite mal lue par NAMD | valeurs relues sur leur ligne « Info: » (`check-run`, `dynamics.run_logs`, `energy.minimization`) | `test_check_run_on_the_real_releve` | `test_check_run_read_back_detects_a_different_seed`, `test_check_run_read_back_detects_target_pressure`, `test_d03_printed_pme_order_is_compared` | fait |
| Protocole : sans graine écrite, graine tirée de l'horloge | graine des phases d'installation écrite dans le point unique et la minimisation, relue | `test_check_run_on_the_real_releve` (point unique du relevé), `test_minimization_seed_written_read_back_and_distinct_q31` (graine attendue dans la minimisation) | `test_revue_single_point_without_a_written_seed_fails` ; graine imprimée différente de la graine écrite (même test Q-M9-31) | fait |
| Protocole : plan FFTW choisi par mesure du temps | `FFTWEstimate yes` écrit (guide p. 59), mot-clé exigé au chargement de la table (`required_keywords`) ; égalité octet pour octet du point unique aux validations | `test_fftw_estimate_is_reread_in_every_written_config` (huit configurations du `ProtocolSpec` de test) | `test_fftw_estimate_removed_or_set_to_no_is_reported_in_every_config` (retiré de la table entière, ou mis à `no`) ; mot-clé exigé renommé : `test_b12_renamed_keyword_in_the_table_is_refused` (`FFTWUseWisdom`) | fait (M9.3.3) ; le test `FAIL` fige la présence du mot-clé, aucun contrôle de `src/` ne le juge |
| Protocole : cellule qui rétrécit sous la grille de patchs | garde côté / patchs > PATCH DIMENSION / k sur chaque ligne du `.xst` (Q-M9-22) ; catégorie `cell_too_small` | `test_analyse_equilibration_on_releve` (garde tenue) ; `test_box_margin_patch_grid_guard_fails_on_a_synthetic_xst` (face `PASS` à 34,5 Å) | catégorie : `test_classify_m9_provoked_failures` (NPT du cas 10 à 16 Å classée `cell_too_small`) ; garde : `test_box_margin_patch_grid_guard_fails_on_a_synthetic_xst` (une ligne de la NPT à 33,5 Å, message qui nomme la garde) | fait (garde depuis M9.3.3) |
| Solvatation : marge de boîte insuffisante (ligne de M8.1, `solvation.box_margin`), revérifiée sur la trajectoire à l'étape 9 (critère 5, Q-M8-8) | `equilibration.box_margin` | `test_analyse_equilibration_on_releve` | `test_e05_solute_closer_than_the_cutoff_to_its_image_fails`, `test_e06_image_distance_looks_along_every_axis`, `test_box_margin_fails_when_side_below_guard` | fait |

Section 17.4, minimisation courte qui doit converger : `energy.minimization`, `PASS` dans `test_minimization_boundary_is_strict` et `test_check_run_on_the_real_releve`, `FAIL` dans `test_minimization_rule_q26` et `test_minimization_boundary_is_strict` ; classée à part avec le critère 7.

Compte : **6 lignes faites**. Deux d'entre elles étaient des lacunes au premier relevé de ce bilan (M9.3.2), présentées à Firas sans test écrit, puis comblées par M9.3.3 (consigne de Firas du 23 décembre 2026, 01 h 08 UTC ; PR #57, fusion `3fb7afc` ; [document M9.3.3](../etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md), section 3) :

- **`FFTWEstimate`** : aucun test ne le nommait, et aucune des campagnes de M9.1 et de M9.3.1 ne le visait. `test_fftw_estimate_is_reread_in_every_written_config` le relit dans les huit configurations du `ProtocolSpec` de test (point unique, minimisation, NVT, NPT et production des deux répliques), présent une fois et à `yes`, valeur attendue tenue par le test (guide p. 59, Q-M9-33), jamais relue dans la table. `test_fftw_estimate_removed_or_set_to_no_is_reported_in_every_config` retire le mot-clé de la table entière (réglages communs et mots-clés exigés) ou le met à `no`, et montre que cette relecture signale chacune des huit configurations. Ce test `FAIL` fige la présence du mot-clé ; aucun contrôle de `src/` ne le juge, les contrôles `protocol.*` recalculant l'attendu depuis la même table que l'écriture (accepté tel quel par Firas le 23 décembre 2026, 08 h 24 UTC).
- **Garde de la grille de patchs** : aucun test `FAIL`, et aucune campagne ne la visait. `test_box_margin_patch_grid_guard_fails_on_a_synthetic_xst` juge des `.xst` synthétiques de la NVT et de la NPT, la grille étant portée à 2 × 2 × 2 dans la copie du journal NPT du relevé M9.1 : `PASS` à 34,5 Å partout, puis `FAIL` quand une ligne de la NPT passe à 33,5 Å, avec le message « 1 ligne(s) du .xst : côté / patchs (2, 2, 2) ≤ PATCH DIMENSION 16.995 / (1, 1, 1) (interprétation du guide p. 197, Q-M9-22) », qui ne nomme pas la garde 2 × `pairlistdist`. Avec la grille réelle du relevé (1 × 1 × 1), la garde des patchs (16,995 Å) est dominée par la garde 2 × `pairlistdist` (28 Å), et le test ne pourrait pas la montrer seule.

Défauts injectés de M9.3.2 sur une copie détachée de `b71989b` (dépôt réel jamais écrit, suite complète par défaut sans `--run-external`, Python 3.13.18, pytest 9.1.1 ; scripts, journaux et résultats hors dépôt, `etape-09/m9.3/m9.3.2/lacunes/`, `LISEZ-MOI.md` SHA-256 `a62de699…4c07`), rejoués sur M9.3.3 (copie isolée de l'arbre de `450d306`, même suite ; campagne de la section 5) :

| Défaut | Modification | Sur `b71989b` (M9.3.2) | Sur `450d306` (M9.3.3) |
|---|---|---|---|
| M0 | aucune (référence) | 2 835 réussis, 24 sautés | 2 854 réussis, 24 sautés |
| M1 | garde de la grille de patchs neutralisée (`if False` à la place de sa condition, `pipeline/protocol_checks.py`) | aucun échec : **survit** | 1 échec : **tué** par une assertion de `test_box_margin_patch_grid_guard_fails_on_a_synthetic_xst` |
| M2 | `FFTWEstimate` retiré des réglages communs **et** des mots-clés exigés (`engines/data/namd_protocol.yaml`) | aucun échec : **survit** | 3 échecs : **tué** par une assertion de `test_fftw_estimate_is_reread_in_every_written_config` ; les deux autres sont les préconditions du test `FAIL` (`ValueError` : l'entrée à retirer n'existe plus) |
| M3 | `FFTWEstimate` retiré des réglages communs seulement | 83 échecs : 81 par la `ReferenceDataError` « mot-clé exigé FFTWEstimate absent des réglages écrits (renommé ou retiré) », 2 sur l'assertion de tests qui attendaient un autre refus, atteints par la même garde : arrêté par la garde des mots-clés exigés | 90 échecs, dont 85 par le même message : **arrêté par une garde nommée** (section 5) |

M3 montre que la garde `required_keywords` attrape le retrait d'un réglage exigé, pas son retrait de la table entière, que seul le test de M2 voit.

### 3.2 Niveaux 1 et 2 (Q-M9.3-9, Q-M9.3-15)

Phrases acceptées par Firas le 23 décembre 2026 telles quelles, avec le complément sur `geometry.vs_quantum_fragment`. Relevé : à `763626e`, le niveau 1 compte quatre contrôles, dont `geometry.after_minimization`, **indisponible** ; à `4f464ef`, il en compte trois, tous disponibles avec l'option psfgen et NAMD. Les 21 commits qui ont modifié `checks/levels.py`, de `8157c19` à `763626e` compris, laissent tous ce contrôle au niveau 1, indisponible.

**Le niveau 1 n'a jamais été atteint avant M9.3.1.** Depuis le 27 novembre 2026 (commit `8157c19`, « Rend le niveau de vérification choisissable et auditable »), le catalogue inscrivait `geometry.after_minimization` au niveau 1, comme contrôle indisponible (« en attente de l'étape 9 »), applicable à toutes les voies et aux deux objectifs. L'audit rend un contrôle indisponible en `FAIL` « pas encore implémenté », et un niveau n'est atteint que si chaque contrôle applicable est `PASS` ou `WARN` (`level_verdict`). Aucun audit du niveau 1, ni d'un niveau supérieur, ne pouvait donc être atteint, quels que soient les autres résultats. Depuis M9.3.1 (`8e1524a`, Q-M9.3-9 (a)), ce contrôle est au niveau 2, disponible avec l'option psfgen et NAMD. Le niveau 1 compte trois contrôles, `energy.single_point`, `energy.single_point_pme` et `energy.minimization`, tous disponibles avec cette option. Il devient donc **atteignable**, quand ces trois contrôles réussissent et que chaque contrôle applicable du niveau 0 réussit aussi (les niveaux sont cumulatifs). Il n'a encore été **montré atteint nulle part** : aucun test ni aucune validation ne calcule le verdict du niveau 1 (seul celui du niveau 0 est calculé, par `validation/module04_checks.py`), et l'enchaînement de toutes les étapes sur une même préparation est l'objet de l'étape 10.

**Le niveau 2 ne peut pas être atteint avant les étapes 11 et 11D.** Deux de ses contrôles restent indisponibles, `dynamics.short_stability` (renvoyé à l'étape 11, Q-M9.3-15 (a)) et `geometry.vs_quantum_fragment` (étape 11D), tous deux applicables à toutes les voies et aux deux objectifs. C'est le comportement attendu.

**Précision ajoutée après la revue de code de cette PR** (constat 1, 23 décembre 2026 ; les deux phrases ci-dessus restent celles que Firas a acceptées) : elles valent pour un **peptide libre**. Pour un complexe peptide–récepteur, `structure.clashes_interface` (niveau 0, complexe seul, indisponible jusqu'à l'étape 12) rend le niveau 0 non atteignable, donc aussi les niveaux 1 et 2, avant l'étape 12 ; les étapes 8 et 9 ne traitent d'ailleurs que le peptide libre.

### 3.3 Critère 1 : constat de la revue de code (23 décembre 2026) et M9.3.3

La revue de cette PR (constat 2) a trouvé trois valeurs du protocole écrites comme texte dans `engines/namd_protocol.py` (lignes à `b71989b`), ni dans le `ProtocolSpec` ni dans une table : `temperature 0` du point unique (l. 506) et de la minimisation (l. 530), avec sa source écrite à côté (`ZERO_TEMPERATURE_SOURCE` : décision de Firas du 15 décembre 2026, option a, gardée pour le point unique et la minimisation par Q-M9-16, écart au guide p. 87 rapporté), et `run 0` du point unique (l. 515). La table du point unique de M7.2a porte bien `temperature 0`, mais le protocole l'exclut de sa reprise (`single_point_settings_excluded`) et réécrit la valeur dans le code. Le relevé du cadrage M9.3.2 ne lisait que les constantes numériques de l'arbre syntaxique et ne voyait pas les nombres écrits comme texte. Un nouveau relevé des textes numériques des dix modules ne trouve rien d'autre qui touche au protocole : `pending_step="12"` (`checks/levels.py`), les notations `"1"` et `"3"` de la CLI, le signe `"0"` d'un volume nul (`pipeline/geometry_checks.py`). Il relève aussi des constantes d'affichage et de format que le texte du critère ne cite pas (longueurs des extraits cités dans les messages, droits du script exécutable, trois axes de l'espace), qui ne sont pas des valeurs du protocole.

Le texte précisé, accepté par Firas, était donc faux sur ces trois valeurs, et le critère a été décoché jusqu'à sa décision, pour la raison que le cadrage donnait à propos de l'ancien texte (Q-M9.3.2-1 : « cocher un texte faux, même avec une note, ne dit pas ce qui est fait »). Choix présentés : déplacer ces valeurs dans `namd_protocol.yaml` avec leur source par une PR de code, puis cocher ; ou les accepter comme exceptions nommées dans la note du critère, puis cocher. Ce bilan ne touche pas au code.

**Suite (M9.3.3)** : Firas a choisi le déplacement dans la table (option A, consigne du 23 décembre 2026, 01 h 08 UTC). M9.3.3 (PR #57, fusionnée le 23 décembre 2026, `3fb7afc`) place les trois valeurs dans la section `setup_phases` de `engines/data/namd_protocol.yaml`, chacune avec sa source : pour `temperature 0` (point unique et minimisation), « décision de Firas du 15 décembre 2026 (option a), gardée pour le point unique et la minimisation (Q-M9-16) ; écart au guide p. 87 rapporté » ; pour `run 0` (point unique), sa source du code, gardée mot pour mot, « point unique (cadrage 3.1, limitation 13 de l'étape 8) ». Le code les relit et refuse au chargement une table qui ne les porte pas (`ReferenceDataError` qui nomme la phase et le mot-clé), ainsi que quatre autres écarts : valeur ou source absente ou vide, mot-clé en double, mot-clé que le code n'écrit pas, mot-clé déjà écrit par les réglages communs. Les fichiers écrits sont identiques octet pour octet avant et après (section 4). Firas a accepté la source de `run 0` et ces quatre refus le 23 décembre 2026 (08 h 24 UTC). Le critère 1 est coché avec le texte précisé, auquel la coche ajoute, pour nommer cette section, les mots « valeurs des phases d'installation (…, section `setup_phases`) » (ajout confirmé par Firas le 23 décembre 2026, 09 h 45 UTC). Hors du critère, qui porte sur le protocole de l'étape 9 : la configuration du point unique dans le vide de l'étape X1 écrit toujours `run 0` comme texte (`engines/namd_single_point.py`, ligne 163), non modifié.

## 4. Validation

Aucune validation relancée pour ce bilan (Q-M9.3.2-4 (a)) : `src/` et les scripts de `validation/` sont inchangés de `8e1524a` à `b71989b` (seuls les deux fichiers de résultats ont changé), et les résultats sont cités par leur SHA-256. Une relance ne changerait au plus que des valeurs de minimisation (limitation 9). M9.3.3 change ensuite `src/` (`engines/namd_protocol.py`, `engines/data/namd_protocol.yaml`) sans changer un octet des fichiers écrits : configurations, copies et scripts relevés identiques avant et après, sur les 12 cas de la validation (180 fichiers, sans NAMD) et sur le système de test des tests unitaires (43 fichiers). Les lancements de NAMD de la validation ne peuvent donc pas changer, et la validation n'a pas été relancée ([document M9.3.3](../etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md), section 2).

| Validation | Résultat | Commit | Remarque |
|---|---|---|---|
| `module09_protocol.py --psfgen … --namd3 … --platform Linux-x86_64-multicore --water-box … --jobs 4` (psfgen, NAMD et boîte de CHARMM-GUI figés, SHA-256 contrôlés) | **156 contrôles réussis sur 156**, aucun sauté (120 de M9.1, plus 3 par cas pour la géométrie), 9 min 11 s | `8e1524a` (arbre propre) | `validation/results/module09_protocol.yaml`, SHA-256 `7a6f90d97a22251a06c76510e3364bec4ed63ee62fccb587e6f5ea0f40dfc3bc` ; point unique PME des ordres 4 et 6 égal à la table M9.1 octet pour octet, sans tolérance ; douze minimisations de 10 000 pas réussies selon la règle ; géométrie `PASS` pour les 12 cas, côté entrée égal à la table M9.3.0 (19 centres, 43 dièdres), côté sortie égal à l'oracle relancé sur le `.coor` du même passage |
| Passages antérieurs de M9.1 | 113 réussis et 7 écarts face à la table de M9.0 (quatre passages identiques, dernier chiffre d'ELECT ou de POTENTIAL), puis **120 sur 120** face à la table M9.1 | `aa84e48` (deux), `0a73a25`, `ad09562`, puis `8ced363` | table M9.1 relevée avec `FFTWEstimate yes` (décision de Firas du 22 décembre 2026, 11 h 37 UTC) ; table de M9.0 gardée comme archive |
| `module04_checks.py` | **248 sur 248** | `8e1524a` | `validation/results/module04_checks.yaml` régénéré (SHA-256 `86b0e3d693c69e48af6de79ccd550aed7a046f724bf4b7ff878671cda9cd1ca1`) : audit du niveau 0 avec les quatre `protocol.*` demandés mais non exécutés |
| `pytest` (suite complète) | **2 835 réussis, 24 sautés nommés** (20 `external`, 4 réservés à Windows) | `3a78c9d` (`src/` égal à `8e1524a`) | `ruff` et `mypy --strict` propres |
| `pytest --run-external` | **20 sur 20** (dont `ProtocolStage` au niveau 2 avec NAMD réel et les deux exécutions de `lancer.sh`) | `8e1524a` | psfgen, NAMD et boîte figés |
| CI | 5/5 (Linux 3.11, 3.12, 3.13 ; Windows 3.11, 3.13) | `4f464ef`, puis `b71989b` (même arbre ; envoi sur `main`, exécution 51206378349) | — |
| Fichiers écrits, `b71989b` contre M9.3.3 (empreintes hors dépôt, `etape-09/m9.3/m9.3.3/empreinte/`) | **identiques octet pour octet** : 43 fichiers du système de test, trois variantes (fichier d'empreintes `8061bf3a…c8b7d9ab` des deux côtés) ; 180 fichiers des 12 cas de la validation, `ProtocolStage` au niveau 0 sans NAMD (`bc3baf98…93651d9f` des deux côtés), 48 contrôles `protocol.*` `PASS` des deux côtés | `b71989b`, `450d306` | psfgen et boîte figés |
| `pytest` (suite complète), M9.3.3 | **2 854 réussis, 24 sautés nommés** (19 tests ajoutés) | `450d306` (`src/` et `tests/` égaux à ceux de `3fb7afc`) | `ruff` et `mypy --strict` propres |
| `pytest --run-external`, M9.3.3 | **20 sur 20** | `450d306` | psfgen, NAMD et boîte figés |
| CI, M9.3.3 | 5/5 | `fcfc2e3` et `6b0246a`, puis `3fb7afc` (même arbre que `6b0246a` ; envoi sur `main`, exécution 51286366090) | — |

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

**Campagne de M9.3.3** (hors dépôt, `etape-09/m9.3/m9.3.3/defauts/`, `LISEZ-MOI.md` SHA-256 `65a8bb46…8cf2` ; rapport : [document M9.3.3](../etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md), section 4) : 22 défauts, dont M1, M2 et M3 de la section 3.1, rejoués, et les nouvelles valeurs de la table avec leurs refus ; tests désignés : la suite complète par défaut ; copie isolée de l'arbre de `450d306`, référence 2 854 réussis et 24 sautés.

| Passage | Code | Défauts | Tués | Arrêtés par une garde nommée | Survivants |
|---|---|---|---|---|---|
| 1 | `450d306` | 22 | **18** (dont M1 et M2, par le test écrit pour chacun) | 4 (M3, N1, N2, N3) | 0 |

M3, N1, N2 et N3 sont classés « tués » par l'exécuteur, parce que des tests annexes échouent sur une assertion (refus attendu d'un autre texte, préconditions des cas de refus). Leur arrêt vient d'une garde de `src/` qui fait ce qu'elle doit : ils sont classés **« arrêtés par une garde nommée »** et ne sont pas comptés comme tués (décision de Firas du 23 décembre 2026, 08 h 24 UTC) ; `passage1.json` (`d917e417…c37ec`) garde la classification brute de l'exécuteur. Messages relevés en entier sur une nouvelle exécution des quatre défauts, échec par échec (`messages-gardes/`, `releve_junit.json`, `8b5fe428…98c2`), totaux identiques à `passage1.json` :

| Défaut | Modification | Garde | Message | Échecs |
|---|---|---|---|---|
| M3 | `FFTWEstimate` retiré des réglages communs seulement | mots-clés exigés (`required_keywords`) de `load_protocol_table` | « namd_protocol.yaml : mot-clé exigé FFTWEstimate absent des réglages écrits (renommé ou retiré) » | 90, dont 85 par ce message |
| N1 | `temperature` du point unique retirée de `setup_phases` | refus « absent » de `_setup_phases`, appelé par `load_protocol_table` | « namd_protocol.yaml : setup_phases.point_unique : temperature absent » | 99, dont 86 |
| N2 | `run` du point unique retiré | idem | « namd_protocol.yaml : setup_phases.point_unique : run absent » | 101, dont 86 |
| N3 | `temperature` de la minimisation retirée | idem | « namd_protocol.yaml : setup_phases.minimisation : temperature absent » | 95, dont 86 |

**Revues de code** (`/code-review`, niveau high) : M9.1, trois passages (3 constats corrigés ; 7 constats traités, dont deux corrections de `src/` ; 6 constats, cinq corrigés, le sixième écrit en limitation, le coût de `box_margin`, levé pour le coût par trame en M9.3.1) ; M9.3.1, un passage sur `8e1524a`, aucun constat important, pas de nouvelle revue (`src/` inchangé ensuite) ; M9.3.3, un passage sur `fcfc2e3`, aucun constat important ; M9.3.2 (cette PR), un passage sur `1adc404`, trois constats importants, traités : niveaux restreints au peptide libre (section 3.2), critère 1 décoché (section 3.3), suffixe du SHA-256 de l'archive du toppar corrigé (`c3209e08`, valeur de `forcefields/data/charmm36m.yaml` ; `e10e22` venait des bilans des étapes X1 et 8, corrigés aussi) ; puis un passage sur `739c269` (mise à jour après M9.3.3), un constat important, corrigé : les `ValueError` de N1, N2 et N3 étaient attribuées au test `FAIL` de `FFTWEstimate`, alors qu'elles viennent de `test_setup_values_written_follow_the_table` et de cas du test des refus de `setup_phases` (document M9.3.3, section 4, et `LISEZ-MOI.md` hors dépôt). **Vérificateur** : écarts de rédaction corrigés à chaque présentation (documents M9.1 et M9.3.1, sections 7 ; M9.3.3, un écart, la cause de N15, corrigé dans `6b0246a`).

## 6. Paquet d'inspection

Aucun paquet à l'étape 9 : le paquet d'inspection est préparé à l'étape 9E, sur la configuration d'étude (Q-T3 (a), arbitrage de Firas du 23 décembre 2026, 11 h 49 UTC ; section 10). Jusqu'au transfert, la règle portait sur le statut : aucun paquet « tant que le statut ne dépasse pas `INCOMPLET` » (Q-M9.3.2-3 (b), décision de Firas du 23 décembre 2026). Une inspection faite sur le `ProtocolSpec` de test serait à refaire sur la configuration d'étude.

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

**TERMINÉ MAIS NON VALIDÉ** (décision de Firas du 23 décembre 2026, 11 h 20 UTC, Q-M9.3-14 (b), et son arbitrage du transfert à 11 h 49 UTC ; section 10). Ce statut remplace `INCOMPLET` (décision du même jour, 00 h 15 UTC, Q-M9.3-14 (a), confirmée à sa revue de 11 h 05 UTC ; section 9).

Transférés à l'**étape 9E**, « Configuration d'étude du peptide libre » (plan) :

- critère 2 : budget par peptide, simulations simultanées, cœurs (Q-M9.3-7), et le débit mesuré par Firas avec le paquet de débit v2, selon la règle de validité écrite à l'étape 9E (Q-T4) ;
- configuration d'étude : `PMEInterpOrder` (`ewald.doc`, Q-M9-25) ; température, pression et sel d'étude (conditions RMN) ; contraintes de position (job Solution Builder, Q-M9-6) ; production d'étude débloquée (`nbxmod 5`, Q-M9-16, documentation de CHARMM) ;
- paquet d'inspection, préparé sur la configuration d'étude (Q-T3 (a)) ; bannière Win64, relevée dans les journaux du paquet de débit v2 et inscrite dans `namd_tools.yaml` avec son test (Q-T2 (a)).

Restent à l'étape 9, non cochés (Q-T2 (a)) ; ce sont eux qui font le « non validé » :

- critère 4 : exécution de `lancer.ps1` chez Firas ; chemin où l'analyse réelle réussit ; arrêt sur un `check-run` en échec ;
- critère 6 : une équilibration réelle.

Les deux ne peuvent être cochés qu'avec une équilibration de durée d'étude, donc avec la configuration de l'étape 9E. Leurs preuves viendront des exécutions de cette étape et seront reportées à ce bilan par une PR de documents, où Firas décidera d'un nouveau statut.

L'objectif de l'étape (« scripts de minimisation, d'équilibration et de production ») est atteint pour le `ProtocolSpec` de test ; la configuration d'étude est l'objet de l'étape 9E. L'étape 9 étant terminée, la règle 1 de la méthode (« pas de module suivant avant que le précédent soit terminé ») ne retient plus l'étape 10, ouverte sur instruction de Firas (même arbitrage : M10.0 après la fusion de la PR du transfert).

## 9. Revue de Firas

Texte de Firas (23 décembre 2026, 11 h 05 UTC), repris mot pour mot :

> Revue de Firas du bilan de l'étape 9 (PR 56). J'ai relu le bilan et je l'approuve sur les points suivants :
>
> 1. Limitations : je suis d'accord avec les 15 limitations du tableau en tête, y compris « aucune prévue » pour les limitations 3, 7, 9 et 12.
> 2. Critères : je suis d'accord avec l'état des sept critères, soit 1, 3 et 5 cochés, 2, 4 et 6 non cochés, et 7 classé à part, « fait, règle à sourcer ».
> 3. Niveaux : la précision de la section 3.2 sur le complexe peptide–récepteur me convient.
> 4. Statut : INCOMPLET. Je ne transfère ni le critère 2 ni la configuration d'étude à une autre étape.
> 5. Éléments à fournir (débit, conditions RMN, ewald.doc, job Solution Builder, documentation de CHARMM, PDF) : pas de date pour l'instant.

Dans le même message, hors du texte à reprendre : « Statut : INCOMPLET », puis la fusion de la PR 56 après le vérificateur et la CI. Plus tôt le même jour (09 h 45 UTC, PR 56 à `bbfa88c`) : « Ajout « section setup_phases » au critère 1 : confirmé. » (section 3.3).

## 10. Changement de statut (23 décembre 2026, 11 h 20 UTC)

Décision de Firas (23 décembre 2026, 11 h 20 UTC), reprise mot pour mot :

> Étape 9 : je change ma décision de statut. Je transfère le critère 2 (durées et répliques tirées du débit) et la configuration d'étude (PMEInterpOrder, conditions RMN, contraintes de position, production débloquée) à une étape nommée, que tu me proposes.

La suite de ce message demandait un cadrage court, sans code (hors dépôt, `etape-10/cadrage-etape-10.md`, partie A : étape d'accueil, critères transférés, ligne de statut, phrase de ce bilan). Arbitrage de Firas (23 décembre 2026, 11 h 49 UTC), qui nomme l'étape 9E, repris mot pour mot :

> Arbitrage du transfert et du cadrage de l'étape 10 (23 décembre 2026).
>
> Partie A :
> - Q-T1 : (a), étape 9E « Configuration d'étude du peptide libre ».
> - Q-T2 : (a), critères 4 et 6 restent à l'étape 9.
> - Q-T3 : (a), paquet d'inspection à l'étape 9E.
> - Q-T4 : autre. Je ne lance pas le paquet de M9.0. Prépare un paquet de débit v2, écrit par PepForge avec le ProtocolSpec de test (FFTWEstimate yes, FFTWUseWisdom no, les deux ordres PME, cas 1 et cas 12), un script corrigé pour PowerShell 7 lancé dans sa fenêtre, journaux en UTF-8, et sa liste pas à pas. Je le mesurerai une seule fois. Cette mesure vaudra pour le critère 2 de l'étape 9E si la configuration d'étude ne diffère que par des valeurs sans effet sur le coût (température, pression, graines, durées) ; si elle change l'ordre PME, les coupures ou la taille du système, nouvelle mesure. Écris cette règle à l'étape 9E.
> - Statut et phrases A.6 et A.7 acceptés, ainsi que les alignements A.8. Mon arbitrage nomme l'étape 9E : reprends-le mot pour mot en section 10 du bilan.
> - PR de documents seuls, /code-review high, vérificateur, CI 5/5. Fusionne-la si tout est vert et donne-moi le SHA de main. Le paquet v2 est hors dépôt, joint à ton message.
>
> Partie B : Q-M10-1 à Q-M10-9 selon tes recommandations, (a) partout, découpage accepté. Après la fusion de la PR du transfert, lance M10.0, puis arrête-toi et présente-la-moi.

Le 23 décembre 2026 à 11 h 20 UTC, Firas a changé sa décision de statut : le critère 2 (durées et répliques tirées du débit) et la configuration d'étude (`PMEInterpOrder`, conditions RMN, contraintes de position, production débloquée) sont transférés à l'étape 9E, et le statut de l'étape 9 passe de `INCOMPLET` à `TERMINÉ MAIS NON VALIDÉ` (Q-M9.3-14 (b)). Cette décision remplace le point 4 de sa revue (section 9), dont le texte reste inchangé.
