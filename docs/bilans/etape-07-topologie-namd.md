# Bilan de l'étape X1 (ex-étape 7) : topologie et énergie en point unique pour NAMD, peptide libre dans le vide

> Bilan ouvert à la sous-étape M7.3.1 (16 décembre 2026, branche `m7.3-bilan`, partie de `main` à `5184bac` ; PR #49 fusionnée le 16 décembre 2026, commit `e24ee257ccaebf77bd58fa14cd7c84d245b6d054`, parents `5184bac` et `ac45f12`, arbre identique à `ac45f12`). Cadrage de l'étape accepté par Firas le 7 décembre 2026 (Q-M7-1 à 13) ; étape suspendue le 7 décembre (renommée X1), reprise le 8 décembre 2026 à 14 h 44 UTC ; M7.0 arbitrée le 9 décembre (Q-M7.0-1 à 9) ; cadrage M7.2 le 10 décembre (Q-M7.2-1 à 12) ; M7.2b.0 le 10 décembre (Q-M7.2b.0-1 à 9) ; cadrage M7.2a le 15 décembre (Q-M7.2a-1 à 8) ; conception de M7.3 le 15 décembre 2026 à 11 h 59 UTC (Q-M7.3-1 à 7) ; M7.3.0 le 16 décembre 2026 à 10 h 51 UTC (constats C1 à C4). Méthode imposée par Firas le 27 novembre 2026 : cycle de sept étapes, bilan, puis arrêt.

Validé porte sur les douze peptides de référence de M7.0 (onze de l'étape 6 et Ac-GGG-NHMe), peptide libre, un seul segment, dans le vide : topologie par psfgen relue et jugée, douze contrôles `inventory.*` et `script.*`, énergie en point unique de NAMD jugée par `energy.single_point` au niveau 1. Aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 16 décembre 2026 après son inspection visuelle dans VMD, section 9 ; Q-M7.3-6). *Historique : jusqu'à cette inspection, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

Périmètre : peptide libre seul, dans le vide. La solvatation est l'étape 8, le protocole (minimisation comprise) l'étape 9, le complexe l'étape 12. PepForge reste un outil de préparation : seuls des contrôles NAMD courts sont lancés (Firas, 7 décembre 2026).

## Limitations

Les 16 limitations de la conception de M7.3 (acceptées comme base par Firas, Q-M7.3-7), la 17e demandée par Firas (Q-M7.3-7), la 18e issue du constat C2 de M7.3.0. Le point 2 porte la correction C1.

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | **`exclude scaled1-4` et nbxmod 5** : rapprochement de sens avec le `.prm` (nbxmod 5), **non recoupé par une source lue**. Lee 2016, le guide de NAMD 3.0 et le supplément de Huang 2017 sont muets sur ce lien. Point ouvert dans la table des réglages (Firas, 15 décembre 2026, 11 h 14 UTC) | à sourcer (documentation de CHARMM, non déposée) |
| 2 | **Électrostatique coupée sans PME, dans le vide** : énergies = contrôles, pas des observables (guide p. 55 : ignorée au-delà de `cutoff`, décalage X-PLOR avec `switching on` ; PME chez Lee 2016 et Huang 2017). Peptides au-delà de la coupure de 12 Å, deux mesures, chacune avec sa source (C1, accepté par Firas le 16 décembre 2026) : **`.pdb` de M7.0** (tous en hélice) : **4** (Ac-KDEY-NH2 14,83 Å ; Ac-EEEE-NH2 12,21 Å ; Ac-RGDS-NH2 et H-RGDS-OH 15,12 Å) ; **sorties de PepForge à `5184bac`** (M7.3.0) : **5**, les mêmes et Ac-GGG-NHMe étendu (16,12 Å). `fshift` reste **à déterminer** | étape 8 (solvatation) et étape 9 (PME) |
| 3 | **`temperature 0`** : écart au guide p. 87 (valeur positive demandée) ; NAMD 3.0.3 l'accepte sans ligne signalée (relevé M7.2a.0). KINETIC et TEMP sont rapportés sans interprétation | étape 9 |
| 4 | **`pairlistdist` 14 Å** (guide p. 197, `cutnb` du `.prm`), contre 16 Å chez Huang 2017 (supplément, p. 46 du PDF) : sans effet sur l'énergie en point unique (12 lignes ENERGY identiques, contrôle de M7.2a) ; marge à revoir pour une dynamique, tout avertissement de liste de paires y sera un échec | étape 9 (critère inscrit) |
| 5 | **Minimisation courte non faite** à l'étape X1 (arbitrage du 10 décembre 2026, Q-M7.2-4) ; critère déplacé explicitement (Q-M7.3-2) | étape 9 (critère inscrit) |
| 6 | **Jokers, paramètres 1-4 et NBFIX rapportés sans verdict** (Q-M7.2b.0-6) : terme exact, « joker seulement » ou absent ; types à 1-4 explicites ; NBFIX applicables (NC2–OC, `.prm` l. 3431, pour les deux RGDS). Convention de joker « convention CHARMM, source à lire » | étape 11D (critères inscrits) |
| 7 | **Charges terminales** : NTER/NNEU et CTER/PCTE ne sont distingués que par la charge par résidu | aucune prévue |
| 8 | **Hydrogènes d'amide d'Asn et de Gln** : correspondance valable sur les coordonnées idéales du CCD seulement (étape 6) | aucune prévue |
| 9 | **`CT2`** : pas de CMAP sur le dernier résidu (toppar, confirmé sur le `.psf`), rapporté en note | aucune (fait du champ de force) |
| 10 | **Équivalence F06** (campagne M7.1) limitée aux 20 résidus standards ; de même I02 et I18 (campagne M7.2b.1) | étape 11 (aza-β³) |
| 11 | **Binaires Windows jamais exécutés** : NAMD et psfgen lancés dans le cloud avec le binaire Linux seulement (Q-M7.3-5) ; URL de téléchargement non fournie | étape 15 |
| 12 | **VMD non utilisé** par PepForge à l'étape X1 (Firas l'utilise pour son inspection) | — |
| 13 | **Cas 12 de M7.0** : son `.pdb` n'est pas la forme étendue ; ses énergies diffèrent de celles de PepForge, ses comptes sont identiques | aucune prévue |
| 14 | **Défaillances silencieuses de psfgen et NAMD** relevées en M7.0 (atome non posé écrit à 0 avec occupation `-1.00`, patch sur un mauvais résidu, `regenerate` omis, `.pdb` dans un autre ordre) : attrapées seulement par la relecture de PepForge, jamais par l'outil | aucune (fait des outils) |
| 15 | **Peptide libre, un seul segment, dans le vide** : second segment refusé (`UnsupportedFeatureError`) | étapes 8 et 12 |
| 16 | **Aucun cas déclaré prêt pour une dynamique moléculaire** | étape 10 et suivantes |
| 17 | **Trois lignes du catalogue 17.2** (jokers, paramètres 1-4, NBFIX) **sans verdict jusqu'à l'étape 11** : comptées à part, ni réussies ni échouées (Q-M7.3-3) | étape 11D |
| 18 | **Coordonnées devinées, partie « distances de liaison dans une plage sourcée »** de la ligne 17.2 : non faite, mise à part, ni réussie ni échouée (C2, Firas, 16 décembre 2026). La partie occupation (`-1.00` et `0.00`) est faite | étape qui définira la coordonnée aberrante avec une source (plan, section « Critères en attente d'une étape ») |

## 1. Nom et numéro

Étape X1 (ex-étape 7) — Topologie et énergie en point unique pour NAMD, peptide libre dans le vide. Sous-étapes :

| Sous-étape | Contenu | PR | Fusion |
|---|---|---|---|
| M7.0 | outils figés, relevés, 19 erreurs provoquées, table attendue (sans code de `src/`) | #41 | `222c756` (9 décembre 2026) |
| M7.1 | topologie par psfgen, 15 contrôles de relecture, option psfgen désactivée par défaut | #42 | `d57b5ec` (10 décembre 2026) |
| M7.1 clôture | SHA de fusion | #43 | `466185b` |
| M7.2b.1 | 12 contrôles `inventory.*` et `script.*` sur le `.psf` relu | #44 | `89ee53c` (14 décembre 2026) |
| M7.2b.1-bis | message de `script.net_charge` (4 décimales, écart signé à 6) | #45 | `53b21e7` (15 décembre 2026) |
| M7.2a.1 | configuration NAMD, lecture du journal, `energy.single_point` au niveau 1, test V | #46 | `c077d32` (15 décembre 2026) |
| M7.2a.1 clôture | SHA de fusion | #47 | `1f5e5ee` |
| M7.2a supplément | supplément de Huang 2017 comparé, point fermé, écart `pairlistdist` | #48 | `5184bac` (15 décembre 2026) |
| M7.3 | conception, M7.3.0 (validations rejouées, paquet d'inspection), ce bilan | #49 | `e24ee25` (16 décembre 2026) |

## 2. Fonctionnalités

- **Outils figés** (M7.0) : NAMD 3.0.3 multicore Linux-x86_64 et Win64, psfgen 2.0 livré avec NAMD, VMD 1.9.4a55 (Linux) et 1.9.4a53 (Windows) ; SHA-256 fichier par fichier (`docs/etape-07/m7.0/outils-SHA256SUMS.txt`), binaires jamais versionnés. `NamdToolchain` (plateforme déclarée, chemins, SHA-256 de `engines/data/namd_tools.yaml`) : outil absent, non exécutable ou SHA-256 différent = `SKIPPED` nommé.
- **Topologie par psfgen** (M7.1) : `NamdWriter(toolchain=None)` écrit les entrées et ne lance rien ; avec l'option, psfgen produit `.psf` (X-PLOR) et `.pdb`. Topologie attendue depuis le seul `.rtf` et le `ParameterSet` (`forcefields/charmm_rtf.py`) ; patches toujours nommés. 15 contrôles de relecture (`engines/reread.py`) toujours actifs, `defaultpatch` compris ; échec = `ExternalRunFailedError` (une `QualityCheckError`) classée, fichiers gardés « non vérifiés ».
- **Contrôles `inventory.*` et `script.*`** (M7.2b) : `pipeline/topology_checks.py` juge les douze contrôles sur le `.psf` relu (`engines/psf_inventory.py`) et le `.prm` (`forcefields/charmm_prm.py`) ; sans option ni fichiers déclarés, `FAIL` « non exécuté », jamais `NOT_VERIFIED` : le niveau 0 n'est pas atteint.
- **Énergie en point unique** (M7.2a) : réglages de Lee 2016 et du guide de NAMD 3.0 (`engines/data/namd_single_point.yaml`), copie du `.prm` contrôlée par SHA-256, `namd3 +p1`, `run 0` ; comptes lus dans le seul bloc STRUCTURE SUMMARY ; `energy.single_point` (niveau 1, `Control.required_option`) : six comptes égaux à la topologie attendue, `TOTAL CHARGE` à 0,001 de la charge du `.psf`, colonnes finies, aucune borne sur une énergie. Garde de `run_stage` : un résultat produit et non jugé lève `ConfigurationError`.

Fichiers de `src/` créés ou modifiés (de `ab69d3c` à `5184bac`) : `engines/` (`namd.py`, `namd_tools.py`, `namd_single_point.py`, `psf.py`, `psf_inventory.py`, `psfgen.py`, `reread.py`, `base.py`, `data/namd_tools.yaml`, `data/namd_single_point.yaml`, `data/amide_cis.yaml`), `forcefields/` (`charmm_rtf.py`, `charmm_prm.py`, `charmm36m.py`), `pipeline/` (`topology_checks.py`, `single_point_checks.py`, `script_expectations.py`, `stage.py`, `__init__.py`), `checks/levels.py`, `checks/__init__.py`, `tools/external.py`, `exceptions.py`. Validation : `validation/module07_psfgen.py`, `module07_inventory.py`, `module07_namd.py` et leurs tables attendues ; `module04_checks.py` et sa table mis à jour. Tests : `tests/test_engines_namd.py` (115), `tests/test_topology_checks.py` (76), `tests/test_namd_single_point.py` (84), relevés `tests/data/engines/` et test V `tests/reference/test_v_m7_2a/`.

## 3. Critères d'acceptation du plan

Choix de Firas sur la conception de M7.3 (15 décembre 2026, 11 h 59 UTC) et sur M7.3.0 (16 décembre 2026, 10 h 51 UTC).

| Critère | État | Preuve |
|---|---|---|
| `assert_engine_writer_contract` passe | coché | `tests/test_engines_namd.py::test_engine_writer_contract` |
| Charge nette relue égale à la charge de l'étape 2 | coché | `script.net_charge`, `inventory.net_charge` (219/219) ; `test_reported_charge_is_read_from_psf`, `test_inventory_net_charge_compares_to_module_2` |
| Avertissement d'outil = échec, sauf exception versionnée | coché | `engines/data/namd_tools.yaml` (lignes signalées, lignes d'écho exclues avec leur raison) ; `test_classify_one_fail_per_category`, `test_accepted_flagged_lines_empty_and_info_lines_recorded` |
| Inventaire attendu contre `.psf` produit | coché | 15 contrôles de relecture (398/398), 12 contrôles `inventory.*`/`script.*` (219/219) |
| Déclaration non traitée refusée | coché | `test_disulfide_is_refused_by_name`, `test_modification_is_refused_by_name`, `test_a_second_segment_is_refused` |
| Motifs d'échec construits sur l'outil installé | coché | 19 erreurs provoquées (M7.0), E12 à E18 rejouées (M7.2a.0) ; `test_every_category_has_a_provoked_case` |
| Contrôles 17.2 applicables, test `PASS` et test `FAIL` | **non coché** : 8 lignes faites (dont « coordonnées devinées » pour sa partie occupation et « pont disulfure » par refus nommé), 4 parties à part (jokers, 1-4, NBFIX : étape 11D ; distances sourcées des coordonnées devinées : étape de la coordonnée aberrante) | section 3.1 |
| Contrôles de dernier recours (charge, énergie, minimisation) | **non coché** : charge et énergie faites, minimisation déplacée à l'étape 9 ; valeurs consignées dans le rapport : étape 10 (C4) | 85/85, test V |
| Versions des outils dans `EngineFiles.tool_versions` | coché | `test_run_records_versions` |

### 3.1 Catalogue 17.2 : lignes applicables à l'étape X1

| Ligne 17.2 | Contrôle réel | Test `PASS` | Test `FAIL` | Compte |
|---|---|---|---|---|
| psfgen : résidu ignoré | nombre de résidus et d'atomes relus | `test_reread_conform_on_m7_0_outputs` | `test_atom_count_judges_the_total`, `test_a_psf_with_fewer_residues_fails_net_charge_by_its_count` | fait |
| psfgen : atome écarté ou régénéré | atome par atome, nom et résidu | `test_reread_conform_on_m7_0_outputs` | `test_e3_unset_atom_caught_by_occupancy`, `test_e10_regenerate_omitted_caught` | fait |
| psfgen : coordonnées devinées, **partie occupation** | occupation `-1.00` (non posé) et `0.00` (`guesscoord`) | `test_reread_conform_on_m7_0_outputs` | `test_e19_guessed_coordinate_caught_by_occupancy` | fait |
| psfgen : coordonnées devinées, **partie distances de liaison dans une plage sourcée** | aucun (coordonnée aberrante sans source) | — | — | **à part** (limitation 18) |
| psfgen : patch absent ou mal placé | `script.termini`, ligne `REMARKS patch`, atomes par résidu | `test_terminus_read_on_the_remarks_patch_line` | `test_e5_patch_on_wrong_residue_caught_by_atoms_per_residue`, `test_default_patch_caught`, `test_terminus_patch_on_another_residue_is_a_named_error` | fait |
| psfgen : pont disulfure | refus nommé (aucun pont construit à X1) | — | `test_disulfide_is_refused_by_name` | **fait par refus nommé** (C3) ; inventaire `S–S` à l'étape qui acceptera un pont (plan, section « Critères en attente d'une étape ») |
| psfgen : CMAP absent | comptage CMAP contre la topologie attendue | `test_ct2_last_residue_has_no_cmap`, `test_reread_conform_without_cmap` | `test_cmap_omitted_caught` | fait |
| Charges | charge relue sur le `.psf`, tolérance 0,001 ; `TOTAL CHARGE` de NAMD | `test_conform_outputs_reread_charge_and_count`, `test_total_charge_exactly_at_the_tolerance_passes` | `test_changed_charge_caught`, `test_a_gap_just_above_the_tolerance_is_written_without_rounding` | fait |
| Protonation | état relu contre l'étape 2, charge par résidu | `test_net_charge_per_residue_rgds` | `test_charge_moved_between_residues_fails_per_residue_only`, `test_nneu_instead_of_nter_is_seen_by_the_charge_only` | fait (limitation 7) |
| Paramètres : dièdre capté par un joker | « exact / joker seulement / absent », listé | `test_wildcard_only_is_found_never_said_resolved` (rapport testé) | aucun verdict | **à part** : rapporté sans verdict, verdict à l'étape 11D |
| Paramètres : 1-4 explicites | types à 1-4 explicites en note | `test_notes_name_nbfix_14_types_ct2_and_the_same_defect_rule` (rapport testé) | aucun verdict | **à part**, étape 11D |
| Paramètres : NBFIX | NBFIX applicables en note | même test, et `test_free_acid_has_no_ct2_note_and_no_nbfix_without_arg` | aucun verdict | **à part**, étape 11D |

Compte : **8 lignes faites, 3 lignes et 1 partie de ligne à part, ni réussies ni échouées.** Hors de l'étape X1 : lecture PDB (étapes A et B), solvatation (étape 8), conversion entre moteurs (étape 13), métal (étape 11F).

## 4. Validation sur `main` final (M7.3.0)

Rejouée le 15 décembre 2026 sur `main` = `5184bac` (copie de travail détachée, arbre propre vérifié avant chaque validation, une validation à la fois, psfgen 2.0 et NAMD 3.0.3 Linux figés, SHA-256 contrôlés, plateforme déclarée `Linux-x86_64-multicore`). Les YAML de `validation/results/` ne sont **pas** recommités : seule leur provenance changerait. Les sorties rejouées sont gardées hors du dépôt (`etape-07/m7.3/m7.3.0/`) et citées par leur SHA-256 :

| Validation | Résultat | Écart avec le YAML versionné | YAML rejoué (SHA-256) |
|---|---|---|---|
| `module07_psfgen.py --psfgen … --platform …` | 398/398, code 0 | `commit` seul (`a2f17c7` → `5184bac`) | `9caf53138b669af8c386424e84e98ff4df2612b88b3698e9cd0620e7a1636fc3` |
| `module07_inventory.py` | 219/219, code 0 | `commit` seul (`3fffe35` → `5184bac`) | `d39e15f98b7f143e336aba6ba6477326dcd83ccb13371d11d24d52f5e27abf99` |
| `module07_namd.py --psfgen … --namd3 … --platform …` | 85/85, code 0 | `commit` et nom du dossier temporaire des journaux ; énergies et `TOTAL CHARGE` identiques | `5cc9c0f834990dc6064dd7723d03c8bded8aa4a1ffa28c54c202ba644fd0b37d` |
| `module04_checks.py` (garde-fou du catalogue, 1AS5 par le réseau) | 248/248, code 0 | `commit` seul (`6c5d5b7` → `5184bac`) | `ea9e10517118b778e44d43d701249e8dd59aa3d3a80b12114a423d5972be9759` |
| `pytest` (suite complète) | 2 515 réussis, 8 sautés nommés (4 `external`, 4 jonctions « Windows seulement »), code 0 | — | journal `88c1a414ce490f32ef496212fa249a9e01924c6e326182318f549c2a6c3fbe19` |
| `pytest --run-external -m external` | 4/4 : `test_psfgen_real_run` ×2, test V ×2 (Ac-GGG-NHMe étendu, Ac-RGDS-NH2 hélice) | — | journal `c4a74a957530ae078f0e6fa023b0d755e6e25553b434edb4bae038aa74afca53` |

CI 5/5 sur `5184bac` (Linux 3.11, 3.12, 3.13 ; Windows 3.11, 3.13). L'arbre est resté propre après les deux passages de pytest.

**Test V** (M7.2a) : scripts psfgen et NAMD écrits à la main hors de PepForge (`tests/reference/test_v_m7_2a/`, relus et acceptés par Firas le 15 décembre 2026) ; sorties de PepForge égales octet pour octet pour ENERGY, comptes, charge et section des atomes du `.psf`, règle du zéro signé (`-0.000` = `0.000`) limitée aux coordonnées. Ac-GGG-NHMe étendu : TOTAL −2,1330 kcal/mol ; Ac-RGDS-NH2 hélice : −171,7117 kcal/mol.

## 5. Tests, défauts injectés et revue

Campagnes de défauts des sous-étapes (hors dépôt, relues sur les JSON du dernier passage) :

| Sous-étape | Passage final | Défauts | Tués | Autres | JSON (SHA-256, 16 premiers) |
|---|---|---|---|---|---|
| M7.1 | 5 | 96 | 88 | 4 arrêtés par garde nommée, 4 équivalents | `276b45b6dd3521b2` |
| M7.2b.1 | 3 | 85 | 78 | 7 équivalents | `42a580098e18d2ce` |
| M7.2b.1-bis | 2 | 20 | 20 | — | `98f653f5325969c9` |
| M7.2a.1 | 5 | 79 (71 + 8 ajoutés) | 78 | 1 équivalent (E05, `Decimal`) | `5b9ca5b9e6ba4a12` |

Rapports : `rapport-campagne-M7.1.md` (`8ab15be8…`), `rapport-campagne-M7.2b.1.md` (`720a4297…`), `rapport-campagne-M7.2a.1.md` (`5b083bd7…`). Chaque défaut non tué a été présenté à Firas avant tout test ou équivalence ; équivalences acceptées par lui (F03, F06, T07, Y01 pour M7.1 ; Q05, I03, I06, C29, I02, I18 pour M7.2b.1 ; E05 pour M7.2a.1). Revue de code au niveau high à chaque sous-étape (constats corrigés ou présentés dans les PR #42, #44, #45, #46) ; vérificateur sans écart bloquant à chaque PR.

## 6. Paquet d'inspection (M7.3.0, Q-M7.3-4)

Hors dépôt, `etape-07/m7.3/m7.3.0/inspection/` (209 fichiers, `SHA256SUMS`) et archive `inspection-M7.3.0.zip` (SHA-256 `0d50b775148d0c74b6a539abb32399d90f7b30380c39c4033f03c3dae9bc993b`) : pour les 12 cas, `peptide.psf`, `peptide.pdb`, configuration et journal NAMD, journal psfgen, copies du `.rtf` et du `.prm` ; tableau des cas ; script `ouvrir_dans_vmd.tcl` ; liste de contrôle (8 points) ; trame de section 9. Généré par `validation/module07_namd.py` de `5184bac` sans modification (dossiers de travail gardés), même passage 85/85 et mêmes énergies que le YAML versionné.

**Liste de contrôle corrigée par Firas** (16 décembre 2026), déposée le 16 décembre 2026 à 11 h 10 UTC et copiée hors dépôt (`etape-07/m7.3/m7.3.0/liste-corrigee/liste-controle-inspection-corrigee-16-12.md`), SHA-256 `37227981f9edb4db6ea07f56ac9e57a89c546fdac077ec3b9150eb536dd6687e` (vérifié, égal à celui donné par Firas). Point 4 approuvé, cité mot pour mot :

> au plus un atome à (0,0,0), le premier atome de la chaîne, avec occupation 1,00 et distances de liaison normales. Aucun atome d'occupation -1,00 (atome non posé de psfgen).

Le premier atome de chaque `peptide.pdb` (N ou CAY) est à (0, 0, 0), occupation `1.00`, et c'est le seul (vérifié sur les 12 cas). **La liste corrigée ne correspond plus au `SHA256SUMS` du paquet ni à l'archive** : la liste livrée dans le paquet (`liste-controle-inspection.md`, SHA-256 `b3a840ab54e206815de77ba6e3a6d1cbe11877ba98f999bd5a39d48c827749e4`) porte l'ancien point 4 ; le paquet et l'archive ne sont pas modifiés.

## 7. Références

| Source | Usage | Lecture |
|---|---|---|
| Lee J. et al., *J. Chem. Theory Comput.* 2016, 12, 405–413 (version publiée, PDF déposé par Firas, SHA-256 `a220e2d9…51a9`) | réglages non liés (commutation des forces 10–12 Å, 1-4 non réduits) | lue (p. 406–410) |
| Guide de l'utilisateur de NAMD, « Version 3.0 », 15 juin 2024 (texte déposé, SHA-256 `a1785db3…3398`) ; binaire 3.0.3 (écart de version rapporté) | mots-clés de la configuration | lu (pages citées dans `namd_single_point.yaml`) |
| Huang J. et al., *Nat. Methods* 2017, 14, 71–73 (manuscrit PMC, `d6e63141…0137`) et supplément (MOESM177_ESM, `03012012…9f53`) | toppar CHARMM36m ; comparaison des réglages (seul système NAMD : ubiquitine, Supplementary Table 1 p. 22, Supplementary Note 12 p. 45–46 du PDF) | lus ; point fermé le 15 décembre 2026 |
| Toppar `toppar_c36_feb26` (archive `7d4d21eb…c3209e08` ; suffixe corrigé le 23 décembre 2026 à la revue de code du bilan de l'étape 9, `e10e22` était une erreur de recopie, valeur de `forcefields/data/charmm36m.yaml`) | `.rtf` et `.prm` (en-têtes « May 2011 », « Jan. 2016 ») | relevé ligne par ligne (étape 6) |
| NAMD 3.0.3, psfgen 2.0 (`namd3` `44635739…`, `psfgen` `46c99e17…`) | outils figés | relevés en M7.0 |

## 7 bis. Reprise du périmètre de l'étape X1 (M10.1, 23 décembre 2026)

Deux changements ont été apportés au périmètre de cette étape après sa clôture, sur les arbitrages de Firas du 23 décembre 2026 (M10.0). Le premier (Q-M10.0-3 (a)) : la configuration du point unique dans le vide n'écrivait **aucune graine**, donc NAMD en tirait une de l'horloge (« pseudo-random value based on current UNIX clock time », guide p. 87), relevée différente d'un passage à l'autre en M10.0 (1798031764 puis 1798031919, cas 9). C'était un écart à la règle de Q-M9-31, qu'aucune configuration écrite par PepForge ne doit enfreindre.

`engines/data/namd_single_point.yaml` déclare désormais `seed 7` avec sa source, comme le `setup_seed` des phases d'installation de l'étape 9 : jamais une constante du code. Relevé avant et après sur le cas 9 (hors dépôt, M10.1) : « Info: RANDOM NUMBER SEED » passe des deux valeurs d'horloge à 7, et la ligne `ENERGY:` du point unique est **identique octet pour octet** avant et après, ETITLE compris — avec `temperature 0` et `run 0`, aucune vitesse n'est tirée. Les défauts injectés de M10.1 (E1 à E3) couvrent le retrait de la graine, son changement de valeur et son exclusion des réglages repris par le protocole.

Le second (Q-M10.0-4 (a)) ne touche que le journal : l'entrée `namd_single_point` garde le verdict brut de NAMD et gagne un renvoi au contrôle qui le juge (`energy.single_point`, issue brute écrite à part), comme les lancements de l'étape 9. Aucun fichier écrit ni aucun verdict ne change.

## 8. Statut final

**TERMINÉ ET VALIDÉ, avec limitations** (Firas, 16 décembre 2026, texte de la section 9 reçu à 11 h 27 UTC ; Q-M7.3-6). Validé porte sur les douze peptides de référence de M7.0, peptide libre, un seul segment, dans le vide ; les 18 limitations en tête sont acceptées ; aucun cas n'est déclaré prêt pour une dynamique moléculaire.

## 9. Revue de Firas

Texte de Firas (16 décembre 2026, 11 h 27 UTC), repris mot pour mot :

> Date et heure de l'inspection : 16 décembre 2026, 11 h 20 UTC.
> Logiciel et version : VMD 1.9.4a53, version Windows 64 bits, sur mon poste.
> Cas ouverts : les 12 cas du paquet, chargés par ouvrir_dans_vmd.tcl.
> Points 1 à 8 de la liste de contrôle :
> - 1 (ouverture) : conforme, 12 cas.
> - 2 (liaisons) : conforme, inspection visuelle des 12 cas, molécule entière.
> - 3 (extrémités) : conforme ; N-terminaux relus dans la Tk Console pour les cas 01 à 04 et 12, C-terminaux vus pour les cas 01 et 12.
> - 4 (hydrogènes, atomes mal posés) : conforme au point 4 corrigé ; un seul atome à l'origine par cas (N ou CAY, occupation 1,00) ; histidine du cas 07 avec HD1 et HE2 (pH 5,0), du cas 08 avec HE2 seul (pH 7,4).
> - 5 à 8 (charge, journal, configuration, SHA-256) : conformes, vérifiés par script, non refaits à la main.
> Limitations (18) : acceptées.
> Statut : TERMINÉ ET VALIDÉ, avec limitations.
