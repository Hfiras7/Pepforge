# Bilan de l'étape 8 : solvatation et neutralisation du peptide libre

> Bilan ouvert à la sous-étape M8.2 (17 décembre 2026, branche `m8.2-bilan`, partie de `main` à `a24d3dd`), sans code de `src/` (consigne de Firas du 17 décembre 2026, 16 h 13 UTC) ; un test ajouté le 21 décembre 2026 à sa demande (R6, section 3.1). M8.1 fusionnée par la PR #51 le 17 décembre 2026 à 16 h 13 UTC : commit `a24d3dd68194485591d9896ab53b059e3df6bd87`, parents `32cd934` et `d8145c9`, arbre identique à `d8145c9` (`55a1d1fd…`), CI 5/5 sur `a24d3dd`. Cadrage de l'étape accepté par Firas le 16 décembre 2026 (Q-M8-1 à 12), M8.0 arbitrée (Q-M8.0-1 à 15), campagne de M8.1 arbitrée le 17 décembre 2026 à 11 h 52 UTC.

Le bilan porte sur les douze peptides de référence de l'étape X1 (onze de l'étape 6 et Ac-GGG-NHMe), **peptide libre seul**, dans un cube d'eau TIP3 du toppar figé, neutralisé puis salé en NaCl. Aucune dynamique, aucune minimisation, aucun lancement de NAMD à l'étape 8 (Q-M8-8). Aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (décision de Firas du 21 décembre 2026, après son inspection visuelle des 12 systèmes dans VMD, section 9 ; 13 limitations, sans ajout). *Historique : jusqu'à cette inspection, le statut était laissé vide.*

Périmètre : peptide libre seul ; le complexe est l'étape 12 ; le point unique NAMD avec PME, la minimisation et l'équilibration sont l'étape 9.

## Limitations

Les 13 limitations de M8.1 ([document M8.1](../etape-08/m8.1/M8.1-solvatation.md), section 6), dont deux ajoutées par Firas le 17 décembre 2026 (points 11 et 12).

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | **Sel** : NaCl 150 mM, convention (Q-M8-5) ; le tampon RMN de la thèse reste une limitation jusqu'à sa confirmation ; le pH du tampon vaut pour la production, pas pour les 12 cas | confirmation du tampon par Firas |
| 2 | **Marge** de 12 Å : règle de construction provisoire, à sourcer avant toute dynamique ; l'argument géométrique est une raison de construction, jamais une source | étape 9 (marge revérifiée sur la trajectoire) |
| 3 | **V_soluté** : union des sphères de M5.3 sur une grille de 0,1 Å, définition déclarée, non sourcée (Q-M8.0-2) | aucune prévue |
| 4 | **Ions** jugés par leurs seules distances de placement (sans effet à la construction) ; rayons ioniques de Shannon refusés ; 5,0 Å = valeur par défaut d'autoionize, reprise comme convention, non sourcée | aucune prévue |
| 5 | **Retrait entre eaux** (lecture V2, Q-M8.0-11) : la limite de 0,6 Å de Word 1999a a été établie pour les protéines ; le contrôle O–O garantit seulement H…O > 1,4428 Å entre eaux (minimum observé 1,4662 Å, cas 12) ; trois retraits tiennent à une seule paire H…O soluté–eau (cas 3, 5 et 6) | aucune prévue |
| 6 | **Boîte d'eau** : motif `tip216.crd` de CHARMM issu d'une configuration TIP4P, fichier absent de l'archive ; densité du titre (0,0334 /Å³) différente de celle du motif (0,032218 /Å³) ; densité de la boîte mesurée, non sourcée ; redistribution des fichiers produits à demander aux auteurs | étape 15 (redistribution) |
| 7 | **Pavage** : une même configuration de 216 eaux tous les 18,856 Å (ordre artificiel), densité du motif appliquée à toute la boîte | étape 9 (effacement de l'ordre vérifié après l'équilibration) |
| 8 | **Retrait aux faces** : densité finale rapportée par cas (0,8645 à 0,9158 g/cm³), sans verdict (Q-M8.0-13) | étape 9 (densité après l'équilibration NPT) |
| 9 | **Constante d'Avogadro** : valeur exacte du SI 2019, citée de mémoire, non lue | à sourcer |
| 10 | **Ordre canonique** (z, y, x arrondis à 6 décimales) et **arrondi des copies du pavage** aux 10 décimales du fichier : conventions de construction sans source, acceptées par Firas (17 décembre 2026) | aucune prévue |
| 11 | **Limites de segment** (9 999 eaux, 99 999 atomes) lues dans `engines/data/namd_solvation.yaml`, à côté des règles de `residues/data/solvation.yaml` : deux fichiers de données pour une même étape (matrice de dépendances) | aucune prévue |
| 12 | **Exception NAMD** des deux lignes de l'eau TIP3 (Q-M8.0-12) vérifiée sur les lignes du relevé R5 de M8.0 seulement ; première application sur un lancement réel à l'étape 9 | étape 9 |
| 13 | **Électrostatique et point unique** sur le système solvaté non faits (PME) | étape 9 |

## 1. Nom et numéro

Étape 8 — Solvatation et neutralisation, peptide libre. Sous-étapes :

| Sous-étape | Contenu | PR | Fusion |
|---|---|---|---|
| Cadrage | Q-M8-1 à 12, sans code ni branche (hors dépôt, `etape-08/cadrage-etape-8.md`) | — | — |
| M8.0 | relevés R1 à R7, table attendue, boîte d'eau de CHARMM-GUI déposée et relevée, pavage, sans code (hors dépôt, `etape-08/m8.0/`) | — | — |
| M8.1 | code, tests, validation, campagne de défauts, document | #51 | `a24d3dd` (17 décembre 2026) |
| M8.2 | ce bilan, catalogue 17.2 (R6, R7), test de R6, paquet d'inspection hors dépôt, inspection de Firas | #52 | `95e3a41` (21 décembre 2026 ; parents `a24d3dd` et `ba99173`, arbre identique à `ba99173`) |

## 2. Fonctionnalités

- **Spécification** : `SolvationSpec` (`config.py`), douze décisions sans défaut listées par `missing_decisions()` (Q-M8-11) : forme, marge, sel, neutralisation, cation, anion, méthode du nombre d'ions, boîte d'eau, pavage, deux distances minimales, graine.
- **Eau et ions du toppar** : fichiers dérivés de `toppar_water_ions.str` (topologie TIP3, SOD, CLA ; paramètres du bloc 1 et des 8 NBFIX du bloc 2 lisibles par NAMD, Q-M8.0-4 (b), Q-M8.0-5 (b)), manifeste avec SHA-256, validation `validation/charmm_water_ions.py` qui échoue si l'un change.
- **Boîte d'eau** : boîte de CHARMM-GUI **jamais versionnée**, déclarée dans `residues/data/water_boxes.yaml` (SHA-256, décimales, nombre d'eaux, côté, pavage, provenance, licence, limitations), désignée par son chemin, refusée si son SHA-256 diffère (`io/water_box.py`, `WaterBoxError`).
- **Construction** (`build/solvation.py`, `residues/solvation_rules.py`, `core/solvent.py`) : cube centré sur la boîte englobante, côté = étendue + 2 × marge, garde côté > 2 × `pairlistdist` ; découpage direct ou **pavage déclaré** (motif reconstruit à l'exécution, période et nombre d'eaux lus avec leur source, tolérances déduites des 10 décimales) ; ordre canonique ; retrait glouton par la règle de M5.3 (lecture V2) ; nombre d'ions par V_cellule − V_soluté, arrondi au plus proche, sel après neutralisation ; placement des ions par tirage à graine déclarée, 5,0 Å, jamais de relâchement.
- **Écriture et psfgen** (`engines/namd_solvation.py`, `NamdWriter.solvate`) : segments d'eau de 9 999 eaux au plus, numérotation redémarrée, segments d'ions nommés par leur RESI, `solvate.pgn`, `cellule.namd` ; psfgen lancé seulement avec l'option ; `.psf` `PSF EXT` refusé.
- **Exception NAMD** (`engines/namd_water_exception.py`, `engines/data/namd_water_exception.yaml`) : deux lignes exactes de l'eau TIP3 et leurs deux contrôles, liées à NAMD 3.0.3 et au SHA-256 du toppar (prête pour l'étape 9).
- **Contrôles** (`pipeline/solvation_checks.py`, `SolvationStage`) : sept contrôles `solvation.*` au niveau 0 (`inventory`, `net_charge`, `ion_count`, `box_margin`, `clashes`, `coordinates`, `nbfix`) ; sans `.psf` du soluté, sans boîte ou sans option psfgen : `FAIL` « non exécuté », jamais `NOT_VERIFIED` ; objectif complexe refusé (« étape 12 ») ; densité finale rapportée sans verdict.

Fichiers créés ou modifiés par M8.1 (de `32cd934` à `a24d3dd`, 46 fichiers) :

- `src/pepforge/` : `config.py`, `exceptions.py`, `checks/levels.py`, `core/solvent.py`, `build/solvation.py`, `io/water_box.py`, `residues/solvation_rules.py`, `residues/data/solvation.yaml`, `residues/data/water_boxes.yaml`, `forcefields/charmm_water_ions.py`, `forcefields/data/charmm36m_derived/` (3 fichiers), `engines/base.py`, `engines/namd.py`, `engines/namd_solvation.py`, `engines/namd_water_exception.py`, `engines/data/namd_solvation.yaml`, `engines/data/namd_water_exception.yaml`, `pipeline/solvation_checks.py`, `pipeline/__init__.py` ;
- `tests/` : `test_solvation_build.py`, `test_solvation_stage.py`, `test_charmm_water_ions.py`, `solvation_synthetic.py` (boîte synthétique), `test_config.py`, `test_engines_namd.py`, `test_interfaces.py`, `test_module04_structure_checks.py`, `tests/data/engines/m8_1/` (système du cas 9 assemblé par psfgen sur la boîte synthétique, `SHA256SUMS`) ;
- `validation/` : `module08_solvation.py`, `data/module08_solvation_expected.yaml`, `charmm_water_ions.py`, `results/module08_solvation.yaml`, `results/module04_checks.yaml` (recommité : audit des sept `solvation.*` au niveau 0) ;
- documentation : `docs/ARCHITECTURE.md` (sections 5.10, 7.17, table des modules, 17.2, 17.3), `docs/PLAN-CONSTRUCTION.md` (étapes 8 et 9), `CLAUDE.md`, `docs/etape-08/m8.1/M8.1-solvatation.md`, `.gitattributes`.

## 3. Critères d'acceptation du plan

| Critère | État proposé | Preuve |
|---|---|---|
| `SolvationSpec.missing_decisions()` vide, sinon `ConfigurationError` avant tout calcul | coché | `test_missing_decisions_are_all_named`, `test_settings_refusals` (`tests/test_solvation_stage.py`) |
| Système neutre ; concentration en sel conforme ; marge respectée ; aucun chevauchement (checklist 04, « Système solvaté ») | coché | `solvation.net_charge`, `solvation.ion_count`, `solvation.box_margin`, `solvation.clashes` : 108/108 sur les 12 cas avec la boîte réelle (section 4) ; tests `PASS` et `FAIL` en section 3.1 |
| Les choix (marge, sel) sont justifiés dans `PrepConfig.notes` et reportés dans le rapport | **non coché, transféré à l'étape 10** (décision de Firas du 21 décembre 2026) | voir ci-dessous |
| Tests U, I (`external`) ; V : nombre d'ions calculé à la main pour un volume donné | coché | U : `test_solvation_build.py`, `test_solvation_stage.py`, `test_charmm_water_ions.py` ; I : 13 tests `external` (psfgen réel, boîte réelle) ; V : `test_salt_pairs_case_12_by_hand` (cas 12, côté 40,1177 Å, n = 5,8141 → 6) et test V de Q-M8.0-15 (`test_v_tiling_equals_direct_cut_on_the_declared_box`, 12 cas) |

**Critère transféré à l'étape 10** (décision de Firas du 21 décembre 2026), en deux parties inscrites aux critères de l'étape 10 du plan : (1) le rapport reprend, pour la solvatation, la marge, le sel, la boîte (SHA-256), le pavage, la graine et la décision ou la source de chaque règle de `solvation.yaml` ; (2) l'étape 10 décidera si une note de `PrepConfig.notes` devient obligatoire pour chaque décision de l'utilisateur (solvatation comme protonation), listée alors par `missing_decisions()`. **Où sont aujourd'hui les justifications** : la décision ou la source de chaque règle de construction est écrite à côté de la règle dans `residues/data/solvation.yaml` (cube, centre, marge, garde de liste de paires, retrait, volume du soluté, ions) ; les valeurs de chaque préparation sont écrites au journal, entrée `solvation` de `SolvationStage` (boîte et son SHA-256, pavage ou non, côté, étendue, marge, volume du soluté, nombre exact et arrondi de paires, graine, comptes, notes du pavage), puis entrée `solvation_checks` (contrôles en échec, densité finale rapportée sans verdict). `PrepConfig.notes` n'est ni lu ni exigé par l'étape 8.

### 3.1 Catalogue 17.2 : lignes applicables à l'étape 8

M8.2 ajoute au catalogue la ligne R7 et cite R6 comme preuve de la ligne « eau ou ion mal formé » (consigne de Firas du 17 décembre 2026).

| Ligne 17.2 | Contrôle réel | Test `PASS` | Test `FAIL` | Compte |
|---|---|---|---|---|
| Solvatation : chevauchement, marge insuffisante | `solvation.clashes`, `solvation.box_margin` | `test_psfgen_system_on_the_synthetic_box_passes_the_seven_controls` | `test_injected_defects_fail_their_control` (`ion_near_solute`, `water_on_water`, `ions_close`, `cell_side`, `cell_origin`, `cell_side_drift`, `cell_shrunk`, `not_cubic`) | fait |
| Solvatation : soluté face à sa propre image (relevé R1) | garde côté > 2 × `pairlistdist` à la construction ; écart soluté–image mesuré (`solvation.box_margin`) | `test_side_is_extent_plus_twice_the_margin_by_hand` | `test_cell_below_twice_pairlistdist_is_refused`, `test_side_equal_to_twice_pairlistdist_is_refused`, défaut `cell_shrunk` (message « écart soluté–image ») | fait |
| Solvatation : eau ou ion mal formé, ion renommé, soluté déplacé (preuve : relevé R6) | `solvation.inventory`, `solvation.coordinates`, `solvation.ion_count` | même test `PASS` | R6 exact : `test_r6_oxygen_and_hydrogen_swapped_fail_the_water_geometry_only` ; défauts `hydrogen_moved`, `hydrogen_rotated`, `duplicate`, `occupancy`, `ion_renamed`, `solute_moved`, `solute_type`, `pdb_name` ; boîte : `test_box_reader_refuses_an_atom_out_of_order` (D03, nom permuté) | fait |
| Solvatation : résidu 10000 écrit `0` (relevé R7) | garde de 9 999 eaux par segment ; `PSF EXT` refusé | `test_water_segments_are_split_and_numbering_restarts` | `test_segment_names_and_limits`, `test_too_many_atoms_or_an_undeclared_ion_segment_is_refused`, `test_extended_psf_is_detected`, défaut `ext_header` | fait |
| Paramètres : NBFIX non appliqués (relevé R4 pour l'eau et les ions) | `solvation.nbfix` | même test `PASS` (SOD–OC l. 373, CLA–SOD l. 392) | défaut `nbfix_removed` | fait pour l'eau et les ions ; NBFIX du peptide : étape 11D (bilan de X1) |
| Charges : charge nette non entière | `solvation.net_charge` | même test `PASS` | défaut `water_charge` | fait |

**R6 rejoué exactement** : `test_r6_oxygen_and_hydrogen_swapped_fail_the_water_geometry_only` (`tests/test_solvation_stage.py`, ajouté en M8.2 à la demande de Firas du 21 décembre 2026) échange OH2 et H1 de la première eau du `.pdb` versionné (`tests/data/engines/m8_1/`, système construit par psfgen sur la **boîte synthétique** des tests, jamais sur celle de CHARMM-GUI), noms gardés, puis juge les sept contrôles : **seul `solvation.coordinates` échoue**, avec le message « géométrie d'eau hors tolérance déduite : W001:1 » ; les six autres passent, dont `solvation.clashes` (l'oxygène déplacé ne chevauche ni le soluté ni une autre eau). C'est ce que dit la ligne : seul le contrôle de la géométrie de chaque eau relue voit R6. Test seulement : `src/` ne change pas, pas de nouvelle campagne. Le même résultat avait été relevé hors dépôt avant le test (`etape-08/m8.2/releve-r6/`).

Compte : **6 lignes faites** pour l'étape 8. Hors de l'étape 8 : lecture PDB (étapes A et B), psfgen du peptide et paramètres (X1, 11D), conversion entre moteurs (13), métal (11F).

## 4. Validation

| Validation | Résultat | Commit | Remarque |
|---|---|---|---|
| `module08_solvation.py --psfgen … --platform Linux-x86_64-multicore --water-box …` (boîte réelle, SHA-256 `9d53d67c…f763`) | **108/108**, code 0 | `0a8e494` (arbre propre) | `src/` et `validation/` inchangés de `0a8e494` à `a24d3dd` (seule la provenance du YAML de résultats a changé en `b522c13`) |
| `charmm_water_ions.py` | conforme (fichiers dérivés égaux au toppar figé) | `a24d3dd` | — |
| `module04_checks.py` | 248/248 (audit : sept `solvation.*` au niveau 0, demandés mais non exécutés) | `4c98eee` | YAML recommité en M8.1 |
| `pytest` (suite complète, copie détachée de `a24d3dd`) | **2 630 réussis, 21 sautés nommés** (17 `external`, 4 jonctions « Windows seulement »), code 0 | `a24d3dd` | journal hors dépôt, `etape-08/m8.2/journaux/` |
| `pytest` après le test de R6 | **2 631 réussis, 21 sautés nommés**, code 0 | `490ac5c` (`src/` égal à `a24d3dd`) | — |
| `pytest --run-external -m external` (psfgen et NAMD figés, boîte réelle) | **17/17** (4 de X1, 13 de l'étape 8) | `a24d3dd` | idem |
| CI | 5/5 (Linux 3.11, 3.12, 3.13 ; Windows 3.11, 3.13) | `a24d3dd` | — |

**Table des 12 cas** (pavage = découpage direct, `.psf` et `.pdb` identiques octet pour octet ; marge 12 Å, NaCl 0,15 M, ions à 5,0 Å, graine 1) :

| Cas | Peptide | Côté (Å) | Eaux | Na⁺ | Cl⁻ | Densité (g/cm³) |
|---|---|---|---|---|---|---|
| 1 | H-GGG-OH, hélice, pH 7,4 | 31,9867 | 968 | 3 | 3 | 0,9033 |
| 2 | Ac-GGG-NH2, hélice, pH 7,4 | 32,2802 | 980 | 3 | 3 | 0,8916 |
| 3 | Ac-GPG-NH2, hélice, pH 7,4 | 32,1987 | 973 | 3 | 3 | 0,8941 |
| 4 | Ac-KDEY-NH2, hélice, pH 7,4 | 38,8328 | 1 676 | 6 | 5 | 0,8820 |
| 5 | Ac-EEEE-NH2, hélice, pH 7,4 | 36,2103 | 1 371 | 8 | 4 | 0,8952 |
| 6 | H-GDG-OH, hélice, pH 2,0 | 33,6211 | 1 138 | 3 | 4 | 0,9158 |
| 7 | Ac-GHG-NH2, hélice, pH 5,0 | 34,7885 | 1 242 | 4 | 5 | 0,9054 |
| 8 | Ac-GHG-NH2, hélice, pH 7,4 | 34,7885 | 1 243 | 4 | 4 | 0,9047 |
| 9 | H-CG-OH, hélice, pH 7,4 | 32,6784 | 1 032 | 3 | 3 | 0,9015 |
| 10 | Ac-RGDS-NH2, hélice, pH 7,4 | 39,1241 | 1 688 | 5 | 5 | 0,8645 |
| 11 | H-RGDS-OH, hélice, pH 7,4 | 39,1243 | 1 693 | 5 | 5 | 0,8658 |
| 12 | Ac-GGG-NHMe, étendu, pH 7,4 | 40,1177 | 1 940 | 6 | 6 | 0,9141 |

Comptes d'eaux retenus : ceux de M8.1 (ordre canonique) ; six cas diffèrent de la table de M8.0 calculée dans l'ordre du fichier (section 5 du document M8.1). Aucun cas n'approche la limite de 9 999 eaux par segment (R7).

## 5. Tests, défauts injectés et revue

Campagne de défauts de M8.1 (hors dépôt, `etape-08/m8.1/defauts/`, rapport `rapport-campagne-M8.1.md`, SHA-256 `fa1c057e…93e7`) :

| Passage | Code | Défauts | Tués | Arrêtés | Survivants |
|---|---|---|---|---|---|
| 1 (CI, sans boîte ni psfgen) | `b522c13` | 76 | 43 | 2 (A01, F20) | 31 |
| 1 bis (non tués, `--run-external`) | `b522c13` | 33 | 4 | 3 | 26 |
| 2 (CI) | `6540106` | 76 | 74 | 0 | 2 (F08, F10) |
| 2 (`--run-external`) | `d8145c9` | 76 | **76** | 0 | 0 |
| 3 (CI, F08 et F10) | `d8145c9` | 2 | 2 | 0 | 0 |

JSON du dernier passage : `resultats_passage2_external.json` (`7b714a6b…7f40`), `resultats_passage3_F08_F10.json` (`9c9464c5…c58a`). Chaque défaut non tué au passage 1 a été présenté à Firas avant tout test (arbitrage du 17 décembre 2026, 11 h 52 UTC) : tests pour tous les survivants, **équivalence de B07 refusée** (test sur un côté multiple exact de la période), F20 tué par une assertion sur le type et le message, A01 garde nommée et côté calculé à la main, B05 et B11 par un motif synthétique à chevauchement H–H. **Aucune équivalence déclarée** : les 76 défauts sont tués par assertion sur le code final.

Revue de code au niveau high : deux fois sur M8.1 (regroupement du motif par la distance O–O de chevauchement de M5.3 au lieu d'une échelle codée en dur ; ligne « rigid H2O » seule refusée par l'exception ; puis tests F08 et F10 renforcés) ; vérificateur sans écart à chaque passage.

## 6. Paquet d'inspection (M8.2)

Hors dépôt, comme la boîte : `etape-08/m8.2/inspection/` (62 fichiers, `SHA256SUMS`) et archive `inspection-M8.2.zip` (SHA-256 `5c6858d861f83d4b3264604934e9556a40b9e21bb29e822b76de270643a7b782`). Pour les 12 cas, les fichiers du pavage produits par `main` `a24d3dd` : `systeme.psf`, `systeme.pdb`, `cellule.namd`, `solvate.pgn`, `solvatation.log` ; tableau des cas ; script `inspection.tcl` (procédure `charger`, cellule réglée par `pbc set` et `pbc box` depuis `cellule.namd`). Générateur `scripts/paquet_inspection_M8_2.py` (reprend `validate_case` de `validation/module08_solvation.py` sans modification ; 108/108 à la génération).

Liste de contrôle `liste-controle-inspection.md` (SHA-256 `2df2ff88cec183e7c7a9fd7b7c082cdf857c299a6d14d1b110033fc9ee458ade`, corrigée le 21 décembre 2026 ; version inspectée du 17 décembre gardée sous `liste-controle-inspection-v1-17-12.md`, `65f208b31f8e411730f62c49fc2f38ceaf8dac6580a4d6f3fd01db5a0fdc74a7`), sept points avec leurs commandes VMD : cellule cubique au côté de la table (`pbc box`), peptide au centre, aucune eau dans le peptide, pas de vide visible dans l'eau hors des faces, ions loin du peptide, ions loin entre eux, nombres d'eaux et d'ions. Relevés joints (images comprises) : centre du peptide − `cellOrigin` = 0,0000 Å pour les 12 cas ; eau–peptide minimale 1,794 à 2,150 Å (liaisons hydrogène admises par la règle de M5.3) ; ion–peptide minimale 5,136 à 8,616 Å ; ion–ion minimale 5,467 à 11,910 Å. **Correction de la liste (relecture de Firas, 21 décembre 2026)** : au point 4, la commande `pbc wrap -center origin -shiftcenter {cellOrigin}` coupait les eaux (par défaut `-nocompound`, atome par atome : dans chaque cas 48 à 102 H d'eau dépassent une face de moins de 0,93 Å, tous les O sont dans la cellule, d'où de longues liaisons à travers la boîte) ; elle est remplacée par une mise en garde (pas de `pbc wrap`, ou seulement avec `-compound res`). L'archive et le dossier `inspection/` ne changent pas. Pour les prochains paquets, `inspection.tcl` sera écrit en ASCII (accents mal affichés sous Windows par `charger`). Trame de la section 9 : `trame-section-9.md` (SHA-256 `4aebae56db214be0719ec43004b071ed1da1bad87b68aff19da5b5d462407136`), vide.

**Fichiers de l'inspection de Firas** (déposés le 21 décembre 2026, rangés tels quels hors dépôt dans `etape-08/m8.2/inspection-firas/`, `SHA256SUMS`) : `aide-inspection-M8.2.tcl` (SHA-256 `8f837e91007b35da298fbc5a62601c7f794867dddcc84853c8d82b3f35edbc22`, égal à celui de la section 9) et `releves-verifier.txt` (SHA-256 `eb87857bf1d70c2f83f3a4c4dd7f9234830cd1041637878fe566abb953412672`, fins de ligne CRLF gardées, passe du 21 décembre 2026 de 10 h 10 à 10 h 48, heure locale). Contrôle avant inscription de la section 9 : 12 blocs, de `cas01` à `cas12`, tous « VMD 1.9.4a53 WIN64 » ; pour chaque cas, cellule aux trois côtés égaux au côté de la table (à 4 décimales) et angles de 90° ; centre du peptide moins `cellOrigin` = 0,0000 sur les trois axes (`-0.0000` compris) ; 0 aux lignes 3, 5 et 6 ; eaux, Na⁺ et Cl⁻ égaux à la table de la section 4. Un premier envoi ne portait que le bloc du cas 01 ; il a été remplacé et n'est pas rangé. **Chronologie** (relevée par la revue de code, expliquée par Firas) : le texte de la section 9 est arrivé le 21 décembre 2026 à 09 h 38 UTC, avec le premier envoi (bloc du cas 01, 10 h 10 heure locale, soit 09 h 10 UTC) ; les blocs des cas 02 à 12 portent 10 h 42 à 10 h 48 heure locale, soit 09 h 42 à 09 h 48 UTC si l'horloge du poste est à UTC+1 comme le dit la section 9 ; le fichier complet est arrivé à 09 h 55 UTC. La section 9 cite aussi une première passe du 17 décembre 2026 (VMD 1.9.4a48, WIN32) aux mêmes relevés, non déposée. Les valeurs des 12 blocs déposés ont été recontrôlées contre la table avant l'inscription du statut. Explication (Firas, 21 décembre 2026) : le texte de la section 9 a été mis en forme à sa demande, à partir de ses constats, avant la fin de la seconde passe. Il s'appuyait alors sur la première passe (12 cas égaux à la table) et sur le cas 01 de la seconde. Son inscription était conditionnée au contrôle d'un fichier de 12 blocs : le premier envoi n'en avait qu'un, et rien n'a été inscrit. Firas a ensuite refait les cas 02 à 12 (verifier, couche_eau et les trois tranches), les a jugés conformes, puis a confirmé son texte sans changement en envoyant le fichier complet.

## 7. Références

| Source | Usage | Lecture |
|---|---|---|
| Toppar `toppar_c36_feb26` (archive `7d4d21eb…c3209e08` ; suffixe corrigé le 23 décembre 2026 à la revue de code du bilan de l'étape 9, `e10e22` était une erreur de recopie, valeur de `forcefields/data/charmm36m.yaml`), `toppar_water_ions.str` | TIP3 (l. 69), SOD (l. 154), CLA (l. 199), NBFIX du bloc 2 (dont SOD–OC l. 373, CLA–SOD l. 392) | relevé ligne par ligne (M8.0) |
| Guide de l'utilisateur de NAMD, « Version 3.0 », 15 juin 2024 (texte déposé, `a1785db3…3398`) | cellule (`cellBasisVector`, `cellOrigin`, p. 82), image minimale (p. 83, 195), ordre O, H, H (p. 65), H–H rigide (p. 69), neutralité non imposée (p. 34) | lu (pages citées) |
| Williams C. J. et al. 2018 (manuscrit accepté), tableau II, colonne noyau ; Word J. M. et al. 1999a, p. 1714, 1715, 1718 | règle de retrait des eaux (M5.3) | lus (étape 5) |
| Archive CHARMM-GUI déposée par Firas (job 9743015367, CHARMM-GUI 3.7, CHARMM 47a2, SHA-256 `7a01c81a…0acb`) et licence (PDF déposé, `20f3da29…5560`) | boîte `step2.1_waterbox.crd`, motif et période (`step2.1_waterbox.inp`) | relevée (M8.0) ; la licence ne dit rien de la redistribution |
| Lee J. et al., *J. Chem. Theory Comput.* 2016, 12, 405–413 (PDF déposé, `a220e2d9…51a9`) | générateur d'entrées de CHARMM-GUI seulement (décision de Firas du 16 décembre 2026) ; ne décrit ni la boîte ni sa densité | lu (p. 407) |
| VMD 1.9.4a55 : `solvate` 1.7, `autoionize` 1.5 (code source déposé) | 5,0 Å de placement (convention) ; constante 0,0187 d'autoionize refusée (l. 431) | lu |
| NAMD 3.0.3, psfgen 2.0 (`namd3` `44635739…`, `psfgen` `46c99e17…`) | outils figés ; relevés R1 à R7 | relevés en M8.0 |

Aucune autre référence n'est citée : la référence de CHARMM-GUI annoncée par Firas sera citée après le dépôt de son PDF (règle du 16 décembre 2026).

## 8. Statut final

**TERMINÉ ET VALIDÉ, avec limitations** (Firas, 21 décembre 2026, texte de la section 9 reçu à 09 h 38 UTC). Validé porte sur les douze peptides de référence, peptide libre, cube d'eau TIP3 neutralisé et salé en NaCl ; les 13 limitations en tête sont acceptées sans ajout ; aucun cas n'est déclaré prêt pour une dynamique moléculaire.

## 9. Revue de Firas

Texte de Firas (21 décembre 2026, 09 h 38 UTC), repris mot pour mot :

> - Outil : VMD 1.9.4a53 (WIN64). Inspection du 21 décembre 2026, à partir de 10 h 10 (heure locale, UTC+1).
> - Paquet inspecté : inspection-M8.2.zip, SHA-256 5c6858d861f83d4b3264604934e9556a40b9e21bb29e822b76de270643a7b782, avec la liste de contrôle du 17 décembre (65f208b3…), sans pbc wrap.
> - Méthode : aide-inspection-M8.2.tcl (SHA-256 8f837e91007b35da298fbc5a62601c7f794867dddcc84853c8d82b3f35edbc22). Sa procédure verifier regroupe les commandes de la liste pour les points 1, 2, 3, 5, 6 et 7 et écrit les relevés dans releves-verifier.txt. Ses vues servent aux points 3 et 4 : eaux à moins de 3 Å du peptide, puis tranches d'eau de 6 Å centrées sur z = cellOrigin, 10 Å au-dessous et 10 Å au-dessus, avec les images en x et en y.
> - Résultat : les 12 cas sont conformes sur les 7 points. Les relevés chiffrés sont égaux à la table du bilan pour les 12 cas. Une première passe, le 17 décembre 2026 avec VMD 1.9.4a48 (WIN32), avait donné les mêmes relevés. Aucune remarque.
> - Limitations : les 13 du bilan, sans ajout.
> - Décision sur le statut : TERMINÉ ET VALIDÉ, avec limitations.
