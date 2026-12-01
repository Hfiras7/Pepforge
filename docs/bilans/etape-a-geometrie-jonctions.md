# Bilan de l'étape A : géométrie des jonctions peptidiques C–N

> Complément du module 3 ([PLAN-CONSTRUCTION.md](../PLAN-CONSTRUCTION.md), « Étape A »). Bilan établi le 1er décembre 2026 (sous-étape A5b), sur `main` à `83b6835` (fusion de A5a, PR #16). Ordre des compléments fixé par Firas le 27 novembre 2026 : C (fait), A (ce bilan), puis B.
>
> À ne pas confondre avec la fonction future « A5 : scan de positions » du tableau aza-β³ de [ARCHITECTURE.md](../ARCHITECTURE.md) (section 10). Ici, A0 à A5 désignent les sous-étapes de l'étape A du plan.

**Statut final : TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 11 h 36 UTC, à la revue de ce bilan, au titre de la règle Q-A5-11 du cadrage A5 : la validation A5 a réussi (252 contrôles, aucun échec, section 6) et Firas l'a approuvée.

---

## 1. Nom et numéro

**Étape A (complément du module 3) : validation géométrique des liaisons peptidiques C–N.**

Sous-étapes et livraison, chacune autorisée séparément par Firas :

| Sous-étape | Contenu | PR | Commit de fusion |
|---|---|---|---|
| A0 | Étude documentaire, sources, arbitrage scientifique (hors dépôt) | — | — |
| A1 | Références de géométrie (`structure_geometry.yaml`, `load_peptide_geometry`) | #6 | `5f06de8` |
| A2 | Mesure et classement d'une jonction (`io/junction_geometry.py`) | #7 | `ef3ac56` |
| A3 | Intégration à l'extraction, `accept_geometry`, CLI | #9 | `713790a` |
| A4.1 | Exécuteur isolé des défauts injectés | #11 | `5d051be` |
| A4.2 | Catalogue de 111 défauts | #12 | `d02a106` |
| A4.3 | Campagne Linux : 108 défauts tués sur 108 | #13 | `24b58aa` |
| A4.4a | Workflow manuel Linux et Windows, `--compare` | #14 | `d76584a` |
| A4.4b | Résultats Linux et Windows, comparaisons, documentation | #15 | `3bf4bb1` |
| A5a | Validation sur structures réelles (`validation/etape_a_junctions.py`) | #16 | `83b6835` |
| A5b | Ce bilan, plan, architecture, `CLAUDE.md` | #18 | `dcfc00f` |

Modules de `src/` touchés pendant l'étape : `residues` (A1), `io` (A2, A3), `cli` (A3). Depuis A4, `src/` n'a plus changé : son empreinte `tree_digest` vaut `174202ab…c6a194` de `5c90a11` à `83b6835`.

## 2. Objectif et responsabilités

Classer la géométrie locale de chaque jonction C(i)–N(i+1) d'une structure importée, sans jamais prendre une géométrie normale pour une preuve de liaison, ni une géométrie anormale pour une preuve d'absence. Concrètement :

- mesurer la distance C–N, les angles CA–C–N, O–C–N et C–N–CA, et ω ;
- les juger contre des références publiées et sourcées ;
- donner à chaque jonction un statut, avec toutes les constatations qui le justifient ;
- bloquer par défaut l'extraction d'une jonction douteuse, et ne la lever que par une décision explicite et nommée (`accept_geometry`), qui ne change jamais le statut ;
- ne choisir aucune conformation alternative, et ne jamais tenir une occupation pour une preuve ;
- montrer, par des défauts injectés, que les tests détectent une erreur, et, sur des structures réelles, que les statuts sont les bons.

Hors périmètre : la résolution des conformations alternatives (étape B et construction 3D), la sélection de structure (étape B), toute référence pour un résidu non standard.

## 3. Fonctionnalités développées

### 3.1 Références sourcées (A1)

`src/pepforge/residues/data/structure_geometry.yaml`, section `peptide_geometry`, chargée par `load_peptide_geometry`. Chaque valeur a sa source :

- longueurs et angles d'Engh et Huber 2001 (Tableau 18.3.2.3), classes générale, glycine et proline, C–N–CA de la proline séparé trans (119,3 ± 1,5°) et cis (127,0 ± 2,4°), jamais groupé ;
- référence C–N 1,336 Å (σ 0,023), qui remplace 1,329 Å (régression déclarée, arbitrage A0) ;
- seuil d'atypie strictement supérieur à 4σ (MolProbity) ;
- bornes inclusives de ω : cis si |ω| ≤ 30°, trans si |ω| ≥ 150° ;
- imides déclarés avec leur parent (`PRO` → `PRO`, `HYP` → `PRO`).

Aucune valeur pour HYP, MSE, les N-méthylés, les aza-β³ ni C–N–CD. Toute valeur ou source manquante, toute incohérence lève `ReferenceDataError`. Le seuil de continuité est validé contre le même objet `CovalentCriteria` que celui de l'extraction.

### 3.2 Mesure et classement d'une jonction (A2)

`io/junction_geometry.py`, `assess_junction` → `JunctionGeometry`, calcul en `math` pur (accord avec gemmi à mieux que 1e-9 Å et 1e-6°).

- **Zones de distance** : `overlap`, `candidate`, `ambiguous_distance`, `beyond_bond_window`, en partition vérifiée. Hors de `candidate`, les valeurs brutes sont gardées sans classement. A2 ne décide jamais d'une rupture.
- **Squelette α** reconnu par la bibliothèque seule (20 standards, ou imide déclaré avec un parent standard), jamais par les noms d'atomes.
- **Statuts** : `normal`, `atypical`, `cis_imide`, `cis_imide_not_assessable`, `cis_not_classified`, `not_assessable`, `insufficient_data`, `terminal_cap`, `overlap`, `ambiguous_distance`, `beyond_bond_window`, `ambiguous_conformations`. Une anomalie mesurable n'est jamais masquée par un manque.
- **Conformations** : chaque combinaison compatible est évaluée ; des statuts différents donnent `ambiguous_conformations`, bloquant, sans choix.

### 3.3 Intégration à l'extraction (A3)

Chaque `Junction` porte `geometry`, `geometry_blocking` et `geometry_decision`, trois informations distinctes. Une jonction bloquante refuse l'extraction, sauf `accept_geometry` nommée jonction par jonction (`--junction` dans la CLI), qui ne change ni le statut ni les constatations. `overlap` et `ambiguous_distance` ne sont jamais levables. Le rapport, le journal, `Peptide.metadata["structure_geometry_accepted"]` et `pepforge inspect` portent ces informations.

### 3.4 Défauts injectés (A4)

`validation/etape_a_mutations.py`, catalogue `validation/data/etape_a_mutants.yaml` (111 défauts : 108 exécutables, 3 équivalents justifiés). Chaque défaut s'exécute dans une copie isolée ; le dépôt réel n'est jamais écrit. Campagnes R (Linux local), L (Linux, CI) et W (Windows, CI) : **108 défauts tués sur 108 partout**, seule garde nommée F2-28. Détails : [ARCHITECTURE.md, section 7.5](../ARCHITECTURE.md#75-défauts-injectés-de-létape-a).

### 3.5 Validation sur structures réelles (A5)

`validation/etape_a_junctions.py` compare **chaque jonction de chaque modèle** à la table attendue A5.0 (`validation/data/etape_a_junctions_expected.yaml`), approuvée par Firas avant tout code. Il vérifie aussi des attentes recopiées à la main de cette table, la concordance PDB/mmCIF et l'empreinte de `src/`. Huit fichiers cis réels sont versionnés pour cela (section 6). Détails : [ARCHITECTURE.md, section 7.6](../ARCHITECTURE.md#76-validation-de-létape-a-sur-structures-réelles).

## 4. Fichiers créés ou modifiés

Diff de `d03a69f` (avant A1) à `83b6835`, hors documentation : 42 fichiers.

- **`src/`** : `io/junction_geometry.py` (créé), `io/peptide_extraction.py`, `io/connectivity.py` (`altlocs_compatible` et `occupancy_is_evidence` exposés), `io/__init__.py`, `residues/structure_components.py`, `residues/data/structure_geometry.yaml`, `cli/main.py`.
- **`tests/`** :
  - créés : `test_junction_geometry.py`, `test_extraction_geometry.py`, `test_peptide_geometry_criteria.py`, `test_etape_a_mutations.py`, `test_etape_a_mutation_catalogue.py`, `test_etape_a_reference_structures.py`, `ideal_backbone.py` ;
  - modifiés : `test_peptide_extraction.py`, `test_connectivity.py`, `test_structure_inventory.py` ;
  - données : 8 fichiers `tests/data/structures/reference/*.gz` et leur README.
- **`validation/`** : `etape_a_mutations.py`, `etape_a_junctions.py`, `data/etape_a_mutants.yaml`, `data/etape_a_junctions_expected.yaml`, et les résultats `results/etape_a_mutations*.yaml`, `etape_a_mutations_comparaisons.md`, `etape_a_mutations_ecart_et_integrite.md`, `etape_a_junctions.yaml`. Les validations existantes `module03_structures.py` et `etape_c_connectivity.py` ont reçu la cause `junction_geometry` (A3).
- **CI** : `.github/workflows/tests.yml` (UTF-8), `.github/workflows/etape-a-mutations.yml` (créé, `workflow_dispatch` seul).
- **Documentation (A5b)** : ce bilan, `docs/PLAN-CONSTRUCTION.md`, `docs/ARCHITECTURE.md` (section 7.6), `CLAUDE.md`.

## 5. Tests effectués et résultats

- **Suite complète** sur `main` à `83b6835` : CI 5/5 ; Linux 1 367 tests réussis et 4 sautés (jonctions, Windows seulement), Windows 1 362 réussis et 9 sautés. `ruff`, `ruff format` et `mypy --strict` propres.
- **Défauts injectés de l'étape A** : 108 tués sur 108 sous R, L et W ; 3 équivalents justifiés non exécutés ; comparaisons R/L (code 0) et L/W (code 3, seul écart la version de Python).
- **Auto-mutants de l'exécuteur** : 126 détectés sur 126 au dernier état (A4.4b).
- **Défauts injectés dans la validation A5** (hors dépôt) : 9 sur 9 détectés. Ils portaient sur les attentes par modèle, un statut nommé, le compte global, une empreinte, `tree_digest`, les conformations de 1KV0 B, le filtre des jonctions normales, la comparaison des formats et la table de données.
- **Tests hors réseau sur les structures cis** (A5a, 16 tests) : empreintes et en-tête `gzip -n`, `cis_imide` de 1ORC, cis non-imide de 1NLS, ω tordu de 1G1Z au seul modèle 15, altloc de 1KV0 B.
- **Validations existantes** : module 3, 157/157 ; étape C, 339/339. Résultats identiques aux fichiers versionnés.

## 6. Validation scientifique et références

### 6.1 Table attendue écrite avant le code

La table A5.0 a été mesurée hors dépôt avec le code de `main` (Python 3.13.18, gemmi 0.7.5), relue jonction par jonction contre la table de décision de A2, puis approuvée par Firas le 1er décembre 2026 (11 h 06 UTC). **Aucun écart** entre la mesure et les règles de A2. Les valeurs concordent avec le classificateur indépendant de A0 (gemmi seul) à 0,1 près.

### 6.2 Structures

- 14 fichiers de la suite de tests de Biopython 1.88, dont 12 lisibles, aux mêmes URL et empreintes que la validation du module 3 (2BEG.pdb et 2n0n_M1.pdb sont refusés à la lecture, NUMMDL incohérent, comme au module 3).
- 4 entrées cis de la PDB, en mmCIF et en PDB, téléchargées de `files.rcsb.org` le 1er décembre 2026 (10 h 57 UTC) et versionnées (`gzip -n -9`, SHA-256 et révision dans le README) :
  - **1ORC** : A:PHE58–A:PRO59 `cis_imide` (ω −0,65°), non bloquant, C–N–CA jugé contre la référence cis-Pro ;
  - **1NLS** : trois cis non-imides `atypical`, bloquants, dont THR120–HIS121 à C–N–CA +13,8σ (référence trans signalée) ;
  - **1KV0** : A:PRO9–A:HIS10 cis non-imide et A:ILE38–A:VAL39 angles atypiques, bloquants ; B:PRO9–B:HIS10 `ambiguous_conformations` ;
  - **1G1Z** (RMN, 18 modèles) : LEU12–PRO13 `cis_imide` dans les 18 modèles, jonctions HYP `not_assessable`, ASP1–ASP2 ω tordu au seul modèle 15.
- Le peptide synthétique `capped_peptide`, dans ses deux formats.

### 6.3 Résultats (252 contrôles, aucun échec)

- Chaque jonction de chaque modèle a le statut, les constatations et le caractère bloquant de la table : 7 164 jonctions, dont 6 850 `normal`, 128 `not_assessable`, 85 `atypical`, 54 `terminal_cap`, 38 `cis_imide`, 7 `beyond_bond_window` et 2 `ambiguous_conformations`.
- **Modèle 1 des fichiers existants** : les 9 jonctions bloquantes connues (14 occurrences) sont retrouvées à l'identique, et aucune autre.
- **Autres modèles RMN** : les jonctions bloquantes de chacun des 14 modèles de 1AS5 et des 18 modèles de 1G1Z sont comparées à l'identique.
- **PDB contre mmCIF** pour 1A8O, 2XHE, 1LCD, 1ORC, 1G1Z, 1KV0, 1NLS et `capped_peptide` : mêmes jonctions, statuts, constatations et caractère bloquant ; écart maximal des mesures nul (0,0000 Å et 0,0000°).
- `src/` inchangé.
- **Depuis B1** (décision de Firas du 1er décembre 2026) : le contrôle porte sur les cinq fichiers de l'étape A (`junction_geometry.py`, `peptide_extraction.py`, `connectivity.py`, `structure_components.py`, `structure_geometry.yaml`, SHA-256 de chacun) et non plus sur tout `src/` ; les résultats ont été régénérés sur `c8466ba` avec les mêmes 252 contrôles.

### 6.4 Statuts couverts par une structure réelle

`normal`, `atypical` (par `cis_non_imide`, `omega_twisted` et `atypical_measure`), `cis_imide`, `not_assessable`, `terminal_cap`, `beyond_bond_window` et `ambiguous_conformations`.

### 6.5 Références

- Engh R. A., Huber R., « Structure quality and target parameters », *International Tables for Crystallography* Vol. F, ch. 18.3 (éd. 2006, p. 382-392 ; Tableau 18.3.2.3, p. 384). Valeur de 1991 conservée comme historique : *Acta Crystallographica* A47, 392-400, DOI 10.1107/S0108767391001071.
- Williams C. J. et al., « MolProbity: More and better reference data for improved all-atom structure validation », *Protein Science* 27(1), 293-315 (2018), DOI 10.1002/pro.3330 ; seuil de 4σ lu dans `mmtbx/validation/restraints.py` (cctbx_project).
- Cock P. J. A. et al., Biopython (seuil de 1,8 Å de `PPBuilder`, version 1.88) ; Hamelryck et Manderick, *Bioinformatics* 19:2308 (2003), lecteur de référence.
- Entrées de la Protein Data Bank (CC0 1.0) : 1ORC, 1G1Z, 1KV0, 1NLS, et les copies de Biopython 1.88.
- Les sources complètes de chaque valeur sont dans `structure_geometry.yaml`, et les arbitrages dans les documents A0 du projet.

## 7. Problèmes connus et limitations

### 7.1 Limitations décidées par Firas (1er décembre 2026)

1. **La validation du module 3 ne lit que le modèle 1.** Pour les fichiers RMN, d'autres modèles portent des jonctions bloquantes supplémentaires :
   - 1AS5, modèles 2 à 14 : TYR13–HYP14 bloque dans 12 modèles sur 14, CYS22–GLN23 dans plusieurs modèles (ω entre −31,5° et −55,8°, tordu et non cis), et six autres jonctions ponctuellement ;
   - 1G1Z, modèle 15 : ASP1–ASP2.

   La validation de l'étape A les compare modèle par modèle, mais l'extraction de A3 ne lit jamais qu'un seul modèle, choisi explicitement (`model=` dans l'API, `--model` dans la CLI).
2. **HYP sans référence publiée.** Les jonctions avec HYP sont `not_assessable` dans 1G1Z (LYS5–HYP6, HYP6–TYR7) et dans 1AS5 (HIS1–HYP2, HYP3–CYS4, HYP14–GLY15, et TYR13–HYP14 quand il n'est pas tordu). Seul ω y est jugé : aucune référence publiée n'est retenue pour les longueurs et les angles de HYP. C'est un statut visible et non bloquant, jamais converti en `normal`. Aucun cis-Hyp réel n'a été repéré, donc `cis_imide_not_assessable` n'est pas observé (point suivant).
3. **Statuts jamais observés sur une structure réelle** : `overlap`, `ambiguous_distance`, `insufficient_data` comme statut principal, `cis_imide_not_assessable` et `cis_not_classified`, ce dernier étant inatteignable avec la bibliothèque actuelle. Ils ne sont exercés que par des tests synthétiques (A2 à A4) et par les défauts injectés.
4. **`pip freeze` jamais exécuté en CI.** L'étape `pip freeze` du workflow `etape-a-mutations.yml` (ajoutée en A4.4b) n'a encore jamais tourné. Elle est vérifiée seulement par un test statique du YAML. Elle est à vérifier au prochain lancement réel du workflow, et le résultat ira dans `validation/results/etape_a_mutations_ecart_et_integrite.md`.
5. **L'altloc de 1KV0 chaîne B n'est pas résolu.** B:PRO9–B:HIS10 a deux conformations à occupation 0,5 : A est cis devant HIS (`atypical`), B est trans (`normal`). Le statut est `ambiguous_conformations`, bloquant, et **aucune conformation n'est retenue**. L'occupation ne départage rien et ne serait pas une preuve. `accept_geometry` lève le blocage sans choisir de conformation (testé). La résolution appartient à une étape ultérieure : sélection (étape B) et contrôle « conformations alternatives résolues ».

### 7.2 Autres limitations connues

- **Campagne Windows sous Python 3.13.17** au lieu de 3.13.18, indisponible sur le runner. Écart accepté par Firas le 29 novembre 2026.
- **Empreinte de `src/` sous Windows** différente de Linux (`c5497c7b…`), par les seules fins de ligne CRLF du checkout. `.gitattributes` n'a pas été élargi : c'est une décision distincte, non prise.
- **Dette de A4.2** (Q-A42-8) : les 5 défauts de A2 sur `connectivity.py` ne sont pas au catalogue (textes perdus) ; aucun défaut dans `covalent_geometry.yaml` (étape C).
- **Défaut 39 de `validation/module03_mutations.py`**, périmé depuis l'étape C : connu, non corrigé, relève du module 3.
- **Code compilé de gemmi** : une exception levée dans le code C++ de gemmi n'est visible que par la frame Python appelante. C'est une limite de la règle de classement des défauts injectés.
- **`not_assessable` n'est pas branché sur `checks.levels.audit`** : hors du périmètre de A3 (Q-A3-7), à reprendre avec le module 4.
- **`mypy` en local** : le stub de numpy installé dans l'environnement de développement échoue sous `--python-version 3.11`. La vérification locale se fait avec 3.12 ; la CI n'est pas concernée.

## 8. Statut final

**TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 11 h 36 UTC, à la revue de la PR #18, au titre de la règle Q-A5-11 (validation A5 réussie et approbation de Firas).

Justification :

- les cinq sous-étapes sont fusionnées après la revue de Firas ;
- les défauts injectés sont tous détectés, sous Linux et sous Windows ;
- la validation sur structures réelles reproduit à l'identique une table attendue écrite et approuvée avant le code, modèle par modèle, sans aucun écart et sans aucune modification de `src/` ;
- les limitations sont écrites en section 7, aucune n'est masquée.

Après ce bilan, le travail s'arrête et attend l'instruction de Firas. **L'étape B (bloc `structure_selection` dans `PrepConfig`) n'est pas commencée.**
