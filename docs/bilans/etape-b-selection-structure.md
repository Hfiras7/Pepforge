# Bilan de l'étape B : sélection dans une structure importée (`structure_selection`)

> Complément du module 3 ([PLAN-CONSTRUCTION.md](../PLAN-CONSTRUCTION.md), « Étape B »). Bilan établi le 1er décembre 2026 (sous-étape B3), sur la branche partie de `main` à `e847846` (fusion de B2, PR #20). Ordre des compléments fixé par Firas le 27 novembre 2026 : C, A, puis B (ce bilan).

**Statut final : TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 14 h 09 UTC, à la revue de ce bilan (PR #21).

---

## 1. Nom et numéro

**Étape B (complément du module 3) : sélection dans une structure importée, écrite dans `PrepConfig`.**

Sous-étapes, chacune autorisée et revue séparément par Firas :

| Sous-étape | Contenu | PR | Commit de fusion |
|---|---|---|---|
| Cadrage | Q-B1 à Q-B11, accepté le 1er décembre 2026 (12 h 01 UTC) avec trois précisions | — | — |
| B0 | Table attendue de 39 cas, hors dépôt, acceptée le 1er décembre 2026 (12 h 05 UTC) avec cinq précisions | — | — |
| B1 | Bloc `StructureSelection` dans `PrepConfig` | #19 | `156c1c3` |
| B2 | `io/altloc_selection.py`, `StructureInputStage`, révision lue, CLI | #20 | `e847846` |
| B3 | Validation `validation/etape_b_selection.py`, défauts injectés, ce bilan | #21 | à la fusion |

Modules de `src/` touchés : `config` (B1), `core`, `exceptions`, `io`, `pipeline`, `cli` (B2). B3 ne modifie aucun fichier de `src/` ni de `tests/`.

## 2. Objectif et responsabilités

Faire de la sélection dans une structure importée une **décision écrite dans la configuration**, pour qu'une préparation partie d'un fichier PDB ou mmCIF se relance à l'identique depuis le seul YAML (règle de code 8). L'étape reprend les trois points que l'étape A lui a laissés :

- le **modèle** d'un ensemble RMN, choisi par l'utilisateur, jamais par PepForge ;
- l'**altloc non résolu** de 1KV0 chaîne B, choisi explicitement, sans défaut ni occupation comme critère ;
- les **conformations alternatives résolues** : aucune structure ne sort de la sélection avec un altloc ouvert dans une chaîne sélectionnée.

L'étape ne reconstruit rien et ne déplace aucun atome. Elle choisit parmi ce que le fichier contient, et elle le journalise.

## 3. Fonctionnalités développées

### 3.1 Le bloc `structure_selection` (B1)

`StructureSelection` (`config.py`), champ `PrepConfig.structure_selection` :

- `sha256` : empreinte du **contenu décompressé** (décision de Firas du 1er décembre 2026, 13 h 30 UTC) ;
- `revision` : révision lue dans le fichier, ou `undeclared` ;
- `model`, `chains` : toujours déclarés, jamais devinés ;
- `decisions` : décisions d'extraction par chaîne, aux formes YAML du module 3 ;
- `altlocs` : choix par résidu (`B:PRO9: A`) ou par chaîne (`B: B`), exclusifs pour une même chaîne ;
- `mixed_conformations` : mélanges déclarés explicitement, admis seulement entre deux choix par résidu d'étiquettes différentes.

Tout manque apparaît dans `missing_decisions()`. Une clé inconnue ou une valeur invalide lève `ConfigurationError`. Le bloc fait l'aller-retour YAML sans perte.

### 3.2 Le filtre d'altlocs (B2, `io/altloc_selection.py`)

Le filtre est placé dans un nouveau module, sans toucher aux cinq fichiers de l'étape A (consigne de Firas, 12 h 38 UTC). Il produit des refus nommés (`SelectionRefusedError`) :

- **altloc non résolu**, avec tous les résidus nommés ;
- **étiquette absente**, sans aucun repli, même pour un seul résidu ;
- **mélange non déclaré** de conformations sur une jonction ;
- **décision sans objet** ;
- **microhétérogénéité**.

Sur les atomes retenus, l'étiquette est effacée, et l'étiquette d'origine et l'occupation passent dans la provenance. Les altlocs des chaînes non sélectionnées restent intacts.

### 3.3 L'étape `StructureInputStage` (B2, `pipeline/stages.py`)

Ordre d'exécution :

1. bloc complet ;
2. SHA-256 du contenu décompressé. L'empreinte d'un `.gz` n'est que journalisée (`received_sha256`). Un refus dit si la révision est inchangée, a changé ou n'est pas déclarée ;
3. modèle déclaré ;
4. révision ;
5. statut des jonctions avant la sélection, au journal ;
6. filtre d'altlocs ;
7. extraction existante, avec les décisions par chaîne.

### 3.4 CLI (B2)

`pepforge inspect` reçoit `--altloc`, `--mixed`, `--write-selection` et `--selection` : la CLI et le YAML donnent le même résultat. Sans ces options, `inspect` garde son comportement du module 3.

### 3.5 Validation sur la table B0 (B3)

`validation/etape_b_selection.py` passe chacun des 39 cas de B0 par `StructureInputStage`, ou par la configuration pour les cas C-1 à C-4. Il compare le résultat à `validation/data/etape_b_selection_expected.yaml`, la transcription de B0 versionnée avant la première exécution (commit `294a01a`). Les 25 cas marqués « règle » ou « mesuré + règle » sont **obtenus par le code de B2** : aucun refus n'est recopié dans le script.

## 4. Fichiers créés ou modifiés

| Sous-étape | Fichiers |
|---|---|
| B1 | `src/pepforge/config.py`, `tests/test_structure_selection.py`, `validation/etape_a_junctions.py` (contrôle restreint aux fichiers de l'étape A), plan, bilan de l'étape A |
| B2 | `src/pepforge/io/altloc_selection.py` (nouveau), `io/structure_formats.py`, `io/structure.py`, `io/retrieval.py`, `core/structure.py`, `exceptions.py`, `pipeline/stages.py`, `cli/main.py`, `tests/test_structure_input.py`, `ARCHITECTURE.md` (5.7, 5.11, 5.12), plan, `CLAUDE.md`, bilan de l'étape A (6.3) |
| B3 | `validation/etape_b_selection.py` (nouveau), `validation/data/etape_b_selection_expected.yaml` (nouveau), `validation/results/etape_b_selection.yaml` (nouveau), ce bilan, `ARCHITECTURE.md` (7.7), plan, `CLAUDE.md` |

## 5. Tests effectués et résultats

- **Tests unitaires** : 24 tests pour B1 (`tests/test_structure_selection.py`) et 41 pour B2 (`tests/test_structure_input.py`). La suite complète passe, avec 1 433 tests et 4 sautés sous Linux. La CI est à 5/5 sur `58f0b57` : ubuntu 1 433 tests et 4 sautés, windows 1 428 tests et 9 sautés. `ruff` et `mypy --strict` sont propres.
- **Défauts injectés dans le code** : 11 sur 11 détectés pour B1 et 21 sur 21 pour B2, par les tests unitaires.
- **Défauts injectés contre la validation de B3** : 15 défauts ont été appliqués à `src/`, puis restaurés avec vérification par SHA-256. Script et résultats hors dépôt : `/mnt/project-files/etape-b/b3/defauts_b3.py`, `defauts_b3.json`.

  | N° | Défaut | Validation B3 |
  |---|---|---|
  | D1 | altloc non résolu accepté | détecté (9 contrôles) |
  | D2 | mélange non déclaré accepté | détecté (2) |
  | D3 | choix par la plus forte occupation quand rien n'est choisi | détecté (9) |
  | D4 | SHA-256 du `.gz` au lieu du contenu | détecté (79) |
  | D5 | chaîne non sélectionnée filtrée | détecté (5) |
  | D6 | repli sur l'étiquette `A` quand l'étiquette demandée manque | détecté (6) |
  | D7 | étiquette non effacée | détecté (6) |
  | D8 | occupation perdue dans la provenance | détecté (4) |
  | D9 | premier modèle pris par défaut | détecté (5) |
  | D10 | révision déclarée ignorée | **non détecté** |
  | D11 | refus d'empreinte muet sur la révision | détecté (2) |
  | D12 | empreinte du contenu = octets reçus | détecté (79) |
  | D13 | décision sans objet ignorée | **non détecté** |
  | D14 | statut d'avant la sélection non inscrit | détecté (3) |
  | D15 | révision PDB : la première `REVDAT` lue l'emporte | détecté (9) |

  **D10 et D13 ne sont pas détectés par la validation**, parce que la table B0 ne contient aucun cas qui les exerce : pas de révision fausse avec un fichier inchangé, pas de décision sans objet. Ils sont détectés par les tests unitaires, vérifié le 1er décembre 2026 en réappliquant les mêmes modifications (script `/mnt/project-files/etape-b/b3/defauts_b3_tests_unitaires.py`) :
  - D10 fait échouer `test_a_wrong_declared_revision_with_the_same_file_is_refused` ;
  - les deux variantes de D13 font échouer `test_decisions_without_object_are_refused`.

  Les cinq défauts minimaux demandés par Firas (D1, D2, D3, D4, D5) sont tous détectés par la validation.
- **Contre-épreuves de l'exclusion de W-2** : retirer une distance de la liste fait échouer « W-2 : identique à W-1 ». Ajouter une jonction sans atome à altloc (A:SER67–A:THR68) fait échouer son contrôle d'exclusion.

## 6. Validation scientifique et références

### 6.1 Table attendue écrite avant le code

B0 a été mesurée hors dépôt, avec le code de `main` et un filtre simulé (`sim.py`). Elle a été présentée et acceptée par Firas avant B1. Sa transcription a été versionnée avant la première exécution de la validation (`294a01a`). La colonne Source distingue trois cas :

- **mesuré** : obtenu par la simulation ;
- **règle** : écrit d'après le cadrage et obtenu en B3 par le code réel ;
- **mesuré + règle**.

### 6.2 Fichiers

Les fichiers sont les suivants. L'empreinte SHA-256 de leur contenu décompressé est vérifiée avant usage, et chaque révision est inscrite :

- 1KV0 en mmCIF et en PDB, 1G1Z en mmCIF, 7DDO en PDB et 6WQA en mmCIF, tous versionnés ;
- 1AS5 (copie Biopython 1.88, révision non déclarée), téléchargé ;
- `capped_peptide` en mmCIF et en PDB, fichier synthétique.

La provenance complète est dans `validation/results/etape_b_selection.yaml`.

### 6.3 Résultats

Le 1er décembre 2026, sous Python 3.13.18 avec gemmi 0.7.5, la validation donne **149 contrôles, aucun échec**. Les 39 cas sont tous obtenus.

- **1KV0 B** :
  - avec la conformation B, PRO9–HIS10 devient `normal` ;
  - avec la conformation A, elle devient `atypical`, et reste bloquante ;
  - sans choix, la sélection est refusée et les quatre résidus non résolus sont nommés.

  Le statut d'avant la sélection (`ambiguous_conformations`) reste au journal dans les trois cas.
- **Modèles RMN** (1G1Z, 1AS5) : les jonctions bloquantes du modèle choisi sont celles de la table A5. Les refus des cas sans modèle ou avec un modèle inexistant sont obtenus par le code.
- **PDB contre mmCIF** (B-9a, B-9b, P-1c, P-1d) : le résultat est identique, texte des refus compris, nom du fichier mis à part.
- **Aller-retour YAML** (C-4) : B-2, P-1a et M-3 rejoués depuis le seul bloc écrit donnent le même résultat.

### 6.4 Écarts entre la première exécution et la transcription

Trois écarts sont apparus à la première exécution. Ils ont été présentés à Firas avant toute modification de la table. Il a choisi de corriger la transcription (1er décembre 2026, 13 h 49 UTC), avec deux nuances (13 h 51 UTC) :

- **B-5, erreur de recopie.** La transcription avait omis la cause `possible_bond_undeclared`, pourtant mesurée par la simulation de B0 (`sim.json`). Il s'agit du contact PRO9:CA–HIS10:N à 1,78 Å, entre deux conformations qui n'ont jamais coexisté. La cause est rétablie.
- **B-6, fait nouveau, et non erreur de recopie.** La simulation de B0 n'avait jamais calculé les contacts covalents de ce cas. Le code de B2 mesure PRO9:O–HIS10:N à **0,96 Å** et donne `possible_bond_undeclared`. Ce contact non physique vient d'un mélange de conformations déclaré ; il confirme qu'un mélange se paie, et le refus de l'extraction est le comportement voulu.
- **W-2, distances.** B0 donnait W-2 (6WQA A, conformation B) « identique à W-1 » (conformation A). La comparaison reste complète : issue, texte des refus, statuts de toutes les jonctions, constatations, causes, atomes retenus. Seules sont exclues **neuf distances C–N, nommées dans la table**, qui impliquent un atome à altloc (C du premier résidu ou N du second) et qui diffèrent entre A et B : GLY5–SER6, CYS28–TRP29, TRP29–ALA30, PHE79–ILE80, ILE80–ALA81, LYS153–ASN154, ASN154–HIS155, HIS278–THR279 et THR279–ASN280. La validation vérifie pour chacune la présence d'un atome à altloc dans le fichier d'origine. SER6–SER7 et SER7–VAL8 impliquent aussi des atomes à altloc, mais leurs distances ne changent pas, et elles restent comparées. Toute autre différence fait échouer le cas.

### 6.5 Validations existantes inchangées

Les trois validations ont été relancées sur `294a01a`, avec `src/` identique à `e847846` :

| Validation | Résultat |
|---|---|
| Module 3 | 157/157 |
| Étape C | 339/339 |
| Étape A | 252/252 |

Les fichiers de résultats ne différaient que par le commit et des chemins temporaires. Le catalogue des défauts injectés de l'étape A reste synchronisé.

### 6.6 Références

- Formats : PDBx/mmCIF, catégorie `_pdbx_audit_revision_history` ; format PDB v3.3, enregistrement `REVDAT`.
- Structures : PDB 1KV0, 1G1Z, 1AS5, 6WQA, 7DDO.
- Statuts géométriques : ceux de l'étape A ([bilan](etape-a-geometrie-jonctions.md)), sans nouvelle référence.

## 7. Problèmes connus et limitations

### 7.1 Changements de comportement et du plan

- **P-2.** Par l'étape B, une chaîne sélectionnée qui garde un altloc ouvert est refusée, même quand l'extraction directe l'accepte. C'est le cas de `capped_peptide`, chaîne A, où ALA1 porte un CB en A (0,6) et en B (0,4). La cause est la décision Q-B7 : la propriété « conformations alternatives résolues » porte sur toute la sortie de la sélection, chaînes latérales comprises. `extract_peptides` n'est pas modifié, et `inspect` sans option de sélection garde son comportement. Ce changement est documenté dans `ARCHITECTURE.md`, section 5.7, et le cas P-2 le vérifie (extraction directe acceptée, sélection refusée).
- **Q-B4, changement du plan.** Le choix des conformations alternatives est appliqué dès B2, avant l'extraction, pour que la géométrie de A3 soit jugée sur la conformation retenue. Le `StructureModifier` « résolution des conformations alternatives » de l'étape 5 se réduit à la reconstruction. Le contrôle formel « conformations alternatives résolues » reste à l'étape 4 et devra concorder avec B.

### 7.2 Limitations prévues par le cadrage

1. La sélection du **récepteur** (complexe, cas principal) reste à l'étape 12. B ne traite que les chaînes du peptide.
2. **Un seul modèle par préparation.** Un ensemble RMN complet demande une configuration par modèle (traitement par lots : étape 11E bis).
3. **Aucune recommandation.** Aucun outil ne recommande un modèle ni une conformation. Le rapport montre les faits (occupations, statuts), et le choix revient à l'utilisateur.
4. **La microhétérogénéité reste refusée**, même avec un choix.
5. **Le contrôle formel « conformations alternatives résolues » de l'étape 4 reste à écrire.** B garantit la propriété à la sortie de sa propre étape seulement.

### 7.3 Autres limitations

- **Deux défauts non couverts par la validation.** D10 (révision ignorée) et D13 (décision sans objet ignorée) ne sont détectés que par les tests unitaires, faute de cas dans B0 (section 5).
- **Révision non déclarée** pour 1AS5, 6WQA (copies de Biopython) et les fichiers synthétiques : elle est inscrite `undeclared`. Un refus d'empreinte ne peut alors pas dire si la révision a changé.
- **Réseau.** 1AS5 est téléchargé depuis raw.githubusercontent.com (Biopython 1.88) ; sans réseau, la validation ne s'exécute pas.
- **Validation sous Linux seulement.** Elle n'a été exécutée que sous Linux (Python 3.13.18). Les tests unitaires de B1 et B2 tournent sous Linux et Windows en CI.
- **Mélange de conformations.** Un mélange déclaré peut produire des contacts non physiques, comme les 0,96 Å de B-6. L'extraction les refuse, mais la sélection elle-même ne les juge pas : c'est voulu, puisque la géométrie appartient à l'étape A.

## 8. Statut final

**TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 14 h 09 UTC, à la revue de la PR #21.

Justification :

- B1 et B2 ont été fusionnés après la revue de Firas ;
- les 39 cas de la table B0, écrite et acceptée avant le code, sont tous obtenus, dont les 25 cas marqués « règle » par le code réel ;
- les trois écarts de la première exécution ont été présentés et tranchés par Firas avant toute modification de la table ;
- les défauts injectés sont tous détectés : 13 sur 15 par la validation, et les deux autres par les tests unitaires ;
- les validations du module 3, de l'étape C et de l'étape A sont inchangées ;
- les limitations sont écrites en section 7, et aucune n'est masquée.

Suite facultative, proposée par Firas pour plus tard : ajouter à la validation deux cas qui exercent D10 (révision déclarée fausse, fichier inchangé) et D13 (décision sans objet), pour qu'elle couvre les 15 défauts.

Après ce bilan, le travail s'arrête et attend l'instruction de Firas.
