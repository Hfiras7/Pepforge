# Bilan du module 4 : contrôles qualité (étape 4 du plan)

> Bilan établi le 3 décembre 2026 (sous-étape M4.4), sur la branche partie de `main` à `e3d70fc` (fusion de M4.3, PR #25). Méthode imposée par Firas le 27 novembre 2026 : cycle de sept étapes, bilan, arrêt et attente de son instruction.

**Statut : TERMINÉ ET VALIDÉ, avec limitations.** Approuvé par Firas le 3 décembre 2026 à 17 h 17 UTC (revue de la PR #26 : « Module 4 : TERMINÉ ET VALIDÉ, avec limitations »). Proposé le même jour (Q-M44-4, 13 h 46 UTC). Firas a accepté à cette revue les limitations en tête du bilan, la sélection jugée malgré un refus d'extraction, 1AS5 sauté et nommé hors réseau, et l'écart de transcription signalé (1AS5, 25 centres). Ponts disulfure : à pH 9, avec le pKa de Cys de 8,6 (Grimsley *et al.* 2009), la charge est cohérente ; vérification close par Firas.

## Limitations (en tête du bilan, Q-M44-4)

| Limitation | Statut aujourd'hui | Étape qui la lèvera |
|---|---|---|
| **Coordonnée aberrante** (atome à l'origine, deux atomes au même endroit ; ancienne partie de `structure.geometry`, ARCHITECTURE 18.2 point 7) : aucun contrôle, aucun seuil sans source (Q-M42b-7) | aucun résultat : rien n'est contrôlé ni annoncé comme contrôlé ; le point reste ouvert au plan | étape pas encore fixée (seuil à définir avec une source) |
| **Planéité** d'un centre chiral : la chiralité est jugée sur le signe seul du volume orienté, sans borne de planéité (Q-M42b-5) ; un volume nul est déjà `NOT_VERIFIED` | `PASS` ou `FAIL` sur le signe ; borne « à déterminer (aucune source vérifiée) » écrite dans les détails | étape pas encore fixée |
| **HYP et MSE de bout en bout** : les chaînes qui les contiennent sont refusées par l'extraction (bibliothèque) ; atomes et chiralité ne sont vérifiés que par les fonctions pures (1G1Z, 1AS5) ; leurs jonctions restent `not_assessable` | `NOT_VERIFIED` (jonctions, niveaux 0 et 1 ; `FAIL` au niveau ≥ 2 sans décision explicite) ; contrôles de bout en bout non exécutés | étape qui étendra la bibliothèque aux résidus modifiés, pas encore fixée au plan |
| **Extrémité non observée** (`unobserved`) : aucune étape ne fixe encore son état chimique | `FAIL` « non calculable » sans numéro d'étape (face attendue de `script.atom_count`, `script.net_charge`, `script.termini`) ; `structure.terminal_caps` `NOT_VERIFIED` | étape pas encore fixée |
| Hydrogènes et chevauchements intrachaîne | `NOT_VERIFIED` : le niveau 0 n'est jamais atteint avant l'étape 5 (comportement attendu, dit par le message du verdict) | 5 |
| Face produite des contrôles de fin de script et des `inventory.*` | `FAIL` « pas encore implémenté dans PepForge (7) » | 7 |
| Chevauchements à l'interface peptide–récepteur | `FAIL` « pas encore implémenté (12) » pour un complexe ; `NOT_APPLICABLE` pour un peptide libre | 12 |
| **Plusieurs peptides** (complexe, chaîne scindée) : un résultat par peptide pour un même contrôle d'étape ; l'audit commun les rend `FAIL` « incohérent » (échec fermé, jamais un réussi), et `run_stage` refuse désormais une étape déjà exécutée dans le même contexte au lieu de remplacer ses résultats en silence (revue de code de M4.4) | `FAIL` « incohérent » à l'audit d'un complexe ; fusion par chaîne (par chaîne puis au total, comme les `script.*`) à concevoir | 12 |
| Résidu aza-β³ (hors CCD), modification, cyclisation | `FAIL` « non calculable (11) » nommant les éléments en cause ; jonction aza-β³ jugeable en 11D | 11 (11D pour les jonctions) |

---

## 1. Nom et numéro

**Module 4 (étape 4 du plan) : contrôles qualité de structure, face attendue des contrôles de fin de script, catalogue complet du niveau 0.**

Découpage décidé par Firas le 2 décembre 2026 (Q-M4-9), chaque sous-étape autorisée et revue séparément :

| Sous-étape | Contenu | PR | Commit de fusion |
|---|---|---|---|
| M4.0 | Sources, entrées du CCD, table attendue, hors dépôt ; acceptée le 2 décembre 2026 (14 h 55 UTC) | — | — |
| M4.1 | Socle : `NOT_VERIFIED`, poids selon le niveau, face attendue obligatoire, `structure.junction_assessment` | #22 | `a21e728` |
| M4.2a | Voie d'entrée, `NOT_APPLICABLE`, verdict d'un niveau | #23 | `c2969fd` |
| M4.2b | CCD versionné, cinq contrôles de structure, axe objectif | #24 | `796e1e5` |
| M4.3 | Face attendue des quatre contrôles de fin de script | #25 | `e3d70fc` |
| M4.4 | Contrôles d'étape au catalogue, sélection jugée malgré un refus d'extraction, validation, ce bilan | à venir | à la fusion |

Modules de `src/` touchés par M4.4 : `checks` (catalogue, `peptide_checks.py`), `pipeline` (`stage.py`, `stages.py`, `structure_checks.py`).

## 2. Objectif et responsabilités

Disposer des contrôles de la section « Structure » de la checklist 04 (`docs/04-checklist-qualite.md`), applicables à n'importe quelle structure, avec la règle de la section 17 : un contrôle non exécuté est un échec, un contrôle sans référence est « non vérifié », jamais réussi. Le catalogue (`checks/levels.py`) dit, pour chaque contrôle, son niveau, ses voies, ses objectifs et sa face attendue ; `audit()` et `level_verdict()` rendent le verdict d'un niveau.

## 3. Fonctionnalités développées

### 3.1 M4.1 à M4.3 (rappel)

Détaillées dans le plan (étape 4) et dans ARCHITECTURE, section 18.9, points 4 à 8 : `Status.NOT_VERIFIED` et `Status.NOT_APPLICABLE` ; poids d'un « non vérifié » selon le niveau, décision explicite `accept_not_assessable` ; voie d'entrée et objectif lus dans la configuration ; verdict « atteint ssi chaque contrôle applicable est `PASS` ou `WARN` » ; CCD versionné (25 CIF) ; `structure.altlocs_resolved`, `structure.missing_heavy_atoms`, `structure.terminal_caps`, `structure.chirality`, `structure.hydrogens`, `structure.clashes_intrachain`, `structure.clashes_interface` ; face attendue de `script.atom_count`, `script.net_charge`, `script.termini`, `script.missing_parameters`.

### 3.2 Contrôles d'étape au catalogue (M4.4, Q-M44-1)

Les dix contrôles d'étape de l'entrée (`peptide.non_empty`, `peptide.termini_declared`, `peptide.links_chemistry`, `peptide.modifications_verifiable`) et de la protonation (`protonation.states_recorded`, `protonation.net_charge`, `protonation.sources`, `protonation.deduced_states_follow_ph`, `protonation.near_pka`, `protonation.imposed_minority`) entrent au catalogue : niveau 0, disponibles, toutes voies et tous objectifs, chacun avec son `checklist_item` et sa face attendue. Leur résultat décide désormais du verdict. Aucun contrôle de PepForge n'est plus hors catalogue ; le mécanisme « hors catalogue » reste pour un identifiant inconnu. Le catalogue compte 40 contrôles (30 au niveau 0), dont 38 aux trois voies.

### 3.3 `inventory.*` en attente de l'étape 7 (Q-M44-2, carte de Firas, 13 h 47 UTC)

La question Q-M44-2 partait d'une prémisse fausse (les `inventory.*` étaient déjà au catalogue, rapportés disponibles). Firas a choisi de les garder, en attente de l'étape 7 : `available=False`, `FAIL` « pas encore implémenté dans PepForge (7) ». Ils seront la face produite des `script.*` ; leur recouvrement se règle à l'étape 7.

### 3.4 Sélection jugée malgré un refus d'extraction (carte de Firas, 13 h 55 UTC)

La concordance des 39 cas de B a montré 12 refus d'extraction après une sélection réussie, pour lesquels `structure.altlocs_resolved` ne produisait aucun résultat alors que M4.0 attendait `PASS`. Firas a choisi de juger la sélection : `StructureInputStage` lève `SelectedExtractionRefusedError` (sous-classe d'`ExtractionRefusedError`, qui porte les atomes sélectionnés et les chaînes ; sérialisable), `run_structure_input` exécute `structure.altlocs_resolved`, l'inscrit au journal (`structure_extraction_refused_check`) et dans les résultats, puis relève le refus tel quel. Les autres contrôles ne sont pas exécutés.

Pour les 6 refus **avant** l'étape (configuration, modèle absent), Firas a choisi d'amender la table M4.0 : aucun résultat, et l'audit du niveau 0 rend `FAIL` « demandé mais non exécuté », la cause restant dans l'exception.

### 3.5 Validation (`validation/module04_checks.py`)

Voir section 6.

## 4. Fichiers créés ou modifiés (M4.4)

| Fichier | Modification |
|---|---|
| `src/pepforge/checks/levels.py` | dix contrôles d'étape au catalogue ; huit `inventory.*` en attente de l'étape 7 ; textes « hors catalogue » mis à jour |
| `src/pepforge/pipeline/stages.py` | `SelectedExtractionRefusedError` |
| `src/pepforge/pipeline/structure_checks.py` | `run_structure_input` juge la sélection avant de relever un refus d'extraction |
| `src/pepforge/pipeline/stage.py` | `run_stage` refuse une étape déjà exécutée dans le même contexte (revue de code) |
| `src/pepforge/checks/peptide_checks.py` | `peptide.non_empty` déclare son item de la checklist, aussi en échec (revue de code) |
| `tests/test_module04_catalogue.py` | nouveau, 18 tests (dont 3 sur les constats de la revue) |
| `tests/test_module04_structure_checks.py` | 3 tests (cas B-3 de 1KV0, contrôle absent, sérialisation) ; préfixes simulés mis à jour |
| `tests/test_levels.py`, `tests/test_module04_applicabilite.py` | exemples adaptés (changement de spécification voulu : `protonation.*` n'est plus hors catalogue) |
| `tests/test_module04_script_expectations.py` | test des ponts disulfure renommé (pH 9, pKa de Cys 8,6 ; demande de Firas) |
| `validation/module04_checks.py`, `validation/data/module04_checks_expected.yaml`, `validation/results/module04_checks.yaml` | nouveaux |
| `docs/ARCHITECTURE.md` (7.8, 18.9 points 5, 7, 8, 9), `docs/PLAN-CONSTRUCTION.md`, `CLAUDE.md`, ce bilan | documentation |

## 5. Tests effectués et résultats

- Suite complète : 1 644 réussis et 4 sautés sous Linux en local (1 623 avant M4.4, plus 21) ; les 4 sautés sont les tests de jonctions réservés à Windows (A4).
- Défauts injectés de M4.4 : **30 sur 30 détectés** (`defauts-M4.4.json`, fichiers de travail du module 4, `m4.4/`) :
  - 20 dans `src/` (catalogue, `SelectedExtractionRefusedError`, `run_structure_input`, puis garde de `run_stage` et item de `peptide.non_empty` après la revue), tous détectés par les tests ; 15 aussi par la validation ; les cinq autres (chaînes de la sélection perdues, `__reduce__` retiré, garde de `run_stage`, item de `peptide.non_empty` dans le résultat et dans la déclaration) par les tests seuls ;
  - 10 dans la table attendue, tous détectés par la validation.
- Défauts des sous-étapes précédentes : M4.1 10/10 (complément), M4.2a 38/38, M4.2b 47 (trois lacunes comblées) puis 9, M4.3 42/42.
- Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 9 constats. Corrigés : plusieurs peptides (important : `run_stage` refuse une étape déjà exécutée dans le contexte au lieu d'en remplacer les résultats en silence ; l'audit commun de deux peptides reste un échec fermé, limitation en tête), item de `peptide.non_empty`, audit des résultats réellement produits pour les cas sans résultat, exceptions inattendues de la validation rapportées en échec nommé, arbre de travail modifié dans la provenance, atomes lourds de la chaîne A seulement (sans D), nom d'un test. Justifiés sans changement de code : décision `accept_not_assessable` sans objet après la sélection (exception délibérée, section 7), `inventory.*` produits par `compare` (commentaire du catalogue).
- CI et agent `verificateur` : rapportés dans la PR de M4.4.

## 6. Validation scientifique et références

### 6.1 Table attendue écrite avant le code

`validation/data/module04_checks_expected.yaml`, transcrite avant la première exécution, chaque entrée avec sa source : B0 (étape B, empreinte de la table vérifiée), M4.0 mesuré (gemmi 0.7.5, Python 3.13.18), M4.0 règle, cartes de Firas du 3 décembre 2026, A5 (jonctions de 1G1Z), M4.2b (HYP), M4.3, M4.4.

### 6.2 Fichiers

Versionnés (empreinte du contenu décompressé vérifiée avant usage) : 1G1Z, 1KV0, 1NLS, 1ORC, 6WQA, 7DDO, 4ZHL, `capped_peptide` et `capped_l_peptide` (PDB et mmCIF). Par le réseau, seul 1AS5 (suite de tests de Biopython 1.88, Q-M44-3) ; 2XHE, non versionné, n'est pas repris. Hors réseau, chaque contrôle qui dépend de 1AS5 est sauté et nommé, code de sortie 3, jamais un réussi (vérifié : 240 contrôles réussis, 6 sautés nommés).

### 6.3 Résultats (3 décembre 2026, Python 3.13.18, gemmi 0.7.5)

**248 contrôles, aucun échec.**

| Partie | Résultat |
|---|---|
| Catalogue | 10 contrôles d'étape au niveau 0, toutes voies et objectifs ; 12 en attente de l'étape 7 ; chaque contrôle a sa face attendue |
| 39 cas de B | 21 `PASS` (dont 12 refus d'extraction, sélection jugée), 4 `FAIL` « altloc ouvert », 8 `FAIL` « non exécuté » (mélange, étiquette absente, empreinte), 6 sans résultat avec audit « demandé mais non exécuté » ; P-1a à P-1d : `structure.chirality` `FAIL` (Cα D involontaires de `capped_peptide`) ; C-4 : même jugement après relecture YAML |
| Atomes lourds manquants | 1ORC A (LYS21) et 6WQA A (28 résidus) en échec ; 13 autres fichiers ou conformations réussis |
| Chiralité | 1 549 centres conformes de M4.0 retrouvés (2 145 moins les 596 de 2XHE, non versionné), plus 8 centres de HYP (1G1Z : 2 ; 1AS5 : 6) ; `capped_peptide` en échec (CYS2:CA ; ALA1:CA et CYS2:CA en conformation B) |
| Groupes terminaux | NH2 de 1G1Z et de 1AS5 conformes par atomes lourds et liaison |
| Jonctions de 1G1Z | A:LYS5–A:HYP6 et A:HYP6–A:TYR7 non vérifiées aux niveaux 0 et 1, en échec au niveau 2 sans décision, non vérifiées avec décision (statut inchangé) |
| Bout en bout, `capped_l_peptide` (PDB et mmCIF, pH 7,4, peptide libre) | 15 contrôles réussis, 2 non vérifiés (hydrogènes, chevauchements), 1 non applicable (interface), 12 en attente de l'étape 7 ; niveau 0 non atteint, audit bloqué ; face attendue : 34 atomes lourds (= atomes lus dans le fichier), charge +0, ACE et NH2 par atomes lourds, aucun paramètre manquant |

### 6.4 Écart entre la première exécution et la transcription

Un seul, une **erreur de transcription**, corrigée et signalée : 1AS5, 25 centres conformes attendus et non 19. M4.0 mesurait sans HYP (19 centres standards) ; les trois HYP de 1AS5 (HYP2, HYP3, HYP14) ajoutent 2 centres chacun depuis M4.2b, le même ajustement que pour 1G1Z. Mesuré séparément : 19 centres hors HYP et 6 de HYP, tous conformes. Aucun défaut de `src/`.

### 6.5 Validations existantes inchangées

Module 3 (157/157), étape C (339/339), étape A (252/252), étape B (149/149) : mêmes verdicts ; catalogue A4 synchronisé (111) ; table du CCD conforme aux 25 CIF.

### 6.6 Références

- Chemical Component Dictionary de la wwPDB, 25 composants versionnés (`src/pepforge/residues/data/ccd/`, provenance et SHA-256).
- Grimsley, Scholtz et Pace (2009), *Protein Science* 18, 247–251, DOI 10.1002/pro.19 : pKa du module 2 (Cys 8,6).
- Chen et al. (2010), *Acta Cryst.* D66, 12–21, DOI 10.1107/S0907444909042073 : borne de chevauchement (> 0,4 Å), appliquée à l'étape 5.
- Engh et Huber (2001), *International Tables for Crystallography*, vol. F, tableau 18.3.2.3 : géométrie de jonction (étape A).

## 7. Problèmes connus et limitations

Voir le tableau en tête du bilan. En outre :

- `structure.altlocs_resolved` sur une liste de chaînes vide rendrait `PASS` ; le cas ne se produit pas (la sélection exige au moins une chaîne), et le défaut « chaînes perdues » est détecté par les tests.
- La validation ne lit que le modèle 1 des ensembles RMN (1G1Z, 1AS5), comme le module 3.
- Une décision `accept_not_assessable` sans objet lève une `ConfigurationError` **après** une sélection réussie : comme pour tout refus de configuration, `structure.altlocs_resolved` n'a alors aucun résultat et l'audit le rend « demandé mais non exécuté » (exception délibérée, constat de la revue de code).
- `checks.inventory.compare` produit déjà les identifiants `inventory.*` ; il ne doit pas alimenter l'audit avant l'étape 7 (commentaire du catalogue).

## 8. Statut final

**TERMINÉ ET VALIDÉ, avec limitations.** Approuvé par Firas le 3 décembre 2026 à 17 h 17 UTC (revue de la PR #26 : « Module 4 : TERMINÉ ET VALIDÉ, avec limitations »).
