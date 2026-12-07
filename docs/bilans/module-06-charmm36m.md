# Bilan de l'étape 6 : adaptateur CHARMM36m

> Bilan établi le 7 décembre 2026 (sous-étape M6.2), sur la branche `m6.2-charmm36m-bilan`, partie de `main` à `3180de6` (fusion de la PR #35, M6.1). Cadrage de M6.2 accepté par Firas le 7 décembre 2026 à 09 h 07 UTC (Q-M6.2-1 à 7). Table attendue de la validation acceptée à 09 h 13 UTC. Méthode imposée par Firas le 27 novembre 2026 : cycle de sept étapes, bilan, puis arrêt.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 7 décembre 2026, revue de la section 9, transmise à 10 h 22 UTC ; Q-M6.2-4). Ce statut ne vaut pas « prêt pour la dynamique moléculaire » : aucun `.psf` n'est produit avant l'étape 7. *Historique : jusqu'à cette revue, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

## Limitations (en tête du bilan, table acceptée par Firas le 7 décembre 2026, complétée de ses remarques du même jour)

| Limitation | Étape qui la lèvera |
|---|---|
| URL du toppar « non fournie » (`url: null`) | message à part de Firas, avec l'URL complète |
| MacKerell, Feig et Brooks 2004 (JACS 126:698), Foloppe 2001 et Reiher 1985 cités, non lus ; masses de classement (`element_from_mass`) non relues | dépôt des PDF si on doit les citer (CMAP : JACS 2004) |
| Pro N-terminale neutre, Tyr déprotonée et Arg neutre : `MissingParameterError` (stream arg0 : piste non chargée) | à décider |
| Pont, cyclisation, modification et peptide d'un seul résidu refusés (`ACED`/`ACPD` non relevés) | 7 ou ultérieure |
| Aucun `.psf` : la complétude des termes (CMAP compris) n'est pas vérifiée ; `CT2` n'a pas de CMAP | 7 |
| Équivalents nommés par convention (ordre des noms), sans pro-R ni pro-S | aucune, convention sans effet sur l'énergie |
| Seul `charmm_modified_tip3p` inscrit, variantes relevées sans être inscrites | sur décision |
| NAMD seul (GROMACS : conversion vérifiée plus tard) | après 7 |
| Campagnes de défauts sous Linux seulement (Q-M6.2-5) | aucune prévue |
| **Pro N-terminale neutre (cas R3)** : le pKa N-ter générique du module 2 (8,0) sous-estime celui de l'amine de Pro (remarque de Firas du 7/12). Le cas, à pH 10, ne sert qu'à atteindre la case vide. Le module 2 n'est pas modifié | à décider (module 2) |
| **Patches non exercés par la validation M6.2** : `CT3`, `ACP`, `PROP`, `NNEU`, `NGNE`, `GLUP`, `LSN` et `CYM` n'apparaissent dans aucun peptide de référence paramétré de `charges.yaml` (`CT3` seulement dans le refus R6). Ils sont couverts par les tests unitaires (boucles sur chaque résidu, état et extrémité de la table) et par la dérivation de `charmm_toppar.py`, pas par la validation | à décider (peptides de référence à ajouter) |
| **Hydrogènes d'amide d'Asn et de Gln (relevé de Firas du 7/12, point bloquant de sa revue)** : la correspondance Asn n'est juste que pour les H posés par le module 5 sur les coordonnées idéales ; une structure importée exigera une attribution par la géométrie réelle (étape 12 ou correction de structure). Dans le CCD, l'H cis à OD1 est HD22 sur les coordonnées idéales (2,45 Å contre 3,09 Å) mais HD21 sur les coordonnées modèles (2,52 Å contre 3,14 Å), comme le `.rtf` ligne 204 : l'inversion Asn de M6.0 repose sur les coordonnées idéales seules. **Même dépendance pour Gln** (vérifiée à sa demande) : l'H cis à OE1 est HE21 sur les coordonnées idéales (2,45 Å contre 3,08 Å) mais HE22 sur les coordonnées modèles (2,46 Å contre 3,17 Å) ; l'identité Gln ne vaut donc, elle aussi, que pour les coordonnées idéales. Relevé et script : document de revue hors dépôt (`etape-06/m6.2/revue/`, section 4) | 12 ou correction de structure |
| **Arg neutre (cas R5)** : pH 14, à 0,2 du pKa de l'arginine (13,8), choisi seulement pour atteindre la case vide. **Ce n'est pas un état physiologique** | — |

---

## 1. Nom et numéro

Étape 6 du plan, **adaptateur CHARMM36m**, en trois sous-étapes :

| Sous-étape | Contenu | Livraison |
|---|---|---|
| M6.0 | relevés sur l'archive `toppar_c36_feb26.tgz`, table attendue, 88 écarts de noms (25 décidés, 63 équivalents) | `/mnt/project-files/etape-06/m6.0/`, arbitrée par Firas le 5/12 à 21 h 54 UTC (Q-M6.0-1 à 10) |
| M6.1 | données, adaptateur, script de dérivation, tests, défauts injectés, revue high | PR #35, fusionnée le 7/12 à 09 h 04 UTC : `3180de6` (parents `d9ff4de`, `dd7584c`), arbre identique à `dd7584c` |
| M6.2 | validation sur les peptides de référence, document de revue, bilan | cette branche |

## 2. Objectif et responsabilités

Traduire un peptide protoné par le module 2 (`ProtonationResult`) dans la nomenclature de CHARMM36m, sans jamais choisir un état ni inventer un nom. L'adaptateur rend un `ParameterSet` sourcé : `RESI` par position, patches nommés (position, raison), correspondance des noms d'atomes par site, charge nette recalculée depuis le `.rtf`, fichiers du toppar cités. Il n'écrit aucun fichier moteur (règle de code 2) : `psfgen` et NAMD viennent à l'étape 7.

## 3. Fonctionnalités développées

- **Toppar versionné** : `top_all36_prot.rtf`, `par_all36m_prot.prm` et `toppar_water_ions.str` de `toppar_c36_feb26` (SHA-256 de l'archive `7d4d21eb…`), copiés octet pour octet (`-text`), SHA-256 contrôlés à chaque chargement, version figée pour la thèse (Q-M6-2).
- **Déclarations sourcées** (`charmm36m.yaml`) : clé PepForge → `RESI`/`PRES`, avec la ligne relue ; sources par fichier ; décisions géométriques (Asn, Gln, `CT2`) ; refus du pont (`DISU`, ligne 1673) ; modèle d'eau.
- **Table dérivée** (`charmm36m_names.yaml`), produite par `validation/charmm_toppar.py` : isomorphisme CCD ↔ CHARMM par la connectivité, équivalents par identité ou ordre des noms, H de charges différentes par la géométrie relue des deux côtés, charge de chaque résidu et extrémité recalculée et comparée au module 2, patches d'état et terminaux disjoints.
- **Adaptateur** `Charmm36mAdapter.parametrize(ProtonationResult)` : états lus et recoupés avec le peptide ; refus nommés (`MissingParameterError`, `UnsupportedFeatureError`, `ChemistryError`, `ConfigurationError`, `ReferenceDataError`) ; aucune exception Python non nommée.
- **Contrat** : `ForceFieldAdapter.parametrize(protonation)` ; `assert_forcefield_contract` exige `net_charge` = charge du module 2.
- **Validation M6.2** : `validation/module06_charmm36m.py` contre `validation/data/module06_charmm36m_expected.yaml`.

## 4. Fichiers créés ou modifiés

M6.1 (PR #35, 18 fichiers) : `.gitattributes`, `CLAUDE.md`, `docs/ARCHITECTURE.md`, `docs/PLAN-CONSTRUCTION.md`, `src/pepforge/forcefields/` (`__init__.py`, `base.py`, `charmm36m.py`, `data/charmm36m.yaml`, `data/charmm36m_names.yaml`, `data/charmm36m/` : 3 fichiers du toppar, `SHA256SUMS`, `provenance.md`), `tests/contracts.py`, `tests/test_charmm36m.py`, `tests/test_interfaces.py`, `validation/charmm_toppar.py`.

M6.2 (cette branche) : `validation/module06_charmm36m.py`, `validation/data/module06_charmm36m_expected.yaml`, `validation/results/module06_charmm36m.yaml`, ce bilan, `docs/PLAN-CONSTRUCTION.md`, `docs/ARCHITECTURE.md`, `CLAUDE.md`. **`src/` inchangé depuis `3180de6`.**

## 5. Tests effectués et résultats

- Suite complète sur `dd7584c` (CI de la PR #35, 5/5) : Linux 2 181 réussis et 4 sautés (Python 3.11, 3.12, 3.13), Windows 2 176 réussis et 9 sautés (3.11, 3.13). `tests/test_charmm36m.py` : 70 tests.
- **Défauts injectés M6.1** (copie isolée, Python 3.13.18, pytest 9.1.1, PyYAML 6.0.3, tête `725ef19`) : 74 défauts, **67 tués par une assertion, 6 arrêtés par une garde nommée** (A29, A33, A34, A42, A43, D04), **1 équivalent** (A40 : la garde de charge A39 rend sans effet la copie de la charge du module 2 ; accepté par Firas le 6/12). A37, V11 et D02, arrêtés par une garde au premier passage, sont tués par l'assertion de message des nouveaux tests (accepté par Firas le 7/12). Résultats hors dépôt (Q-M6.2-5) : `/mnt/project-files/etape-06/m6.1/defauts/resultats_m61.json` (SHA-256 `dd2ab88a66e9bfd5e230e19aea2b562b4c870877da32c9923129e569f427197a`), `journal_m61.log` (`ed115b2af2a5ef0c5cac8a752dc6ffd37fb3674a2d93958f82b217ded46c5534`), rapport `rapport-campagne-M6.1.md`. Le commit `dd7584c` ne change que le docstring de V18 : pas de nouvelle campagne (décision de Firas du 7/12).
- **Mécanisme `_error`** des tests de garde : gardé dans tous les tests de garde, le type exact de l'exception faisant partie du contrat de chaque garde (décision de Firas du 7/12).
- **Défauts injectés M6.2** (validation, Q-M6.2-5) : 16 défauts sur une copie isolée (10 dans l'adaptateur, 4 dans les données, 2 dans le lecteur du `.rtf` du script), **16 détectés** par un contrôle nommé en échec, aucun survivant, aucune trace. D02 (RESI de `his_epsilon` remplacé par HSD dans la table dérivée) est arrêté par la garde nommée de cohérence des atomes de l'adaptateur, que la validation rapporte en échec du cas 8. Résultats hors dépôt : `/mnt/project-files/etape-06/m6.2/defauts/resultats_m62.json` (SHA-256 `2571318388df9fbc748a091b4413793f22df3e3b17f7b0558276981085fed381`), campagne relancée après les corrections de la revue high du script, script `defauts_m62.py`.

## 6. Validation scientifique et références

### 6.1 Peptides de référence (Q-M6.2-1 et 2)

Les peptides de référence sont ceux de `tests/reference/charges.yaml` (module 2), charges calculées à la main. `validation/module06_charmm36m.py` les protone par le module 2, les paramètre par l'adaptateur et les compare à la table attendue : **125 contrôles, 125 réussis** (`validation/results/module06_charmm36m.yaml`, commit `966fa71`, Python 3.13.18, PyYAML 6.0.3).

- **11 cas paramétrés** : états du module 2 = états à la main ; `RESI` par position ; patches (nom, position, raison) ; `net_charge` = charge à la main = somme des charges relue dans le `.rtf` par un lecteur indépendant de l'adaptateur et de la table dérivée ; aucun paramètre manquant ; trois fichiers du toppar cités ; `assert_forcefield_contract` passe.
- **6 refus attendus**, jamais comptés comme peptides paramétrés, chacun du type exact attendu et nommé : H-CGC-OH avec pont (`UnsupportedFeatureError`, `DISU`) ; Ac-GHG-NH2 à pH 7,4 sans tautomère (`ChemistryError` du module 2) ; Pro N-terminale neutre, Tyr déprotonée, Arg neutre (`MissingParameterError`, fichier et version nommés) ; peptide d'un seul résidu (`UnsupportedFeatureError`, « do NOT use to create dipeptides, see ACED »).
- **Refus à l'adaptateur** : les états du module 2 avant le refus et sa charge sont aussi comparés à la table (raisonnement de la section 2 de la table attendue).
- **Cohérence** : chaque charge de la table est celle de `charges.yaml` ; le refus du module 2 est celui de `charges.yaml` (séquence, pH et type d'exception) ; chacun des 12 peptides acceptés de `charges.yaml` est couvert une fois, et seulement eux ; pour chaque position, les patches sommés dans le `.rtf` sont ceux que l'adaptateur a appliqués ; les lignes des 19 entrées du toppar utilisées sont celles du `.rtf`.

### 6.2 Levée des mentions « à relire » de `charges.yaml`

Relecture de Firas du 7 décembre 2026 (09 h 13 UTC), sur la table attendue :
1. Ac-RGDS-NH2 et H-RGDS-OH : états et charges validés (0 et 0). La mention « à relire » de `charges.yaml` est **levée pour ces deux peptides** par cette relecture.
2. N-ter à 0,7992 (H-GGG-OH, H-CG-OH, H-RGDS-OH) : forme protonée validée.
3. Ac-GHG-NH2 à pH 7,4 : His à 0,9 du pKa, tautomère `his_epsilon` imposé, validé.
4. R5 : pH 14 accepté, seulement pour atteindre la case vide.

`charges.yaml` **n'est pas modifié en M6.2** (consigne de Firas). **Proposition**, pour plus tard et dans une modification séparée : remplacer, dans l'en-tête et les raisonnements de `charges.yaml`, les mentions « à relire » levées par « relu par Firas le 7 décembre 2026 (M6.2) ».

### 6.3 Critères d'acceptation de l'étape 6

| Critère | Preuve |
|---|---|
| `assert_forcefield_contract` passe sur tous les peptides de référence, avec le `ProtonationResult` du module 2 ; un test échoue si la protonation est ignorée | validation : 11 des 12 peptides acceptés de `charges.yaml` ; le 12e, H-CGC-OH avec son pont, est refusé par son nom (`DISU`, étape 7 ou ultérieure) et ne passe donc pas le contrat ; `test_contract` ; `_ProtonationBlindForceField` (`tests/test_interfaces.py`) |
| `amide` et `n_methylamide` donnent deux patches distincts (`CT2`, `CT3`), jugés par leurs atomes lourds | `test_amide_and_n_methylamide_are_distinct_patches_by_their_atoms` ; isomorphisme de `charmm_toppar.py` sur chaque résidu |
| Résidu, état ou extrémité absents : `MissingParameterError` nommée, sans repli | refus R3 à R5 de la validation ; tests des cases vides, de HYP et d'un état inconnu |
| Modèle d'eau non inscrit : `ConfigurationError` ; seul le TIP3P modifié de CHARMM est inscrit et sourcé | `test_only_charmm_modified_tip3p_is_inscribed`, `test_tip3p_values_are_those_read_in_the_stream` |

### 6.4 Références

Lues : Huang et al. 2017 (manuscrit d'auteur PMC), Best et al. 2012, MacKerell et al. 1998, MacKerell, Feig et Brooks 2004 (J. Comput. Chem. 25:1400), Jorgensen et al. 1983 (tableau I). Citées, non lues : MacKerell, Feig et Brooks 2004 (JACS 126:698, cité par le toppar, non déposé), Foloppe et al. 2001 (`CYM`), Reiher 1985 (TIP3P modifié). Le JCC 2004 reste référencé.

**Dates des références dans le toppar** (relevé de Firas du 7/12, vérifié sur les fichiers versionnés) :
- Best et al. : `top_all36_prot.rtf` (ligne 15) donne « JCTC, 8: 3257-3273, 2013 », alors que `par_all36m_prot.prm` (lignes 19-20) et la publication donnent 2012. C'est une coquille du toppar ; la référence est citée 2012.
- Huang et al. : `par_all36m_prot.prm` (ligne 13) donne « Nature Methods, 14:71-73, 2016 », date de la parution en ligne ; la référence est citée 2017 (volume 14).

## 7. Problèmes connus et limitations

Voir la table en tête. Faits relevés pour l'étape 7, non jugés ici : `CT2` (comme `CTER`) ne porte aucune ligne CMAP, alors que le CMAP de chaque `RESI` exige `+N` ; à vérifier sur le `.psf` produit.

## 8. Statut final

**Statut : TERMINÉ ET VALIDÉ, avec limitations**, accepté par Firas le 7 décembre 2026 (section 9). Il porte sur la traduction en nomenclature CHARMM36m et sa concordance avec les sources, pas sur la préparation d'une simulation : sans valeur de « prêt pour la dynamique moléculaire ». *Historique : statut en vigueur jusqu'à sa revue, TERMINÉ MAIS NON VALIDÉ.*

## 9. Revue de Firas (correspondances de nomenclature et citations)

Document de revue hors dépôt : `/mnt/project-files/etape-06/m6.2/revue/revue-M6.2.md` (rapprochement avec les 88 écarts de M6.0, correspondances finales, extrémités, décisions géométriques, entrées et lignes du toppar, citations par fichier). Revue de Firas, reçue le 7 décembre 2026 (10 h 22 UTC), reprise mot pour mot, ni écrite ni complétée par Claude. Firas a confirmé à 10 h 24 UTC accepter les quatre points et le statut sans réserve, et demandé de retirer les alternatives vides du formulaire (« / réserve : ___ » et « / statut refusé : ___ ») pour n'inscrire que les options acceptées :

> Revue de Firas, 7 décembre 2026 :
>
> 1. Rapprochement avec M6.0 (88 écarts, aucune contradiction, 19 noms non couverts expliqués par la décision Asn et les patches ASPP, GLUP et LSN) : relu, accepté.
> 2. Correspondances des résidus et des extrémités (sections 2 et 3 du document de revue) : relues, acceptées.
> 3. Asn/Gln : relevé vérifié par moi sur ASN.cif, Gln mesuré à ma demande. Dans le CCD, l'H cis à l'oxygène ne porte pas le même nom dans les coordonnées idéales et modèles. La correspondance est juste pour les H posés par le module 5 sur les coordonnées idéales, et la limitation pour les structures importées est acceptée.
> 4. Lignes du toppar et citations (coquilles Best 2013, .rtf ligne 15, et Huang 2016, .prm ligne 13, notées) : relues, acceptées.
> Conclusion : statut accepté, TERMINÉ ET VALIDÉ, avec limitations, sans valeur de « prêt pour la dynamique moléculaire ».
