# Bilan du module 5 : construction 3D, hydrogènes et chevauchements (étape 5 du plan)

> Bilan établi le 5 décembre 2026 (sous-étape M5.4), sur la branche partie de `main` à `ddc0bd9` (fusion de la PR #32, plan : M5.3 terminée). Cadrage de M5.4 accepté par Firas le 5 décembre 2026 à 17 h 12 UTC (Q-M5.4-1 à 6). Méthode imposée par Firas le 27 novembre 2026 : cycle de sept étapes, bilan, arrêt et attente de son instruction.

Validé porte sur les contrôles et leur concordance avec les sources ; 13 cas sur 28 ne sont pas prêts pour une simulation (FAIL ou refusés).

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 7 décembre 2026 après son inspection visuelle, section 9 ; Q-M5.4-2). *Historique : jusqu'à cette inspection, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

## Limitations (en tête du bilan, liste acceptée par Firas le 4 décembre 2026, complétée le 5 décembre)

| Limitation | Effet aujourd'hui | Étape qui la lèvera |
|---|---|---|
| **Pas de rotamères** : chaînes latérales au χ du CCD idéal, groupes tournants (méthyles, OH, NH3+) au dièdre du CCD, sans optimisation | Cause des 6 refus `covalent_contact_possible` en forme étendue (KDEY, GDG, CGC, RGDS ×2, ACTIG) et des `FAIL` de `structure.clashes_intrachain` sur Ac-EEEE-NH2 et Ac-GHG-NH2 (pH 5 et ε) étendus, Ac-KDEY-NH2 et Ac-ACTIG-NH2 en hélice. **Cas ILE4 de `capped_l_peptide`** (fichier de test, chaînes latérales du CCD idéal) : `FAIL` sur A:ILE4:HG22–A:ILE4:HD13, chevauchement 0,47 Å (d 1,87 Å, plus de 4 liaisons), H de deux méthyles placés au dièdre idéal du CCD sans optimisation. Décision de Firas (5 décembre 2026, 17 h 03 UTC) : résultat attendu, pas un défaut du contrôle ; la borne de 0,4 Å ne change pas, la paire n'est pas exclue, le test dédié `test_capped_l_peptide_has_the_known_ile_overlap` est gardé | 5R (rotamères, à cadrer) |
| **Pas de pont disulfure construit** | H-CGC-OH est construit sans pont ; un pont déclaré est refusé (`disulfide_not_built`) | à fixer |
| **Pas de conformation cis-Pro** ; Pro N-terminal libre refusé (`proline_n_terminal_no_phi`) | Pro construit en trans seulement, pucker déclaré | à fixer |
| **Résidu qui précède Pro en hélice** (MacArthur et Thornton 1991, p. 401, fig. 5) | Ac-GPG-NH2 en hélice : `FAIL` en UP (1 paire, GLY1:N–PRO2:CD 0,49 Å) et en DOWN (3 paires, pire GLY1:N–PRO2:HD2 0,70 Å) | 5R |
| **Écart à la figure 2A de Ho et al. 2005** : bornes de fermeture calculées −92,0° et −28,0°, contre environ −90,3° et −30,2° lus sur la figure | Cause non trouvée ; refus fondé sur l'absence de solution seule, jamais sur une borne lue sur la figure | aucune fixée |
| **CA–C–O avant Pro (121,8°)** déduit de la planéité (360 − 117,1 − 121,1) | Garde de somme à 360,0° exécutée mais satisfaite par construction : aucune borne sourcée sur la valeur déduite ; écart rapporté (+1,6°, +0,67 σ, σ = 2,4°, Engh et Huber 2012, colonne Proline) | aucune fixée (source à trouver) |
| **Garde de contact `covalent_contact_possible`** : « règle de construction provisoire, borne à sourcer » (rayons covalents + 0,45 Å de `covalent_geometry.yaml` ; rayons copiés d'ASE 3.30.0 et de RDKit, table de Cordero et al. 2008, article non lu ; 0,45 Å = convention d'Open Babel) | Pré-filtre de construction ; chaque refus rapporte les chevauchements que `clashes_intrachain` aurait trouvés sans la garde | à fixer (lecture de Cordero et al. 2008) |
| « covalent_contact_possible juge les seuls atomes lourds, avant la pose des H (peptide_builder.py l. 344, 494, 532). Des contacts O–H quasi covalents passent donc la garde : Ac-EEEE-NH2 étendu (O–HG3 1,31 Å, sous la borne O–H de 1,42 Å) et Ac-KDEY-NH2 hélice (O–HD1 1,50 Å). Les deux cas sont en FAIL par structure.clashes_intrachain, et aucun n'est compté comme réussi. Extension de la garde aux H et rotamères renvoyés à 5R. » (limitation ajoutée à la demande de Firas, 7 décembre 2026 ; lignes de `main` à `3180de6`) | Ac-EEEE-NH2 étendu et Ac-KDEY-NH2 hélice construits, `FAIL` | 5R |
| **Chevauchements par paires** (r1 + r2 − d, pas une équation des articles) : ni mesure par points ni occlusion OneDotEach (Williams p. 12) ; faces aromatiques non comptées comme accepteurs ; H porté par S classé polaire d'après le code de reduce | Écrit dans chaque résultat de `structure.clashes_intrachain` | à fixer |
| **Chemins /tmp aléatoires** dans `validation/results/etape_c_connectivity.yaml` (deux messages `detail`, `2BEG.pdb` et `2n0n_M1.pdb`) | Le fichier change à chaque relance sans changement réel ; non corrigé (Q-M5.4-4) | à fixer, PR distincte sur demande de Firas |
| **Résidus non construits** (refus nommés) : HYP, MSE, N-méthylés, aza-β³ ; cyclisation, modification, autre liaison, extrémité non chimique | Refus `BuildRefusedError` nommés, jamais une construction approchée | 11 (aza-β³), à fixer pour les autres |
| **Hors de l'étape 5** : correction d'une structure importée (atomes lourds manquants) et mutation | Atome lourd manquant = refus nommé (`structure.missing_heavy_atoms`) ; aucune mutation | 5R (5R-b depuis le 8 décembre 2026, non commencée) |
| **Un seul peptide par préparation** | Complexe peptide–récepteur non construit ni hydrogéné | 12 |
| Hélice de Barlow et Thornton 1988 (−62°, −41°), différente de l'IUPAC (−57°, −47°) ; noms H1, H2, H3 du NH3+ de reduce, pas ceux de la règle 3.3.1 de l'IUPAC ; carboxylate libre construit avec la géométrie de l'acide neutre, C–OXT non jugé | Choix écrits dans les données et le journal | — |

---

## 1. Nom et numéro

**Module 5 (étape 5 du plan) : construction 3D d'un peptide, hydrogènes selon la protonation du module 2, chevauchements intrachaîne.**

Découpage accepté par Firas le 3 décembre 2026 (Q-M5-1 à 9), chaque sous-étape autorisée et revue séparément :

| Sous-étape | Contenu | PR | Commit de fusion |
|---|---|---|---|
| M5.0 | Sources et table attendue des hydrogènes, hors dépôt ; acceptée le 3 décembre 2026 (22 h 17 UTC) | — | — |
| M5.1 | Hydrogènes et extrémités, `structure.hydrogens` | #27 | `8ac7db5` |
| M5.2.0 | Lectures (Engh et Huber 2012, IUPAC 1970, Barlow et Thornton 1988) et table attendue du constructeur, hors dépôt | — | — |
| M5.2.1 | Constructeur 3D (forme étendue, hélice α), sans Pro | #28 | `eac9d96` |
| M5.2.2 | Construction de Pro (Ho et al. 2005, pucker déclaré) | #29 | `ff1bebe` |
| — | Plan : suite de l'étape 5, étape 5R, critère reformulé | #30 | `06e16e6` |
| M5.3 | Chevauchements intrachaîne, `structure.clashes_intrachain` | #31 | `a5cb653` |
| — | Plan : M5.3 terminée | #32 | `ddc0bd9` |
| M5.4 | Validation sur les peptides de référence construits, inspection, ce bilan | à venir | à la fusion |

M5.4 ne modifie pas `src/` (Q-M5.4-5 : toute modification de `src/`, même d'une ligne, aurait arrêté M5.4 pour présenter une campagne de défauts).

## 2. Objectif et responsabilités

Produire une `Structure` à partir d'un `Peptide` protoné, dans une conformation nommée (jamais par défaut), placer les hydrogènes selon l'état de protonation du module 2 (sur une structure construite ou importée), puis juger la structure produite par les contrôles `structure.*` de l'étape 4, dont `structure.hydrogens` et `structure.clashes_intrachain`, qui rendaient `NOT_VERIFIED` avant l'étape 5. La correction d'une structure importée (atomes lourds manquants, mutation) est sortie de l'étape 5 (décision de Firas, 4 décembre 2026, 14 h 03 UTC) : étape 5R.

## 3. Fonctionnalités développées

### 3.1 Hydrogènes (M5.1)

`build.hydrogens.HydrogenPlacer` (`StructureModifier`), `pipeline.HydrogenStage` et `structure.hydrogens`. Convention « noyau » ; direction du CCD versionné, longueur du jeu « noyau » de `residues/data/hydrogens.yaml`, chaque longueur citée de Williams 2018, tableau I, colonne noyau (manuscrit accepté p. 59), avec la provenance d'origine du code de reduce. H amide sur la bissectrice extérieure de C(i−1)–N–Cα, jamais sur Pro, HYP ni un N-méthylé ; NH3+ N-terminal tétraédrique décalé, H1, H2, H3 ; Lys neutre sans HZ3, Arg neutre refusée ; H du fichier retirés puis replacés, écart rapporté par résidu.

### 3.2 Constructeur (M5.2.1 et M5.2.2)

`build.PeptideBuilder(conformation, protonation, proline_puckers=...)` : squelette par coordonnées internes (tableau 18.3.2.3 d'Engh et Huber, éd. 2012, p. 482), conformations `extended` (IUPAC 1970) et `alpha_helix` (Barlow et Thornton 1988), chaînes latérales du CCD idéal, puis `HydrogenPlacer`. Pro : cycle de Ho et al. 2005, pucker UP ou DOWN déclaré par résidu. Refus nommés (`BuildRefusedError.refusal`), garde `covalent_contact_possible` en pré-filtre.

### 3.3 Chevauchements (M5.3)

`build.overlaps.steric_overlaps` et `structure.clashes_intrachain`, jugé par `HydrogenStage` : rayons de Williams 2018, tableau II, colonne noyau ; chevauchement sérieux ≥ 0,4 Å (Word 1999a p. 1718) ; paires à plus de trois liaisons (Word p. 1714), topologie tirée du CCD, des H attendus et des sites ; paire H polaire – accepteur jugée au-delà de 0,6 Å, 0,8 Å pour un pont salin (Word p. 1715). Seuls les atomes du peptide sont jugés ; les autres (eau, ions) sont nommés dans le résultat.

### 3.4 Validation et inspection (M5.4)

Validations relancées sur la tête finale (section 6) ; fichiers d'inspection régénérés depuis `ddc0bd9` (section 9). Aucun code de `src/` ajouté.

## 4. Fichiers créés ou modifiés (M5.4)

- `docs/bilans/module-05-construction-3d.md` (ce bilan, copié dans `/mnt/project-files/bilans/`) ;
- `docs/PLAN-CONSTRUCTION.md` (critères de l'étape 5 cochés avec leur preuve, M5.4), `docs/ARCHITECTURE.md`, `CLAUDE.md` ;
- `validation/results/*.yaml` régénérés sur la tête finale.

Hors dépôt : `/mnt/project-files/module-05/m5.4/` (cadrage, `generer_inspection.py`, dossier `inspection/`). Fichiers de `src/`, `tests/` et `validation/*.py` modifiés par l'étape 5 : voir les PR #27, #28, #29 et #31.

## 5. Tests effectués et résultats

Résultats de la suite sur la tête finale : voir section 6.4. Tests propres à l'étape 5 : `tests/test_hydrogens.py`, `tests/test_hydrogens_data.py`, `tests/test_peptide_builder.py`, `tests/test_proline_builder.py`, `tests/test_overlaps.py`. Contrat : `assert_builder_contract` (`test_peptide_builder.py`).

Défauts injectés (un défaut n'est tué que si un test désigné échoue sur une assertion) :

| Sous-étape | Défauts | Tués | Arrêtés par une garde nommée | Survivants | Exception non nommée |
|---|---|---|---|---|---|
| M5.1 | 41 | 41 | 0 | 0 | 0 |
| M5.2.1 | 54 | 50 | 4 (D15, D18, D25, D45) | 0 | 0 |
| M5.2.2 | 107 | 101 | 6 | 0 | 0 |
| M5.3 | 77 | 77 | 0 | 0 | 0 |

Revue de code `/code-review` high à chaque sous-étape (M5.1 : 8 remarques ; M5.2.2 : 7 remarques, un point ouvert, CA–C–O déduit ; M5.3 : 6 constats, tous corrigés), vérificateur, CI 5/5 avant chaque fusion.

## 6. Validation scientifique et références

### 6.1 Peptides de référence

28 cas : 13 peptides × 2 conformations, plus Ac-GPG-NH2 en hélice UP et DOWN (table `validation/data/module05_overlaps_expected.yaml`, calculée par un code indépendant hors dépôt).

| Résultat de `structure.clashes_intrachain` | Cas |
|---|---|
| `PASS` (15) | H-GGG-OH, Ac-GGG-NH2, Ac-GGG-NHMe (étendus et hélice) ; Ac-EEEE-NH2, H-GDG-OH (pH 2), Ac-GHG-NH2 (pH 5 et ε), H-CGC-OH, Ac-RGDS-NH2, H-RGDS-OH en hélice ; H-CG-OH (étendu et hélice) |
| `FAIL` attendus (7, Q-M5.3-7) | Ac-KDEY-NH2 hélice (6 paires), Ac-EEEE-NH2 étendu (16), Ac-GHG-NH2 pH 5 étendu (3), Ac-GHG-NH2 ε étendu (3), Ac-ACTIG-NH2 hélice (3), Ac-GPG-NH2 hélice UP (1) et DOWN (3) |
| Refusés par `covalent_contact_possible`, non construits, donc non jugés (6) | Ac-KDEY-NH2 (18 chevauchements sans garde), H-GDG-OH pH 2 (4), H-CGC-OH (2), Ac-RGDS-NH2 (6), H-RGDS-OH (6), Ac-ACTIG-NH2 (17), tous en forme étendue ; renvoyés à 5R |

Aucun cas refusé n'est compté comme réussi, ni dans un total ni dans un pourcentage. Les `FAIL` sont des résultats attendus ; aucun n'est un succès.

### 6.2 Critère de clôture

Décision écrite de Firas (4 décembre 2026, 14 h 30 UTC) : le critère est rempli quand `structure.clashes_intrachain` rend `PASS` ou `FAIL` sur chaque peptide de référence. Application décidée par Firas le 5 décembre 2026 (Q-M5.4-1) : **rempli sur les 22 cas construits ; 6 cas refusés par covalent_contact_possible, non construits, donc non jugés.**

Sur les 22 cas construits, relus en PDB et en mmCIF par l'étape d'entrée puis `HydrogenStage`, les six autres contrôles `structure.*` (`altlocs_resolved`, `junction_assessment`, `missing_heavy_atoms`, `terminal_caps`, `chirality`, `hydrogens`) rendent `PASS` ; les `script.*` sont renvoyés à l'étape 7.

### 6.3 Critères d'acceptation de l'étape 5

| Critère du plan | État | Preuve |
|---|---|---|
| `assert_builder_contract` passe | rempli | `tests/test_peptide_builder.py` (`assert_builder_contract`) |
| Contrôles `structure.*` sur les peptides de référence construits ; `script.*` à l'étape 7 | rempli selon la décision de Firas (6.2) | `validation/module05_builder.py`, statuts relus par cas et par format ; `test_written_file_passes_the_structure_checks` |
| Extrémités conservées (contrôle et test) | rempli | `structure.terminal_caps` `PASS` sur les 22 cas relus ; tests des extrémités de `tests/test_hydrogens.py` |
| Chaque modification d'une structure importée est journalisée (jugé sur les hydrogènes) | rempli | `test_file_hydrogens_are_replaced_and_the_difference_reported`, `test_every_refusal_of_the_stage_is_journaled` |
| Revue : inspection visuelle d'au moins une structure par peptide de référence | **en attente de Firas** | section 9 |

### 6.4 Résultats sur la tête finale

Sur `0300186` (même `src/` et mêmes `tests/` que `ddc0bd9`), Python 3.13.18, le 5 décembre 2026 :

| Vérification | Résultat |
|---|---|
| `pytest` (sur `ddc0bd9`, aucun fichier de `src/` ni de `tests/` changé depuis) | 2 087 passés, 4 sautés (jonctions : Windows seulement) |
| Module 3 (`module03_structures.py`) | 157/157 |
| Étape C (`etape_c_connectivity.py`) | 339/339 |
| Étape A (`etape_a_junctions.py`) | 252/252 |
| Étape B (`etape_b_selection.py`) | 149/149 |
| Module 4 (`module04_checks.py`) | 248/248, aucun sauté |
| Module 5 (`module05_builder.py`) | 223/223 : 22 construits, 9 refus attendus (les 6 `covalent_contact_possible` de 6.1, Ac-GPG-NH2 étendu UP et DOWN `proline_ring_no_closure`, H-CGC-OH en hélice avec pont déclaré `disulfide_not_built`) |
| Catalogue A4 (`etape_a_mutations.py --check-only`) | synchronisé, 111 défauts |
| Tables du CCD (`ccd_components.py`, `ccd_hydrogens.py`) | conformes aux 25 CIF |

### 6.5 Références lues

Engh et Huber, *International Tables for Crystallography*, vol. F, éd. 2012, ch. 18.3, tableau 18.3.2.3, p. 482 ; IUPAC-IUB 1970 ; Barlow et Thornton 1988 (résumé PubMed) ; Ho, Coutsias, Seok et Dill 2005, *Protein Sci.* 14, 1011-1018 ; MacArthur et Thornton 1991, *J. Mol. Biol.* 218, 397-412 ; Word et al. 1999a, *J. Mol. Biol.* 285, 1711-1733 ; Word et al. 1999b, *J. Mol. Biol.* 285, 1735 ; Williams et al. 2018 (manuscrit accepté, pages du manuscrit) ; Chen et al. 2010, *Acta Cryst.* D66, 12-21. Logiciels cités comme tels : reduce (`StdResH.cpp`, SHA-256), ASE 3.30.0, RDKit, Open Babel. PDF identifiés par leur SHA-256 dans les fichiers de données.

## 7. Problèmes connus et limitations

Voir le tableau en tête du bilan. En outre :

- le message du commit 079955b (PR #31) cite « 157 » à tort ; la correction est notée dans le commit suivant, l'historique n'est pas réécrit (décision de Firas, 5 décembre 2026) ;
- revue de code high de M5.4 (5 décembre 2026) : M5.4 ne touche pas `src/` ; la revue a relu le code de M5.3 déjà fusionné et relevé 7 constats, présentés à Firas **sans correction** (Q-M5.4-5), aucun ne change un résultat des 28 cas (liste : `/mnt/project-files/module-05/m5.4/revue/revue-code-high-M5.4.md`). Deux sont importants : (R1) en voie structure, un fichier dont les atomes lourds sont corrects peut être bloqué par un chevauchement entre H placés par PepForge au dièdre du CCD, sans optimisation (cas ILE4 de `capped_l_peptide`, rangé sous « pas de rotamères ») ; (R2) quand le diagnostic d'un refus `covalent_contact_possible` échoue, `overlaps` est vide et le journal porte `overlaps_without_guard: []`, comme si aucun chevauchement n'avait été trouvé ; seul le message dit « chevauchements non calculés » ;
- R2 à R7 corrigés par la PR #34 (M5.3b, fusionnée le 5 décembre 2026 avec l'accord de Firas, 20 h 50 UTC : d9ff4de) : `BuildRefusedError.overlaps_computed` et `overlaps_error` disent si le diagnostic a été calculé ; campagne de 108 défauts, tous tués par une assertion ; aucun résultat des 28 cas ne change (`validation/results/module05_builder.yaml` identique à la provenance près, table indépendante 28/28) ; R1 gardé, limitation « pas de rotamères », levée à l'étape 5R ;
- `tests/data/structures/capped_peptide` a des Cα D involontaires : jamais une référence de structure correcte ; `capped_l_peptide` est le cas en L ;
- aucun fichier réel versionné et extractible ne porte d'hydrogènes : l'écart entre H du fichier et H placés est testé sur une structure modifiée.

## 8. Statut final

**Statut : TERMINÉ ET VALIDÉ, avec limitations**, accepté par Firas le 7 décembre 2026 (section 9). Validé porte sur les contrôles et leur concordance avec les sources ; 13 cas sur 28 ne sont pas prêts pour une simulation (FAIL ou refusés). *Historique : statut en vigueur jusqu'à son inspection, TERMINÉ MAIS NON VALIDÉ.*

## 9. Inspection visuelle de Firas

Fichiers fournis (hors dépôt, `/mnt/project-files/module-05/m5.4/inspection/`, SHA-256 dans `SHA256SUMS`) : PDB et mmCIF des 22 cas construits et de `capped_l_peptide` hydrogéné à pH 7,4, et `inspection.pml` (PyMOL : un groupe par cas, chaque paire sérieuse de `structure.clashes_intrachain` en pointillé rouge, son chevauchement en commentaire). Régénérés le 7 décembre 2026 sur `main` à `3180de6` dans `/mnt/project-files/etape-05/inspection/` (SHA-256 identiques), avec une liste de contrôle mesurée par peptide et un script ChimeraX.

Inspection de Firas, reçue le 7 décembre 2026 (16 h 56 UTC), reprise mot pour mot, ni écrite ni complétée par Claude. Comme pour sa revue de l'étape 6, seule l'option gardée est inscrite sur chaque ligne : les alternatives vides du formulaire (« / remarque : ___ », « / ___ », « / statut refusé : ___ ») sont retirées ; le champ « version ___ » est laissé tel que Firas l'a envoyé :

> Inspection visuelle de Firas, 7 décembre 2026 (logiciel : PyMOL, version ___).
> Fichiers inspectés : /mnt/project-files/etape-05/inspection/ (22 cas construits et capped_l_peptide hydrogéné, SHA-256 identiques au paquet M5.4).
>
> 1. Chiralité L des 22 cas et de capped_l_peptide : conforme.
> 2. Liaisons peptidiques trans (ω) : conforme.
> 3. Extrémités conservées (ACE, -CO-NH2, NME, amine libre, acide libre) : conforme.
> 4. H amide dans le plan de la liaison peptidique : conforme.
> 5. Pucker de Pro (Ac-GPG-NH2, UP et DOWN) : conforme.
> 6. capped_l_peptide, ILE4 HG22–HD13 (0,47 Å) : conforme au FAIL attendu.
> 7. Autres chevauchements sérieux (KDEY, EEEE étendu, GHG étendus, ACTIG, GPG) : conformes aux FAIL attendus, renvoyés à 5R ; contacts O–H quasi covalents de EEEE et KDEY couverts par la limitation de la PR 37.
> 8. Autre remarque : aucune.
> Conclusion : statut accepté, TERMINÉ ET VALIDÉ, avec limitations (« Validé porte sur les contrôles et leur concordance avec les sources ; 13 cas sur 28 ne sont pas prêts pour une simulation »).
