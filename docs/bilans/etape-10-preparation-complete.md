# Bilan de l'étape 10 : préparation complète, rapport reproductible et relance

> Bilan de la sous-étape M10.2 (25 décembre 2026, branche `claude/project-thread-izapqg`, base `main` `050c384`), documents seuls. M10.0 (relevé et questions) a été remise hors dépôt le 23 décembre 2026 ; M10.1 (code, tests et validation) est portée par la PR [#59](https://github.com/Hfiras7/Pepforge/pull/59), **non fusionnée au moment où ce bilan est écrit** : M10.1 s'arrête à `decac45` (23 commits depuis `main`), et les commits de M10.2, documents seuls, s'y ajoutent. Arbitrages de Firas : cadrage de l'étape (Q-M10-1 à 9, 23 décembre 2026, 11 h 49 UTC), M10.0 (Q-M10.0-1 à 6, 20 h 53 UTC), verdicts de Q-M10.0-1 et consignes en cinq points (22 h 32 UTC), campagne de M10.1 (24 décembre 2026, 06 h 57 UTC), section F (13 h 29 UTC), section E (14 h 12 et 18 h 07 UTC), détection avant lancement (25 décembre 2026, 08 h 35 UTC).

L'étape 10 porte sur un **peptide libre en voie séquence** : la voie structure 3D (étape 5R-b), le complexe peptide–récepteur (étape 12) et la substitution aza-β³ (étape 11C) sont refusés par une erreur nommée. Les verdicts de ce bilan portent sur **deux cas de référence**, 9 (`H-CG-OH`) et 10 (`Ac-RGDS-NH2`), **et non sur les douze** systèmes des étapes X1 à 9 (consigne de Firas du 23 décembre 2026, point 5). Aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut proposé : TERMINÉ MAIS NON VALIDÉ.** Les sept critères d'acceptation du plan sont remplis et cochés, mais le test V du plan — « courte simulation lancée et relue par Firas » — n'a pas eu lieu, et un module n'est jamais validé au motif que son code s'exécute sans erreur (règle 5 de la méthode de travail). Le statut en vigueur est celui que Firas déclare : son inspection a valu validation aux étapes 5, 8 et X1, et sa revue des correspondances et des citations à l'étape 6 ; ici cette revue reste à faire (section 8).

## Limitations

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | Les verdicts des cinq contrôles `structure.*` et les niveaux atteints portent sur **deux** cas (9 et 10), pas sur les douze des étapes X1 à 9 | une campagne sur les douze cas, à l'étape qui la demandera |
| 2 | Le `PASS` de `structure.terminal_caps` au cas 9 ne juge **aucun** groupe terminal : il est écrit comme tel (« aucun groupe terminal à juger ») et ne prouve rien sur les extrémités libres, dont l'OXT et les hydrogènes de l'amine relèvent de `structure.missing_heavy_atoms` et de `structure.hydrogens` | aucune prévue (portée écrite, pas un défaut) |
| 3 | `structure.chirality` juge le **signe du volume orienté** seul : la borne de planéité reste à déterminer, faute de source | dépôt d'une source |
| 4 | Voie séquence et peptide libre seuls | 5R-b (structure importée), 11C (aza-β³), 12 (complexe) |
| 5 | Les sorties de la minimisation ne sont pas reproductibles en général (limitation 9 de l'[étape 9](etape-09-protocole-namd.md)) : comparées sans verdict, identiques à ce passage seulement | aucune cause nommée à ce jour |
| 6 | La campagne de défauts exclut les tests `external` : six défauts (G5, K20, K21, M3, M4, N2) ne se montrent qu'avec psfgen, NAMD ou la boîte d'eau et ne sont tués que par les tests `external` relancés sur ces seuls défauts ; les autres défauts n'ont pas été lancés contre les tests `external` | une campagne `external` complète, si Firas la demande |
| 7 | Un remplacement du rapport qui échoue **entre** les deux fichiers (`rapport.md` verrouillé sous Windows après le remplacement de `rapport.yaml`) laisse un YAML neuf et un Markdown ancien ; l'erreur est relevée telle quelle (revue n° 8, `_replace_together`) | aucune prévue (écriture atomique des deux fichiers impossible sans dépendance) |
| 8 | La tête et l'état git ne sont relevés que depuis les sources de PepForge suivies par git : un paquet installé donne « non relevé » (revue n° 11), si bien que le rapport d'une installation ordinaire ne dit la révision du code que par la version du paquet | étape 15 (empaquetage et versions) |
| 9 | Deux des tests de la revue n° 13 (solvatation, protocole) rendent un contrôle en échec **par substitution** : ils jugent ce que garde le rapport partiel, pas une erreur réelle de ces étapes ; celui de la topologie est un échec réel (option psfgen désactivée) | aucune prévue (limite assumée du test) |
| 10 | `_added_notes` (revue n° 14) reconnaît les notes reprises à leur place, **en tête** des notes de la sortie : une étape qui reprendrait les notes reçues ailleurs qu'en tête les verserait une seconde fois. Aujourd'hui, seule la solvatation non exécutée en reprend, en tête | l'étape qui ajouterait une reprise de notes ailleurs |
| 11 | **Aucun peptide portant une proline ne va aujourd'hui au bout de la construction 3D en voie séquence** ; en forme étendue le refus de fermeture du cycle l'arrête avant tout pucker (φ = 180°, Ho et al. 2005) ; en hélice α ce sont les chevauchements attendus de M5.3 qui l'arrêtent (ψ(i−1) en région α devant Pro, MacArthur et Thornton 1991, p. 401, fig. 5) ; une proline comme premier résidu d'une extrémité N libre a son propre refus de M5.2.2, quelle que soit la conformation. La cause est le **constructeur à conformation unique**, pas une lacune de paramètre. Relevé joint au texte de Firas (son choix du 24 décembre 2026, 14 h 22 UTC) : en hélice α, la construction s'arrête aussi sur le refus `no_rotamer_without_overlap` du résidu qui précède la proline (11 des 19 autres résidus standards en position 1 d'Ac-XPG-NH2) et, la proline plus loin dans l'hélice, sur la garde `covalent_contact_possible` (Ac-GGGGP-NH2, Ac-AAAAPAAAA-NH2) | **question ouverte, non décidée** (section « Critères en attente d'une étape » du plan) |
| 12 | Sous `python -O`, les 32 `assert` de `src/` disparaissent et aucun test de la suite ne le voit ; le point est **clos** par la décision de Firas du 24 décembre 2026 (14 h 12 UTC) : aucun n'est porteur, `src/` ne change pas. Les huit échecs de l'exécuteur de l'étape A relevés sous `-O` viennent d'un `assert` nu de son dépôt synthétique, qui ne disparaît que sous `PYTHONOPTIMIZE` | sans objet (décision prise) |
| 13 | La réécriture d'assertions de `tests/contracts.py` ne vaut que dans un lancement de pytest : `validation/module06_charmm36m.py` l'importe hors pytest, donc sous `-O` son appel à `assert_forcefield_contract` passerait sans rien vérifier (mesuré). Depuis la décision du 24 décembre 2026 (18 h 07 UTC), la garde `__debug__` **refuse** ce lancement au lieu de le laisser passer ; elle ne fait pas revivre les assertions et ne couvre pas les 32 `assert` de `src/` : un script de validation qui exercerait l'un d'eux n'est protégé que par l'absence de lancement sous `-O` | sans objet (garde en place, périmètre écrit) |
| 14 | **Aucun peptide portant une histidine neutre ne se prépare sans un état de protonation imposé ; le refus est correct, mais il n'est annoncé qu'à l'étape de protonation et non par `missing_decisions()`** (texte de Firas du 24 décembre 2026, 18 h 07 UTC). Départager les deux tautomères au pH serait l'invention qu'interdit P6 : le refus reste tel quel, et il nomme la correction à apporter | **étape 16** : la détection d'avant lancement est une fonction publique nommée du pipeline, que l'interface et la ligne de commande appellent (décision de Firas du 25 décembre 2026, 08 h 35 UTC ; section 3.4) |

## 1. Nom et numéro

**Étape 10 — Rapport reproductible et peptide libre de bout en bout.** Découpage accepté par Firas le 23 décembre 2026 (Q-M10-9 (a)) : **M10.0** relevé et questions (hors dépôt, `/mnt/project-files/etape-10/m10.0/`), **M10.1** code, tests et validation (PR #59), **M10.2** bilan et statut (ce document).

## 2. Fonctionnalités

- **`pepforge prepare <configuration ou rapport> --workdir …`** enchaîne les sept étapes d'un peptide libre en voie séquence : séquence, protonation, construction 3D, adaptateur CHARMM36m, topologie psfgen, solvatation, protocole NAMD. Six passent par `run_stage` ; l'adaptateur CHARMM36m, qui n'a pas de contrôle propre, est jugé sur le `.psf` relu à l'étape suivante.
- **Rapport écrit après *chaque* étape** (`report/preparation.py`) : `rapport.yaml`, rejouable, et `rapport.md`, lisible, chacun en dix sections. Sur échec, le rapport **partiel** nomme l'étape, le type d'erreur et son message ; l'étape qui échoue n'est jamais écrite « terminée ».
- **Relance depuis le seul rapport** (règle 8 du projet) : `pepforge prepare DOSSIER/rapport.yaml --workdir AUTRE_DOSSIER …` rejoue la préparation.
- **`BuildStage`** (`pipeline/build_checks.py`, Q-M10.0-1 (a)) fait juger les cinq contrôles `structure.*` applicables en voie séquence, qu'aucune étape ne produisait : `missing_heavy_atoms`, `terminal_caps`, `chirality`, `hydrogens`, `clashes_intrachain`. Aucun contrôle n'est réécrit — mêmes fonctions, mêmes données versionnées ; seule la façon d'obtenir leur sujet change. `structure.terminal_caps` passe par le cœur commun `judge_peptide_ends` avec `declaration_from_name=False`, argument nommé **sans valeur par défaut** : en voie séquence la déclaration des extrémités vient du `Peptide`, jamais du nom du résidu. La jonction d'un groupe terminal est **mesurée** (`junction_between`), jamais supposée.
- **Portée écrite à côté du statut** (`verdict_scope`, clé `portée`, consigne du 23 décembre 2026, points 2 et 3) : « aucun groupe terminal à juger » pour le `PASS` de `terminal_caps` d'un peptide aux extrémités libres ; nombre de centres jugés et borne de planéité « à déterminer » pour `chirality`.
- **Décisions et notes** : `PrepConfig.build` (`BuildSpec` : conformation, politique de rotamères, rotamères déclarés, puckers), sans valeur par défaut ; `missing_notes()` réclame une note pour chaque décision **prise** qu'aucune source versionnée ne justifie, et **une note ne vaut jamais source** (les distances minimales de placement des ions restent « règle provisoire, à sourcer » dans le rapport).
- **Éléments variables déclarés** : `report/data/excluded_elements.yaml` dit quelles formes de ligne varient d'un passage à l'autre et pourquoi (durées et mémoire, répartition de charge, chemin du dossier, horodatages écrits par PepForge), est recopiée dans chaque rapport, et **toute autre différence est un écart**.
- **Verdict brut et verdict retenu** (Q-M10.0-4 (a)) : le journal garde le verdict brut de chaque lancement de NAMD (`FAIL unexpected_warning` sur la ligne TIP3) avec un renvoi au contrôle qui le juge ; le rapport présente le verdict **retenu** et l'exception versionnée appliquée. Un contrôle sans résultat est écrit « non jugé ».
- **Reprise du périmètre de l'étape X1** (Q-M10.0-3 (a)) : la graine du point unique dans le vide est déclarée avec sa source (`seed 7` dans `namd_single_point.yaml`), jamais une constante du code — aucune configuration écrite par PepForge ne dépend de l'horloge. Relevé avant/après joint, colonnes ENERGY identiques.
- **Refus avant la première étape** : dossier de travail ni neuf ni vide, configuration illisible, moteur, champ de force ou modèle d'eau autres que ceux de l'enchaînement — chacun par une erreur nommée, jamais une trace Python.

## 3. Critères d'acceptation du plan

Les **sept** critères de l'étape 10 sont cochés (plan, section « Étape 10 »). En résumé : rapport complet (dix sections) ; relance donnant des fichiers identiques hors éléments déclarés ; rapport partiel lisible sur échec à n'importe quelle étape ; séquence lue dans le mode déclaré ; valeurs des contrôles de dernier recours consignées ; solvatation reprise dans le rapport avec la source ou la décision de chaque règle ; note obligatoire pour chaque décision de l'utilisateur sans source.

Deux critères ne sont cochés que **depuis une revue de code** : la solvatation dans le rapport (clé `règles_de_construction`, revue n° 3) et le rapport partiel (revues n° 4, 5, 7 à 9, 13 et 14). Le bilan le dit plutôt que de les présenter comme remplis d'emblée.

### 3.1 Deux cas, et non les douze

Les verdicts des cinq `structure.*`, les niveaux atteints et la comparaison de deux passages portent sur les cas **9 (`H-CG-OH`)** et **10 (`Ac-RGDS-NH2`)**, choisis en M10.0 (Q-M10.0-2 (a)) : extrémités libres et **aucun terme CMAP** pour le premier, groupes ACE et NH2 et trois termes CMAP pour le second. Les dix autres systèmes des étapes X1 à 9 n'ont pas été préparés de bout en bout.

### 3.2 Niveaux atteints

Avant M10.1, l'audit rendait les cinq contrôles `structure.*` « demandé mais non exécuté » et **aucune préparation n'atteignait le niveau 0**. Avec `BuildStage`, les **niveaux 0 et 1 sont atteints sur ces deux cas**, option psfgen et NAMD activée (Q-M10-6 (a)) : ce sont les premiers niveaux atteints du projet. L'affirmation est tirée de l'**audit relu dans `rapport.yaml`** de chaque passage, comparé à la projection écrite avant le code (`validation/data/module10_levels_projection.yaml`, jamais régénérée) : 8 comptes sur 8 concordent, aucun écart à présenter.

### 3.3 Ce que le plan demande encore

Le plan demande aussi, sous « Tests » : l'essai de bout en bout sur `Ac-RGDS-NH2` — **fait** (cas 10) ; l'essai sur son analogue aza-β³ en une position — **sans objet avant l'étape 11C** ; le test de reproductibilité (deux exécutions, fichiers comparés) — **fait** ; et **V : une courte simulation lancée et relue par Firas — non fait**. C'est ce dernier point qui porte le statut (section 8).

### 3.4 Détection d'avant lancement : décision du 25 décembre 2026

La limitation 14 (histidine neutre annoncée seulement à l'étape de protonation) a reçu sa décision le 25 décembre 2026 à 08 h 35 UTC : la détection va dans le **pipeline**, sous la forme d'une **fonction publique nommée** que tout client appelle, que `run_preparation` appelle lui-même avant la première étape, qui réutilise la logique de protonation du module 2 et ne nomme aucun résidu en dur. `PrepConfig.missing_decisions()` ne change pas. **Aucun code n'est écrit en M10.1** : le travail est porté en critère de l'[étape 16](../PLAN-CONSTRUCTION.md#étape-16--interface-utilisateur), avec son test, la liste de contrôle visible étant alimentée par les deux ensemble.

## 4. Validation

`validation/module10_prepare.py` (cas 9 et 10, **deux passages chacun**, le second depuis le seul `rapport.yaml` du premier, outils figés et boîte d'eau déclarée) contre `validation/data/module10_prepare_expected.yaml` : **56 contrôles sur 56**, code 0. Tout ce qu'elle compare est lu dans le rapport relu, jamais dans la mémoire du passage.

Le fichier de résultats versionné (`validation/results/module10_prepare.yaml`, SHA-256 `11c9f0de…`) a été écrit sur `e4f74da`. La validation a été **rejouée sur la tête `2c61424`** (24 décembre 2026, 11 h 18 à 11 h 30) : 56 sur 56, code 0 ; son fichier (SHA-256 `ace96c6d…`, déposé dans `etape-10/m10.1/validation-2c61424/`, **non recommité**, comme aux bilans précédents) ne diffère du fichier versionné que par la tête, le dossier de sortie et le SHA-256 des deux journaux de minimisation de chaque cas, comparés sans verdict. Elle n'a pas été relancée après `2c61424` : `src/` et `validation/` n'ont changé depuis que par la garde `__debug__`, qui n'écrit aucun verdict.

Aucun essai de dynamique moléculaire n'a été fait, et aucun cas n'est déclaré prêt pour une simulation de production.

## 5. Tests, défauts injectés et revues de code

- **Suite par défaut** sur la tête `decac45` : **2 990 réussis, 32 sautés** ; `ruff check` et `ruff format --check` propres, `mypy` propre lancé avec `--python-version 3.12` (le `mypy` nu échoue ici sur les stubs de numpy : écart d'environnement, pas du code ; la CI reste l'autorité). Tests propres à l'étape : `tests/test_preparation.py` (126 tests, dont 8 `external`) et `tests/test_validation_assertion_guard.py` (14 tests).
- **Tests `external`** (psfgen et NAMD figés, boîte d'eau déclarée, `pytest --run-external`) : `tests/test_preparation.py` et `tests/test_interfaces.py` réunis, **133 sur 133**, dont les 8 tests `external` de la préparation. Mesure faite sur `c6cc089` : les deux commits suivants (`d7977ea`, `decac45`) ne touchent ni `src/` ni ces deux fichiers, et le test ajouté depuis ne porte aucun marqueur `external`.
- **Campagne de défauts injectés** (hors dépôt, cinq passages plus deux passages `external`) : au passage final, sur la tête `2c61424`, **111 défauts, 111 tués** — 105 par un test désigné de la suite par défaut, 6 (G5, K20, K21, M3, M4, N2) par les tests `external` relancés sur ces seuls défauts — **aucun survivant, aucun arrêté**. Les défauts non tués des passages précédents ont tous été présentés à Firas avant qu'un test soit écrit (décisions des 24 décembre 2026, 06 h 57, 13 h 29, 14 h 12 et 18 h 07 UTC). Le défaut **D2 est compté dans les 111 et tué** au passage final : son arrêt du passage 2 avait été classé « arrêté par une garde nommée » (comme M3 et N1 à N3 de M9.3.3) par la décision du 24 décembre 2026, 06 h 57 UTC, qui demandait en même temps le test d'assertion directe qui le tue depuis. « Aucun arrêté » vaut donc pour le passage final seul.
- **Revues de code** (`/code-review`, niveau high, consigne du projet) : **dix-huit revues, 37 constats**, dont 35 corrigés avec leurs tests et 2 justifiés sans changement (campagne hors dépôt, table attendue pas encore relevée au moment de la revue) ; les revues n° 10, 12, 15 et 16 n'ont relevé aucun constat. Chaque constat et son traitement sont dans la présentation de M10.1 (`/mnt/project-files/etape-10/m10.1/M10.1-presentation.md`).
- **Les 32 `assert` de `src/` antérieurs à M10.1**, non touchés et disparaissant sous `python -O` : module 1 (3, `checks/inventory.py`), module 3 (2, `io/peptide_extraction.py` et `io/structure.py`), étape A2 (3, `io/junction_geometry.py`), étape B2 (3, `cli/main.py` et `pipeline/stages.py`), M5.1 (3, `build/hydrogens.py` et `pipeline/structure_checks.py`), M5.2.1 (6) et M5.2.2 (2) (`build/peptide_builder.py`), M7.2b.1 (1, `pipeline/topology_checks.py`), M8.1 (5, `pipeline/solvation_checks.py`), M9.1 et M9.2 (4, `engines/namd_protocol.py`).
- Les quatre `assert` ajoutés par M10.1 dans `src/` ont été remplacés par une `ConfigurationError` nommée (décision du 24 décembre 2026, 06 h 57 UTC, règle 5).
- **La suite n'est jamais lancée sous `python -O` ni sous `PYTHONOPTIMIZE`**, à deux exceptions nommées : le relevé unique du 24 décembre 2026 demandé par Firas (suite entière sous `PYTHONOPTIMIZE=1 python -O` : 9 échecs, aucun dû à un `assert` de `src/`) et le test `test_a_faulty_adapter_still_fails_its_contract_under_pythonoptimize`, qui lance un seul nœud sous `PYTHONOPTIMIZE=1` dans un sous-processus.
- **Garde `__debug__` des scripts de validation** (décision du 24 décembre 2026, 18 h 07 UTC) : `validation/assertion_guard.py` refuse par l'erreur nommée `AssertionsDisabledError` le lancement d'un script dont un verdict dépend d'une assertion, sans écrire aucun verdict ; huit scripts l'appellent, `module05_pro_figure2a.py` est laissé dehors parce qu'il n'écrit aucun verdict, et `tests/test_validation_assertion_guard.py` fige ce périmètre.

## 6. Fichiers touchés

41 fichiers entre `main` `050c384` et `decac45` : **18 sous `src/pepforge/`** (dont les nouveaux `pipeline/preparation.py`, `pipeline/build_checks.py`, `report/preparation.py` et la table `report/data/excluded_elements.yaml`), 7 sous `tests/` (dont `test_preparation.py` et `test_validation_assertion_guard.py`), 12 sous `validation/` (dont `module10_prepare.py`, `assertion_guard.py`, deux tables attendues et le fichier de résultats) et 4 documents (`CLAUDE.md`, `docs/ARCHITECTURE.md`, `docs/PLAN-CONSTRUCTION.md`, et une ligne du bilan de l'étape X1 pour la graine du point unique).

## 7. Références

- Guide de l'utilisateur de NAMD 3.0 et réglages déjà cités aux étapes X1, 8 et 9 : aucun réglage nouveau n'est introduit par l'étape 10.
- Ho, B. K. *et al.* (2005), *Protein Science* 14, 1011–1018 — fermeture du cycle de la proline (limitation 11).
- MacArthur, M. W. et Thornton, J. M. (1991), *J. Mol. Biol.* 218, 397–412, p. 401, fig. 5 — résidu précédant une proline en région α (limitation 11).
- Aucune référence nouvelle n'est citée pour les règles de construction restées « à sourcer » (marge de boîte, distances minimales de placement des ions) : elles sont reportées telles quelles dans chaque rapport.

## 8. Statut final

**Statut proposé : TERMINÉ MAIS NON VALIDÉ.**

Ce qui est fait : les sept critères d'acceptation du plan, la validation à 56 contrôles sur 56, la campagne à 111 défauts tués sur 111, dix-huit revues de code, et les premiers niveaux atteints du projet (0 et 1) sur deux cas.

Ce qui manque pour « validé » :

1. le test **V** du plan — une courte simulation lancée et **relue par Firas** — n'a pas eu lieu ; aux étapes 5, 8 et X1, c'est son inspection qui a valu validation, et à l'étape 6 sa revue des correspondances et des citations ;
2. les verdicts portent sur **deux cas**, pas sur les douze (limitation 1) ;
3. deux familles de peptides ne se préparent pas aujourd'hui en voie séquence : celles qui portent une **proline** (limitation 11, question ouverte) et celles qui portent une **histidine neutre** sans état imposé (limitation 14, décidée le 25 décembre 2026 et portée en critère de l'étape 16).

Aucun cas n'est déclaré prêt pour une dynamique moléculaire. Le statut en vigueur est celui que Firas déclare après sa revue.
