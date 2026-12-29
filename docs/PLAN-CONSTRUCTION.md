# PepForge — Plan de construction

> Construction de PepForge en étapes courtes, chacune livrée par une PR séparée, revue et testée avant de passer à la suivante. L'architecture cible est décrite dans [ARCHITECTURE.md](ARCHITECTURE.md).

## Mode d'emploi

- **Une étape = une PR** (ou quelques PR si l'étape est longue), sur une branche dédiée, fusionnée seulement quand tous ses critères d'acceptation sont cochés.
- **Définition de « terminé »**, commune à toutes les étapes :
  1. CI verte : `ruff check`, `ruff format --check`, `mypy --strict`, `pytest` sur Python 3.11, 3.12 et 3.13 ;
  2. `tests/test_architecture.py` passe : aucune dépendance interdite ;
  3. toute nouvelle donnée scientifique a sa source (publication, base de données, version) ;
  4. toute opération qui modifie une structure est journalisée ;
  5. `ARCHITECTURE.md` est à jour si un contrat ou un type d'échange a changé ;
  6. le modèle de PR est rempli, et Firas a relu la partie scientifique.
- **Étapes bloquées par une décision** : elles sont marquées 🔒. On peut avancer sur les étapes suivantes qui n'en dépendent pas.
- **Tests** : quatre niveaux (voir [ARCHITECTURE.md, section 7](ARCHITECTURE.md#7-vérification--revue-contrôles-et-tests)). Abréviations ci-dessous : **U** unitaire, **K** contrat, **I** intégration, **V** validation scientifique.

## Méthode de travail imposée (Firas, 27 novembre 2026)

Quatre phases, dans cet ordre, et **une progression module par module**.

1. **Architecture et conception** — objectifs, architecture globale, modules et responsabilités, interfaces et formats d'échange, dépendances, organisation des fichiers, et documentation des choix architecturaux **et scientifiques**. *Livré : [ARCHITECTURE.md](ARCHITECTURE.md) et ce plan.*
2. **Développement** — les modules un par un, dans l'ordre du plan, en respectant les responsabilités et les interfaces déjà définies. **Pas deux modules à la fois sans nécessité, et pas de module suivant avant que le précédent soit terminé.**
3. **Tests et validation scientifique** — pour chaque module : tests unitaires, interactions avec les autres composants quand c'est applicable, conformité aux spécifications, validation scientifique propre à sa fonction, comparaison aux références et aux logiciels de référence quand c'est pertinent, et documentation des résultats, des limites et des anomalies.
4. **DevOps et distribution** — intégration et tests continus, environnement et dépendances, gestion des versions, documentation technique et utilisateur, distribution des versions stables.

> **Un module n'est jamais validé au motif que son code s'exécute sans erreur.** C'est la même exigence que la politique d'absence d'erreur silencieuse ([ARCHITECTURE.md, section 17](ARCHITECTURE.md#17-politique-dabsence-derreur-silencieuse)) : un code de retour nul ne prouve rien.

### Le cycle obligatoire de chaque module

1. Présenter l'objectif et les responsabilités du module.
2. Définir sa conception technique.
3. Développer son code.
4. Exécuter les tests.
5. Effectuer sa validation scientifique, si elle s'applique.
6. Documenter les résultats.
7. Déclarer explicitement le statut du module.

Puis **s'arrêter et attendre l'instruction de Firas.** Aucun enchaînement automatique vers le module suivant : Firas contrôle chaque étape, examine les résultats et confirme la poursuite.

### Le bilan de fin de module

À produire à la fin de chaque module, dans cet ordre :

- nom et numéro du module ;
- fonctionnalités développées ;
- fichiers créés ou modifiés ;
- tests effectués et résultats obtenus ;
- validation scientifique et références utilisées ;
- problèmes connus et limitations ;
- **statut final** : `TERMINÉ ET VALIDÉ`, `TERMINÉ MAIS NON VALIDÉ` ou `INCOMPLET`.

Chaque bilan est conservé dans [`docs/bilans/`](bilans/), un fichier par module, et lié depuis l'étape correspondante de ce plan.

### Règles générales

- Ne pas anticiper le développement des modules futurs.
- Ne pas modifier l'architecture globale sans **justifier et documenter** la modification.
- Ne jamais inventer de résultat de test ou de validation.
- Ne masquer ni erreur ni limitation.
- Préserver la compatibilité entre modules.
- Git et commits structurés, pour la traçabilité.
- Privilégier la fiabilité scientifique et la reproductibilité plutôt que la rapidité.

### Un écart assumé sur la phase 4

La phase 4 place l'intégration continue après le développement. Elle est **déjà en place** depuis l'étape 0, et tourne sur Linux et Windows ([ARCHITECTURE.md, section 19.5](ARCHITECTURE.md#195-comment-on-sassure-que-cest-vrai)). La garder en avance est délibéré : sans elle, chaque module serait déclaré terminé sans preuve que rien n'a cassé ailleurs, ce qui contredirait la règle de fiabilité de la phase 3. Ce qui reste bien en phase 4 : l'empaquetage, la gestion des versions, la documentation utilisateur et la distribution (étape 15).

---

> **Fil central, ajouté le 26 novembre 2026.** La fonction centrale de PepForge est la substitution d'un acide aminé par un résidu **aza-β³**, pour n'importe quel acide aminé et n'importe quelle position, suivie de la génération des fichiers de dynamique moléculaire (voir [ARCHITECTURE.md, section 10](ARCHITECTURE.md#10-cas-dusage-central--substituer-un-acide-aminé-par-un-résidu-aza-β³)). Les étapes 11A à 11E ci-dessous portent ce fil. Elles ne sont plus une extension tardive : dès que l'étape 4 est passée, le fil aza-β³ avance **en parallèle** des étapes 5 à 10, parce que la dérivation des paramètres est l'étape la plus longue et la plus risquée du projet. L'étape 10 (bout en bout) doit être démontrée sur un **pseudopeptide aza-β³**, et pas seulement sur un peptide standard.

```mermaid
flowchart LR
    E0[0. Socle] --> E1[1. Modèle enrichi]
    E1 --> E2[2. Protonation et charge]
    E1 --> E3[3. PDB / mmCIF]
    E3 --> E4[4. Contrôles structure]
    E2 & E4 --> E5["5. Construction 3D 🔒"]
    E2 --> E6[6. Adaptateur CHARMM36m]
    E5 & E6 --> E7["7. Topologie NAMD"]
    E7 --> E8[8. Solvatation]
    E8 --> E9[9. Protocole]
    E9 --> E10[10. Rapport et peptide libre de bout en bout]
    E4 --> E11["Fil aza-β³ : 11A à 11E<br/>fonction centrale"]
    E11 --> E10
    E10 --> E12[12. Complexe peptide–récepteur]
    E10 --> E13[13. GROMACS puis AMBER]
    E10 --> E14[14. Analyses]
```

---

## Étape 0 — Socle d'architecture ✅ (cette PR)

**Objectif** : fixer les modules, leurs contrats et les règles de vérification avant d'écrire les fonctionnalités.

**Livrables** : `docs/ARCHITECTURE.md`, ce plan, `core.Structure`, module `checks` **dont la comparaison d'inventaires** (`checks.inventory`, mécanisme central de l'absence d'erreur silencieuse, section 17), module `build` (interfaces), `EngineWriter` revu (`write_topology`, `solvate`, `EngineFiles`), `ParameterSet` enrichi, `pipeline.Stage` / `run_stage`, `ExternalTool` déplacé dans `tools`, `SolvationSpec`, `tests/test_architecture.py`, `tests/contracts.py`, modèle de PR.

**Critères d'acceptation**

- [x] Chaque module a un rôle, des entrées, des sorties et des interdits écrits.
- [x] La matrice de dépendances est vérifiée automatiquement.
- [x] Chaque interface a une fonction de contrat réutilisable.
- [x] Une étape réelle (`SequenceInputStage`) passe par `run_stage` avec ses contrôles.
- [x] Aucun moteur, champ de force ni paramètre de solvatation par défaut.
- [x] Le mécanisme d'inventaire attendu contre fichier produit est implémenté et testé, avec un test par piège du catalogue 17.2, et un champ non vérifiable échoue au lieu de passer.

**Tests** : U (`test_structure`, `test_checks`, `test_config`, `test_inventory`), K (`test_interfaces`), architecture (`test_architecture`). 92 tests au total.

---

## Étape 1 — Modèle de données enrichi

**Statut : TERMINÉ ET VALIDÉ.** Code, tests et documentation livrés le 27 novembre 2026 (commits `1aa6b0a` à `d8ef025`), CI verte sur Linux et Windows. Revue de Firas faite le même jour, en deux temps (bilan, sections 9 et 10), puis validation : il a demandé de passer au module 2 (bilan, section 10.7). Bilan complet : [bilans/module-01-modele-de-donnees.md](bilans/module-01-modele-de-donnees.md).

**Objectif** : que `core` puisse représenter tout ce dont les étapes suivantes ont besoin, sans connaître de champ de force.

**Modules** : `core`, `residues`, `io.sequence`. *Réalisé : `core` et `io.sequence` ; `checks`, `exceptions` et `cli` ajustés pour la compatibilité, sans quoi une déclaration aurait traversé les contrôles et l'inventaire sans être vue. À la revue : `residues` (forme écrite des extrémités), `config` (`sequence_notation`) et `pipeline` (mode de lecture de `SequenceInputStage`).*

**Livrables**

- `Peptide` immuable (opérations qui renvoient un nouveau peptide : mutation, changement d'extrémité), chacune journalisée par l'appelant.
- Résidu avec état de protonation optionnel (`protonation: str | None`, clé interne neutre comme `his_delta`, `his_epsilon`, `his_protonated`).
- Modifications de chaînes latérales et liaisons non linéaires (pont disulfure, cyclisation tête-queue) déclarées, même si leur prise en charge complète vient plus tard.
- Notation des non standards dans une séquence (ex. `Ac-RG[Aib]S-NH2`), avec la règle de lecture documentée.
- *Ajouté à la revue (demande de Firas) : mode de lecture déclaré au départ, code à une lettre ou code à trois lettres, sans valeur par défaut ; conversion d'une séquence entre les deux codes, à la manière de PyMOL.*

**Critères d'acceptation**

- [x] Aucun nom de résidu de champ de force dans `core` (vérifié par un test qui cherche `NHE`, `NME`, `HIE`, `HID`, `HIP`, `CYX` dans `src/pepforge/core/`). *Le test cherche aussi seize autres noms AMBER et CHARMM, et il attrape bien ceux de l'ancienne version de `core`.*
- [x] Une mutation renvoie un nouveau `Peptide` ; l'original est inchangé.
- [x] Les notations existantes (`Ac-RGDS-NH2`, `NH2-Arg-Gly-CO-NH2`...) donnent le même résultat qu'avant. *Les 49 tests des fichiers existants, dans leur version d'avant l'étape, réussissent sur le nouveau code. Depuis la revue, ces notations donnent le même résultat une fois le mode de lecture déclaré ; seule la lecture devinée d'un bloc comme `ALA` a disparu.*

**Tests** : U (mutations, notation entre crochets, erreurs) ; V : aucune (pas encore de chimie quantitative). *Réalisé : 97 tests ajoutés, 209 au total ; 9 défauts injectés volontairement sur 9 détectés. Après la revue : 333 tests ; 16 défauts injectés sur 16 détectés pour le mode de lecture et la conversion.*

**Revue** : relire la règle de lecture des séquences ; vérifier que les clés internes de protonation sont neutres. *Faite par Firas le 27 novembre 2026 : règle de lecture et clés de protonation approuvées, refus de mutation conservé. Deuxième retour le même jour : le mode de lecture se déclare au départ et une conversion entre les deux codes est ajoutée, ce qui remplace l'avertissement de lecture ambiguë (bilan, section 10). Ces ajouts et l'item « liaisons hors squelette » de la checklist 04 (bilan, section 9) sont validés avec le module.*

---

## Étape 2 — Protonation et charge nette théorique

**Statut : TERMINÉ ET VALIDÉ** (27 novembre 2026). Code, tests et documentation livrés sur une branche et une PR dédiées (PR #2), CI verte sur Linux et Windows. Firas a validé la source des pKa, les charges de référence, le pKa de l'arginine (Fitch 2015, qu'il a lu) et la fenêtre d'alerte. Bilan complet : [bilans/module-02-protonation.md](bilans/module-02-protonation.md).

**Objectif** : choisir l'état de chaque groupe ionisable au pH de l'étude et calculer la charge nette théorique, référence de tous les contrôles de charge ultérieurs.

**Modules** : `residues/data/` (nouveau fichier de groupes ionisables), `residues`, `checks`, `pipeline` (étape « normalisation »).

**Prérequis** : choisir la **source** des pKa de référence (valeurs de résidus isolés publiées, ou outil de prédiction comme PROPKA pour une structure). À décider avec Firas ; aucune valeur n'est saisie sans sa source. *Décidé par Firas le 27 novembre 2026 : pKa mesurés sur des pentapeptides d'alanine (Thurlkill et al. 2006, tableau I de Grimsley et al. 2009). PROPKA pourra s'ajouter comme seconde source, sur structure, après l'étape 3.*

**Livrables**

- `residues/data/ionizable_groups.yaml` : groupes ionisables (amine N-terminale, carboxyle C-terminal, Asp, Glu, His, Cys, Tyr, Lys, Arg), charge de chaque état, pKa de référence et sa source.
- Fonction `theoretical_net_charge(peptide, ph) -> float` et choix des états (`assign_protonation(peptide, ph) -> Peptide`).
- Étape `ProtonationStage` et contrôles associés.

**Critères d'acceptation**

- [x] Une extrémité acétylée ou amidée ne porte pas de charge ; une extrémité libre en porte une selon le pH.
- [x] Le pH vient de `PrepConfig.ph` ; s'il manque, `ConfigurationError`.
- [x] Un pH proche d'un pKa (fenêtre définie et justifiée) produit un `WARN` : l'état choisi doit être relu. *Fenêtre : \|pH − pKa\| < 1, justifiée par Henderson–Hasselbalch dans le fichier de données (forme minoritaire au-delà de 9 %), validée par Firas.*
- [x] Le choix de chaque état est journalisé avec la source du pKa.

**Tests** : U (chaque groupe, cas limites de pH) ; I (`SequenceInputStage` puis `ProtonationStage`) ; V : charges nettes des peptides de référence calculées à la main et consignées dans `tests/reference/charges.yaml` avec le raisonnement.

**Revue** : Firas valide la source des pKa et les charges attendues des peptides de référence. *Faite par Firas le 27 novembre 2026 : source, charges de référence, pKa de l'arginine et fenêtre d'alerte validés.*

---

## Étape 3 — Lecture et écriture PDB / mmCIF, inventaire

**Statut : TERMINÉ ET VALIDÉ** (28 novembre 2026) : validation technique acceptée par Firas le 27 novembre, PR #3 fusionnée le 28 novembre sur son autorisation (commit `3e98201`). *Historique, remplacé par le statut ci-dessus : le 27 novembre, l'étape était au statut TERMINÉ MAIS NON VALIDÉ.* Revue de Firas du 27 novembre : gemmi **validé** (encapsulé dans `io`) ; structures de validation : **validation provisoire** ; extraction d'un peptide : **à corriger**, orientations validées (seuil C–N de 1,8 Å, classement des jonctions et des composants, mode strict, décisions `reject`, `split`, `observed_segment`). Correction livrée sur la PR #3 : `io/peptide_extraction.py`, rapport d'extraction par jonction, trois défauts corrigés (4ZHL, 6WQA, 7DDO). Extrémité non chimique `unobserved` décidée par Firas le même jour et livrée (petite modification du module 2 : refus explicite). Bilan complet : [bilans/module-03-structures.md](bilans/module-03-structures.md).

**Objectif** : importer une structure (expérimentale ou issue de docking) et en dresser l'inventaire, sans la modifier.

**Modules** : `io`, `core.structure`. *Réalisé : aussi `residues` (eaux et groupes terminaux, données sourcées), `exceptions` (deux sous-classes de `StructureError`) et `cli` (commande `inspect`).*

**Prérequis** : décider de lire les formats nous-mêmes ou via une bibliothèque (gemmi, Biopython...). Recommandation : une bibliothèque éprouvée pour mmCIF, encapsulée dans `io` pour que le reste du code ne voie que `Structure`. *Retenu : gemmi 0.7.5, confiné à `io/structure_formats.py`, avec une relecture stricte du fichier brut par PepForge (gemmi laisse passer des coordonnées illisibles et remplit des valeurs absentes). Choix soumis à Firas le 27 novembre 2026, réponse attendue.*

**Livrables** : `io.read_structure(path) -> Structure`, `io.write_pdb(structure, path)`, `inventory(structure) -> StructureInventory` (chaînes, résidus, hétéroatomes, eaux, ions, conformations alternatives, hydrogènes, trous de numérotation). *Ajouté à la demande de Firas (27 novembre 2026) : `io.read_structure_url(url)`, importation par URL avec téléchargement contrôlé et vérification du fichier obtenu ; architecture générique (registre de formats). Livré : `read_structure`, `read_structure_url`, `write_structure(structure, path, fmt)` pour PDB et mmCIF, `inventory`, `structure_to_peptide`, commande `pepforge inspect`.*

**Critères d'acceptation**

- [x] Lecture puis écriture puis relecture sans perte (coordonnées, noms, chaînes). *Atome par atome, liaisons déclarées comprises, sur les fichiers d'essai et sur les 12 fichiers réels lisibles, en PDB et en mmCIF ; ce que le PDB ne peut pas porter est refusé, pas tronqué.*
- [x] L'inventaire signale tout ce qui demandera une décision (conformations alternatives, résidus manquants, ligands).
- [x] Aucune correction silencieuse à la lecture. *Vérifié par l'inventaire attendu (fichier brut relu par PepForge) contre la lecture de gemmi ; 33 défauts injectés sur 33 détectés.*
- [x] Correspondance `Structure` → `Peptide` quand la structure est un peptide reconnu. *Corrigé après la revue : rapport d'extraction par jonction (distance C–N mesurée, seuil sourcé), un saut de numérotation n'est plus une rupture, ligands et glycanes ne sont plus comptés comme résidus ; 48 défauts injectés sur 48 détectés.*
- [x] *Décisions `split` et `observed_segment` : un peptide par segment, bords marqués par l'extrémité non chimique `unobserved` (décision de Firas du 27 novembre 2026), refusée par la protonation.*
- [x] *Importation par fichier local et par URL, une seule lecture, provenance et SHA-256 au journal.*

**Tests** : U (petits fichiers PDB et mmCIF écrits à la main dans `tests/data/`) ; I (lecture d'une sortie de docking type) ; V : ~~inventaire d'une structure publique d'un récepteur ciblé, comparé à la description de la PDB~~. *Corrigé le 27 novembre 2026 : Firas a d'abord demandé qu'aucune structure ne soit choisie à sa place, puis, le même jour, que des structures de test soient choisies pour valider le module. Les serveurs de la PDB étant refusés par le réseau de développement, la validation porte sur 14 copies d'entrées de la PDB distribuées avec Biopython 1.88 (adresse figée), importées par URL et comparées à Biopython et aux en-têtes des fichiers ([validation/module03_structures.py](../validation/module03_structures.py)). Les récepteurs ciblés (DCC, TrkC, UNC5) restent à faire sur les fichiers ou liens que Firas fournira. Le test I (sortie de docking) n'est pas fait : aucune sortie de docking n'existe encore dans le projet.*

**Revue** : vérifier la gestion des conformations alternatives et des numéros d'insertion.

*Note d'architecture (27 novembre 2026) : la mesure C(i)–N(i+1) est avancée de l'étape 4 à l'étape 3, parce que l'extraction d'une séquence en dépend. L'étape 4 garde les autres contrôles et réutilise le seuil de `residues/data/structure_geometry.yaml`.*

---

## Étape C — Liaisons covalentes entre résidus d'une structure importée

**Statut : TERMINÉ ET VALIDÉ** (28 novembre 2026) : implémentation validée par Firas à la revue finale, PR #4 fusionnée après la PR #3 (commit `b1690b8`). Complément du module 3, approuvé par Firas le 28 novembre 2026 (ordre C, puis A, puis B). *Historique : à la date de cette fusion, l'étape A était au stade de l'audit et l'étape B n'était pas commencée ; cet état n'est plus à jour pour A.* Branche `claude/etape-c-liaisons-covalentes`. Bilan : [docs/bilans/etape-c-liaisons-covalentes.md](bilans/etape-c-liaisons-covalentes.md).

**Objectif** : ne perdre aucun composant lié de façon covalente à un peptide importé, sans jamais prendre une proximité pour une preuve de liaison.

**Modules** : `io` (`connectivity.py` nouveau, `structure_formats.py`, `structure.py`, `peptide_extraction.py`), `residues` (`covalent_geometry.yaml`, `CovalentCriteria`), `core.structure` (champs de provenance de `Connection` seulement), `cli` (`--component`, `--contact`). Non modifiés : `Peptide`, `PrepConfig` (`input_structure` conservé), protonation, `checks`.

**Critères d'acceptation**

- [x] `CONECT` lus et résolus par modèle ; `LINK`, `SSBOND` et `struct_conn` gardent leur source.
- [x] Composants non standards examinés dans toutes les chaînes ; contacts détectés sans déclaration.
- [x] Chaque liaison rapportée avec composants, atomes, chaînes, distance, source et certitude.
- [x] Aucun composant écarté sans décision explicite et nommée.
- [x] Pas de faux positif systématique sur les 14 fichiers réels ; ligands non liés et ions inchangés.
- [x] Tolérance de 0,45 Å validée provisoirement par Firas (28/11/2026) ; bornes et sensibilité testées.
- [x] Entrées originales 6WQA et 4ZHL (fournies par Firas) comparées atome par atome : copies identiques ; 6WQA déclare ses quatre ponts, 4ZHL U reste refusée.

---

## Étape A — Validation géométrique des liaisons peptidiques C–N

**Statut : TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 11 h 36 UTC, au titre de la règle Q-A5-11 (validation A5 réussie et approbation de Firas) ; bilan [etape-a-geometrie-jonctions.md](bilans/etape-a-geometrie-jonctions.md). Complément du module 3, après l'étape C (ordre C, A, B fixé par Firas le 27 novembre 2026). Audit et proposition remis le 28 novembre 2026 ; étude documentaire A0 et arbitrage scientifique final approuvés par Firas le 28 novembre 2026 (16 h 31 UTC), qui a autorisé **A1 seulement**. A1 a été fusionnée le 28 novembre 2026 après la revue finale de Firas (PR #6, commit de fusion `5f06de8`). Proposition A2 approuvée et implémentation autorisée par Firas le 28 novembre 2026 (19 h 05 UTC) ; A2 a été fusionnée le 28 novembre 2026 après la revue finale de Firas (PR #7, commit de fusion `ef3ac56`). Proposition A3 approuvée et implémentation autorisée par Firas le 28 novembre 2026 (23 h 08 et 23 h 33 UTC) ; A3 a été fusionnée le 29 novembre 2026 après la revue finale de Firas (PR #9, commit de fusion `713790a`). Proposition A4 approuvée dans son principe par Firas le 29 novembre 2026 (11 h 28 UTC, Q-A4-1 à Q-A4-9) ; **A4.1 seule autorisée** ; revue finale approuvée par Firas le 29 novembre 2026 (15 h 34 UTC), fusion autorisée (PR #11). Cadrage A4.2 approuvé et implémentation autorisée par Firas le 29 novembre 2026 (17 h 39 UTC, Q-A42-1 à Q-A42-9) ; revue approuvée et fusion faite le 29 novembre 2026 (19 h 13 UTC, PR #12, commit de fusion `d02a106`). A4.3 (campagne Linux seule) approuvée le 29 novembre 2026 à 19 h 13 UTC sous sept conditions ; revue approuvée par Firas le 29 novembre 2026 (20 h 39 UTC), fusion faite (PR #13, commit de fusion `24b58aa`). Cadrage A4.4 approuvé le 29 novembre 2026 (21 h 06 UTC) : A4.4a fusionnée le 29 novembre 2026 (PR #14, commit de fusion `d76584a`) ; campagnes Linux et Windows acceptées par Firas le 30 novembre 2026 (21 h 50 UTC), A4.4b fusionnée le 1er décembre 2026 (PR #15, commit de fusion `3bf4bb1`). Cadrage A5 accepté par Firas le 1er décembre 2026 (10 h 32 UTC) ; table attendue A5.0 approuvée le 1er décembre 2026 (11 h 06 UTC) ; A5a acceptée par Firas et fusionnée le 1er décembre 2026 (PR #16, commit de fusion `83b6835`) ; A5b (bilan et documents) autorisée le 1er décembre 2026 (11 h 31 UTC). L'étape B n'est pas commencée.

**Objectif** : classer la géométrie locale de chaque jonction C(i)–N(i+1) d'une structure importée (normale, atypique, non évaluable, conformations divergentes, recouvrement, extrémité), sans jamais prendre une géométrie normale pour une preuve de liaison ni une géométrie anormale pour une preuve d'absence.

**Décisions de l'arbitrage A0** : référence trans-Pro étroite (119,3 ± 1,5°) ; C–N–CA non évalué pour un X–Pro tordu, la jonction restant bloquée par son ω ; ω évalué pour Hyp quand le squelette α le permet, un cis-Hyp étant « cis imide, longueurs et angles non évaluables » ; bornes inclusives de ω (cis |ω| ≤ 30°, trans |ω| ≥ 150°) ; atypique si l'écart est strictement supérieur à 4σ ; `not_assessable` ne bloque pas seul, n'est jamais converti en normal et reste visible ; NH2, NME et ACE reconnus comme `terminal_cap` sans jugement en σ ; distance C–N strictement inférieure à `CovalentCriteria.min_distance` classée `overlap` avant tout calcul de σ ; C–N–CD exclu de A1 ; référence C–N 1,329 → 1,336 Å (σ 0,023), régression déclarée.

**Sous-étapes** : A0 (sources, terminée), **A1 (données et chargeur, fusionnée : PR #6, `5f06de8`)**, **A2 (`io/junction_geometry.py`, fusionnée : PR #7, `ef3ac56`)**, **A3 (intégration à l'extraction, `Junction.geometry`, `accept_geometry`, CLI, fusionnée : PR #9, `713790a`)**, A4 (défauts injectés, CI ; A4.1 exécuteur isolé, fusionnée, PR #11, `5d051be` ; A4.2 catalogue, fusionnée, PR #12, `d02a106` ; A4.3 campagne Linux, 108 défauts tués sur 108, fusionnée, PR #13, `24b58aa` ; A4.4 campagne Windows par `workflow_dispatch` et CI, A4.4a fusionnée (PR #14, `d76584a`), A4.4b fusionnée (PR #15, `3bf4bb1`)), **A5 (validation sur structures réelles : A5a fusionnée, PR #16, `83b6835` ; A5b, bilan, revue acceptée le 1er décembre 2026)**. Chacune attend l'autorisation de Firas.

**Critères d'acceptation de A1**

- [x] Section `peptide_geometry` de `structure_geometry.yaml`, une source par valeur, valeurs identiques au Tableau 18.3.2.3 d'Engh et Huber 2001.
- [x] `load_peptide_geometry` refuse toute valeur ou source manquante, toute convention non décidée et toute classe pour un composant non standard.
- [x] Garde `référence < max_c_n_distance ≤ CovalentCriteria.max_distance("C", "N")`, bornes exactes testées.
- [x] Référence 1,336 Å (σ 0,023) : configuration, tests, rapport d'extraction, `ARCHITECTURE.md` et bilan du module 3 mis à jour ; validations du module 3 et de l'étape C régénérées et comparées.
- [x] Revue de Firas du 28/11/2026 (16 h 53 UTC) : `CovalentCriteria` chargé d'abord et seul objet de validation du seuil, y compris pour un critère fourni ; cohérence de `imide_residues` (liste `{code, parent}`) vérifiée au chargement ; 1,329 Å présenté comme historique.
- [x] Tolérance (décision de Firas, 17 h 04 UTC) : 0,45 Å conservée, 0,30 Å non validée. À 0,30 Å, la borne C–N (1,77 Å) est sous le seuil de 1,80 Å : le test de sensibilité de l'étape C vérifie désormais ce refus par `ReferenceDataError` sur l'extraction, et le détecteur seul (`find_contacts`) reste testé sur toute la plage ; la validation de l'étape C inscrit le refus à 0,30 Å au lieu d'un décompte. Aucun paramètre de l'étape C modifié.
- [x] Revue finale de Firas avant fusion : fusion autorisée et faite le 28 novembre 2026 (PR #6, commit de fusion `5f06de8`).

**Critères d'acceptation de A2** (proposition A2 approuvée par Firas le 28 novembre 2026, arbitrages de 18 h 36 et 18 h 58 UTC)

- [x] `io/junction_geometry.py` : distance C–N, angles CA–C–N, O–C–N, C–N–CA et ω, calcul en `math` pur (sans numpy ni gemmi), accord avec gemmi à mieux que 1e-9 Å et 1e-6° sur toutes les jonctions des structures versionnées.
- [x] Aucun résultat masqué : chaque conformation compatible, chaque valeur brute et chaque constatation (`Finding`) sont gardées ; le statut principal suit la table de décision où les anomalies mesurables passent avant les manques (O absent et C–N–CA > 4σ : `atypical`, bloquant).
- [x] Aucune conformation choisie : statuts différents → `ambiguous_conformations`, bloquant (comparaison sur les statuts stricts, Q-B) ; occupation nulle jamais preuve.
- [x] Squelette α reconnu par la bibliothèque seule (20 codes standards, ou parent standard déclaré dans `imide_residues`) ; tout autre code, N-méthylés et aza-β³ compris, `not_assessable` ; `cis_not_classified` défini, bloquant et distinct des états Pro et Hyp (Q-A, Q-C).
- [x] Hors de la zone candidate (`overlap`, `ambiguous_distance`, `beyond_bond_window`), valeurs brutes gardées à l'état `unclassified`, sans classement (Q-D) ; fenêtres de distance et de ω vérifiées sans chevauchement (`ReferenceDataError`).
- [x] `blocks_by_default` porte sur toutes les constatations ; rien ne l'applique à l'extraction avant A3 (interprétation I1).
- [x] Étape C : `altlocs_compatible` public (`_compatible` gardé comme alias, même objet) et `occupancy_is_evidence`, utilisé par `assess_declared` à comportement identique (Q-E) ; validations du module 3 (136/136) et de l'étape C (158/158) identiques à `5f06de8`, chemins temporaires exclus.
- [x] Aucune constante décimale dans le module (test AST) ; défauts injectés tous détectés.
- [x] Revue finale de Firas avant fusion : fusion autorisée et faite le 28 novembre 2026 (PR #7, commit de fusion `ef3ac56`).

**Critères d'acceptation de A3** (proposition A3 approuvée par Firas le 28 novembre 2026, arbitrages Q-A3-1 à Q-A3-7, exigences E1 et E2)

- [x] Chaînes synthétiques des tests à jonctions trans idéales (`tests/ideal_backbone.py`), références lues dans `structure_geometry.yaml`, positions sur x inchangées ; aucune assertion existante modifiée (Q-A3-1).
- [x] `Junction.geometry`, `geometry_blocking` et `geometry_decision` distincts ; statut initial jamais modifié, caractère bloquant conservé après acceptation, dans le rapport, le journal, `Peptide.metadata["structure_geometry_accepted"]` et la CLI (E2).
- [x] `accept_geometry` nommée jonction par jonction, seulement pour les statuts levables ; jamais pour `overlap` ni `ambiguous_distance`, cherchés dans chaque constatation de chaque conformation (Q-A3-2, E1) ; `split` ne contourne pas `ambiguous_distance` (Q-A3-3) ; décision sans objet ou interdite refusée (`ConfigurationError`).
- [x] Un seuil C–N imposé n'est pas une acceptation géométrique : les deux tests de seuil imposé reçoivent `accept_geometry` explicite, assertions inchangées (Q-A3-4).
- [x] Occupation nulle jamais preuve de continuité : `_measure` utilise `occupancy_is_evidence`, étape C inchangée (Q-A3-5).
- [x] Validations : cause `junction_geometry` reconnue ; les 9 jonctions distinctes et leurs occurrences vérifiées exactement (module 3 : 14 occurrences, 157/157 contrôles ; étape C : 126 occurrences sur 9 analyses, 339/339) ; résultats identiques à `424af1f` hors ajouts de A3 et chemins temporaires (Q-A3-6).
- [x] Audit des niveaux hors périmètre (Q-A3-7) : `not_assessable` visible, non bloquant.
- [x] 1 043 tests, `ruff`, `mypy --strict` ; défauts injectés détectés (une mutation équivalente signalée).
- [x] Revue finale de Firas avant fusion : fusion autorisée et faite le 29 novembre 2026 (PR #9, commit de fusion `713790a`, parents `424af1f` et `86b9863`, arbre identique à `86b9863` ; CI 5/5 sur `86b9863`).

**Critères d'acceptation de A4.1** (arbitrage de Firas du 29 novembre 2026 : T1 catalogue manuel, test désigné d'avance, C1 ; A4.1 seule autorisée)

- [x] Exécuteur `validation/etape_a_mutations.py` : chaque défaut appliqué dans une copie temporaire neuve de `src/`, `tests/` et `pyproject.toml`, jamais dans le dépôt réel ; empreinte SHA-256 de `src/` et `git status` comparés avant et après (`IntegrityError`).
- [x] Origine du code exécuté vérifiée deux fois, par un greffon pytest dans le processus des tests (arrêt, code 97) et par l'exécuteur (`verify_origin`) ; l'installation editable ne fait jamais exécuter le vrai code (`IsolationError`).
- [x] UTF-8 explicite pour toute lecture, écriture et sous-processus (contrôle AST).
- [x] Issues : `killed` seulement sur assertion ou échec explicite de pytest d'un test désigné ; `killed_elsewhere`, `crashed`, `invalid` (import, syntaxe, collecte : jamais détecté), `timeout`, `survived`, `equivalent` et `not_evaluable` (jamais exécutés ni comptés).
- [x] Catalogue `validation/data/etape_a_mutants.yaml` vide à l'étape A4.1 ; couverture des résultats exigée seulement à l'étape A4.3 ; test de synchronisation dans la CI ordinaire.
- [x] Interruption (exception, `SIGKILL` sous POSIX) sans modification du dépôt ; `src/` identique octet pour octet à `5c90a11`.
- [x] Isolation des chemins (revues de Firas du 29 novembre 2026, 12 h 46 et 13 h 02 UTC) : tests désignés, sous-ensemble et cibles pytest strictement dans `tests/`, fichiers mutés strictement dans `src/` avec l'extension `.py` ; chemins absolus, `..`, barres obliques inverses et liens symboliques refusés ; résultats seulement dans `validation/results/*.yaml`, sans lien sur la racine, `validation/`, `validation/results/` ni le fichier ; chaque refus nomme sa cause réelle (`PathCause` : absent, casse, lien symbolique, redirection, hors du périmètre, extension).
- [x] Audit final (Firas, 29 novembre 2026, 13 h 29 UTC) : liens et jonctions détectés par l'attribut de réanalyse (`os.lstat`), sans dépendre de `Path.is_junction` absent de Python 3.11 ; résultats et fichier muté ouverts sans suivre de lien (descripteurs de répertoire et `O_NOFOLLOW` sous POSIX) puis vérifiés sur l'objet ouvert ; répertoire de travail unique, marqué et verrouillé, seuls les répertoires abandonnés (marqueur valide, même machine, verrou libre) étant supprimés au lancement suivant.
- [x] Revue de Firas (29 novembre 2026, 14 h 24 UTC) : cause d'un échec d'ouverture relue sur le disque (lien, composante qui n'est plus un répertoire, entrée qui n'est pas un fichier ordinaire), jamais d'`OSError` brut ni de « pas un lien » par défaut ; répertoire sans marqueur supprimé seulement s'il ne contient que son verrou, libre, et date de plus d'une heure ; fermeture du répertoire de travail qui ne masque jamais l'erreur d'origine.
- [x] Revue de Firas (29 novembre 2026, 15 h 03 UTC) : signalement de fermeture qui ne lève jamais (console non UTF-8 comprise) ; ancêtres remontés jusqu'au premier existant pour distinguer « pas un répertoire » d'une absence ; âge négatif d'un répertoire sans marqueur tenu pour récent ; sortie de pytest en UTF-8 dans la CI (`PYTHONIOENCODING`).
- [x] Revue finale de Firas avant fusion : approuvée le 29 novembre 2026 à 15 h 34 UTC (PR #11, CI 5/5 sur `acc5055`, 1 261 tests collectés par configuration, auto-mutants 66 sur 66, `src/` identique à `5c90a11`) ; fusion autorisée par commit de fusion.


**Critères d'acceptation de A4.2** (cadrage approuvé par Firas le 29 novembre 2026 à 17 h 39 UTC, arbitrages Q-A42-1 à Q-A42-9 ; aucune campagne en A4.2)

- [x] Catalogue `validation/data/etape_a_mutants.yaml` à l'étape `A4.2` : **108 défauts exécutables et 3 équivalents justifiés** (EQ-01, EQ-03, EQ-04), dans les six familles F1 à F6 ; chaque texte d'origine présent une seule fois dans le code de `main` (`check_sync`) et chaque test désigné existant (Q-A42-2 a).
- [x] EQ-02 refusé comme équivalent : exécuté comme défaut ordinaire sous l'identifiant F2-35 ; s'il survit, c'est un test manquant à présenter en A4.3 (Q-A42-4).
- [x] EQ-03 accepté sous condition : test de sécurité `test_eq_03_stays_equivalent_only_while_the_library_is_standard`, qui échoue dès qu'un résidu non standard entre dans la bibliothèque, avec un message qui renvoie à EQ-03 (Q-A42-4). EQ-01 et EQ-04 acceptés.
- [x] F2-34 et F5-03, survies probables, gardés et exécutés (Q-A42-5 a).
- [x] Seul fichier de données mutable : `src/pepforge/residues/data/structure_geometry.yaml` (`MUTABLE_DATA`), chemin exact, mêmes contrôles d'isolement qu'un `.py` ; un YAML muté illisible donne `invalid` sans lancer pytest ni écrire la copie ; les valeurs mutées n'existent que dans la copie et ne sont jamais présentées comme des paramètres (Q-A42-1 a).
- [x] Règle de la frame la plus interne (Q-A42-3 a, précisée par la revue de Firas du 29 novembre 2026, 18 h 01 UTC) : le traceback est remonté depuis la frame la plus interne en ignorant les frames hors de la copie (pytest, bibliothèque standard, dépendances) ; la première frame de la copie décide. Dans `src/`, une `AssertionError` (ou un échec pytest) donne `crashed`, libellé « arrêté par une garde du code », distinct d'un crash ordinaire, y compris quand elle vient d'une dépendance appelée depuis `src/` ; dans `tests/` (test, helper, `pytest.raises` « DID NOT RAISE » ou `match` en échec), c'est une détection ; aucune frame de la copie, jamais une détection. Les tests arrêtés par une garde restent nommés dans les résultats (`guarded`), même quand le défaut est `killed` (cas de F2-28).
- [x] Tests désignés au niveau de la fonction ; le rapport et la sortie de l'exécuteur nomment l'identifiant complet du cas paramétré en échec (Q-A42-6 a).
- [x] Origine de chaque défaut en commentaire YAML ; A3 M1 (F3-07) marqué « reconstruit, texte d'origine perdu » (Q-A42-7 a).
- [x] Auto-mutants de l'exécuteur rejoués, nouveaux compris (règle de garde, fichier de données, cas paramétré).
- [x] Aucun fichier de résultats `validation/results/etape_a*` ; `src/` et les fichiers YAML de référence identiques à `5d051be`.
- [x] Revue de Firas : approuvée le 29 novembre 2026 à 19 h 13 UTC (catalogue, règle de garde telle qu'en `67a0e48`, F2-28 `killed` sans retirer de test désigné) ; fusion par commit de fusion `d02a106` (parents `5d051be` et `67a0e48`, arbre identique à `67a0e48`).

**Exclusions de A4.2, reconnues comme dette explicite** (Q-A42-8) :

1. **Les 5 défauts de A2 sur l'exposition de l'étape C dans `connectivity.py`** : leurs textes exacts sont perdus (absents de l'historique conservé) ; les reconstruire reviendrait à inventer des défauts présentés comme ceux de A2.
2. **`covalent_geometry.yaml`** : données de l'étape C, hors du périmètre A1–A3 de l'étape A ; aucun défaut n'y est injecté, et l'exécuteur refuse ce fichier (`MUTABLE_DATA`).
3. **Défaut 39 du module 3** (`validation/module03_mutations.py`) : périmé depuis l'étape C, signalé et non corrigé ; il relève du module 3, pas du catalogue de l'étape A.


**Critères d'acceptation de A4.3** (approuvée par Firas le 29 novembre 2026 à 19 h 13 UTC, sous conditions)

- [x] Périmètre : campagne **Linux seulement** ; la campagne Windows reste en A4.4, par `workflow_dispatch`. (fait le 29 novembre 2026)
- [x] Le fichier de résultats `validation/results/etape_a_mutations.yaml` enregistre le commit, la plateforme, les versions de Python, pytest, gemmi et PyYAML, la durée totale et celle de chaque défaut. (fait le 29 novembre 2026)
- [x] Chaque défaut dont un échec a traversé une frame de gemmi ou de PyYAML est nommé dans les résultats, avec son classement ; limite reportée : une exception levée dans le code compilé de gemmi n'est visible que par la frame Python appelante. (fait le 29 novembre 2026)
- [x] `stage: A4.3` commis sur une branche partie du nouveau `main`, puis `--check-only`, puis la campagne ; rien n'est fusionné. (fait le 29 novembre 2026)
- [x] Si la référence non mutée échoue : arrêt, cause présentée à Firas, rien n'est modifié ; la référence n'a échoué dans aucune des deux campagnes. (fait le 29 novembre 2026)
- [x] Chaque issue autre que `killed`, et chaque garde nommée sur un défaut `killed`, présentée à Firas avec son analyse ; aucun test écrit et aucune équivalence déclarée avant son accord. (fait le 29 novembre 2026)
- [x] Livrables : fichier de résultats, synthèse par famille (F1 à F6) et par issue, durée réelle comparée à l'estimation (Linux : 1 min 15 à 18 min), intégrité du dépôt réel après la campagne. (fait le 29 novembre 2026)

- [x] Deux campagnes Linux (29 novembre 2026), Python 3.13.18, pytest 9.1.1, gemmi 0.7.5, PyYAML 6.0.3 :
  - **campagne 1 sur `129b4da`** : 103 défauts tués sur 108 exécutés (3 équivalents non exécutés), 130,7 s. F2-34, F2-35 et F5-03 ont survécu ; F1-14 (`ReferenceDataError`) et F4-09 (`IndexError`) ont fini en `crashed`. Résultats commis en `1e91f44`, puis remplacés ;
  - **campagne 2 sur `12960a6`** : **108 défauts tués sur 108**, aucune autre issue, 80,1 s. Seule garde nommée : F2-28, classement `killed` validé par Firas. Aucune traversée de gemmi ni de PyYAML. Résultats commis en `380c4db` : c'est le fichier retenu. Entre `12960a6` et `380c4db`, seul ce fichier a changé.
- [x] Cinq tests historiques complétés après l'accord de Firas (29 novembre 2026, 20 h 07 UTC), par ajouts seuls (26 lignes ajoutées, aucune retirée ni affaiblie), chacun dans la fonction déjà désignée par le catalogue, qui est inchangé :
  - F2-34 : `tests/test_junction_geometry.py::test_cis_pro_with_normal_measures_is_accepted_and_reported` (ω d'un cis-Pro accepté : `MeasureState.NORMAL`) ;
  - F2-35 : `tests/test_junction_geometry.py::test_twisted_x_pro_leaves_c_n_ca_not_assessable_and_stays_blocked_by_omega` (motif exact de la mesure C–N–CA non évaluable) ;
  - F5-03 : `tests/test_peptide_geometry_criteria.py::test_invalid_geometry_data_is_refused` (sources vide et faite d'espaces, ajoutées à `INVALID`) ;
  - F1-14 : `tests/test_peptide_geometry_criteria.py::test_threshold_bound_is_computed_from_step_c_criteria` (borne incluse de 1,92 Å affirmée, `ReferenceDataError` interceptée puis `pytest.fail`) ;
  - F4-09 : `tests/test_extraction_geometry.py::test_cli_refuses_a_blocking_junction_and_shows_its_geometry` (ligne « omega_twisted (bloquante) » et nombre de lignes affirmés avant tout accès par indice).
- [x] **Levée limitée de l'invariant des 1 043 tests identiques à `5c90a11`** : autorisée par Firas pour ces cinq corrections seulement, en ajouts. Partout ailleurs, l'invariant tient toujours.
- [x] Libellé de la console corrigé : « 108/108 exécutés (3 équivalents non exécutés) » ; le dénominateur ne compte que les défauts exécutés. Auto-mutants de l'exécuteur : 102 détectés sur 102 (dont le rétablissement de l'ancien dénominateur 103/111).
- [x] Intégrité : empreinte SHA-256 de `src/` identique avant et après les deux campagnes ; `src/` inchangé depuis `5d051be`.
- [ ] **A4.4 reste ouverte** : campagne Windows et `workflow_dispatch`, cadrage approuvé le 29 novembre 2026 (21 h 06 UTC), voir ci-dessous.

**Critères d'acceptation de A4.4** (cadrage approuvé par Firas le 29 novembre 2026 à 21 h 06 UTC : réponse (a) à Q-A44-1 à Q-A44-10, plus cinq conditions)

*A4.4a : workflow et comparaison, sans aucun résultat*

- [x] Workflow séparé `.github/workflows/etape-a-mutations.yml`, déclenché par `workflow_dispatch` seul (Q-A44-1 a, Q-A44-10 a) ; `permissions: contents: read`, aucun secret (condition 4) ; `tests.yml` inchangé.
- [x] Matrice `ubuntu-latest` et `windows-latest`, Python 3.13 (Q-A44-2 a), épinglé à 3.13.18 si le runner le propose ; sinon, la version exacte est reportée et l'écart signalé avant toute comparaison (condition 2). Fait : Python 3.13.18 sous Linux ; 3.13.18 absent sous Windows, 3.13.17 installé, écart présenté puis accepté par Firas (29 novembre 2026, 22 h 50 UTC).
- [x] pytest 9.1.1, gemmi 0.7.5 et PyYAML 6.0.3 épinglés dans le workflow seulement, égaux aux versions du fichier de référence (Q-A44-3 a, vérifié par un test).
- [x] Délai par défaut de 120 s sur les deux systèmes (Q-A44-7 a), sans réseau.
- [x] Résultats dans `etape_a_mutations_linux_ci.yaml` et `etape_a_mutations_windows.yaml` ; `etape_a_mutations.yaml` (référence R) inchangé (Q-A44-4 a).
- [x] Rapatriement par l'artifact du run ; en secours, le YAML et son empreinte SHA-256 sont recopiés dans le résumé et le journal du job, et l'empreinte est vérifiée. Le mode utilisé est signalé à Firas (condition 4). Fait : téléchargement de l'artifact refusé par le proxy du conteneur (403), YAML extraits des journaux, SHA-256 vérifiées (L `11e752bb…`, W `4a821398…`).
- [x] Option `--compare A B` de l'exécuteur (Q-A44-5 a), sans écriture. Une issue différente, un défaut présent d'un seul côté ou le motif différent d'un défaut non exécuté est **bloquant** (code 1). Une différence de `failing`, `guarded`, `killed_elsewhere` ou `third_party` avec la même issue **ne bloque pas** (code 3), mais elle est présentée à Firas avant la PR A4.4b (condition 3). Durées, commit et plateforme ne sont jamais comparés ; une version différente est signalée.
- [x] Identifiants de tests normalisés : séparateur `/`, et dans la partie paramétrée, échappements `\xe9`, `\u03c9`, `\U…` décodés, puis forme NFC. Normalisation testée et tenue par des auto-mutants (condition 3).
- [x] Tests de l'exécuteur et auto-mutants rejoués ; CI 5/5 ; présentation à Firas, fusion seulement après son accord (condition 5). Fait : 123/123 auto-mutants, CI 5/5 sur `fec103e`, PR #14 fusionnée (`d76584a`, accord de Firas 22 h 13 UTC).

*Lancement et comparaison, après la fusion de A4.4a*

- [x] Workflow lancé **une seule fois** sur `main` après la fusion (condition 5). Fait : run 46316641099 sur `d76584a` (29 novembre 2026, 22 h 14 UTC), deux jobs réussis.
- [x] Vérification avant comparaison (condition 1). Diff vide entre `12960a6` et le commit de la campagne pour `src/`, `validation/data/` et tous les fichiers de `tests/`, sauf `test_etape_a_mutations.py` et `test_etape_a_mutation_catalogue.py`. Pour ces deux fichiers, liste des tests ajoutés, et preuve qu'aucun test désigné ni le sous-ensemble ne change. Un changement de l'exécuteur entre R et L est permis : R contre L le mesure. Fait : (a) diff vide ; (b) 17 fonctions de test ajoutées à `test_etape_a_mutations.py`, aucune ligne retirée, `test_etape_a_mutation_catalogue.py` inchangé, catalogue et sous-ensemble identiques.
- [x] Comparaisons R contre L, puis L contre W. Une différence d'issue, entre R et L comme entre L et W, arrête tout (Q-A44-8 a) : une relance au plus pour séparer stable et intermittent (Q-A44-6 a), puis présentation, sans test écrit, sans équivalence déclarée et sans résultat retouché. Fait : R contre L, code 0, aucun écart ; L contre W, code 3, seul écart la version de Python. 108 `killed` et 3 `equivalent` sur les trois systèmes, garde F2-28 seule, aucune traversée tierce.
- [x] Résultats présentés à Firas avant d'ouvrir A4.4b (condition 5). Fait : revue acceptée par Firas le 30 novembre 2026 (21 h 50 UTC), sans second lancement.

*A4.4b : résultats et documentation (après accord)*

- [x] Résultats L et W, rapport de comparaison, durées de Windows comparées à l'estimation (3 à 35 min), intégrité de `src/` sur les deux systèmes. Fait : `validation/results/etape_a_mutations_linux_ci.yaml`, `…_windows.yaml`, `etape_a_mutations_comparaisons.md` (sorties de `--compare` telles quelles, synthèse R/L/W), `etape_a_mutations_ecart_et_integrite.md`. Durées : L 116,6 s, W 113,5 s (estimation Windows 3 à 35 min). Empreinte de `src/` identique avant et après sur chaque système ; celle de W diffère de R par les seules fins de ligne CRLF (cause reproduite).
- [x] `docs/ARCHITECTURE.md` (section 7, défauts injectés de l'étape A ; section 19.5) et `CLAUDE.md` (commandes, point d'attention) mis à jour (Q-A44-9 a). Fait : section 7.5 (avec le CRLF de Windows comme cause connue d'une empreinte différente) et section 19.5 ; `CLAUDE.md` mis à jour ; `.gitattributes` inchangé.

- [x] Remarques de Firas sur A4.4a (29 novembre 2026, 22 h 13 UTC), traitées en A4.4b :
  1. Barre oblique inverse littérale (`\\` écrite par pytest) jamais décodée comme un échappement. Test ajouté, en échec avant la correction, et auto-mutant détecté après.
  2. `pip freeze` dans le journal et dans l'artifact de chaque job. L'étape n'a **jamais tourné en CI** : elle s'appliquera au prochain lancement. Elle est vérifiée par un test statique du YAML.
  3. Intégrité après vérifiée depuis le journal, avant toute comparaison.

**Critères d'acceptation de A5** (cadrage accepté par Firas le 1er décembre 2026, 10 h 32 UTC, Q-A5-1 à Q-A5-11 ; critère du modèle 1 précisé à 10 h 44 UTC)

*A5.0 : table attendue, hors dépôt*

- [x] `files.rcsb.org` autorisé par Firas (environnement « files », 10 h 56 UTC), sans contournement auparavant ; 1ORC, 1G1Z, 1KV0 et 1NLS téléchargés en mmCIF et en PDB. Les 3 mmCIF conservés le 28 novembre ont le même SHA-256, donc la même révision, que le téléchargement canonique.
- [x] Mesure avec le code de `main` sous Python 3.13.18 et gemmi 0.7.5, versions inscrites ; chaque écart entre la mesure et les règles de A2 signalé séparément : **aucun**.
- [x] Traitement de l'altloc de 1KV0 B documenté (occupations 0,5, aucune conformation retenue, statut déterminé par la divergence des statuts) ; statut par modèle des entrées RMN distinct du modèle choisi par l'extraction.
- [x] Table présentée et approuvée avant toute branche (11 h 06 UTC).

*A5a : validation* (PR #16, fusionnée, `83b6835`)

- [x] Chaque jonction de chaque modèle a le statut, les constatations et le caractère bloquant de la table attendue approuvée.
- [x] Modèle 1 des fichiers existants : les 9 jonctions bloquantes connues (14 occurrences) retrouvées à l'identique, et aucune autre.
- [x] Autres modèles des entrées RMN (1AS5, 1G1Z) : jonctions bloquantes comparées à l'identique, modèle par modèle.
- [x] Chaque paire PDB/mmCIF (1A8O, 2XHE, 1LCD, 1ORC, 1G1Z, 1KV0, 1NLS, `capped_peptide`) : mêmes jonctions, statuts et constatations ; écart maximal des mesures nul.
- [x] Fichiers versionnés : les 8 téléchargements canoniques, `gzip -n -9`, SHA-256, révision et date dans le README.
- [x] Provenance complète (URL, SHA-256, révision, gemmi 0.7.5, Python 3.13.18) ; `src/` inchangé (`tree_digest` `174202ab…c6a194`).
- [x] Validations du module 3 (157/157) et de l'étape C (339/339) identiques ; catalogue des défauts injectés synchronisé (`--check-only`).
- [x] 16 tests hors réseau (Q-A5-7) ; 252 contrôles, aucun échec ; 9 défauts injectés dans la validation, tous détectés ; CI 5/5 (Linux 1 367 + 4 sautés, Windows 1 362 + 9 sautés).
- [x] Revue de Firas : acceptée le 1er décembre 2026 (11 h 31 UTC), fusion par commit de fusion `83b6835` (parents `3bf4bb1` et `316a41a`, arbre identique à `316a41a`).

*A5b : bilan et documents*

- [x] Bilan `docs/bilans/etape-a-geometrie-jonctions.md` au format imposé, avec les limitations décidées par Firas : modèle 1 seul dans la validation du module 3, HYP sans référence, statuts jamais observés en réel, `pip freeze` jamais exécuté en CI, altloc de 1KV0 B non résolu.
- [x] `docs/ARCHITECTURE.md` (section 7.6), `CLAUDE.md` (commande, point d'attention) et ce plan mis à jour.
- [x] Revue de Firas : acceptée le 1er décembre 2026 (11 h 36 UTC) ; statut de l'étape A : **TERMINÉ ET VALIDÉ**, approuvé par Firas au titre de la règle Q-A5-11.

---

## Étape B — Sélection dans une structure importée (`structure_selection`)

**Statut : TERMINÉ ET VALIDÉ** (1er décembre 2026). Approuvé par Firas le 1er décembre 2026 à 14 h 09 UTC ; [bilan](bilans/etape-b-selection-structure.md). Complément du module 3, après l'étape A (ordre C, A, B fixé par Firas le 27 novembre 2026). Cadrage accepté par Firas le 1er décembre 2026 (12 h 01 UTC), recommandations Q-B1 à Q-B11 et trois précisions (mélange de conformations refusé sauf déclaration, forme par chaîne refusée dès qu'un résidu n'a pas l'étiquette demandée, révision inscrite et rapportée dans un refus d'empreinte). Table attendue B0 acceptée le 1er décembre 2026 (12 h 05 UTC), avec cinq précisions : 39 cas numérotés, règle des chaînes sélectionnées, refus marqués « règle » à obtenir réellement en B3, changement de comportement P-2 documenté, cas « un seul résidu sans l'étiquette demandée » obligatoire dans les tests de B2.

**Objectif** : faire de la sélection dans une structure importée (empreinte, révision, modèle, chaînes, décisions d'extraction, conformations alternatives) une décision écrite dans `PrepConfig`, pour qu'une préparation partie d'un fichier se relance depuis le seul YAML (règle 8). Reprend trois points laissés par l'étape A : altloc non résolu (1KV0 B), choix du modèle RMN, conformations alternatives résolues à la sortie de la sélection.

**Changement du plan (Q-B4, accepté par Firas)** : le choix des conformations alternatives est appliqué dès B2, par un filtre journalisé avant l'extraction, pour que la géométrie de A3 soit jugée sur la conformation retenue. Le `StructureModifier` « résolution des conformations alternatives » de l'étape 5 se réduit donc à ce qui reste de la reconstruction. Le contrôle formel « conformations alternatives résolues » reste à l'étape 4 et devra concorder avec B.

**Sous-étapes** : B0 (table attendue, hors dépôt, acceptée), B1 (bloc `StructureSelection` dans `PrepConfig`, PR #19, fusionnée : `156c1c3`), B2 (`StructureInputStage`, application, CLI, PR #20, fusionnée : `e847846`), B3 (validation `validation/etape_b_selection.py`, défauts injectés, bilan, PR #21). Chacune présentée à Firas avant fusion.

**Critères d'acceptation de B1**

- [x] `StructureSelection` dans `config.py`, champ `PrepConfig.structure_selection` ; `input_structure` inchangé ; matrice de dépendances inchangée (`config` ne dépend que d'`exceptions`).
- [x] Aucun choix implicite : SHA-256, révision (ou `undeclared`), modèle et chaînes sont des décisions manquantes tant qu'ils sont absents (cas C-1 et C-2 de B0) ; un bloc sans structure est refusé.
- [x] Clé inconnue, étiquette non textuelle ou de plus d'un caractère, SHA-256, modèle ou identifiant invalides : `ConfigurationError` (cas C-3).
- [x] Règle des chaînes sélectionnées : choix d'altloc ou décision visant une chaîne non sélectionnée refusés ; forme par chaîne et forme par résidu exclusives pour une même chaîne.
- [x] Mélange déclaré admis seulement entre deux choix par résidu d'étiquettes différentes ; sinon décision sans objet.
- [x] Aller-retour YAML sans perte (forme du cas C-4) ; les décisions par chaîne relues par `ChainDecisions.from_dict` sans perte.
- [x] 24 tests (`tests/test_structure_selection.py`) ; 11 défauts injectés dans `config.py`, tous détectés ; suite complète, `ruff`, `mypy --strict`.
- [x] Validation de l'étape A toujours à 252/252 : son contrôle « `src/` inchangé », qui échouait depuis B1, porte désormais sur les seuls fichiers de l'étape A (SHA-256 de chacun), décision de Firas du 1er décembre 2026.
- [x] Revue de Firas avant fusion (acceptée le 1er décembre 2026, 12 h 38 UTC).

**Critères d'acceptation de B2** (consignes de Firas du 1er décembre 2026, 12 h 38 UTC : filtre dans un nouveau module de `io`, aucun des cinq fichiers de l'étape A modifié)

- [x] Révision lue dans le fichier : dernière ligne de `_pdbx_audit_revision_history` (mmCIF, `5 (1.4, 2024-10-30)`) ou plus grand `REVDAT` (PDB, `5 (30-OCT-24)`), `undeclared` sinon ; inscrite dans `Structure.metadata` et au journal de lecture.
- [x] `io/altloc_selection.py` (nouveau module) : choix par résidu ou par chaîne ; refus nommés « non résolu » (tous les résidus nommés), étiquette absente (aucun repli, y compris un seul résidu), mélange non déclaré, décision sans objet, microhétérogénéité ; étiquette effacée, étiquette d'origine et occupation gardées ; altlocs des chaînes non sélectionnées intacts ; sortie vérifiée sans altloc.
- [x] `StructureInputStage` : bloc complet, SHA-256 du contenu décompressé (décision de Firas du 1er décembre 2026 ; l'empreinte d'un `.gz` n'est que journalisée ; même contenu recompressé à un autre niveau accepté, contenu modifié refusé ; le refus dit si la révision a changé, est inchangée ou non déclarée), modèle déclaré, révision, statut des jonctions avant la sélection, filtre, extraction existante avec les décisions par chaîne. La préparation se relance depuis le seul YAML (cas C-4).
- [x] CLI : `--altloc`, `--mixed`, `--write-selection`, `--selection` ; sans ces options, `inspect` garde son comportement du module 3.
- [x] Cas « un seul résidu sans l'étiquette demandée » sur un fichier synthétique (précision 5 de B0).
- [x] P-2 documenté dans `ARCHITECTURE.md` (section 5.7), avec sa cause (Q-B7).
- [x] Les cinq fichiers de l'étape A inchangés (validation A5 : 252/252) ; catalogue des défauts injectés synchronisé (111 défauts).
- [x] 41 tests (`tests/test_structure_input.py`) ; 21 défauts injectés dans le code de B2, tous détectés ; suite complète, `ruff`, `mypy --strict`.
- [x] Revue de Firas avant fusion (acceptée le 1er décembre 2026, 13 h 38 UTC ; PR #20 fusionnée : `e847846`).

**Critères d'acceptation de B3** (consignes de Firas du 1er décembre 2026, 13 h 42 UTC)

- [x] `validation/etape_b_selection.py` compare chacun des 39 cas de B0 à la table versionnée avant la première exécution (`validation/data/etape_b_selection_expected.yaml`, `294a01a`) ; les 25 cas marqués « règle » sont obtenus par le code de B2. Résultat : 149 contrôles, aucun échec.
- [x] Écarts de la première exécution présentés avant toute modification de la table et tranchés par Firas (13 h 49 et 13 h 51 UTC) : B-5 erreur de recopie, B-6 fait nouveau, W-2 comparé en entier sauf neuf distances nommées impliquant un atome à altloc.
- [x] Défauts injectés sur la sélection : 15, dont les cinq demandés (non résolu accepté, mélange non déclaré accepté, choix par l'occupation, SHA-256 du `.gz`, chaîne non sélectionnée filtrée) ; 13 détectés par la validation, D10 et D13 (absents de B0) détectés par les tests unitaires.
- [x] Validations du module 3 (157/157), de l'étape C (339/339) et de l'étape A (252/252) inchangées.
- [x] Bilan `docs/bilans/etape-b-selection-structure.md` : limitations du cadrage, P-2, changement du plan Q-B4 ; `ARCHITECTURE.md` (section 7.7) et `CLAUDE.md` à jour.
- [x] Revue de Firas avant fusion, et approbation du statut (1er décembre 2026, 14 h 09 UTC).

---

## Étape 4 — Contrôles de structure

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (3 décembre 2026). Approuvé par Firas le 3 décembre 2026 à 17 h 17 UTC (revue de la PR #26 : « Module 4 : TERMINÉ ET VALIDÉ, avec limitations ») ; [bilan](bilans/module-04-controles-qualite.md). L'étape 5 ne commence pas sans instruction de Firas.

**Objectif** : disposer de tous les contrôles de la section « Structure » de la checklist 04, applicables à n'importe quelle `Structure`.

**Modules** : `checks`, `residues/data/` (atomes attendus par résidu).

**Livrables** : contrôles « résidus attendus », « atomes lourds manquants », « hydrogènes présents », « conformations alternatives résolues », « extrémités conformes au peptide », « stéréochimie des carbones alpha », « chevauchements atomiques ». Données des atomes attendus tirées d'une source publiée (ex. dictionnaire des composants chimiques de la PDB), avec la version.

**Critères d'acceptation**

- [x] Chaque item automatisable de la section « Structure » de la checklist 04 a un contrôle et l'indique dans `checklist_item` (M4.4). Limitations : la conformité du nombre de résidus à la séquence voulue et la présence des liaisons dans la topologie produite attendent l'étape 7 (`inventory.*`) ; les hydrogènes, l'étape 5.
- [x] Les lignes du catalogue de la [section 17.2](ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses) relevant de la lecture PDB sont couvertes : conformations alternatives résolues (`structure.altlocs_resolved`), continuité de la chaîne (jonctions de l'étape A, `structure.junction_assessment`), atomes manquants (`structure.missing_heavy_atoms`).
- [x] Chaque contrôle a un test `PASS` et un test `FAIL`, sauf `structure.hydrogens` et `structure.clashes_intrachain`, `NOT_VERIFIED` jusqu'à l'étape 5 (limitation du bilan).
- [x] Les seuils viennent de fichiers de données sourcés (`covalent_geometry.yaml`, `structure_geometry.yaml`, CCD versionné), pas du code. La borne de chevauchement (> 0,4 Å, Chen et al. 2010) n'est encore citée que dans un message : elle entrera dans un fichier de données à l'étape 5, qui l'appliquera ; la coordonnée aberrante et la planéité restent sans seuil (limitations du bilan).

**Tests** : U (structures construites à la main, correctes et volontairement défectueuses) ; V : structures publiques connues.

**Revue** : Firas relit les seuils et leurs sources.

**Découpage décidé (Firas, 2 décembre 2026, Q-M4-9)** : M4.0 hors dépôt (sources, entrées du CCD, table attendue, acceptée le 2 décembre 2026 à 14 h 55 UTC), puis une PR par étape, chacune présentée avant fusion : M4.1 socle, M4.2 contrôles de structure, M4.3 contrôles de fin de script, M4.4 validation et bilan. Cadrage, arbitrages et table attendue : fichiers de travail du module 4 (`cadrage-module-04.md`, `m4.0/`).

**M4.1 — Socle** (terminée le 3 décembre 2026 : PR #22 fusionnée après trois passages de l'agent `verificateur` et une revue de code ; accord de Firas du 3 décembre 2026, 09 h 11 UTC)

- [x] `Status.NOT_VERIFIED`, distinct de `WARN`, jamais compté comme réussi ; un contrôle non exécuté reste `FAIL` (Q-M4-1).
- [x] Poids selon le niveau dans `audit()` (`Control.not_verified_fails_from`) : non bloquant aux niveaux 0 et 1, `FAIL` à partir du niveau 2 sans décision explicite (Q-M4-3).
- [x] Traduction de `not_assessable` dans `pipeline` (`structure.junction_assessment`, `STRUCTURE_INPUT_CHECKS`), matrice de dépendances inchangée (Q-M4-2).
- [x] Décision par jonction `structure_selection.accept_not_assessable`, justification obligatoire, décision sans objet refusée, statut inchangé, rapportée dans l'audit.
- [x] Catalogue : les cinq contrôles de M4.2 inscrits, rapportés « pas encore implémenté » d'ici là ; les quatre contrôles de fin de script inscrits aussi (ligne suivante).
- [x] Face attendue obligatoire pour chaque contrôle du catalogue (`Control.expected_face`), reprise dans les détails de chaque échec de l'audit (`face_attendue`), y compris le « non vérifié sans décision » du niveau ≥ 2 ; complément demandé par Firas le 3 décembre 2026.
- [x] Contrôles de fin de script inscrits dès M4.1 (demande de Firas du 3 décembre 2026, avancée sur M4.3) : `script.net_charge`, `script.atom_count`, `script.missing_parameters`, `script.termini`, niveau 0, rapportés `FAIL` « pas encore implémenté dans PepForge (7) » jusqu'à l'étape 7. M4.3 calculera leur face attendue (charge, atomes, extrémités) ; la face produite reste à l'étape 7.
- [x] Étape capable de juger chaque jonction non jugée, dans le résultat de `structure.junction_assessment` (`jugeable par <jonction>`) : 11D pour un aza-β³, aucune étape pour HYP, MSE et les N-méthylés (décision explicite seulement). Tant que la bibliothèque aza-β³ n'existe pas (étape 11), un aza-β³ n'est pas distinguable de MSE ou d'un N-méthylé : le texte nomme les deux cas.
- [x] `capped_peptide` gardé tel quel et documenté (Cα D involontaire, cas `FAIL` de chiralité) ; `capped_l_peptide`, en L partout, ajouté pour le cas `PASS`, chiralité mesurée avant usage (`tests/data/structures/README.md`).
- [x] Validations du module 3 (157/157), de l'étape C (339/339), de l'étape A (252/252) et de l'étape B (149/149) : mêmes verdicts, aucun échec. Seul écart textuel : le motif du cas C-3 de B liste la nouvelle clé `accept_not_assessable`.
- [x] Tests : 1 484 réussis et 4 sautés sous Linux, 1 479 et 9 sautés sous Windows (CI 5/5) ; `tests/test_module04_socle.py` : 50 tests ; défauts injectés du complément : 10 sur 10 détectés.
- [x] Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 5 constats. Corrigés : jonction X–PRO tordue entre squelettes standards (plus d'exception, « aucune étape »), clé `non_décidées` absente traitée en échec fermé, texte `UNKNOWN` générique (D-acides aminés, résidus modifiés), décision sans objet jugée sur les chaînes analysées (texte aligné sur le contrôle). Non corrigé : `structure.junction_assessment` exigé au niveau 0 même pour une préparation partie d'une séquence (le catalogue n'a pas de notion de voie d'entrée) ; reporté en M4.2 par Firas (3 décembre 2026, 09 h 11 UTC), traité en M4.2a.
- [x] Revue de Firas avant fusion (3 décembre 2026).

**M4.2 — Contrôles de structure** (conception acceptée par Firas le 3 décembre 2026, 10 h 26 UTC, Q-M42-1 à 5 selon les recommandations, avec trois précisions ; livrée en deux PR, Q-M42-5)

**M4.2a — Applicabilité selon la voie d'entrée** (terminée le 3 décembre 2026 : PR #23 acceptée par Firas)

- [x] Voie d'entrée `InputRoute` (`sequence`, `structure_3d`, `chemical_structure`) dans `config`, matrice de dépendances inchangée ; lue dans le champ d'entrée par `PrepConfig.input_route()`, jamais une décision de plus, inscrite dans le YAML (`input_route`) et vérifiée à la relecture (Q-M42-1). Voie structure chimique déclarée, configuration refusée avant l'étape 11A (Q-M42-4).
- [x] **Règle provisoire** (précision 2 de Firas) : `sequence` et `input_structure` donnés ensemble sont refusés par une `ConfigurationError` nommée. Le cas principal de la thèse, une substitution aza-β³ dans un peptide tiré d'un complexe, pourra demander une structure **et** une description des modifications : ce cas sera conçu le moment venu, pas contourné.
- [x] `Status.NOT_APPLICABLE`, distinct des quatre autres états, jamais compté réussi ; posé par `audit()` seul, à partir de la voie (argument obligatoire) et de `Control.routes` (obligatoire pour chaque contrôle), jamais déduit d'un résultat absent. Résultat produit pour un contrôle non applicable, ou `NOT_APPLICABLE` produit par un contrôle d'étape : `FAIL` « incohérent » ; `run_stage` refuse un contrôle d'étape qui le rendrait.
- [x] Catalogue : `structure.junction_assessment` et `structure.altlocs_resolved` propres à la voie structure 3D, les 27 autres contrôles aux trois voies (Q-M42-2 : les contrôles de structure restent en échec dans la voie séquence jusqu'à l'étape 5). Seule la voie est traitée ici ; objectif et contenu suivront (Q-M42-3).
- [x] **Verdict d'un niveau** (précision 1 de Firas, revue avant fusion du 3 décembre 2026) : un niveau est atteint si et seulement si chaque contrôle applicable à la voie est `PASS` ou `WARN` ; `NOT_VERIFIED` et `FAIL` le rendent non atteint, y compris au niveau 0 ; `NOT_APPLICABLE` ne bloque pas le niveau et n'est jamais compté réussi. Le message distingue « non atteint » de « bloqué » (un `NOT_VERIFIED` seul au niveau 0 ne bloque ni l'étape ni l'audit) et compte séparément avertissements, non vérifiés et non applicables. Testé : `WARN` seul → atteint ; `NOT_VERIFIED` seul → non atteint, étape non bloquée.
- [x] Résultats hors catalogue (`protonation.*`, etc.) : comptés et affichés sans décider du verdict (accepté par Firas pour l'instant) ; un `FAIL` hors catalogue figure en tête de l'audit avec la mention « hors catalogue, non pris en compte dans le verdict ».
- [x] Interface (précision 3 de Firas) : `NOT_APPLICABLE` ajouté dans `ARCHITECTURE.md`, section 21, aux états qui se distinguent autrement que par la couleur.
- [x] Tests : 1 524 réussis et 4 sautés sous Linux en local (1 484 + 40) ; `tests/test_module04_applicabilite.py` : 40 tests. Défauts injectés : 38 sur 38 détectés par les tests (25 avant la revue de Firas, 13 ajoutés pour ses deux précisions et la revue du différentiel).
- [x] Validations du module 3 (157/157), de l'étape C (339/339), de l'étape A (252/252) et de l'étape B (149/149) : mêmes verdicts, aucun échec.
- [x] Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 8 constats, tous corrigés : deux entrées posées après construction (refus aussi dans `input_route()` et `to_dict()`), résultats en double (`FAIL` « incohérent » au lieu de « le dernier gagne »), résultats hors catalogue (conservés et comptés, sans décider du verdict), `unavailable` filtrable par voie, verdict calculé depuis ses résultats, voie absente en `ConfigurationError`, `input_route` omis du modèle vide, étape « M4.2b » pour `structure.geometry`.
- [x] CI 5/5 sur b5dbf3a (Linux 1 520 + 4 sautés, Windows 1 515 + 9 sautés) ; agent `verificateur` : aucun écart.
- [x] Après les précisions de Firas : CI 5/5 sur 4df2c66 (Linux 1 524 + 4 sautés, Windows 1 519 + 9 sautés) ; agent `verificateur` : aucun écart.
- [x] Revue du différentiel des précisions de Firas (`/code-review`, niveau high, 3 décembre 2026) : 5 constats, tous corrigés : étape arrêtée par un `FAIL` hors catalogue jamais dite « non bloquée » (`stage_failures`), définition de « audit bloqué » alignée sur ce qui est compté, `FAIL` d'un contrôle d'un niveau non demandé placé en tête (constat antérieur), libellé « aucun contrôle applicable », `NOT_APPLICABLE` produit hors catalogue placé en tête comme incohérent.
- [x] Revue de Firas avant fusion : PR #23 acceptée le 3 décembre 2026 (11 h 03 UTC) avec deux précisions (verdict PASS ou WARN, `FAIL` hors catalogue en tête de l'audit), appliquées ; fusion autorisée si CI 5/5 et aucun écart.

**M4.2b — Les cinq contrôles de structure et les chevauchements** (terminée le 3 décembre 2026 : PR #24 acceptée par Firas à 12 h 57 UTC ; conception acceptée le 3 décembre 2026, 11 h 31 UTC, Q-M42b-1 à 9 selon les recommandations, avec précisions)

- [x] CCD versionné (Q-M42b-9) : 25 CIF (20 standards, ACE, NH2, NME, HYP, MSE) dans `src/pepforge/residues/data/ccd/`, octet pour octet (`-text`), `SHA256SUMS`, `provenance.tsv` et `provenance.md` ; table dérivée `ccd_components.yaml` produite par `validation/ccd_components.py` et recomparée aux CIF (contenu et SHA-256) par `tests/test_ccd_components.py`.
- [x] HYP et MSE ajoutés (Q-M42b-4), téléchargés le 3 décembre 2026 à 11:31:56 UTC depuis `files.rcsb.org/ligands/download` ; centres de HYP vérifiés avant usage (CA `S`, CG `R`) ; atomes et chiralité seulement, jonction toujours `not_assessable` (décision explicite au niveau ≥ 2) ; N-méthylés `NOT_VERIFIED`.
- [x] Catégorie typée des refus de B (Q-M42b-1) : `RefusalCategory` (non résolu, mélange, étiquette absente, empreinte, révision, décision, microhétérogénéité, sortie non résolue), une par motif dans `SelectionRefusedError.categories`, testée sur chaque catégorie ; verdicts des 149 cas de B inchangés. Modèle absent et configuration incomplète restent `StructureFormatError` et `ConfigurationError` (pas des refus de sélection).
- [x] `structure.altlocs_resolved` : relecture de la sortie ; refus « non résolu » → `FAIL` « altloc ouvert », autre refus → `FAIL` « non exécuté » avec la cause (`run_structure_input`).
- [x] `structure.missing_heavy_atoms` : CCD hors atomes partants ; 1ORC A et 6WQA A en échec, 1KV0 B, 1G1Z, 1NLS A et `capped_l_peptide` réussis.
- [x] `structure.terminal_caps` : règle d'atomes lourds et de liaisons (NH2, NME, ACE) ; règle FAIL/WARN écrite dans la face attendue (Q-M42b-2) ; cas `FAIL` synthétiques : N–C déclaré amide, NME à N seul, `NHE` portant CHES, acétyle sans O (Q-M42b-3).
- [x] `structure.chirality` : signe seul, borne de planéité « à déterminer » (Q-M42b-5) ; `capped_l_peptide` réussi (6 centres), `capped_peptide` en échec (CYS2:CA ; ALA1:CA et CYS2:CA en conformation B), miroir entier en échec, voisin absent `NOT_VERIFIED`.
- [x] `structure.hydrogens` et `structure.clashes_intrachain` : `NOT_VERIFIED` avant l'étape 5 ; le niveau 0 n'est pas atteint avant l'étape 5, et le message du verdict le dit explicitement.
- [x] `structure.geometry` retiré, remplacé par `structure.clashes_intrachain` (Q-M42b-7) ; retrait tracé dans le catalogue A4 (en-tête de `validation/data/etape_a_mutants.yaml`, aucun défaut ne le visait, 111 inchangés).
- [ ] **Coordonnée aberrante** (ancienne partie de `structure.geometry`, ARCHITECTURE 18.2 point 7) : **à définir avec une source**, aucun seuil choisi par défaut. Voir la section [« Critères en attente d'une étape »](#critères-en-attente-dune-étape).
- [x] Axe objectif (Q-M42b-8) : `Control.goals` ; objectif lu dans la configuration, jamais déduit ; `structure.clashes_interface` et `experiment.affinity` `NOT_APPLICABLE` pour un peptide libre, `FAIL` « pas encore implémenté » pour un complexe (12 pour l'interface).
- [x] Validations du module 3 (157/157), de l'étape C (339/339), de l'étape A (252/252) et de l'étape B (149/149) : mêmes verdicts ; cinq fichiers de l'étape A intacts ; catalogue A4 synchronisé (111).
- [x] Tests : 1 589 réussis et 4 sautés sous Linux en local ; `tests/test_module04_structure_checks.py` (55) et `tests/test_ccd_components.py` (9). Défauts injectés : 47 (44 détectés au premier passage ; S13, S14 et S22 ont révélé trois lacunes, comblées par trois tests), puis 9 sur les corrections de la revue : 56 sur 56 détectés.
- [x] Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 8 constats, tous corrigés : groupes terminaux jugés par nom dans `missing_heavy_atoms` (NME `CH3` d'un moteur, important : renvoyés à `terminal_caps`), permutations sans borne (`CapTooLargeError`, `FAIL` « non jugé »), `SelectionRefusedError` non sérialisable (`__reduce__`), `ValueError` nu au chargement du CCD (`ReferenceDataError`, source exigée), coordonnées idéales `?` (refus à la dérivation), « comportement attendu » à côté d'un échec (supprimé), docstring du deutérium, refus inscrit pour un contrôle non demandé.
- [x] **Limite constatée, non corrigée** (demande de Firas du 3 décembre 2026, 12 h 57 UTC) : les chaînes contenant HYP ou MSE sont encore refusées par l'extraction (bibliothèque de résidus) ; ces deux résidus ne sont jugés que par les fonctions pures (`missing_heavy_atoms`, `chirality`), et le contrôle de bout en bout sur 1G1Z reste à faire. Reporté comme critère de l'étape qui étendra la bibliothèque aux résidus modifiés (ci-dessous). Aucune référence géométrique n'est ajoutée pour eux.
- [x] Revue de Firas avant fusion : PR #24 acceptée le 3 décembre 2026 (12 h 57 UTC), avec l'ajout de la limite ci-dessus ; fusion autorisée si CI 5/5 et arbre identique.

**Critère reporté à l'étape qui étendra la bibliothèque aux résidus modifiés (HYP, MSE ; étape pas encore fixée au plan)**

- [ ] Une chaîne contenant HYP ou MSE est acceptée par l'extraction, et `structure.missing_heavy_atoms` et `structure.chirality` sont vérifiés de bout en bout sur 1G1Z (HYP), pas seulement par les fonctions pures. La jonction reste `not_assessable` : aucune référence géométrique publiée n'est ajoutée pour ces résidus sans source.

**M4.3 — Face attendue des contrôles de fin de script** (terminée le 3 décembre 2026 : PR #25 acceptée par Firas à 13 h 41 UTC ; conception acceptée le 3 décembre 2026, 13 h 03 UTC, Q-M43-1 à 3 selon les recommandations, avec précisions)

- [x] `pipeline/script_expectations.py` : face attendue des quatre contrôles `script.*` calculée dans `pipeline` (lecture du CCD versionné), matrice de dépendances inchangée (Q-M43-2) ; face produite toujours `FAIL` « pas encore implémenté dans PepForge (7) », face calculée dans les détails.
- [x] `script.atom_count` : atomes lourds seulement (Q-M43-1), atomes lourds non partants de chaque résidu, OXT de l'acide C-terminal libre tiré des atomes partants lourds du CCD (table dérivée étendue : `leaving_heavy_atoms`, `leaving_heavy_bonds`), atomes du groupe terminal déclaré (ACE, NH2, NME) ; hydrogènes renvoyés à l'étape 6, mention dans la face attendue. Compte à la main vérifié par un test : `capped_l_peptide` 34 (3 + 5 + 6 + 7 + 8 + 4 + 1, égal aux atomes lourds du fichier) ; `AG` libre 10 (OXT au C-terminal seulement).
- [x] `script.net_charge` : charge du module 2 au pH lu dans la configuration, détail et somme de chaque groupe ionisable et de chaque extrémité ; complexe par chaîne puis au total ; pH et objectif lus, jamais déduits.
- [x] `script.termini` : atomes lourds, éléments et liaisons de chaque extrémité, jamais le nom d'un résidu (`NHE` n'est jamais un indice).
- [x] `script.missing_parameters` : « aucun paramètre manquant », sans calcul.
- [x] `FAIL` « non calculable (11) » (Q-M43-3), distinct de « pas encore implémenté (7) », avec la liste des résidus, modifications ou cyclisations en cause ; extrémité non observée : « non calculable » sans étape.
- [x] Validations du module 3 (157/157), de l'étape C (339/339), de l'étape A (252/252) et de l'étape B (149/149) : mêmes verdicts ; cinq fichiers de l'étape A intacts ; catalogue A4 synchronisé (111) ; table du CCD conforme aux 25 CIF.
- [x] Tests : 1 623 réussis et 4 sautés sous Linux en local ; 33 nouveaux : `tests/test_module04_script_expectations.py` (32), un test ajouté à `tests/test_ccd_components.py`. Défauts injectés : 42 sur 42 détectés (36, puis 6 sur les corrections de la revue).
- [x] Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 6 constats, tous corrigés : identité du peptide protoné sans ses ponts disulfure (important : un pont absent change la charge attendue), nombre de chaînes vérifié seulement pour la charge d'un peptide libre (important : désormais `ConfigurationError` pour les quatre contrôles, peptide libre = une chaîne, complexe = au moins deux), groupe terminal du CCD (ACE, NH2, NME) accepté comme résidu de chaîne, lien `C–OXT` dans l'ordre du CCD au lieu de `OXT–C`, clés de détails d'une chaîne pouvant écraser un total, côté d'extrémité non vérifié.
- [x] Ponts disulfure (condition de Firas du 3 décembre 2026, 13 h 41 UTC) : test sur CAAC à pH 9, une Cys engagée dans un pont n'entre pas dans la charge comme thiol ionisable (−3 sans pont, −1 avec le pont 1–4), et le compte d'atomes lourds ne change pas (23 dans les deux cas, SG présent).
- [x] Validations relancées sur la tête finale, après les corrections de la revue (condition de Firas) : résultats dans le corps de la PR #25.
- [x] Revue de Firas avant fusion : PR #25 acceptée le 3 décembre 2026 (13 h 41 UTC) sous trois conditions (validations sur la tête finale, point ouvert de l'extrémité non observée, test des ponts disulfure) ; fusion autorisée si CI 5/5 et arbre identique.

**Point ouvert (étape pas encore fixée au plan) : état chimique d'une extrémité non observée**

- [ ] Aucune étape ne fixe encore l'état chimique d'une extrémité non observée (`unobserved`, bord d'un segment extrait d'une structure). D'ici là, la face attendue de `script.atom_count`, `script.net_charge` et `script.termini` est un `FAIL` « non calculable » sans numéro d'étape (accepté par Firas le 3 décembre 2026, 13 h 41 UTC), et la protonation la refuse.

**M4.4 — Validation et bilan** (terminée le 3 décembre 2026 : PR #26 acceptée par Firas à 17 h 17 UTC ; contenu accepté par Firas le 3 décembre 2026, 13 h 46 UTC, Q-M44-1 à 4 selon les recommandations ; trois cartes du même jour, 13 h 47 et 13 h 55 UTC)

- [x] Concordance complète des 39 cas de B avec `structure.altlocs_resolved` dans `validation/module04_checks.py` (Q-M42b-6 de Firas) : 21 `PASS`, 4 `FAIL` « altloc ouvert », 8 `FAIL` « non exécuté » avec la catégorie typée du refus, 6 sans résultat.
- [x] **Table M4.0 amendée** (carte de Firas, 13 h 55 UTC) : pour les 12 refus d'extraction **après** une sélection réussie (B-3, B-5, B-6, B-9b, B-10, W-1, W-2, D-1, M-2 à M-5), la sélection reste jugée (`PASS`) : `StructureInputStage` lève `SelectedExtractionRefusedError` (sous-classe d'`ExtractionRefusedError`, atomes sélectionnés et chaînes), `run_structure_input` exécute `structure.altlocs_resolved`, l'inscrit, puis relève le refus tel quel ; les autres contrôles ne sont pas exécutés. Pour les 6 refus **avant** l'étape (M-1, C-1, C-2, C-3 : configuration ; M-6, M-8 : modèle absent), aucun résultat : l'audit du niveau 0 rend `FAIL` « demandé mais non exécuté », la cause restant dans l'exception.
- [x] Contrôles d'étape au catalogue (Q-M44-1) : les dix contrôles `peptide.*` (4) et `protonation.*` (6), niveau 0, disponibles, toutes voies et tous objectifs, chacun avec son `checklist_item` et sa face attendue ; leur résultat décide désormais du verdict. Aucun contrôle de PepForge n'est plus hors catalogue ; le mécanisme reste pour un identifiant inconnu.
- [x] `inventory.*` (Q-M44-2, carte de Firas, 13 h 47 UTC) : les huit contrôles restent au catalogue, en attente de l'étape 7 (`available=False`, `FAIL` « pas encore implémenté dans PepForge (7) ») ; ils seront la face produite des `script.*`, et **leur recouvrement avec les `script.*` se règle à l'étape 7**.
- [x] Validation `validation/module04_checks.py` contre `validation/data/module04_checks_expected.yaml` (transcrite avant la première exécution, colonne `source`) : catalogue, 39 cas de B, atomes lourds manquants et chiralité sur 15 fichiers et conformations (M4.0 mesuré), groupes terminaux de 1G1Z et 1AS5, jonctions sans référence de 1G1Z selon le niveau, bout en bout sur `capped_l_peptide` (PDB et mmCIF) jusqu'au verdict du niveau 0 : **248/248**. 1AS5 seul vient du réseau (Q-M44-3) : hors réseau, 240 contrôles et 6 sautés nommés, code de sortie 3, jamais un réussi. Un écart de transcription corrigé après la première exécution et signalé : 1AS5, 25 centres conformes et non 19 (trois HYP, 2 centres chacun depuis M4.2b, comme pour 1G1Z ; 19 + 6 mesurés séparément).
- [x] Défauts injectés : 30 sur 30 détectés ; 20 dans `src/` (dont 3 sur les corrections de la revue), tous par les tests, 15 aussi par la validation (les cinq autres par les tests seuls) ; 10 dans la table attendue, tous par la validation.
- [x] Tests : 1 644 réussis et 4 sautés sous Linux en local (1 623 + 21) ; `tests/test_module04_catalogue.py` (18), 3 tests dans `tests/test_module04_structure_checks.py`. Validations du module 3 (157/157), de l'étape C (339/339), de l'étape A (252/252) et de l'étape B (149/149) inchangées ; catalogue A4 synchronisé (111) ; table du CCD conforme aux 25 CIF.
- [x] Revue de code (`/code-review`, niveau high, 3 décembre 2026) : 9 constats, 7 corrigés (dont l'important : `run_stage` refuse une étape déjà exécutée dans le même contexte, au lieu d'en remplacer les résultats en silence), 2 justifiés (bilan, section 5).
- [x] Bilan du module 4 : [docs/bilans/module-04-controles-qualite.md](bilans/module-04-controles-qualite.md), statut « TERMINÉ ET VALIDÉ, avec limitations » (proposé en Q-M44-4), limitations en tête.
- [x] Revue de Firas avant fusion : Approuvé par Firas le 3 décembre 2026 à 17 h 17 UTC (revue de la PR #26 : « Module 4 : TERMINÉ ET VALIDÉ, avec limitations »).

---

## Étape 5 — Construction et correction 3D 🔒

**Décision requise** : outil de construction (ex. `tleap` d'AmberTools, constructeur Python, autre). Le choix n'affecte que `build`.

**Objectif** : produire une `Structure` à partir d'un `Peptide` (conformation étendue ou hélicoïdale) et corriger une structure importée (atomes manquants, hydrogènes selon la protonation de l'étape 2).

**Modules** : `build`, `tools` (si l'outil est externe).

**Livrables** : un `StructureBuilder`, des `StructureModifier` (sélection de chaîne, résolution des conformations alternatives, ajout d'atomes manquants, ajout des hydrogènes, mutation), étapes du pipeline correspondantes. *Depuis l'étape B (Q-B4, accepté par Firas le 1er décembre 2026), le choix des conformations alternatives et la sélection de chaîne d'une structure importée sont faits par l'étape B ; il ne reste à l'étape 5 que la reconstruction.* *Depuis la décision de Firas du 4 décembre 2026 (14 h 03 UTC), la correction d'une structure importée (ajout d'atomes lourds manquants, mutation) sort de l'étape 5 : elle devient l'étape 5R ci-dessous, à cadrer avec les rotamères. D'ici là, un atome lourd manquant reste un refus nommé.*

**Critères d'acceptation**

- [x] `assert_builder_contract` passe (`tests/test_peptide_builder.py`).
- [x] Tous les contrôles `structure.*` de l'étape 4 passent sur les peptides de référence construits ; les `script.*` sont renvoyés à l'étape 7 (face produite). *Reformulé par Firas le 4 décembre 2026 (14 h 03 UTC). Raison : les quatre `script.*` jugent le script et les fichiers produits pour le moteur ; leur face produite n'existe qu'à l'étape 7 et ils restent `FAIL` « pas encore implémenté (7) » d'ici là, si bien que l'ancien libellé (tous les contrôles de l'étape 4) ne pouvait être atteint par aucune étape 5. `structure.clashes_intrachain` reste dans le critère : l'étape 5 n'est pas close tant qu'il est `NOT_VERIFIED`, sauf décision écrite de Firas au bilan.* *Décision écrite de Firas (4 décembre 2026, 14 h 30 UTC), à reporter au bilan : le critère est rempli quand `structure.clashes_intrachain` rend `PASS` ou `FAIL` sur chaque peptide de référence. Les `FAIL` de Q-M5.3-7 sont des résultats attendus, listés et renvoyés à l'étape 5R ; aucun n'est un succès.* *Application décidée par Firas le 5 décembre 2026 (Q-M5.4-1) : rempli sur les 22 cas construits ; 6 cas refusés par covalent_contact_possible, non construits, donc non jugés (bilan, section 6.2).*
- [x] Extrémités conservées (vérifié par contrôle et par test) : `structure.terminal_caps` `PASS` sur les 22 cas relus ; tests des extrémités de `tests/test_hydrogens.py`.
- [x] Chaque modification d'une structure importée est journalisée. *Jugé sur les hydrogènes seulement (seule modification d'une structure importée faite à l'étape 5) : l'ajout d'atomes lourds et la mutation relèvent de l'étape 5R (décision de Firas, 4 décembre 2026, 14 h 03 UTC), devenue l'étape 5R-b, non commencée (Q-M5R.2-2, 8 décembre 2026).*

**Tests** : K, U, I (séquence → protonation → construction) ; V : géométrie (longueurs de liaison, angles dièdres de la conformation demandée) comparée à des valeurs de référence sourcées ; tests marqués `external` si un outil externe est utilisé.

**Revue** : inspection visuelle d'au moins une structure par peptide de référence (PyMOL ou VMD), consignée dans la PR. *M5.4 : fichiers des 22 cas construits et de `capped_l_peptide` fournis à Firas (`/mnt/project-files/module-05/m5.4/inspection/`) ; inspection faite par Firas le 7 décembre 2026 (PyMOL), conforme sur tous les points, reprise mot pour mot au bilan, section 9.*

### M5.1 — Hydrogènes et extrémités (lancée par Firas le 3 décembre 2026, 22 h 17 UTC)

**Statut : TERMINÉE** (PR #27 acceptée par Firas le 3 décembre 2026 à 23 h 06 UTC, avec quatre points réglés avant la fusion : noms H1, H2, H3 cités dans le code de reduce, source de chaque longueur X–H, Q-M5.0-10, provenance de `validation/module04_checks.py`). L'étape 5 continue avec M5.2 (constructeur), qui ne commence pas sans instruction de Firas.

Cadrage accepté le 3 décembre 2026 (17 h 35 UTC, Q-M5-1 à Q-M5-9) ; M5.0 (sources, table attendue) acceptée à 22 h 17 UTC avec les décisions Q-M5.0-1 à Q-M5.0-9. Q-M5.0-10 : Firas autorise les trois hôtes (PMC, doi.org, iupac.qmul.ac.uk ; carte du 3 décembre 2026, 23 h 07 UTC) ; aucune valeur n'est écrite avant lecture (Williams 2018, Engh et Huber, IUPAC 1970).

**Correction de M5.0** : M5.0 affirmait que reduce nomme les H du NH3+ N-terminal « H, H2, H3 ». C'est faux : le plan « nt-amide » de `StdResH.cpp` (SHA-256 c6b6eb75…, lignes 119 à 121, drapeau USENEWNAMES) écrit H1, H2, H3, comme le module 3. Firas a retenu H1, H2, H3.

**Livrables** : `residues/data/hydrogens.yaml` (convention « noyau », longueurs X–H de reduce, règles des groupes que le CCD ne décrit pas en chaîne, retraits par état du module 2, refus) ; `residues/data/ccd_hydrogens.yaml`, table dérivée des 25 CIF par `validation/ccd_hydrogens.py` ; `residues.hydrogens` (`residue_roles`, `expected_hydrogens`) ; `build.hydrogens.HydrogenPlacer` (`StructureModifier`) ; `pipeline.HydrogenStage` et le contrôle `structure.hydrogens` (`HYDROGEN_CHECKS`), jugé par cette étape et retiré de l'étape d'entrée (`STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS`), si bien que l'audit n'en reçoit qu'un résultat.

**Critères d'acceptation**

- [x] Inventaire attendu égal à la table de M5.0, comptée à la main : 12 peptides de référence, `capped_l_peptide` (36) et Ac-GGG-NHMe (16, Q-M5.0-8) ; tous les états du module 2 ont une règle (test).
- [x] H amide sur la bissectrice extérieure de C(i−1)–N–Cα (Q-M5-1), aucun sur l'azote de Pro et HYP ; direction du CCD et longueur du jeu « noyau » (Q-M5.0-2 b), longueur du CCD rapportée quand elle diffère ; NH3+ N-terminal tétraédrique décalé (Q-M5.0-3), noms H1, H2, H3 (décision de Firas, reduce `StdResH.cpp` lignes 119 à 121) ; Lys neutre sans HZ3, journalisé (Q-M5.0-4) ; Arg neutre refusée (Q-M5.0-5) ; H d'aldéhyde d'ACE retiré par règle (Q-M5.0-6). Chaque règle est relue sur la structure produite par un test géométrique.
- [x] H du fichier retirés puis replacés, écart rapporté par résidu (Q-M5-5 b) ; dièdre des groupes qui tournent repris du CCD, sans optimisation, écrit dans le contrôle (limitation).
- [x] Contrôle `structure.hydrogens` : `PASS` sur `capped_l_peptide` et sur H-ACTIG-OH (pH 2, 7,4, 12) ; `FAIL` sur H manquant, H en trop, longueur fausse, H plus proche d'un autre atome lourd.
- [x] Chaque longueur X–H des données porte sa source : « code de reduce (StdResH.cpp, dist_nuclear, SHA-256), Williams 2018 non lu », avec la ligne du plan de reduce ; rien n'est présenté comme tiré de Williams 2018 (test).
- [x] Défauts injectés : 41 sur 41 tués par une assertion d'un test désigné (16 dans les données, 25 dans `src/`, dont 8 ajoutés après la revue de code et 1 après la revue de Firas).
- [x] `validation/module04_checks.py` : premier chemin de `working_tree_modified` tronqué, corrigé (`validation/provenance.py`, test) ; 248/248, seule la provenance change.
- [x] Validations inchangées : module 3 157/157, étape C 339/339, étape A 252/252, étape B 149/149, catalogue A4 synchronisé (111), module 04 248/248, table `ccd_components` conforme.

**Limitations** : un seul peptide par préparation (complexe : étape 12) ; `structure.clashes_intrachain` reste `NOT_VERIFIED` (Q-M5.0-1 : aucun seuil avant la lecture de Williams 2018) ; longueurs tirées du code de reduce, Williams 2018 non lu ; aucun constructeur encore (M5.2) : les peptides de référence ne sont vérifiés que par l'inventaire attendu, pas sur une structure construite ; aucun fichier réel versionné et extractible ne porte d'hydrogènes (l'écart fichier / placés est testé sur une structure modifiée).

### M5.2 — Constructeur 3D (M5.2.0 acceptée par Firas le 4 décembre 2026, 0 h 00 UTC ; M5.2.1 lancée à 0 h 41 UTC, sans Pro)

**Statut : M5.2.1 TERMINÉE** (PR #28, fusionnée le 4 décembre 2026 : eac9d96, arbre identique à la tête testée, accepté par Firas à 9 h 12 UTC). **M5.2.2 TERMINÉE** (PR #29, acceptée par Firas le 4 décembre 2026 à 13 h 15 UTC avec trois points réglés avant la fusion). M5.2 est terminée ; l'étape 5 reste ouverte jusqu'à son bilan.

**Sources lues** : tableau 18.3.2.3 d'Engh et Huber (*International Tables for Crystallography*, vol. F, éd. 2012, p. 482, PDF fourni par Firas, SHA-256 b626b61d…), dont les douze valeurs de jonction sont identiques à `structure_geometry.yaml` ; IUPAC-IUB 1970 (forme étendue, règle 3.2.1, note iii) ; Barlow et Thornton 1988 (hélice α, −62°, −41°, résumé PubMed).

**Livrables** : `residues/data/backbone_geometry.yaml` (valeurs internes N–CA, CA–C, C–O, N–CA–C, CA–C–O des colonnes Peptide, Glycine et Proline ; règles de construction ; conformations `extended` et `alpha_helix`) et son chargeur `residues.backbone` ; `build.peptide_builder.PeptideBuilder` (`StructureBuilder`), qui place le squelette par coordonnées internes, transporte les chaînes latérales du CCD idéal, puis appelle `HydrogenPlacer` ; `BuildRefusedError` (refus nommés, `refusal` stable).

**Règles de construction** (décisions de Firas, jamais présentées comme des mesures de référence) : CA–C de la colonne Peptide pour tous les résidus, Gly compris, écart avec 1,514 Å rapporté (Q-M5.2.0-7) ; carbonyle C(i) (C–O et les trois angles) dans la classe du résidu i+1, somme des trois angles vérifiée à 360,0° ± 0,05° ; jonction vers NH2 ou NME : colonne « général » (Q-M5.2.0-4) ; acide C-terminal libre : géométrie lourde du CCD idéal, ψ_T vers OXT (Q-M5.2.0-8) ; CH3–C d'ACE et N–C de NME du CCD idéal ; chaînes latérales du CCD idéal sans rotamère (Q-M5.2-2).

**Refus nommés** : Pro (« Pro : géométrie de cycle sans source ») ; pont disulfure déclaré (Q-M5.2.0-5 : H-CGC-OH est construit sans pont) ; composant sans géométrie de squelette sourcée (HYP, MSE, N-méthylés, aza-β³) ; cyclisation ; autre liaison ; modification ; extrémité non chimique ; **contact covalent possible entre résidus** : garde acceptée par Firas le 4 décembre 2026 (8 h 18 UTC) comme **règle de construction provisoire, borne à sourcer**, appliquée à toutes les conformations. Borne : d ≤ r1 + r2 + 0,45 Å de `covalent_geometry.yaml` (rayons : copies concordantes de la table de Cordero et al. 2008, *Dalton Trans.*, 2832-2838, relues dans ASE 3.30.0 et RDKit, `atomic_data.cpp` de la branche master relue le 28/11/2026, version non relevée ; l'article reste à lire ; 0,45 Å = convention d'Open Babel, pas une constante physique). Jamais un jugement de chevauchement : `structure.clashes_intrachain` reste `NOT_VERIFIED`. Les trois paires les plus proches de leur borne sont journalisées (`closest_contacts`) pour chaque construction.

**Critères d'acceptation**

- [x] Comptes d'atomes égaux à la table de M5.2.0 (13 peptides, deux conformations) ; Ac-GPG-NH2 refusé, charge 0 ajoutée à `tests/reference/charges.yaml`.
- [x] Longueurs, angles, φ, ψ, ω, χ du CCD, chiralité et H amide mesurés sur la structure produite par des fonctions de test indépendantes, contre des valeurs écrites en clair (1e-6 Å, 1e-4°).
- [x] Bout en bout : structure écrite en PDB ou mmCIF, relue par l'étape d'entrée puis `HydrogenStage` : contrôles `PASS`, `structure.clashes_intrachain` `NOT_VERIFIED` ; positions relues à √3 × 0,0005 Å.
- [x] `assert_builder_contract` passe ; construction déterministe et journalisée (`build_peptide`, `build_refused`).
- [x] Défauts injectés : 54 (8 dans les données, 46 dans `src/`, campagne sur 716cc99) ; 50 tués par une assertion d'un test désigné (D34 et D49, survivants de la première campagne, tués par deux tests ajoutés avec l'accord de Firas du 4 décembre 2026, 8 h 18 UTC ; D26 tué depuis sa garde explicite), 4 arrêtés par une garde nommée de `src/` (`crashed`) : D15 (refus de Pro retiré) → garde de planéité du carbonyle `BackboneGeometry.carbonyl` (358,4°), vérifiée par `test_proline_carbonyl_is_refused_at_358_4_degrees` ; D18 (liaison C–N comptée comme contact) → garde de contact elle-même, vérifiée par `test_extended_side_chain_contact_is_a_named_refusal` ; D45 (chaîne latérale de Ser omise) → garde des atomes lourds attendus (`_atoms`), vérifiée par `test_d34_…` ; D25 (codes de résidus non comparés) → garde « atome lourd absent » de `HydrogenPlacer` (`StructureError` donnant le résidu et l'atome), vérifiée directement par `test_missing_heavy_atom_is_a_named_refusal_with_residue_and_atom` (ajout demandé par Firas le 4 décembre 2026, 8 h 40 UTC). D26 (conformation inconnue non refusée) arrêtait sur une `KeyError` Python : remplacée par une garde explicite (`ConfigurationError` donnant la clé `conformations.<nom>` manquante, sa provenance (`backbone_geometry.yaml` ou géométrie fournie) et les unités concernées, groupes terminaux compris ; table sans conformation : `ReferenceDataError`), attendue par `test_unknown_or_missing_conformation_is_a_configuration_error`, qui vérifie le type exact et le message. Règle de Firas : aucun défaut n'est arrêté par une exception Python non nommée ; les arrêts de D15 (`ReferenceDataError`), D18 (`BuildRefusedError`), D25 (`StructureError`) et D45 (`ReferenceDataError`) sont tous des refus nommés de `pepforge.exceptions`, vérifié en rejouant chaque défaut.
- [x] Validations inchangées (157, 339, 252, 149, A4 111, module 04 248) ; `validation/module05_builder.py` 135/135 ; `/code-review high` à chaque tour de revue, remarques corrigées ; vérificateur.
- [x] CI 5/5 et PR présentée à Firas avec les fichiers d'inspection (PDB, CIF, .pml).

**Limitations** : Pro refusé ; aucun pont disulfure construit ; χ du CCD idéal, sans rotamère, **cause** des six peptides de référence refusés en forme étendue (O(i−1) au contact de la chaîne latérale quand φ = 180° ; aucun refus en hélice) ; contacts O(i−1)–chaîne latérale de 2,0 à 2,3 Å en hélice, sous la garde, non jugés tant que `clashes_intrachain` est `NOT_VERIFIED` (Firas, 4 décembre 2026, 8 h 40 UTC : ACE0:O–TYR4:CD1 2,01 Å, borne 1,87 Å ; ACE0:O–THR3:OG1 2,31 Å, borne 1,77 Å ; Williams 2018 non lu) ; borne de la garde de contact à sourcer (article de Cordero et al. 2008 non lu) ; carboxylate libre construit avec la géométrie de l'acide neutre, C–OXT non jugé ; hélice de Barlow et Thornton, différente de l'IUPAC (−57°, −47°, Arnott et Dover 1967) ; noms H1, H2, H3 de reduce, pas ceux de la règle 3.3.1 de l'IUPAC. Aucune correction dans M5.2.1 : une étape « rotamères » (bibliothèque publiée, lue avant tout choix) sera proposée plus tard, sans code. Pro : M5.2.2 ci-dessous.

**Point ouvert (Firas, 4 décembre 2026, 9 h 12 UTC), sans correction pour l'instant** : `validation/results/etape_c_connectivity.yaml` enregistre des chemins de répertoires temporaires aléatoires (`/tmp/tmp…/2BEG.pdb`, `/tmp/tmp…/2n0n_M1.pdb`) dans deux messages `detail` : le fichier change à chaque relance sans changement réel, ce qui gêne la comparaison par simple diff (remarque préexistante de `/code-review high`, PR #28).

#### M5.2.2 — Construction de Pro (présentation acceptée par Firas le 4 décembre 2026, 9 h 28 UTC ; code autorisé à 9 h 51 UTC)

**Statut : TERMINÉE** (PR #29, acceptée par Firas le 4 décembre 2026 à 13 h 15 UTC ; fusionnée après la CI 5/5, arbre identique à la tête testée).

**Sources lues** : Ho, Coutsias, Seok et Dill 2005 (*Protein Sci.* 14, 1011-1018 ; tableaux 1 p. 1013 et 2 p. 1016, méthode p. 1014-1016, figure 2A p. 1014) ; MacArthur et Thornton 1991 (*J. Mol. Biol.* 218, 397-412 ; p. 401, fig. 5) ; colonne Proline du tableau 18.3.2.3 (éd. 2012, p. 482).

**Décisions de Firas (Q1 à Q6)** : N–Cα = 1,468 Å (Engh et Huber) partout, écart à Ho (1,464) rapporté ; angles fixés du cycle = moyennes UP du tableau 2 pour les deux puckers, écarts DOWN rapportés ; CA–C–O avant Pro = 121,8° déduit de la planéité (360 − 117,1 − 121,1), écart de +1,6° à 120,2 rapporté, garde de somme à 360,0° sans exception (exécutée, mais satisfaite par construction pour une valeur déduite : aucune borne sur 121,8°, point ouvert relevé par la revue de code, aucune source lue pour une telle borne) ; hors de la plage de fermeture, refus nommé « Pro : φ hors de la plage de fermeture du cycle », φ jamais remplacé ; figure 2A reproduite avant le code ; résidu qui précède Pro en hélice : limitation (MacArthur et Thornton). Pucker déclaré par résidu (`PeptideBuilder(..., proline_puckers={"PRO2": "UP"})`), `ConfigurationError` nommée s'il est absent, inconnu ou s'il nomme un résidu qui n'est pas Pro ; refus `proline_pucker_mismatch` si aucune solution n'a le signe de χ2 du pucker.

**Méthode** : squelette au φ demandé ; Cδ dans le plan C(i−1)–N–Cα, opposé à C(i−1) (azote plan, C–N–Cδ = 129,4° déduit) ; Cβ au dièdre χ5 = φ + 60° ; Cγ ferme le cycle en forme fermée (A cos χ1 + B sin χ1 = D). Aucune coordonnée du CCD idéal pour le cycle. Pro N-terminal libre : refus `proline_n_terminal_no_phi` (φ non défini). H du cycle : méthode de M5.1 (direction du CCD transportée), écart des angles H–C–X chiffré par résidu.

**Figure 2A** (`validation/module05_pro_ring.py`, fonction indépendante ; `validation/module05_pro_figure2a.py`, numérisation ; sorties dans `validation/results/`) : à φ = −62°, χ1 = −22,9° (UP) et +25,3° (DOWN) avec la géométrie de Ho, −22,7° et +25,1° avec les valeurs retenues. Bornes exactes de fermeture : −92,0° à −28,0° (valeurs retenues : −91,97° et −28,03°), −92,2° à −27,8° (géométrie de Ho), contre environ −90,3° à −30,2° lus sur la figure ; écart médian de 0,9° à l'intérieur. L'écart ne vient pas du choix Q1 : cause non trouvée (essais : Cδ–N–Cα de 111,3 à 112,0°, angles du tableau 1, angles DOWN).

**Critères d'acceptation**

- [x] Figure 2A reproduite par une fonction indépendante, écart lu et présenté (arrêt), option A choisie par Firas (9 h 51 UTC).
- [x] Ac-GPG-NH2 en hélice, UP et DOWN : 19 atomes lourds, 18 H, charge 0 ; longueurs et angles du cycle, χ5, azote plan, χ1 contre la fonction indépendante, signe de χ2, CA–C–O 121,8° ; relu en PDB : contrôles `PASS`, `clashes_intrachain` `NOT_VERIFIED`.
- [x] Forme étendue refusée (`proline_ring_no_closure`) ; juste à l'intérieur de chaque borne calculée (0,01°) : construit ; juste à l'extérieur : refus.
- [x] Pucker absent, inconnu, en trop : `ConfigurationError` nommée ; signe de χ2 contraire : refus nommé (test).
- [x] Première campagne de défauts injectés (avant la revue de Firas ; résultat final plus bas : 107, 101 tués, 6 gardes nommées) : 101 défauts (54 de M5.2.1 repris, D15 et D45 réécrits, 47 propres à Pro), tests désignés `test_peptide_builder.py` et `test_proline_builder.py` : 89 tués, 6 arrêtés par une garde nommée (D18, P46 : `BuildRefusedError`/`StructureError` ; D25 `StructureError` ; D45, P13, P38 `ReferenceDataError`), **aucun arrêté par une exception Python non nommée** (première campagne : P17 `ValueError` et P21 `KeyError`, corrigés par un test du refus nommé et une garde nommée de `_close_ring`) ; 6 survivants présentés à Firas sans test ajouté : P10, P24, P25, P26 (valeurs et signes des écarts rapportés), P37 (χ5 du journal, ordre des atomes), P39 (clé de pucker en trop ignorée sans la garde). Script et résultats : `/mnt/project-files/module-05/m5.2/m5.2.2/defauts/`.
- [x] Premier passage des validations (901db4f ; remplacé par le passage sur c5839a6, plus bas ; A4 111 = synchronisation du catalogue, `--check-only`) : module 3 157, étape C 339, étape A 252, étape B 149, module 4 248, module 5 151 (22 construits, 9 refusés), A4 111, tables CCD conformes ; fichiers d'inspection Ac-GPG-NH2 UP et DOWN (`/mnt/project-files/module-05/m5.2/m5.2.2/inspection/`).
- [x] `/code-review high` : 7 remarques ; corrigées : paire C(i−1)–Cδ hors de la garde de contact (1-3 à travers N), écart CA–C–O rapporté pour toute classe déduite (ACE compris), seuil « PLANAR » lu dans les données (`planar_chi2`, Ho p. 1012, inégalité stricte), limitation de MacArthur et Thornton sans objet quand seul ACE précède Pro, exemple de `BuildRefusedError` ; point ouvert : garde de somme satisfaite par construction pour la valeur déduite (aucune borne sur 121,8°) ; écartée : commit dans `module05_pro_ring.yaml` (provenance voulue).
- [x] Revue de Firas (4/12, 13 h 15 UTC), trois points avant fusion :
  - un test par survivant : écarts rapportés (P10, P24, P25, P26 : valeur, signe construit − référence, référence et source dans le journal, `reported_deviations`, qui porte aussi CA–C de la colonne Peptide ; CA–C–O mesuré sur les atomes placés) ; χ5 du journal (P37 : `chi5_atoms` « CD-N-CA-CB », χ5 = φ + 60) ;
  - P39 : clé de pucker en trop dans les données refusée par un test ; `proline_puckers` nommant un résidu qui n'est pas Pro ou un résidu absent : `ConfigurationError` nommée (tests GLY1, PRO3, PRO7) ;
  - CA–C–O déduit : écart rapporté en degrés et en σ (+1,6°, +0,67 σ, σ = 2,4°, Engh et Huber 2012, colonne Proline) ; **point ouvert : valeur déduite de la planéité, aucune borne sourcée** ;
  - défauts relancés sur c5839a6 : **107, 101 tués, 6 arrêtés par une garde nommée, aucun survivant** (P10, P24, P25, P26, P37, P39 tués par les tests ajoutés ; P48 à P53 ajoutés pour les écarts structurés, χ5 et le point ouvert ; aucune exception non nommée) ;
  - validations relancées sur la tête finale du code (c5839a6) : module 3 157, étape C 339, étape A 252, étape B 149, module 4 248, module 5 151 (22 construits, 9 refusés), A4 111, tables CCD conformes.
- [x] Vérificateur ; CI 5/5.

**Limitations** : plage de fermeture calculée plus large d'environ 2° aux bornes que la figure 2A (cause non trouvée) ; Pro DOWN construit avec les angles UP ; angles libres du cycle rapportés face au tableau 2, jamais ajustés ; χ1 construit à environ 2° des moyennes de Ho, rapporté, non jugé ; résidu qui précède Pro en hélice dans la région α évitée (MacArthur et Thornton 1991, p. 401, fig. 5), garde de contact appliquée, `clashes_intrachain` `NOT_VERIFIED` ; H du cycle non réajustés au pucker ; Pro N-terminal libre refusé ; cis-Pro non construit (aucune conformation cis).

---

### Suite de l'étape 5 (décision de Firas, 4 décembre 2026, 14 h 03 UTC)

Ordre : **M5.3** (chevauchements : `structure.clashes_intrachain` jugé à partir d'une borne et de rayons lus dans Word et al. 1999a, Williams et al. 2018 et Chen et al. 2010, présentée en dix lignes au plus avant tout code, chaque PDF lu avant d'en tirer quoi que ce soit), puis **M5.4** (validation sur les peptides de référence construits et bilan de l'étape 5). Revue visuelle : l'inspection transmise par Firas est consignée telle quelle, datée, au bilan. Limitations du bilan : liste acceptée par Firas le 4 décembre 2026 (aucun rotamère, aucun pont disulfure construit, aucune conformation cis-Pro, écart à la figure 2A de Ho et al. 2005 de cause non trouvée, CA–C–O déduit sans borne sourcée, borne de la garde de contact à sourcer, chemins /tmp de `etape_c_connectivity.yaml`, HYP, MSE, N-méthylés et aza-β³ non construits).

### M5.3 — Chevauchements intrachaîne (`structure.clashes_intrachain`)

**Statut : TERMINÉE** : PR #31 fusionnée le 5 décembre 2026 (accord de Firas, 17 h 03 UTC), commit de fusion a5cb653 (parents 06e16e6, f0ba3e6), arbre identique à f0ba3e6 ; CI 5/5 sur f0ba3e6 ; `/code-review` high, 6 constats corrigés (120a745) ; défauts injectés 77/77 tués par une assertion, aucun arrêté par une exception non nommée. Décisions de Firas à la fusion : lecture littérale de Word p. 1715 acceptée (GHG ε étendu et ACTIG hélice à 3 chevauchements) ; `FAIL` de `capped_l_peptide` (A:ILE4:HG22–A:ILE4:HD13, 0,47 Å) attendu, ni borne changée ni paire exclue, test dédié gardé, cas à consigner au bilan M5.4 sous « pas de rotamères » ; atomes hors du peptide signalés, jamais jugés ; le message du commit 079955b cite « 157 » à tort, correction notée dans f0ba3e6, historique non réécrit. Présentation acceptée par Firas le 4 décembre 2026 (14 h 30 UTC), Q-M5.3-1 à 8 selon les recommandations. PDF lus : Word et al. 1999a (J. Mol. Biol. 285, 1711-1733), Williams et al. 2018 (**manuscrit accepté**, pages du manuscrit) et Chen et al. 2010 (Acta Cryst. D66, 12-21), identifiés par leur SHA-256 dans `residues/data/steric_overlap.yaml`.

**Règle** (`steric_overlap.yaml`, `build/overlaps.py`) : chevauchement d'une paire = r1 + r2 − d (calcul par paires, pas une équation des articles) ; rayons de Williams 2018, tableau II, colonne noyau (p. 60), C carbonyle au rayon « C » ; C et H aromatiques selon le drapeau du CCD ; H polaire porté par N, O ou S (classement du code de reduce, cité comme tel) ; paires séparées par trois liaisons ou moins exclues (Word p. 1714), topologie tirée du CCD, des hydrogènes attendus et des sites, jamais des distances ; chevauchement sérieux ≥ 0,4 Å (Word p. 1718, Williams p. 6 ; « > 0,4 » chez Chen p. 14 et Williams p. 14, incohérence écrite) ; paire H polaire – accepteur jugée au-delà de 0,6 Å, 0,8 Å pour un pont salin (Word p. 1715 ; accepteurs O, S, N de His sans H selon l'état du module 2 ; charges des états du module 2) ; une paire donneur lourd – accepteur est un contact ordinaire (lecture littérale de « the H and the acceptor atom »).

**Contrôle** : `structure.clashes_intrachain` est jugé par `HydrogenStage` (`HYDROGEN_CHECKS`) et retiré de `STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS` ; sans étape des hydrogènes, il reste `NOT_VERIFIED`. La garde `covalent_contact_possible` est gardée en pré-filtre de construction (Q-M5.3-6) : chaque refus rapporte les chevauchements trouvés sans la garde (`BuildRefusedError.overlaps`, journal `overlaps_without_guard`) ; depuis M5.3b, `overlaps_computed` et `overlaps_error` disent si ce diagnostic a été calculé. `hydrogens.yaml` cite désormais Williams 2018, tableau I, colonne noyau (p. 59), avec la provenance du code de reduce (Q-M5.3-8). Les mentions « `clashes_intrachain` `NOT_VERIFIED` » de M5.1 et M5.2 ci-dessus décrivent l'état d'alors.

**Critères d'acceptation**

- [x] Table attendue `validation/data/module05_overlaps_expected.yaml` calculée par un code indépendant hors dépôt (`/mnt/project-files/module-05/m5.3/implementation/attendu_independant.py`) : 28 cas (13 peptides × 2 conformations, Ac-GPG-NH2 UP et DOWN en hélice).
- [x] Tests sur la table complète : compte, paires, valeurs à 0,01 Å, séparation, limite de liaison H, pire paire ; verdict du contrôle ; aucun verdict ne change entre ≥ et > (test) ; GLY1:N–PRO2:CD (4 liaisons) jugée.
- [x] `FAIL` attendus (Q-M5.3-7), avec leurs paires et valeurs dans la table : Ac-EEEE-NH2 et Ac-GHG-NH2 (pH 5 et ε) étendus, Ac-KDEY-NH2 et Ac-ACTIG-NH2 en hélice (cause : χ du CCD idéal sans rotamère, étape 5R) ; Ac-GPG-NH2 UP et DOWN (cause : ψ(i−1) en région α devant Pro, MacArthur et Thornton 1991, p. 401, fig. 5).
- [x] Chaque refus `covalent_contact_possible` (six peptides étendus) rapporte ses chevauchements sans garde, comparés à la table.
- [x] Validation du constructeur relue sur fichiers PDB et mmCIF : verdict et compte exacts, pire valeur à l'arrondi près. `validation/module05_builder.py` : 223/223 sur 120a745 (151 avant M5.3 : contrôles de chevauchement ajoutés) ; autres validations inchangées sur la même tête : module 3 157/157, étape C 339/339, étape A 252/252, étape B 149/149, module 4 248/248, catalogue A4 111 défauts synchronisé.

**Limitations** : ni mesure par points ni occlusion OneDotEach (Williams p. 12) ; faces des cycles aromatiques non modélisées comme accepteurs ; H porté par S classé polaire d'après le code de reduce (les articles ne définissent pas « H polar ») ; `capped_l_peptide` (fichier de test, chaînes latérales du CCD idéal) porte un chevauchement A:ILE4:HG22–A:ILE4:HD13 de 0,47 Å (méthyles au dièdre du CCD, sans optimisation), jugé par un test dédié.

### M5.4 — Validation et bilan de l'étape 5 (cadrage accepté par Firas le 5 décembre 2026, 17 h 12 UTC)

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 7 décembre 2026 après son inspection visuelle, Q-M5.4-2) ; validé porte sur les contrôles et leur concordance avec les sources, 13 cas sur 28 ne sont pas prêts pour une simulation ; [bilan](bilans/module-05-construction-3d.md). *Historique : jusqu'à l'inspection, TERMINÉ MAIS NON VALIDÉ.*

**Décisions de Firas (Q-M5.4-1 à 6)** : critère `clashes_intrachain` jugé sur les 22 cas construits, les 6 refusés listés avec leurs chevauchements sans garde (18, 4, 2, 6, 6, 17), renvoyés à 5R, jamais comptés comme réussis ; phrase en tête du bilan sur la portée de « validé » ; inspection des 22 structures et de `capped_l_peptide`, avec un .pml des paires sérieuses ; chemins /tmp inscrits comme limitation, sans correction ; pas de nouvelle campagne de défauts tant que `src/` ne change pas (toute modification de `src/` arrête M5.4) ; PR #32 fusionnée.

**Critères d'acceptation**

- [x] `src/` inchangé depuis `ddc0bd9` (aucune campagne de défauts requise).
- [x] Critères de l'étape 5 cochés avec leur preuve (bilan, section 6.3).
- [x] Fichiers d'inspection régénérés depuis `ddc0bd9` : 23 structures (PDB, mmCIF), `inspection.pml` (36 paires sérieuses), chargé sans erreur par PyMOL open-source 3.2.0a0.
- [x] Validations relancées sur la tête finale (résultats dans `validation/results/`).
- [x] Inspection visuelle de Firas reprise telle quelle au bilan, section 9 (7 décembre 2026).

### M5.3b — Corrections R2 à R7 du code de M5.3 (cadrage accepté par Firas le 5 décembre 2026, 18 h 17 UTC)

**Statut : TERMINÉE** : PR #34 fusionnée le 5 décembre 2026 (accord de Firas, 20 h 50 UTC), commit de fusion d9ff4de (parents d00e1ce, 3e19233), arbre identique à 3e19233 ; campagne de défauts sur db323b1, les commits suivants ne touchant que le plan (accepté par Firas). Constats de la revue de code high de M5.4 (`/mnt/project-files/module-05/m5.4/revue/`), corrigés dans une PR distincte, après la fusion de la PR #33 (décision de Firas, 18 h 12 UTC). R1 reste une limitation (bilan), levée en 5R.

**Corrections** : (R2) `BuildRefusedError.overlaps_computed` (vrai seulement si le diagnostic des chevauchements sans garde a été calculé) et `overlaps_error` (nom du type de l'exception, le message restant dans le texte du refus), conservés au pickle et écrits au journal (`build_refused`) : une liste vide ne dit plus jamais « non calculé » ; une topologie incomplète compte comme un échec du diagnostic. (R3) les problèmes de topologie sont rapportés avant toute lecture de rayon, sans aucune paire jugée. (R4) protonation ou pont nommant une position hors des sites : `StructureError` nommée (jamais `IndexError` ni `ValueError`), reprenant les problèmes déjà relevés ; `clashes_intrachain` rend un `FAIL` nommé, `structure.hydrogens` garde son propre verdict. (R5) topologie incomplète : le message nomme les atomes ou les sites en cause, comptes et paires « non significatif ». (R6) `_refuse_contacts` annoté `NoReturn`. (R7) l'hydrogénation de diagnostic est inscrite au journal de la construction (`diagnostic_hydrogenation` : sites, hydrogènes placés, calculé ou non), ses propres entrées ne le sont pas.

**Critères d'acceptation**

- [x] Garde-fou : `validation/results/module05_builder.yaml` identique à la provenance près, table indépendante 28/28, aucun verdict changé.
- [x] Tests des corrections (`tests/test_overlaps_corrections.py`), suite complète, `ruff`, `mypy --strict`.
- [x] Campagne de défauts : 108, dont les 77 de M5.3 relancés (5 réécrits, même effet) et 31 propres aux corrections. Première campagne (b1a96d2) : 101 tués, 2 arrêtés sans assertion (N13, N24), 5 survivants (N04, N07, N16, N20, N22), présentés à Firas ; tests acceptés par Firas (5 décembre 2026, 19 h 00 UTC), ajoutés sans toucher `src/` ; seconde campagne (db323b1) : **108/108 tués par une assertion**, N24 compris.
- [x] `/code-review` high (5 remarques mineures, 3 corrigées dans le code), vérificateur, CI 5/5.

## Étape 5R — Rotamères des chaînes latérales construites (sortie de l'étape 5)

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 8 décembre 2026 après son inspection visuelle, section 9 du bilan ; Q-M5R.2-4). **Ordre décidé par Firas (5 décembre 2026, 21 h 26 UTC)** : l'étape 6 (adaptateur CHARMM36m) d'abord ; 5R ensuite, au plus tard avant l'étape 12. Bilan : [docs/bilans/etape-5R-rotameres.md](bilans/etape-5R-rotameres.md).

**Cadrage** (accepté par Firas le 7 décembre 2026, 17 h 30 UTC, Q-M5R-1 à 10) : 5R = rotamères des chaînes latérales construites, les 6 refus en forme étendue, garde étendue aux H, `FAIL` de `clashes_intrachain` ; structure importée et mutation cadrées à part (5R-b) ; Ac-GPG-NH2 hors 5R (cause : ψ(i−1) en région α devant Pro, MacArthur et Thornton 1991, p. 401, fig. 5). Bibliothèque **Top8000** seule (Hintze et al. 2016, commit `7b0c33d`, CC BY 4.0), pas de Dunbrack. Trois formes de politique, aucune par défaut : déclarée, règle (N vers C, fréquence décroissante), `ccd_ideal`. Garde aussi après la pose des H, entre résidus seulement. Option reduce retenue pour les groupes tournants, en attente de Word et al. 1999b. Découpage : M5R.0 (relevés, table attendue, sans code), M5R.1 (données, code, tests, défauts, revue, vérificateur, CI, PR sans fusion), M5R.2 (bilan et inspection de Firas, puis statut).

**M5R.0** (remise le 7 décembre 2026, arbitrée par Firas le 8 décembre 2026, 1 h 30 et 1 h 33 UTC, Q-M5R.0-1 à 8) : Word 1999b non déposé, OH, SH et NH3+ au dièdre du CCD (limitation nommée ; règle de M5R.0 bis cadrée après dépôt) ; politique = argument obligatoire du constructeur ; contexte du choix = résidu lui-même, résidus déjà posés, squelette et groupes terminaux des suivants ; 5 refus en forme étendue attendus (brin β sourcé hors 5R) ; ACTIG hélice, ILE4 `mt` refusé à χ1 = −63° publié (Q-M5R.0-5, sans ajustement, repli ni tolérance) ; libellé « Règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), tolérance d'Open Babel (O'Boyle 2011) » ; garde-fou « identique à module05_builder.yaml, sauf Ac-EEEE-NH2 étendu » ; « valeur centrale (colonne chiN_mean du CSV) ».

**M5R.1** (PR #39, fusionnée le 8 décembre 2026 à 8 h 42 UTC, commit `23145ed`) : `RotamerPolicy`, bibliothèque versionnée, garde avec H, `validation/module05r_rotamers.py` (28 cas en forme règle : 20 `PASS`, 2 `FAIL` GPG, 6 refus `no_rotamer_without_overlap`), garde-fou de l'étape 5 tenu. Arbitrages de Firas du 8 décembre 2026 (3 h 19 et 7 h 03 UTC) : contexte de la forme règle élargi à tous les atomes des résidus suivants sans rotamère et au CB des résidus suivants à rotamère.

**M5R.2** (cadrage accepté par Firas le 8 décembre 2026 à 8 h 42 UTC, Q-M5R.2-1 à 7 ; branche `m5r.2-bilan`, `src/` inchangé) : 5R close sans Word et al. 1999b (limitation OH, SH et NH3+ nommant Ac-ACTIG-NH2 étendu, levée par M5R.0 bis, cadrée après le dépôt) ; bilan complété ; paquet d'inspection des 22 cas construits en forme règle ; section 9 : inspection de Firas du 8 décembre 2026, reprise mot pour mot.

**Critère de clôture** (Q-M5R-9) :
- [x] Les 28 cas sont relancés en forme règle contre une table attendue calculée hors dépôt avant le code (M5R.0).
- [x] Chaque cas rend `PASS` ou `FAIL` par `clashes_intrachain`, ou un refus nommé de 5R ; aucun `FAIL` n'est un succès.
- [x] Les 6 cas refusés par la garde lourde sont construits (H-CGC-OH étendu) ou refusés par `no_rotamer_without_overlap`, jamais par la garde seule sans examen des rotamères.
- [x] Garde-fou en `ccd_ideal` : identique à `module05_builder.yaml`, sauf Ac-EEEE-NH2 étendu (Q-M5R.0-7).
- [x] Bilan, inspection de Firas (section 9 mot pour mot) et statut (M5R.2) : inspection du 8 décembre 2026, statut TERMINÉ ET VALIDÉ, avec limitations.

**Objet** : rotamères des chaînes latérales construites (bibliothèque publiée, lue avant tout choix), cause des refus `covalent_contact_possible` en forme étendue. La correction d'une structure importée et la mutation sont l'étape 5R-b ci-dessous (Q-M5R.2-2).

## Étape 5R-b — Correction d'une structure importée et mutation

**Statut : NON COMMENCÉE** (séparée de 5R par décision de Firas, Q-M5R.2-2, 8 décembre 2026 ; cadrage quand Firas le décidera, au plus tard avant l'étape 12).

**Objet** : ajout d'atomes lourds manquants dans une structure importée (décision justifiée par atome, Q-M5-5 b) et mutation d'un résidu, par `build.MutateResidue` conforme à `StructureModifier`. *`MutateResidue` est rattaché ici par l'arbitrage du 28 décembre 2026 (12 h 43 UTC) : en voie séquence, la substitution d'un résidu aza-β³ n'est pas une modification de structure mais un **paramètre de construction** (étape 11B), et seule une structure **importée** se modifie en place.*

**Règle d'ici là** : un atome lourd manquant reste un refus nommé (`structure.missing_heavy_atoms`, étape 4) ; aucune mutation n'est faite.

## Étape 6 — Adaptateur CHARMM36m

**Champ de force retenu : CHARMM36m + CGenFF**, confirmé par Firas le 26 novembre 2026, cohérent avec NAMD. Modèle d'eau : TIP3P modifié CHARMM. Les fichiers à produire (`.rtf`, `.prm`, `.str`, `.psf`) et les deux pièges à éviter sont décrits en [ARCHITECTURE.md, section 11.3](ARCHITECTURE.md#113-les-fichiers-charmm-et-namd-à-produire).

**Objectif** : traduire un `Peptide` protoné dans la nomenclature du champ de force et produire un `ParameterSet` complet et sourcé.

**Modules** : `forcefields`, `forcefields/data/`.

**Livrables** : un adaptateur, ses tables de correspondance (résidus, extrémités, tautomères) avec leur source, la liste des modèles d'eau compatibles avec la publication qui l'établit.

**Cadrage** (accepté par Firas le 5 décembre 2026, 21 h 29 UTC, Q-M6-1 à 10) : toppar déposé tel que téléchargé (`toppar_c36_feb26.tgz`, SHA-256 `7d4d21eb…`), version figée pour la thèse ; périmètre = 20 standards, `acetyl`, `amide` et `n_methylamide` (clés de `termini.yaml`), le reste en refus nommés ; `parametrize` reçoit le `ProtonationResult` ; tables lues et sourcées, aucun paramètre fabriqué ; psfgen, NAMD et complétude des termes à l'étape 7. Découpage : M6.0 (relevés sur l'archive, table attendue, sans code), M6.1 (données, adaptateur, validation, tests, défauts injectés, revue, PR), M6.2 (bilan).

**M6.0** (faite le 5 décembre 2026, arbitrée par Firas à 21 h 54 UTC, Q-M6.0-1 à 10) : 23 `RESI` isomorphes au CCD ; Asn HD21/HD22 et `CT2` HT1/HT2 par la géométrie (cis à O), Gln garde HE21 ; atomes équivalents : identité si même nom, sinon ordre des noms (convention, pas de pro-R/pro-S) ; `PCTE` pour l'acide protoné, `CYM` pour la Cys déprotonée ; Pro N-terminale neutre, Tyr déprotonée et Arg neutre : `MissingParameterError` nommée (stream arg0 noté comme piste, non chargé) ; patches toujours nommés, fusion des groupes terminaux à l'étape 7 ; URL du téléchargement non fournie.

**M6.1** (PR #35, fusionnée le 7 décembre 2026 : `3180de6`) : `Charmm36mAdapter`, `forcefields/data/charmm36m*` et `validation/charmm_toppar.py` (voir [ARCHITECTURE.md, sections 5.9 et 7.12](ARCHITECTURE.md#712-table-charmm36m-étape-6-m61)). Défauts injectés : 74, 67 tués par une assertion, 6 arrêtés par une garde nommée, A40 équivalent (accepté par Firas).

**M6.2** (cadrage accepté par Firas le 7 décembre 2026, Q-M6.2-1 à 7 ; table attendue acceptée le même jour) : `validation/module06_charmm36m.py` sur les peptides de référence de `tests/reference/charges.yaml` (11 paramétrés, 6 refus nommés), 125/125 ; [bilan](bilans/module-06-charmm36m.md).

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 7 décembre 2026 après sa revue des correspondances de nomenclature et des citations, section 9 du [bilan](bilans/module-06-charmm36m.md) ; Q-M6.2-4), sans valeur de « prêt pour la dynamique moléculaire ». *Historique : jusqu'à cette revue, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

**Faits relevés pour l'étape 7, non jugés ici** : `CT2` ne porte aucune ligne CMAP (pas plus que `CTER`), alors que le CMAP de chaque `RESI` exige `+N` : avec `CT2`, le dernier résidu n'aurait pas de CMAP, à vérifier sur le `.psf` produit ; `ACE` et `ACP` ne servent pas à un dipeptide bloqué (`ACED`, `ACPD`, non relevés) : un peptide d'un seul résidu est refusé.

**Critères d'acceptation**

- [x] `assert_forcefield_contract` passe sur tous les peptides de référence, avec le `ProtonationResult` du module 2 ; un test échoue si la protonation est ignorée. *Peptides de référence = `tests/reference/charges.yaml` (Q-M6.2-2) : 11 des 12 peptides acceptés passent ; H-CGC-OH, avec son pont, est refusé par son nom (`DISU`, étape 7 ou ultérieure). Preuves : [bilan, section 6.3](bilans/module-06-charmm36m.md).*
- [x] Critère reformulé pour CHARMM (remplace « `NHE`/`NME` en AMBER », cadrage section 3) : `amide` (−CO−NH2) et `n_methylamide` (−CO−NH−CH3) donnent deux patches distincts (`CT2`, `CT3`), jugés par leurs atomes lourds et leurs liaisons relus dans le toppar, jamais par leur nom ; test dédié. La même règle vaut pour ACE, l'acide libre, l'amine libre et les tautomères His.
- [x] Un résidu, un état ou une extrémité absents du toppar lèvent `MissingParameterError` nommée, sans repli.
- [x] Un modèle d'eau non inscrit lève `ConfigurationError` ; seul le TIP3P modifié de CHARMM est inscrit, sourcé (toppar, Jorgensen 1983 tableau I, Huang 2017 p. 6-7).

**Tests** : K, U (chaque correspondance) ; V : règle 7 de `CLAUDE.md`, charge nette et absence de paramètre manquant pour chaque résidu pris en charge.

**Revue** : Firas vérifie les correspondances de nomenclature et les citations.

---

## Étape X1 (ex-étape 7) — Topologie pour NAMD

*Suspendue* (décision de Firas, 7 décembre 2026) : l'étape 7 est renommée X1 et suspendue, NAMD et VMD ne pouvant pas être téléchargés depuis son poste. Son cadrage (Q-M7-1 à 13) reste accepté tel quel et reprendra quand Firas aura déposé les outils.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 16 décembre 2026 après son inspection visuelle dans VMD, section 9 du [bilan](bilans/etape-07-topologie-namd.md) ; 18 limitations ; aucun cas prêt pour une dynamique moléculaire) — reprise par Firas le 8 décembre 2026 (14 h 44 UTC), cadrage Q-M7-1 à 13 accepté tel quel ; outils lancés dans le cloud avec le binaire Linux, sans Remote Control (consigne de Firas, qui remplace la reco de Q-M7-3). **Outils figés pour la thèse** (carte de Firas, 14 h 46 UTC : « figer ce qui est déposé ») : NAMD **3.0.3** multicore (Linux-x86_64 et Win64), son psfgen **2.0** (retenu par la même carte), VMD **1.9.4a55** (Linux) et **1.9.4a53** (Windows), téléchargés par Firas le 8 décembre 2026 depuis `ks.uiuc.edu`, URL exacte non fournie ; empreintes fichier par fichier dans [`etape-07/m7.0/outils-SHA256SUMS.txt`](etape-07/m7.0/outils-SHA256SUMS.txt), binaires jamais versionnés (licences). Relevés, erreurs provoquées et table attendue : [M7.0](etape-07/m7.0/M7.0-outils-releves.md), questions Q-M7.0-1 à 9 arbitrées par Firas le 9 décembre 2026 (section 6 du document : passage psfgen + NAMD au choix, option désactivée par défaut, contrôles de relecture toujours actifs) ; M7.1 ne commence qu'après la fusion de la PR M7.0.

**M7.0 terminée** : PR #41 fusionnée le 9 décembre 2026 (`222c756`, arbre = `424c8b8`). **M7.1 terminée** : PR #42 fusionnée par Firas le 10 décembre 2026 (`d57b5ec9d65cf83b925e0786864a3a952c114b5d`, parents `222c756` et `28cf04f`, arbre = `28cf04f`, CI 5/5) ; consigne de Firas du 9 décembre 2026, 09 h 04 UTC : topologie du peptide libre dans le vide par psfgen, table attendue `validation/data/module07_psfgen_expected.yaml` (12 cas, liaisons, angles, dièdres, impropres et CMAP, générateur indépendant de PepForge), contrôles de relecture toujours actifs, passage psfgen en option désactivée par défaut (`NamdToolchain`), tests `external` exclus sans `--run-external` ([ARCHITECTURE, section 7.14](ARCHITECTURE.md#714-topologie-namd-par-psfgen-étape-7-m71)). Hors de M7.1 : lancement de NAMD (énergie en point unique, minimisation : réglages à sourcer, Q-M7-9) et branchement des contrôles `script.*`/`inventory.*` du catalogue (M7.2 et suivantes : cadrage sans code demandé par Firas le 10 décembre 2026).

**M7.2 cadrée** (arbitrage de Firas du 10 décembre 2026, 10 h 26 UTC) : M7.2b d'abord, M7.2a (NAMD, énergie en point unique) après le dépôt de Lee 2016, du supplément de Huang 2017 et du guide de NAMD 3.0, minimisation à l'étape 9. **M7.2b en cours** : table attendue M7.2b.0 acceptée (10 h 41 UTC, Q-M7.2b.0-1 à 9), M7.2b.1 en revue (PR sans fusion) : douze contrôles `inventory.*` et `script.*` jugés sur le `.psf` relu ([document M7.2b](etape-07/m7.2b/M7.2b-inventaire-script.md), [ARCHITECTURE, section 7.15](ARCHITECTURE.md#715-contrôles-inventory-et-script-sur-le-psf-relu-étape-7-m72b)). **M7.2b terminée** (PR #44 et #45 fusionnées, `53b21e7`). **M7.2a en cours** : M7.2a.0 (relevés, table des réglages, table attendue, test V côté main) accordée par Firas le 15 décembre 2026 (07 h 32 UTC) ; M7.2a.1 **fusionnée** (PR #46, accord de Firas du 15 décembre 2026, 09 h 55 UTC : `c077d32`, parents `53b21e7` et `6d26ac7`, arbre identique à `6d26ac7`) : configuration NAMD, lecture du journal, `energy.single_point` au niveau 1 ([document M7.2a](etape-07/m7.2a/M7.2a-namd-point-unique.md), [ARCHITECTURE, section 7.16](ARCHITECTURE.md#716-énergie-en-point-unique-de-namd-étape-7-m72a)). Décisions de Firas sur la PR (15 décembre 2026, 09 h 02 UTC) : niveau 1 seul pour NAMD ; règle du zéro signé du test V limitée aux coordonnées ; campagne (7 tests, E05 équivalent) ; `unavailable()` (option psfgen et NAMD déclarée par `Control.required_option`) et garde de `run_stage` (`JudgedOutput`) corrigés dans la PR. Supplément de Huang 2017 : **point fermé** (Firas, 15 décembre 2026, 11 h 14 UTC), aucun réglage ne change ; écart `pairlistdist` (16 Å chez Huang, p. 46 du PDF, contre 14 Å retenu, guide p. 197) écrit avec son contrôle (12 lignes ENERGY identiques) ([comparaison](etape-07/m7.2a/M7.2a-supplement-Huang2017.md)). Suite : conception de M7.3.

**M7.3 fusionnée** : PR #49 fusionnée par Claude à la demande de Firas le 16 décembre 2026 (`e24ee257ccaebf77bd58fa14cd7c84d245b6d054`, parents `5184bac` et `ac45f12`, arbre identique à `ac45f12`). **Étape X1 close** ; la suite attend l'instruction de Firas. **M7.3 (validation et bilan de l'étape X1)** : conception acceptée par Firas le 15 décembre 2026 (11 h 59 UTC, Q-M7.3-1 à 7 : consolidation sans code nouveau, minimisation déplacée à l'étape 9, jokers/1-4/NBFIX à part jusqu'à l'étape 11, paquet d'inspection, Windows à l'étape 15) ; M7.3.0 (validations rejouées sur `main` = `5184bac`, paquet d'inspection) relue par Firas le 16 décembre 2026 (10 h 51 UTC, constats C1 à C4). [Bilan](bilans/etape-07-topologie-namd.md) : section 9 (inspection de Firas dans VMD, 16 décembre 2026, 11 h 20 UTC) reprise mot pour mot ; statut **TERMINÉ ET VALIDÉ, avec limitations**. *Historique : jusqu'à cette inspection, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

**Moteur retenu : NAMD**, d'après le projet de thèse (NAMD pour l'affinement des modèles, la dynamique moléculaire et la minimisation d'énergie, VMD pour l'outillage). Fichiers visés : `.psf` et `.pdb` via `psfgen`, plus les `.prm`, `.rtf` et `.str` du champ de force. Rappel : un `.str` CHARMM est un *stream file* de topologie et de paramètres, pas un fichier de coordonnées.

**Objectif** : écrire topologie, paramètres et coordonnées du soluté dans le vide.

**Modules** : `engines`, `tools`.

**Livrables** : un `EngineWriter` (`write_topology`), les motifs d'échec de l'outil utilisé (`failure_patterns`), les contrôles de l'étape 5 du pipeline (charge nette relue, nombre d'atomes, résidus terminaux).

**Critères d'acceptation**

- [x] `assert_engine_writer_contract` passe. *Preuve : `test_engine_writer_contract` ([bilan, section 3](bilans/etape-07-topologie-namd.md#3-critères-dacceptation-du-plan)).*
- [x] Charge nette **relue dans les fichiers produits** égale à la charge théorique de l'étape 2. *Preuve : `script.net_charge` et `inventory.net_charge` sur le `.psf` relu (219/219).*
- [x] Toute ligne d'avertissement de l'outil fait échouer l'étape, sauf exception inscrite dans une liste versionnée, motivée avec la version de l'outil, et reportée dans le rapport ([section 17.3](ARCHITECTURE.md#173-les-avertissements-sont-des-erreurs)). *Preuve : `engines/data/namd_tools.yaml`, lignes signalées et lignes d'écho exclues avec leur raison.*
- [x] **Inventaire attendu contre fichier produit** : l'inventaire construit depuis le `Peptide` et le `ParameterSet` (atomes par résidu, ordre des résidus, liaisons du squelette, extrémités, ponts disulfure, charge nette, nombre de termes CMAP attendus) est comparé à celui relu dans le `.psf` réellement produit. Toute différence lève `QualityCheckError` ([section 17.1](ARCHITECTURE.md#171-le-principe--ne-jamais-croire-loutil-sur-parole)). *Preuve : 15 contrôles de relecture (398/398, `ExternalRunFailedError`, une `QualityCheckError`) et 12 contrôles `inventory.*`/`script.*` (219/219) ; ponts disulfure : refusés par leur nom à X1.*
- [x] Un peptide portant une déclaration que l'écrivain ne sait pas traiter (cyclisation tête-queue, modification de chaîne latérale...) est **refusé explicitement** (`UnsupportedFeatureError`), jamais écrit sans elle. `expected_from_peptide` refuse déjà ces deux cas depuis l'étape 1 ; l'étape 7 garde ce refus tant qu'elle ne les prend pas en charge. *Preuve : pont, modification et second segment refusés par leur nom (tests nommés au bilan).*
- [x] Les motifs d'échec de `ExternalTool` sont **construits et vérifiés contre l'outil réellement installé**, en provoquant délibérément chaque erreur pour observer ce qu'il affiche. Ils ne sont jamais écrits d'avance. *Preuve : 19 erreurs provoquées (M7.0), E12 à E18 rejouées (M7.2a.0).*
- [ ] Les contrôles du catalogue de la [section 17.2](ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses) applicables à cette étape sont implémentés, chacun avec son test `PASS` et son test `FAIL`. *Non coché (Q-M7.3-3, C2, C3) : 8 lignes faites, dont « coordonnées devinées » pour sa partie occupation (`-1.00`, `0.00`) et « pont disulfure » **fait par refus nommé** ; à part, ni réussies ni échouées : jokers, paramètres 1-4 et NBFIX (**rapporté sans verdict, verdict à l'étape 11**, critères de l'étape 11D) et la partie « distances de liaison dans une plage sourcée » des coordonnées devinées (section [« Critères en attente d'une étape »](#critères-en-attente-dune-étape)), comme l'inventaire `S–S`. [Bilan, section 3.1](bilans/etape-07-topologie-namd.md#31-catalogue-172--lignes-applicables-à-létape-x1).*
- [ ] Contrôles de dernier recours : charge nette relue, **énergie en point unique** sur le système produit, et minimisation courte qui doit converger. Les trois valeurs sont consignées dans le rapport. *Non coché : charge relue et énergie en point unique faites (85/85, test V) ; minimisation **déplacée à l'étape 9** (arbitrage du 10 décembre 2026, Q-M7.2-4 ; Q-M7.3-2) ; valeurs consignées dans le rapport : étape 10 (C4). À l'étape 9, la minimisation est le critère 7, classé à part, « fait, règle à sourcer » (Q-M9.3-5 (a) ; [bilan de l'étape 9](bilans/etape-09-protocole-namd.md)).*
- [x] Versions des outils dans `EngineFiles.tool_versions`. *Preuve : `test_run_records_versions`.*

**Tests** : K, U (génération des scripts d'entrée de l'outil), I (séquence → topologie, marqué `external`) ; V : énergie en point unique d'un peptide de référence comparée à un calcul fait à la main avec l'outil, consigné dans `tests/reference/`.

**Revue** : relire les fichiers d'entrée générés (scripts tleap, gmx ou psfgen).

---

## Étape 8 — Solvatation et neutralisation

**Objectif** : boîte, eau, contre-ions et sel selon `SolvationSpec`.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (décision de Firas du 21 décembre 2026 après son inspection visuelle des 12 systèmes dans VMD, section 9 du [bilan](bilans/etape-08-solvatation.md) ; 13 limitations ; aucun cas prêt pour une dynamique moléculaire). Cadrage accepté par Firas le 16 décembre 2026 (Q-M8-1 à 12), M8.0 (relevés, table attendue, boîte d'eau, pavage) arbitrée (Q-M8.0-1 à 15) ; **M8.1** (code, tests, validation, peptide libre seul) fusionnée par la PR #51 le 17 décembre 2026 (`a24d3dd`, parents `32cd934` et `d8145c9`, arbre identique à `d8145c9` ; [document M8.1](etape-08/m8.1/M8.1-solvatation.md)) ; **M8.2** : [bilan](bilans/etape-08-solvatation.md), catalogue 17.2 (R6, R7), test de R6, paquet d'inspection hors dépôt, fusionnée par la PR #52 le 21 décembre 2026 (`95e3a41`, parents `a24d3dd` et `ba99173`, arbre identique à `ba99173`).

**Modules** : `engines` (`solvate`, `namd_solvation`), `build` (`solvation`), `residues` (`solvation.yaml`, `water_boxes.yaml`), `forcefields` (fichiers dérivés de l'eau et des ions), `pipeline` (`SolvationStage`), `checks`, `config`.

**Critères d'acceptation**

- [x] `SolvationSpec.missing_decisions()` vide, sinon `ConfigurationError` avant tout calcul. ([bilan](bilans/etape-08-solvatation.md), section 3)
- [x] Système neutre ; concentration en sel conforme ; marge de boîte respectée ; aucun chevauchement (contrôles de la section « Système solvaté » de la checklist 04). (108/108 sur les 12 cas avec la boîte réelle ; bilan, section 3)
- [ ] Les choix (marge, sel) sont justifiés dans `PrepConfig.notes` et reportés dans le rapport. **Non coché à l'étape 8, transféré à l'étape 10 en deux parties** (décision de Firas du 21 décembre 2026) ; aujourd'hui, la décision ou la source de chaque règle est dans `residues/data/solvation.yaml` et les valeurs de chaque préparation au journal (entrée `solvation`) ([bilan](bilans/etape-08-solvatation.md), section 3).

**Tests** : U, I (marqués `external`) ; V : nombre d'ions calculé à la main pour un volume donné.

---

## Étape 9 — Protocole de simulation

**Statut** : **TERMINÉ MAIS NON VALIDÉ** (décision de Firas du 23 décembre 2026, 11 h 20 UTC, Q-M9.3-14 (b) ; [bilan](bilans/etape-09-protocole-namd.md)) : critères 1, 3 et 5 cochés, 4 et 6 non cochés, 7 à part, critère 2 et configuration d'étude transférés à l'étape 9E ; 15 limitations ; paquet d'inspection à l'étape 9E, sur la configuration d'étude (Q-T3 (a)) ; section 10 du bilan : décision et arbitrage du transfert (11 h 20 et 11 h 49 UTC, Q-T1 à Q-T4). Auparavant **INCOMPLET** (bilan M9.3.2, décision de Firas du 23 décembre 2026, 00 h 15 UTC ; critère 1 décoché à la revue de code du bilan, puis coché après M9.3.3), statut confirmé à sa revue de 11 h 05 UTC (section 9 du bilan : ni le critère 2 ni la configuration d'étude transférés alors, pas de date pour les éléments à fournir) ; PR #56 fusionnée le même jour (`b600399`). Cadrage arbitré par Firas le 21 décembre 2026 (Q-M9-1 à 18), M9.0 (relevés, table attendue) acceptée le même jour (Q-M9-19 à 30) ; **M9.1 et M9.2 en une seule PR** (Q-M9-18 : écriture du protocole, point unique PME, minimisation, lecture des sorties d'équilibration ; [document](etape-09/m9.1/M9.1-protocole.md)), fusionnées par la PR #54 (`763626e`, 22 décembre 2026) ; M9.3 (bilan) ensuite, découpé par Firas le 22 décembre 2026 (Q-M9.3-13) : M9.3.0 (tables attendues, sans code, acceptée le même jour), **M9.3.1** (une PR sans fusion : borne du pas dans la table, `pepforge analyse-equilibration` dans les scripts, table de la méthode des blocs sans verdict, `geometry.after_minimization` au niveau 2, calcul exact de `equilibration.box_margin`, `dynamics.short_stability` renvoyé à l'étape 11, textes H-CG-OH corrigés ; [document](etape-09/m9.3/M9.3.1-geometrie-et-corrections.md)), fusionnée par la PR #55 (`b71989b`, 23 décembre 2026), puis M9.3.2 (bilan, cadrage arbitré le 23 décembre 2026, Q-M9.3.2-1 à 5 : critères réécrits selon Q-M9.3-3 à 5 et Q-M9.3.2-1, cochés au bilan, statut), et **M9.3.3** (consigne de Firas du 23 décembre 2026, 01 h 08 UTC, après la revue de code du bilan : valeurs des phases d'installation lues dans `namd_protocol.yaml`, tests des deux lacunes du relevé 17.2 ; [document](etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md)), fusionnée par la PR #57 (`3fb7afc`, 23 décembre 2026). Valeurs encore en attente (température de l'étude, conditions RMN, contraintes de position, durées, répliques, `PMEInterpOrder`) : champs du `ProtocolSpec` sans défaut, les tests utilisent un `ProtocolSpec` de test déclaré comme tel ; ces valeurs relèvent de l'étape 9E.

**Objectif** : scripts de minimisation, d'équilibration (NVT puis NPT) et de production.

**Modules** : `config` (nouveau `ProtocolSpec`, sans valeur par défaut), `engines` (`write_protocol`), `engines/data/` (modèles de scripts commentés).

**Critères d'acceptation**

- [x] Aucune valeur numérique du protocole dans le code : température, pression, pas de temps, amortissement du thermostat, période et amortissement du piston, grille et ordre PME, `pairlistdist`, nombre de pas de minimisation, graines, durées, répliques et fréquences de sortie viennent du `ProtocolSpec` (chaque champ `{value, source}`, sans défaut) ; rayons de coupure et commutation, de la table du point unique (`engines/data/namd_single_point.yaml`, acceptée par Firas le 15 décembre 2026) ; autres réglages du moteur, valeurs des phases d'installation (`temperature 0` du point unique et de la minimisation, `run 0` du point unique, section `setup_phases`), borne du pas avec `rigidBonds all` (guide p. 88, Q-M9.3-1 (a)) et règles de Firas, de `engines/data/namd_protocol.yaml`, chacun avec sa source. *Restent dans le code deux conversions d'unités exactes (1 ps = 1 000 fs dans `namd_protocol.py` ; 1 L = 1 000 cm³ dans `protocol_checks.py`) et des constantes de format (en-têtes des fichiers `.dcd` et `.coor` lus, quatre atomes d'un dièdre) : ce ne sont pas des valeurs du protocole. Texte précisé au bilan (Q-M9.3.2-1 (b), 23 décembre 2026) : l'ancien texte disait que les rayons de coupure venaient du `ProtocolSpec`. Décoché à la revue de code du bilan (23 décembre 2026) : trois valeurs restaient écrites comme texte dans `engines/namd_protocol.py`, `temperature 0` du point unique et de la minimisation et `run 0` du point unique ; le relevé du cadrage ne lisait que les constantes numériques et ne voyait pas les nombres écrits comme texte. Coché après M9.3.3 (consigne de Firas du 23 décembre 2026, 01 h 08 UTC ; PR #57, fusion `3fb7afc`) : ces trois valeurs sont lues dans la section `setup_phases` de `engines/data/namd_protocol.yaml`, chacune avec sa source (pour `temperature 0` : décision de Firas du 15 décembre 2026, option a, gardée par Q-M9-16, écart au guide p. 87 rapporté), et la table qui ne les porte pas est refusée au chargement. Ajouté au texte précisé avec la coche, pour nommer cette section : « valeurs des phases d'installation (…, section `setup_phases`) », ajout confirmé par Firas le 23 décembre 2026 (09 h 45 UTC) ([bilan](bilans/etape-09-protocole-namd.md), section 3.3).*
- [ ] Durées de production et nombre de répliques choisis en fonction du **débit réel du matériel disponible** ([section 16.5](ARCHITECTURE.md#165-le-vrai-poste-de-calcul-cest-la-dynamique)), et non recopiés d'articles utilisant des calculateurs. Le matériel est consigné dans le rapport. **Non coché à l'étape 9, transféré à l'étape 9E** (décision de Firas du 23 décembre 2026, 11 h 20 UTC ; arbitrage de 11 h 49 UTC, Q-T1 (a) ; [bilan](bilans/etape-09-protocole-namd.md), section 10). *Au moment du transfert : budget par peptide, nombre de simulations simultanées et cœurs non donnés (Q-M9.3-7) ; `resultats.txt` et journaux du débit non déposés. Méthode prête (cadrage M9.3, section 2) : nouvelle mesure au-delà des cellules mesurées, jamais d'extrapolation (Q-M9.3-6 (a)).*
- [x] Contrôles de la section « Protocole de simulation » de la checklist 04 (pas d'intégration cohérent avec les contraintes sur les liaisons hydrogène, électrostatique longue portée déclarée, plusieurs répliques). *Coché au bilan : `protocol.timestep_constraints`, `protocol.long_range_electrostatics` et `protocol.replicas` (au moins deux répliques, graines distinctes relues, Q-M9-14), au niveau 0, chacun avec son test `PASS` et son test `FAIL` ; `PASS` sur les 12 cas de la validation (`8e1524a`, 156 sur 156) avec le `ProtocolSpec` de test ; le nombre de répliques d'étude attend le critère 2.*
- [ ] Les scripts produits se terminent par leurs propres contrôles (règle 5 de `CLAUDE.md`). *Non coché (Q-M9.3.2-2 (b)) : `lancer.sh` et `lancer.ps1` lancent `pepforge check-run` après chaque phase et `pepforge analyse-equilibration` après la NPT de chaque réplique, et s'arrêtent au premier échec (Q-M9.3-2 (a)) ; leur contenu est comparé octet pour octet à l'attendu. `lancer.sh` a été exécuté dans le cloud (tests `external` : arrêt sur l'analyse réelle en échec ; huit phases de bout en bout avec un double d'analyse déclaré). Non exécutés : `lancer.ps1` (poste Windows ; aujourd'hui tout `check-run` sous Windows échoue faute de bannière Win64 relevée), le chemin où l'analyse réelle réussit (il faut une équilibration de durée d'étude) et l'arrêt sur un `check-run` en échec.*
- [x] **Système solvaté de l'étape 8** (décisions de Firas du 16 décembre 2026, Q-M8-8, Q-M8.0-1, Q-M8.0-13, Q-M8.0-15) : point unique NAMD avec PME (`energy.single_point_pme`) ; marge de boîte revérifiée sur la trajectoire (`equilibration.box_margin`) ; **densité calculée en fin d'équilibration NPT et rapportée sans verdict** (`densité_finale`, dans le résultat de `equilibration.stability`), aucune référence déposée n'étant une cible pour ce système (Q-M9.3-3 (a), 22 décembre 2026) ; effacement de l'ordre artificiel du pavage (une même configuration tous les 18,856 Å) vérifié en fin de NVT (`equilibration.tiling_erased`, Q-M9-13) ; exception des deux lignes de l'eau TIP3 (`namd_water_exception.yaml`) appliquée avec ses deux contrôles ; non-neutralité (`neutralize: false`) refusée (Q-M9-10, refus gardé par Firas le 21 décembre 2026). *Contrôles de trajectoire exécutés sur des trajectoires d'essai seulement (NPT de M9.0, cas 1 et 10 ; relevé M9.1 ; exécution de `lancer.sh`), jamais sur une équilibration d'étude. Texte réécrit au bilan (Q-M9.3-3 (a) ; précisions sur le pavage et la neutralité acceptées par Firas le 23 décembre 2026) : l'ancien texte disait « densité vérifiée », « vérifié après l'équilibration » pour le pavage et « à décider » pour la non-neutralité.*
- [ ] Marge de `pairlistdist` revue pour la dynamique (14 Å n'est sourcé que pour le point unique de M7.2a) ; tout avertissement de liste de paires de NAMD est un échec (décision de Firas du 15 décembre 2026). *Règle révisée par Firas le 21 décembre 2026 (Q-M9-21 (c)) au vu des relevés de M9.0 : les lignes « Info: N pairlist warnings » sont comptées et rapportées par phase, sans verdict (guide p. 198) ; restent des échecs toute violation de marge (p. 196), le FATAL de grille de patchs (`cell_too_small`) et toute autre ligne signalée hors exception ; 14 Å retenu (Q-M9-8 (a)). Ajout du 22 décembre 2026 (Q-M9-32 (a)) : la ligne « Info: Pairlistdist is too small for N computes during timestep T. » est comptée à part, sans verdict ; un compte non nul est écrit à côté de `pairlistdist` et de l'écart documenté avec les 16 Å de Huang 2017, et **rouvre ce point en production** sans être un échec.* *Non coché jusqu'à une équilibration réelle (Q-M9.3-4 (a), 22 décembre 2026). La NPT d'essai du cas 10 (M9.0) porte déjà 76 lignes « Pairlistdist is too small » : ce compte non nul rouvre le point en production (Q-M9-32 (a)).*
- [ ] **Minimisation courte qui doit converger** (contrôle de dernier recours de la section 17.4), **déplacée depuis l'étape X1** (arbitrage de Firas du 10 décembre 2026, Q-M7.2-4 ; Q-M7.3-2 ; [bilan de l'étape X1](bilans/etape-07-topologie-namd.md)) : critère de convergence sourcé, jamais choisi par défaut ; valeur consignée dans le rapport. *Q-M9-26 (b), 21 décembre 2026 : aucune source déposée ne donne de critère (NAMD n'en a pas, guide p. 86) ; règle de Firas, « règle de construction, à sourcer » : `minimize 10000` (pratique du générateur, step4_equilibration.inp l. 143), énergies finies à chaque pas, potentiel final inférieur à l'initial, baisse sur les 1 000 derniers pas inférieure à 1 % de la baisse totale ; REDUCING GRADIENT rapporté sans verdict.* *À part (Q-M9.3-5 (a), 22 décembre 2026) : fait, règle à sourcer, ni coché ni compté en échec. `energy.minimization` applique la règle de Firas ; les 12 minimisations de chaque passage de validation la satisfont (dernier passage : `8e1524a`) ; aucune source déposée ne donne de critère (guide p. 86).*

**Tests** : U (rendu des modèles), V : exécution courte de chaque script sur un peptide de référence (marqué `external`, hors CI si trop long). *U fait ; V fait pour le point unique PME, la minimisation et `lancer.sh` (tests `external`, NAMD réel) ; `lancer.ps1` non exécuté.*

---

## Étape 9E — Configuration d'étude du peptide libre

**Statut** : **non commencée**. Créée par la décision de Firas du 23 décembre 2026 (11 h 20 UTC) et son arbitrage de 11 h 49 UTC (Q-T1 à Q-T4 ; [bilan de l'étape 9](bilans/etape-09-protocole-namd.md), section 10 ; cadrage hors dépôt, `etape-10/cadrage-etape-10.md`, partie A). Elle démarre sur instruction de Firas, quand ses éléments sont déposés : mesure du débit (paquet de débit v2) et budget, conditions RMN, `ewald.doc`, job Solution Builder, documentation de CHARMM. Elle ne bloque pas l'étape 10, qui travaille avec le `ProtocolSpec` de test (`purpose: test`).

**Objectif** : écrire et juger la configuration d'étude du protocole NAMD du peptide libre (`ProtocolSpec` avec `purpose: study`), avec les valeurs fournies par Firas, et débloquer la production d'étude.

**Critères d'acceptation**

- [ ] **Durées et répliques** (critère 2 de l'étape 9, transféré par la décision de Firas du 23 décembre 2026, 11 h 20 UTC ; texte inchangé) : « Durées de production et nombre de répliques choisis en fonction du **débit réel du matériel disponible** ([section 16.5](ARCHITECTURE.md#165-le-vrai-poste-de-calcul-cest-la-dynamique)), et non recopiés d'articles utilisant des calculateurs. Le matériel est consigné dans le rapport. » *Méthode arbitrée : cadrage M9.3, section 2 ; nouvelle mesure au-delà des cellules mesurées, jamais d'extrapolation (Q-M9.3-6 (a)) ; budget par peptide, simulations simultanées et cœurs déclarés par Firas (Q-M9.3-7), la mesure étant faite dans la configuration de simultanéité retenue.* *Règle de validité de la mesure (arbitrage de Firas du 23 décembre 2026, 11 h 49 UTC, Q-T4), mot pour mot : « Cette mesure vaudra pour le critère 2 de l'étape 9E si la configuration d'étude ne diffère que par des valeurs sans effet sur le coût (température, pression, graines, durées) ; si elle change l'ordre PME, les coupures ou la taille du système, nouvelle mesure. » La mesure est celle du paquet de débit v2 (hors dépôt), écrit par PepForge avec le `ProtocolSpec` de test (`FFTWEstimate yes`, `FFTWUseWisdom no`, ordres PME 4 et 6, cas 1 et 12), que Firas lance une seule fois ; le paquet de M9.0 n'est pas lancé. **Complément décidé par Firas le 23 décembre 2026 à 20 h 46 UTC** (carte « Classer les fréquences de sortie ») : Firas **classe les fréquences de sortie** parmi les valeurs sans effet sur le coût, si bien que la mesure reste valable si seules elles changent. Le relevé qui lui a été présenté donne, dans le nuage et à l'ordre PME 4 seulement, de **−0,04 % à −3,10 %** entre les sorties du `ProtocolSpec` de test et des sorties tous les 5 000 pas, selon le cas et le nombre de cœurs (note déposée hors dépôt avec le paquet) : **aucune borne n'est posée pour « sans effet »**, et ce relevé n'est ni étendu à l'ordre 6 ni à la machine de Firas. C'est sur cette décision, et non sur le relevé, que le paquet est mesuré sans sa variante de sorties espacées (option `-VarianteSorties` du script de mesure, hors dépôt).*
- [ ] **`PMEInterpOrder` d'étude**, fixé avec sa source (`ewald.doc`, Q-M9-25). Sans lui, aucune configuration d'étude n'est écrite : le refus actuel est gardé.
- [ ] **Conditions de l'étude** : température, pression, sel et pH tirés des conditions RMN déposées, chacun avec sa source (Q-M9-2, Q-M9-11). Les systèmes de production sont préparés de nouveau (étapes 2 à 8) si le sel ou le pH diffèrent de ceux des systèmes de validation (NaCl 0,15 M).
- [ ] **Contraintes de position**, décidées d'après le job Solution Builder (Q-M9-6 (a)). Jusque-là, seule `none` est acceptée.
- [ ] **Production d'étude débloquée** : `nbxmod 5` recoupé dans la documentation de CHARMM (Q-M9-16). Jusque-là, aucune production d'étude n'est écrite.
- [ ] **Configuration d'étude écrite et jugée** par les contrôles de l'étape 9 (`protocol.*` au niveau 0, `energy.single_point_pme`, `energy.minimization`, `geometry.after_minimization`), puis **paquet d'inspection** préparé sur elle (Q-T3 (a)).
- [ ] **Bannière Win64** relevée dans les journaux du paquet de débit v2 et inscrite dans `namd_tools.yaml` (`banner_read` de `Win64-multicore`, aujourd'hui `null`), avec son test : elle lève la cause de l'échec de tout `check-run` sous Windows (limitation 6 de l'étape 9 ; Q-T2 (a)).

**Critères 4 et 6 de l'étape 9** (Q-T2 (a)) : ils restent à l'étape 9. Leurs preuves viendront des exécutions de cette étape (équilibration de durée d'étude, `lancer.ps1` chez Firas) et seront reportées au bilan de l'étape 9 par une PR de documents, où Firas décidera d'un nouveau statut de l'étape 9.

**Tests** : à définir au cadrage de l'étape 9E.

---

## Étape 10 — Rapport reproductible et peptide libre de bout en bout

**Objectif** : la commande `pepforge prepare config.yaml` enchaîne toutes les étapes pour un **peptide libre en solution** et produit un rapport rejouable.

**Modules** : `report`, `pipeline`, `cli`.

**Découpage** (accepté par Firas le 23 décembre 2026, Q-M10-9 (a)) : M10.0 relevé et questions (hors dépôt), **M10.1 code, tests et validation**, M10.2 bilan et statut. Voie séquence et peptide libre seuls : la voie structure 3D est refusée par une erreur nommée (Q-M10-1 (a)), la substitution aza-β³ est l'étape 11C.

**Critères d'acceptation**

- [x] Le rapport contient : configuration complète, journal, résultats de tous les contrôles, versions des outils, objectif de simulation, points à vérifier manuellement. *(M10.1 : dix sections dans `rapport.yaml` et `rapport.md`.)*
- [x] Relancer avec le YAML du rapport donne des fichiers identiques (hors horodatages). *(M10.1 : `pepforge prepare rapport.yaml` rejoue la préparation ; chaque différence entre deux passages est une forme de ligne de la table versionnée `report/data/excluded_elements.yaml` — durées et mémoire, répartition de charge, chemin du dossier de travail, horodatages écrits par PepForge — et toute autre différence est un écart de la validation.)*
- [x] Un échec à n'importe quelle étape produit un rapport partiel lisible. *(M10.1 : le rapport est écrit après chaque étape et nomme l'étape, le type d'erreur et son message. Revues de code n° 4, 5 et 7 à 9 : une exception hors `PepForgeError` (un défaut) est nommée dans le rapport partiel puis relancée telle quelle ; l'erreur d'un rapport partiel qui ne s'écrit pas reste attachée à celle de l'étape, jamais à sa place ; le rapport d'une étape réussie qui ne s'écrit pas est tenté une seconde fois, qui nomme l'échec, sinon `ReportWriteError` ; chaque rapport est écrit entier dans des fichiers `.partiel` puis substitué, jamais tronqué. Revues de code n° 13 et 14 : la sortie d'une étape est versée au rapport avant que ses contrôles soient jugés (`_RecordedStage` dans `pipeline/preparation.py`), si bien qu'un contrôle en échec ne fait plus écrire « placé : non exécuté » d'un système placé, ni perdre les notes de l'étape, sans verser deux fois celles qu'une solvatation non exécutée reprend de la topologie (`_added_notes`).)*
- [x] La séquence de la configuration est lue dans le mode déclaré (`PrepConfig.sequence_notation`), jamais deviné.
- [x] Les valeurs des contrôles de dernier recours (charge nette relue, énergie en point unique, minimisation) sont consignées dans le rapport, avec le matériel et les versions d'outils ([section 17.4](ARCHITECTURE.md#174-contrôles-de-dernier-recours)) ; à l'étape X1, l'énergie n'est que dans le journal NAMD (C4, Firas, 16 décembre 2026).
- [x] **Solvatation dans le rapport** (critère transféré de l'étape 8, décision de Firas du 21 décembre 2026, première partie) : le rapport reprend la marge, le sel, la boîte d'eau (SHA-256), le pavage, la graine et la décision ou la source de chaque règle de `residues/data/solvation.yaml` ([bilan de l'étape 8](bilans/etape-08-solvatation.md), section 3). *(M10.1 : section 7 du rapport, clé `règles_de_construction` : le fichier relu, son SHA-256, chaque règle avec le texte de sa décision ou de sa source, et les lignes de commentaire du fichier. Coché d'abord sans cette clé : la revue de code n° 3 l'a relevé, et le critère n'est rempli que depuis.)*
- [x] **Note obligatoire pour une décision de l'utilisateur ?** (même critère, seconde partie) : **oui** (Q-M10-7 (a), confirmé par Q-M10.0-6 (a)) : `PrepConfig.missing_notes()` réclame une note pour chaque décision **prise** qu'aucune source versionnée ne justifie (pH, chaque état de protonation imposé, décisions de construction, quatre valeurs de solvatation), et `missing_decisions()` les liste. Une note ne vaut jamais source : les distances minimales de placement des ions restent « règle provisoire, à sourcer » dans le rapport.

**Fait en M10.1** (ne figurait dans aucun critère) : les cinq contrôles `structure.*` applicables en voie séquence sont jugés par une étape du pipeline (`BuildStage`, Q-M10.0-1 (a)). Avant M10.1 l'audit les rendait tous « demandé mais non exécuté » et **aucune préparation n'atteignait le niveau 0** ; les niveaux 0 et 1 sont désormais atteints sur les deux cas de référence, option psfgen et NAMD (Q-M10-6 (a)), d'après l'audit relu dans `rapport.yaml` de chaque passage et comparé à la projection de M10.0 (`validation/data/module10_levels_projection.yaml`), comme Firas l'a demandé le 23 décembre 2026 (point 4). Le rapport écrit la portée de deux verdicts à côté de leur statut : « aucun groupe terminal à juger » pour le `PASS` de `structure.terminal_caps` d'un peptide aux extrémités libres, nombre de centres jugés et borne de planéité « à déterminer » pour `structure.chirality` (points 2 et 3). **À écrire au bilan de M10.2** (point 5) : ces verdicts portent sur deux cas, pas sur les douze. Le rapport présente, pour chaque lancement de NAMD, le verdict brut du journal, le verdict retenu par son contrôle et l'exception versionnée appliquée (Q-M10.0-4 (a)). La graine du point unique dans le vide de l'étape X1 est déclarée avec sa source (`seed 7`, Q-M10.0-3 (a)) : reprise du périmètre de X1, relevé avant/après joint, colonnes ENERGY identiques.

**Décisions de Firas du 24 décembre 2026 sur la campagne de M10.1** : les quatre `assert` ajoutés par M10.1 dans `src/` sont remplacés par une `ConfigurationError` nommée (règle 5 ; un `assert` disparaît sous `python -O`). Les revues de code qui ont suivi font aussi refuser à la lecture, par leur nom, une valeur simple mal typée dans le YAML, un bloc `notes` qui n'est pas un dictionnaire de textes et un contenu qui n'est pas de l'UTF-8 (revues n° 3 et 6). **À écrire au bilan de M10.2**, en une seule ligne qui nomme l'étape de chacun et dit qu'ils disparaissent sous `python -O`, sans rouvrir aucun bilan clos (même décision, point 3 ; décision du 24 décembre 2026, 13 h 29 UTC, point 4) : les 32 `assert` de `src/` antérieurs à M10.1, non touchés, relevés par l'étape qui les porte : module 1 (3, `checks/inventory.py`), module 3 (2, `io/peptide_extraction.py` et `io/structure.py`), étape A2 (3, `io/junction_geometry.py`), étape B2 (3, `cli/main.py` et `pipeline/stages.py`), M5.1 (3, `build/hydrogens.py` et `pipeline/structure_checks.py`), M5.2.1 (6) et M5.2.2 (2) (`build/peptide_builder.py`), M7.2b.1 (1, `pipeline/topology_checks.py`), M8.1 (5, `pipeline/solvation_checks.py`), M9.1 et M9.2 (4, `engines/namd_protocol.py`).

**Décisions de Firas du 24 décembre 2026 (13 h 29 UTC) sur les points présentés** : K20 est compté tué, son test désigné (`test_a_failed_protocol_check_keeps_the_notes_of_the_protocol`, écrit pour la revue n° 13) inscrit au catalogue de la campagne, hors dépôt ; la docstring du test `external` de la dernière étape renvoie à ce test pour les notes du protocole, sans assertion ajoutée. **Limitation inscrite** (point 3 ; élargie à 14 h 12 UTC, paragraphe suivant) : **aucun peptide portant une proline ne se prépare en forme étendue** : à φ = 180°, le cycle n'a aucune solution de fermeture (Ho et al. 2005) et la construction 3D s'arrête sur le refus nommé « Pro : φ hors de la plage de fermeture du cycle », que le rapport partiel porte sans trace Python (`test_a_proline_in_extended_form_stops_the_preparation_by_its_named_refusal`) ; une proline N-terminale libre est refusée par son propre nom, dans toute conformation (M5.2.2). La suite par défaut est lancée une fois sous `python -O` : relevé présenté à Firas, aucun changement de `src/` sans sa décision (point 4).

**Décisions de Firas du 24 décembre 2026 (14 h 12 UTC) sur les points présentés** : le relevé sous `python -O` est accepté et le point est clos : aucun des 32 `assert` de `src/` n'est porteur, leur disparition ne faisant échouer aucun test, et `src/` ne change pas ; les huit échecs de l'exécuteur de l'étape A viennent d'un `assert` nu de son dépôt synthétique, qui ne disparaît que sous `PYTHONOPTIMIZE` (noté dans le relevé, rien à corriger). `tests/contracts.py` est déclaré pour la réécriture d'assertions de pytest (`pytest.register_assert_rewrite("contracts")` dans `tests/conftest.py`, son nom d'import réel), si bien que ses `assert` survivent à `-O` (règle 7) ; `test_a_faulty_adapter_still_fails_its_contract_under_pythonoptimize` le démontre : dans un sous-processus où `PYTHONOPTIMIZE=1`, l'adaptateur qui ignore la protonation fait encore échouer sa fonction de contrat. La réécriture ne vaut que dans un lancement de pytest : `validation/module06_charmm36m.py` importe `contracts` directement, sans le crochet d'import de pytest, donc ses `assert` y disparaissent sous `-O` et `assert_forcefield_contract` passerait sans rien vérifier (constat de la revue n° 17, reproduit). Aucun script de validation n'est lancé sous `-O` ni sous `PYTHONOPTIMIZE` ; une garde sur `__debug__` dans ce script est proposée à Firas, hors du périmètre « `tests/` seulement » de sa décision. **Limitation de la proline** (point 3) : **aucun peptide portant une proline ne va aujourd'hui au bout de la construction 3D en voie séquence ; en forme étendue le refus de fermeture du cycle l'arrête avant tout pucker (φ = 180°, Ho et al. 2005) ; en hélice α ce sont les chevauchements attendus de M5.3 qui l'arrêtent (ψ(i−1) en région α devant Pro, MacArthur et Thornton 1991, p. 401, fig. 5) ; une proline comme premier résidu d'une extrémité N libre a son propre refus de M5.2.2, quelle que soit la conformation**. La cause est le constructeur à conformation unique (une seule conformation nommée pour tout le peptide : la proline reçoit le φ de la forme, le résidu qui la précède son ψ), pas une lacune de paramètre. L'étape qui lèvera ce point est une question ouverte, non décidée (section « Critères en attente d'une étape »). Relevé hors dépôt du 24 décembre 2026 (60 préparations portant une proline, aucune au-delà de la construction 3D) : en hélice α, la construction s'arrête aussi sur le refus `no_rotamer_without_overlap` du résidu qui précède la proline (11 des 19 autres résidus standards en position 1 d'Ac-XPG-NH2) et, la proline plus loin dans l'hélice, sur la garde `covalent_contact_possible` (O(i−4), et O(i−3) pour Ac-AAAAPAAAA-NH2, contre les H de Cδ : Ac-GGGGP-NH2, Ac-AAAAPAAAA-NH2). **À écrire au bilan de M10.2**, sans rouvrir aucun bilan clos : cette limitation, et la phrase de Firas : la suite n'est jamais lancée sous `python -O` ni sous `PYTHONOPTIMIZE` — à deux exceptions près, nommées : le relevé unique du 24 décembre 2026 demandé par Firas (suite entière sous `PYTHONOPTIMIZE=1 python -O`, 9 échecs) et le test ci-dessus, qui lance un seul nœud sous `PYTHONOPTIMIZE=1` dans un sous-processus.

**Décisions de Firas du 24 décembre 2026 (18 h 07 UTC) sur les points présentés** : la garde sur `__debug__` est acceptée, et **le périmètre est ouvert à `validation/` pour elle seule** — `src/` n'est pas touché. Une **seule aide partagée** (`validation/assertion_guard.py`, `require_assertions(__file__)`) refuse le lancement par l'erreur nommée `AssertionsDisabledError` quand `__debug__` est faux, sans écrire aucun verdict, et elle est appelée en tête des huit scripts dont un verdict dépend d'une assertion : `etape_a_junctions.py`, `etape_b_selection.py`, `module03_mutations.py`, `module03_structures.py`, `module04_checks.py`, `module05r_rotamers.py`, `module10_prepare.py` (onze `assert` nus : le douzième des douze comptés par Firas est celui de `module05_pro_figure2a.py`, laissé dehors ci-dessous) et `module06_charmm36m.py` (les 26 `assert` des fonctions de contrat qu'il importe de `tests/contracts.py`). `tests/test_validation_assertion_guard.py` démontre le refus sous `python -O` et sous `PYTHONOPTIMIZE=1`, et **déclare le périmètre** : un script de validation qui gagnerait une assertion sans appeler la garde, ou qui l'appellerait après ses constantes, fait échouer un test. La dépendance est vue aussi quand elle passe par une aide de `tests/` (constat de la revue n° 18 : `module09_protocol.py` importe `tests/protocol_test_spec.py`, sans `assert` aujourd'hui ; `tests/box_margin_reference.py` en porte deux, donc le cas est vivant). Un seul script porteur d'une assertion est laissé dehors, et la raison est écrite au lieu de l'inclure (consigne de Firas) : `module05_pro_figure2a.py` **n'écrit aucun verdict** — il mesure l'écart à la figure 2A de Ho et al. 2005, écrit un texte et une superposition, rend toujours 0, et son unique `assert` est une garde de type sur `Image.load()`. **Limitation de l'histidine** (point 2) : **aucun peptide portant une histidine neutre ne se prépare sans un état de protonation imposé ; le refus est correct, mais il n'est annoncé qu'à l'étape de protonation et non par `missing_decisions()`**. Départager les deux tautomères au pH serait l'invention que P6 interdit : le refus reste tel quel. Ce qui est en cause est le moment où l'exigence est dite : elle n'est écrite que dans la docstring du champ `protonation` de `PrepConfig`, donc la liste de contrôle d'avant lancement passe et la préparation s'arrête à l'étape de protonation. Rien n'est écrit dans `src/` : l'endroit où va la détection avant lancement est une **question ouverte, laissée à Firas** (alors inscrite en « Critères en attente d'une étape », en notant que faire lire la séquence à `config.py` toucherait la matrice de dépendances ; **décision prise le 25 décembre 2026, paragraphe suivant**).

**Décision de Firas du 25 décembre 2026 (08 h 35 UTC) : où va la détection avant lancement.** Le **deuxième endroit, le pipeline**, est retenu. Le troisième est écarté, qui écrirait la règle du pKa une fois par client, donc de la logique scientifique dans l'interface, interdite par la [section 21](ARCHITECTURE.md#21-interface-utilisateur) ; le premier est écarté aussi : `config.py` doit rester une feuille, et la question « quelles décisions manquent » n'est pas calculable depuis la seule configuration, puisqu'elle dépend de la séquence et du pH. **Forme retenue** : `PrepConfig.missing_decisions()` ne change pas, il reste le contrôle structurel des champs ; la part chimique est une **fonction publique nommée du pipeline**, documentée comme le contrôle d'avant lancement que tout client appelle, jamais un contrôle noyé dans `run_preparation` ; `run_preparation` l'appelle lui-même avant la première étape, pour qu'aucun client ne puisse la sauter ; elle réutilise la logique de protonation du module 2, qui sait déjà ce que le pKa ne départage pas, si bien que la règle n'est jamais écrite une seconde fois ; elle ne nomme aucun résidu en dur et rend tout résidu dont l'état n'est pas départagé au pH retenu, l'histidine neutre n'étant que le cas d'aujourd'hui (règle 3) ; l'interface de l'[étape 16](#étape-16--interface-utilisateur) appelle cette même fonction, avec son test, et la liste de contrôle visible est alimentée par les deux ensemble. **Aucun code en M10.1** : la décision est inscrite ici et à ARCHITECTURE (7.19 et 21.5), le travail est porté en critère de l'étape 16, aucun bilan clos n'est rouvert, et la question sort de la section « Critères en attente d'une étape » puisque son étape est désignée. Le refus actuel reste tel quel entre-temps : il est correct et il nomme la correction à apporter.

**M10.2** : PR [#59](https://github.com/Hfiras7/Pepforge/pull/59) (M10.1 et M10.2), fusionnée le 25 décembre 2026 après la revue de Firas et une CI à 5/5 sur `656c519` → `main` = **`fa32fa01666ad349ec273396c1b768d38a4c58f5`** (parents `050c384` et `656c519`, arbre identique à la tête de la branche ; CI de `main` 5/5 sur le commit de fusion).

**Statut de l'étape 10** : **TERMINÉ MAIS NON VALIDÉ**, retenu par Firas le 25 décembre 2026 après sa lecture du `rapport.md` du cas 10 (section 9 du [bilan](bilans/etape-10-preparation-complete.md), 15 limitations). Les sept critères d'acceptation ci-dessus sont remplis et cochés ; ce qui manque pour « validé » : le test V (« courte simulation lancée et relue par Firas ») n'a pas eu lieu, les verdicts des cinq `structure.*` et les niveaux atteints portent sur deux cas et non sur les douze, et deux familles de peptides ne se préparent pas aujourd'hui en voie séquence (proline, limitation 11 ; histidine neutre sans état imposé, limitation 14). Aucun cas n'est déclaré prêt pour une dynamique moléculaire. Sa revue dit que le rapport lui suffit pour décider de lancer une simulation, avec pour réserve sa longueur sans résumé en tête (limitation 15), et retient ce statut parce que le test V n'a pas été fait et que les verdicts ne portent que sur deux des douze cas (règle 5 de la méthode de travail : un module n'est jamais validé au motif que son code s'exécute sans erreur).

**Ce statut ne peut pas évoluer avant l'étape 11C** (condition 9 de Firas, 25 décembre 2026) : ce plan exige que l'étape 10 soit démontrée sur un **pseudopeptide aza-β³** (encadré du fil aza-β³, en tête de ce document) et son test I porte sur `Ac-RGDS-NH2` **et** sur son analogue aza-β³ « dès que l'étape 11C est passée ». Cette condition-là appartient au fil aza-β³ et **s'ajoute** à ce qui manque en propre à l'étape 10, rappelé ci-dessus (test V, deux cas sur douze, proline, histidine neutre) : aucune des deux ne remplace l'autre.

**Tests** : I de bout en bout sur `Ac-RGDS-NH2` **et sur son analogue aza-β³ en une position** (dès que l'étape 11C est passée) ; test de reproductibilité (deux exécutions, fichiers comparés) ; V : courte simulation lancée et relue par Firas.

---

## Fil aza-β³ — étapes 11A à 11E (fonction centrale)

Ce fil réalise la substitution d'un acide aminé par un résidu aza-β³ et la paramétrisation qui va avec. Il démarre dès l'étape 4 passée, en parallèle des étapes 5 à 10.

> **Préalable, avant toute ligne de code : bibliographie.** Déterminer la variante exacte visée (aza-β³ `-NH-N(R)-CH2-CO-` ou azapeptide α `-NH-N(R)-CO-`), et chercher s'il existe des paramètres publiés pour des aza-peptides ou des β-peptides réutilisables, à quel niveau de théorie, et avec quelle validation conformationnelle. Livrable : une note dans `docs/` avec les références, la voie retenue et le **niveau de théorie quantique** à fixer pour toute la bibliothèque, relue par Firas. Aucun paramètre n'est écrit dans le dépôt sans sa source ou sa procédure de dérivation complète.

**M11.0 remise le 25 décembre 2026** : [note bibliographique](etape-11/m11.0/M11.0-note-bibliographique.md), sans code, sans dépendance ajoutée et sans fichier de données. Ce qu'elle établit, chaque point appuyé sur un article lu page par page : (1) **aucun jeu de paramètres publié pour un squelette aza**, ni dans sa variante α `-NH-N(R)-CO-` ni dans sa variante β³ `-NH-N(R)-CH2-CO-` — la dérivation de 11C n'a pas d'alternative par citation ; (2) l'analogue carboné, le β³, a une **extension CHARMM36m publiée** (Wacha *et al.* 2019, *ChemPlusChem* 84, 927-941, [10.1002/cplu.201900180](https://doi.org/10.1002/cplu.201900180)) : diamides `Ac-X-NHMe`, trois torsions, balayages relaxés MP2/6-31G(d), types d'atomes **copiés** de `CT1`/`CT2`, charges par analogie, **aucun CMAP** ; elle n'est pas réutilisable pour l'aza-β³, dont les nouveaux types sont des azotes, mais une comparaison publiée (Wacha *et al.* 2023, *J. Chem. Inf. Model.* 63, 3799-3813, [10.1021/acs.jcim.3c00175](https://doi.org/10.1021/acs.jcim.3c00175)) montre qu'**un jeu de charges ajusté avec des dièdres pris par analogie échoue** sur un β-peptide acyclique : le travail irréductible est le balayage dièdre ; (3) **l'ordre relevé dans les articles d'origine est : programme CGenFF d'abord, quantique ensuite** — **accordé le 26 décembre 2026** (Q-M11.0-1) sous trois conditions, portées aux critères de 11C —, phrases exactes dans la note (section 4), avec deux réserves — les données quantiques cibles restent nécessaires, et une pénalité mesure l'analogie, jamais la justesse, donc ne peut pas servir de critère de réussite ; (4) le **niveau de théorie**, **accordé le 26 décembre 2026 comme protocole de toute la bibliothèque** (Q-M11.0-2), est celui du protocole publié de CGenFF (MP2/6-31G(d) pour les géométries et les balayages, HF/6-31G(d) pour les complexes avec l'eau, × 1,16 et −0,2 Å, acceptation 0,03 Å et 3°), avec une lacune nommée : l'analyse PED n'a pas d'équivalent identifié dans Psi4. **Arbitrée par Firas le 26 décembre 2026** (section 12 de la note) : les sept questions sont tranchées, et la note est corrigée sur le seul point de fond relevé — l'ancienne Q-M11.0-7 reposait sur une prémisse fausse (`Ac-X-aza-Y-NMe` est un tripeptide dont le dernier résidu est un α) et elle est retirée, la mesure qui l'avait fait naître servant désormais à la règle des patches aza de 11C. Deux défaillances silencieuses nouvelles sont entrées au [catalogue 17.2](ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses), la cinquième (troncature de `writepdb`) et la sixième (chemin CMAP non connexe), chacune avec son contrôle ; le **jugement** du critère N–N passe de 11B à 11C ; les trois lacunes de `QuantumSpec` sont portées aux critères de 11C. **PR 61 fusionnée le 26 décembre 2026** après le second arbitrage du même jour (section 12.1 de la note : quatre corrections, dont les deux colonnes de coût du tableau 16.2 déclarées périmées et le balayage du résidu de référence tranché à deux tours complets dans chaque sens, soit quatre passages et 864 points) : **`main` = `dafa15e044d1ae1778ae2c87ed8753d46edd0477`**. M11.0 est close, et **M11A.1 est ouverte** à périmètre inchangé.

### Étape 11A — Fragment chimique et template de résidu

**Modules** : `core` (`ResidueTemplate`), `io` (SMILES, MOL/SDF), `checks`.

**Décision requise** : bibliothèque chimique (RDKit ou autre). *Tranchée : **RDKit**, borné `>=2024.3,<2026.1`, ajouté aux conditions de la condition 2 de l'arbitrage de M11.0 ; la plage est défendue, non héritée ([bilan](bilans/etape-11A-fragment-chimique.md), section 7.2), et la version employée pour les validations est 2025.9.6.*

**Livrables** : type `ResidueTemplate` (fragment, atomes d'ancrage côté N et côté C, atomes retirés au greffage, charge attendue), lecture d'un fragment depuis SMILES ou SDF, contrôles de valence, de stéréochimie et de protonation du fragment.

**Statut : TERMINÉ ET VALIDÉ, avec limitations**, retenu par Firas le 28 décembre 2026 ([bilan](bilans/etape-11A-fragment-chimique.md), 10 limitations ; sa décision, qui nomme la portée exacte de ce « validé », est recopiée telle quelle en [section 9](bilans/etape-11A-fragment-chimique.md#9-revue-de-firas-28-décembre-2026)). **M11A.1** (code et tests) et **M11A.2** (validation contre le CCD versionné et bilan) sont portées par la PR [#62](https://github.com/Hfiras7/Pepforge/pull/62), ouverte sur la base `main` `dafa15e` et **fusionnée le 28 décembre 2026** : `main` = `11f83db01f23f004c23aca30453be499f7dcda21` (parents `dafa15e` et `f5ed76a`, arbre du commit de fusion identique à celui de `f5ed76a`, CI 5/5 sur `f5ed76a` puis 5/5 sur `main`). Périmètre rappelé mot pour mot par Firas le 26 décembre 2026 (16 h 18 UTC) ; revue de la PR 62 et instruction de M11A.2 le même jour (20 h 46 UTC), avec trois décisions : modèle de valence accordé tel quel et **table de valences dérivée du CCD refusée** (sa raison est au bilan, section 7.1), `fragment.stereochemistry` en `NOT_VERIFIED` dès qu'un centre est déclaré avec la portée du `PASS` précisée, et les trois contrôles hors catalogue jusqu'à 11C.

**Critères d'acceptation**

- [x] Les points d'ancrage sont déclarés explicitement, jamais devinés. *M11A.1 : `TemplateAnchor` (côté N et côté C, atome d'ancrage et atomes partants) est déclaré dans le template comme dans la déclaration de lecture ; les deux ancrages sont exigés une fois chacun sur deux atomes distincts, et leur absence, leur doublon ou un atome inconnu lèvent `PeptideModelError`. Un atome partant doit tenir à son ancrage par des atomes partants seulement, et son retrait ne doit pas couper le fragment.*
- [x] Un fragment de valence incohérente lève `ChemistryError`. *M11A.1 : `FragmentChemistryError`, une `ChemistryError`, avec le motif rendu par RDKit et la version de la bibliothèque ; aucun drapeau de sanitisation partielle n'est employé et aucune seconde tentative n'est faite. Limitation déclarée : le modèle de valence est celui de RDKit, PepForge n'en versionne aucun.*
- [x] Le template ne contient aucun paramètre de champ de force : c'est de la chimie, pas de la paramétrisation. *M11A.1 : éléments, liaisons de Kekulé et charges formelles entières seulement. Deux tests de contrat le figent — aucun champ flottant dans les cinq types, les deux seuls champs « charge » annotés `int`, et aucun mot de paramètre (`atom_type`, `epsilon`, `cmap`…) dans le texte du module. `BondOrder` n'a pas de valeur « aromatique ».*
- [x] Les noms de résidus tiennent **dans quatre caractères**, et le test d'unicité porte sur les nouveaux noms **et** sur les 64 noms de `RESI`/`PRES` du toppar figé (41 de trois caractères, 21 de quatre, 2 de deux). *Limite mesurée en M11.0 sur le psfgen 2.0 figé (SHA-256 contrôlé) : un nom de `RESI` de 3 à 8 caractères est accepté et le `.psf` X-PLOR le garde entier, en décalant les colonnes suivantes, mais `writepdb` le **tronque silencieusement à quatre caractères** — code 0, aucun avertissement, journal terminé par `Info: pdb file complete.` ([note M11.0, section 8](etape-11/m11.0/M11.0-note-bibliographique.md#8-limite-de-longueur-des-noms-de-résidus--mesurée-sur-loutil-figé-condition-6)). Reste à mesurer sur un cas réel avant d'arrêter la nomenclature : la lecture d'un nom de quatre caractères par NAMD et par VMD dans les deux fichiers.* **M11A.1** : la limite et sa mesure sont dans `engines/data/residue_names.yaml`, jamais dans la logique ; le test d'unicité relit les 64 `RESI`/`PRES` dans les fichiers versionnés du toppar (2 noms de deux caractères, 41 de trois, 21 de quatre, aucun au-delà) et vérifie qu'un nom nouveau tient dans la limite et ne reprend aucun d'eux.
- [x] **Les deux contrôles de la troncature silencieuse** (arbitrage du 26 décembre 2026, cinquième défaillance silencieuse de la série mesurée sur psfgen et NAMD depuis M7.0, inscrite au [catalogue 17.2](ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses)) : **prévention**, l'écriture refuse un nom de plus de quatre caractères par une **erreur nommée** ; **détection**, la relecture compare les noms de résidus du `.pdb` à ceux du `.psf` — ce serait un **seizième contrôle** de `engines/reread.py`. La détection vaut mieux que la seule règle, puisqu'elle attrape aussi une troncature venue d'ailleurs. **Écrits en M11A.1** : `check_residue_names` (prévention, `ResidueNameTooLongError` nommant l'écriture et disant « Rien n'a été écrit. »), appelée par `engines/psfgen.py` avant toute écriture, et `reread.pdb_residue_names` (détection), seizième contrôle de `engines/reread.py`, qui dit quand l'écart **est** exactement la troncature mesurée et le rapporte autrement quand il ne l'est pas.

**Validation** (M11A.2) : `validation/etape_11a_fragments.py` lit les **vingt acides aminés standards** comme fragments et compare chaque `ResidueTemplate` au composant du CCD déjà versionné, sur la **topologie** — éléments, liaisons, ordres de Kekulé, charges formelles, comptes, et atomes partants contre `pdbx_leaving_atom_flag` — **plus les étiquettes CIP** du SMILES déclaré contre `pdbx_stereo_config`, qui portent verdict à constitution identique : vingt des soixante contrôles sont ces verdicts, et la clause « topologie seule » a été corrigée partout le 28 décembre 2026, la clé `basis` du résultat comprise. **Base de comparaison déclarée avant de comparer** (condition impérative de l'instruction du 26 décembre 2026), et versionnée dans `validation/data/etape_11a_fragments_declaration.yaml` : la **molécule d'acide aminé libre**, c'est-à-dire le composant du CCD avec tous ses atomes, atomes partants compris, parce que pour les vingt standards le composant complet **est** exactement cette molécule ; aucun atome n'est retiré d'un côté ni ajouté de l'autre, et l'état de protonation est lu dans le CCD. S'y ajoutent, depuis l'arbitrage du 27 décembre 2026, les **étiquettes CIP du SMILES déclaré contre `pdbx_stereo_config` du CCD** : un contrôle par résidu, glycine comprise (son contrôle étant qu'aucune des deux faces ne déclare de centre), écart nommé et code de sortie non nul. La comparaison est bien définie parce que les contrôles de topologie établissent déjà la **même constitution**, donc les mêmes priorités ; quatre bornes l'accompagnent (elle porte sur la déclaration et rien n'entre au catalogue du module 4 ; elle repose sur cette constitution identique ; deux implémentations de CIP peuvent diverger sur un cas difficile ; la configuration d'une structure construite reste jugée par `structure.chirality`). **60 contrôles sur 60**, aucun écart ; un seul résidu, le **TRP**, diffère par sa structure de Kekulé (cycle benzénique kékulisé autrement par RDKit), ce que l'équivalence déclarée accepte — même squelette, même nombre de doubles, une par atome au plus, et les mêmes atomes non couverts des deux côtés — condition **nécessaire** : les neuf appariements fautifs placent tous une double sur `NE1`, qui garde `HE1`, et rien d'autre dans la comparaison ne recalcule de valence depuis le CCD, pas même les hydrogènes par porteur (correction de Firas du 28 décembre 2026, mesurée par le onzième défaut) — (l'indole admet **onze** appariements de quatre doubles sans atome commun, l'atome découvert tombant sur les neuf atomes (`CG` et `NE1` deux fois chacun, les sept autres une fois) ; seuls les **deux** qui laissent `NE1` décrivent le tryptophane, et ce sont les deux faces comparées, les neuf autres plaçant une double sur `NE1` — mesure du 28 décembre 2026, figée par un test) — et que le résultat rapporte comme équivalence, jamais comme une égalité. **Onze défauts injectés et un témoin** (copie isolée) montrent que la validation attrape une lecture fautive, et **les onze sont tués** : quatre par un refus de lecture nommé, six par un écart de la comparaison de topologie, un (ALA déclarée en forme D) par le verdict des étiquettes CIP, aucun par une trace Python. Le onzième qui change l'appariement des doubles du cycle du TRP sans changer leur nombre (deux doubles déplacées, quatre doubles avant comme après) — le cas que « double retirée » n'exerçait pas, l'ancienne règle attrapant déjà un changement de nombre — et le même défaut jugé par l'ancienne règle rend **60/60 et le code 0**, ce qui mesure la nécessité de la condition des atomes non couverts ([bilan](bilans/etape-11A-fragment-chimique.md), sections 4 et 5).

**Tests** : U (fragments corrects et défectueux) ; K. *M11A.1 : 83 tests ajoutés — 25 sur le template (`tests/test_residue_template.py`, dont les deux de contrat K), 35 sur la lecture (`tests/test_fragment.py` : SMILES, bloc MOL 2D versionné, et un refus nommé pour chaque perception non déclarée, chaque désaccord avec la déclaration et chaque entrée illisible), 12 sur les trois contrôles (`tests/test_fragment_checks.py`), 11 sur les noms (`tests/test_residue_names.py`, prévention et détection comprises). M11A.2 : 19 de plus — 18 dans `tests/test_validation_etape_11a_fragments.py` (la déclaration porte les vingt standards, chaque SMILES décrit le bon nombre d'atomes lourds, chaque résidu déclare ses ancrages et leurs atomes partants, un composant du CCD est lu tel quel, un ordre qui diffère hors système aromatique est un écart, l'équivalence de Kekulé accepte le cas du TRP, refuse un système auquel il manque une double, refuse une référence qui n'est plus une structure de Kekulé et refuse un appariement de même taille qui laisse un autre atome non couvert, et le verdict CIP rend un écart nommé, distingue un centre présent d'un seul côté, juge la glycine par l'absence de centre des deux côtés, refuse de conclure sans sa prémisse et n'affirme un désaccord que si cette prémisse tient, une marque d'atome partant étant un écart sans être un écart de constitution, le compte des appariements que l'indole admet étant réénuméré depuis le CIF versionné — onze, dont deux seulement décrivent le tryptophane —, la base de comparaison déclarée dans la clé `basis` nommant bien les étiquettes CIP et restant identique à la constante du script, et un SMILES déclaré illisible un échec nommé) et 1 dans `tests/test_fragment_checks.py` (la portée du `PASS` de `fragment.stereochemistry` nomme la lecture qui la garantit et les deux cas qu'elle ne couvre pas). Suite complète : 3 097 réussis, 32 sautés.*

### Étape 11B — Substitution d'un résidu aza-β³ dans le peptide

**Modules** : `build` (`PeptideBuilder`, généralisé à un squelette de quatre atomes), `checks`, `pipeline`.

**Livrables** : substitution du résidu en position i par un `ResidueTemplate`, **déclarée dans `BuildSpec` comme paramètre de construction**, construction du **squelette à quatre atomes** du résidu aza (N, NX, CA, C) et de ses deux liaisons de jonction, **choix de conformation déclaré**, journalisation complète.

*Trois corrections de ce livrable, arbitrage du 28 décembre 2026 (12 h 43 UTC), chacune avec sa raison.* **(1) « Minimisation locale du voisinage » décrivait une opération impossible** : le seul minimiseur du projet est NAMD, qui a besoin d'un `.psf` ; or l'adaptateur CHARMM36m lève `MissingParameterError` pour un résidu absent du toppar, donc aucun `ParameterSet` n'est produit et `engines` n'a rien à sérialiser (un adaptateur n'écrit jamais un fichier moteur : règle de code 2). Tant que cette ligne était écrite, tout lecteur du plan — y compris une session future — aurait cherché pourquoi la minimisation manque. Elle est remplacée par un **choix de conformation déclaré**, jugé par la garde de contact covalent puis par `structure.clashes_intrachain`, avec un refus nommé `no_conformation_without_overlap` sur le modèle de `no_rotamer_without_overlap` de l'étape 5R. **(2) « Greffage » et `MutateResidue` sont retirés** : un `StructureModifier` qui remplacerait le résidu *i* devrait reposer tout l'aval, donc ce serait un constructeur. La substitution est un **paramètre de construction**, lue dans `BuildSpec` au même titre que la conformation, les rotamères et les puckers, et il n'y a aucune structure intermédiaire à juger. `MutateResidue` comme `StructureModifier` **passe à l'étape 5R-b**, où la structure est importée et non construite. **(3) Le vrai coût de l'étape est nommé** : le constructeur suppose aujourd'hui **trois** atomes de squelette par résidu, et la supposition est dans sa structure de données (`positions[i] = {"N": …, "CA": …, "C": …}`, `src/pepforge/build/peptide_builder.py:1076` et `:1097`) autant que dans ses règles (`BACKBONE_ATOMS`, `:89`). Un résidu aza-β³ en a **quatre** et porte **trois** torsions : 11B est donc une généralisation du module 5, qui touche sa boucle centrale, la pose des hydrogènes, la garde de contact et le contexte de rotamère. `NX` entre dans `BACKBONE_ATOMS` et `CHAIN_BACKBONE_NAMES`, faute de quoi le transport des coordonnées idéales de chaîne latérale depuis le CCD (`:1330`) et le contexte du choix de rotamère (`:800-806`) le prendraient pour un atome de chaîne latérale. **Le relevé de code corrige sur un point le mécanisme annoncé au point 8 de l'arbitrage** : le compte « paires à plus de trois liaisons » ne dépend d'aucun de ces deux ensembles ; il vient de `_Topology` dans `src/pepforge/build/overlaps.py`, construite depuis les liaisons du **CCD** et la liaison peptidique C(i−1)–N, et pour un résidu aza elle s'arrête sur « atome hors du CCD versionné ». La topologie des chevauchements, la pose des hydrogènes et le transport des coordonnées de chaîne latérale lisent **tous les trois le CCD**, qui ne décrira jamais un résidu aza : ils doivent lire le **template**, et c'est là qu'est le travail.*

**Critères d'acceptation**

- [ ] Le squelette reste continu après substitution (contrôle de connectivité, et non un comptage d'atomes supposé).
- [ ] La portée de la substitution est mesurée **en trois parties séparées**, et les extrémités du peptide sont conservées : (1) résidus 1 à *i−1* et groupe terminal N, **égalité exacte des coordonnées** ; (2) résidu *i*, **la chimie déclarée du template, posée aux valeurs déclarées** ; (3) résidus *i+1* à *n* et groupe terminal C, **coordonnées internes identiques à la construction toute standard** (mêmes longueurs, angles, dièdres, χ), donc un **déplacement rigide**, mesuré par les distances internes au fragment et **rapporté avec sa translation et sa rotation**, jamais passé sous silence. *Reformulation de l'arbitrage du 28 décembre 2026 (12 h 43 UTC). L'énoncé précédent — « le reste de la structure est inchangé hors de la zone minimisée » — était **impossible**, et pas seulement imprécis : le résidu aza porte un atome de squelette de plus, donc, les résidus 1 à i−1 étant fixes, son carbonyle ne retombe pas où tombait celui du résidu α, N(i+1) se déplace et tout l'aval avec lui. Forcer l'aval à ne pas bouger serait une contrainte de cinématique inverse qui déformerait la jonction **en silence**, et le critère 1 ne le verrait pas, son critère covalent étant de 1,8 Å. La formulation en trois parties est plus forte que « inchangé », et elle est vraie. Deux précisions l'accompagnent, toutes deux relevées à la revue de code et **à arbitrer avec M11B.0**. La première : la partie 1 a une exception, **O(i−1)**, car l'oxygène carbonyle d'un résidu est posé avec la classe du résidu **suivant** (règle `carbonyl: following` de `residues/data/backbone_geometry.yaml`, appliquée à `peptide_builder.py:1086` et `:1094`), de sorte que substituer le résidu i déplace un atome du résidu i−1 ; la recommandation est de compter O(i−1) dans l'empreinte de la substitution et de le mesurer avec la partie 2. La seconde : les distances internes sont invariantes par **réflexion** autant que par déplacement rigide, et `structure.chirality` ne ferme pas ce trou, son argument étant **vide** dès que l'aval ne porte aucun centre du CCD (cas d'un aval tout glycine suivi d'un NH2) ; la fermeture est la mesure elle-même, la rotation optimale `R` dont `det(R) = +1` établit un déplacement **propre**. Ici la superposition **est** la mesure, à l'inverse de la règle de `geometry.after_minimization` (M9.3.1), qui rapporte déplacement maximal et RMSD **sans** superposition.*
- [ ] La liaison N–N est **mesurée et rapportée**, et son contrôle rend `Status.NOT_VERIFIED` — « exécuté, sans référence pour juger », jamais compté réussi (M4.1) ; **le jugement de ce critère est transféré à l'étape 11C** (arbitrage du 26 décembre 2026, Q-M11.0-3), où la géométrie MP2/6-31G(d) du fragment coiffé fournit la référence avec sa fenêtre publiée — le même mécanisme que le critère 2 de l'étape 9 transféré à l'étape 9E. **11B peut donc se clore sur ses propres termes**, et le dépôt de Salaün 2005 n'est plus ce qui débloque son statut, seulement ce qui avance le jugement. **Conséquence à écrire dans le rapport, sur le modèle de l'étape 5** : la règle `level_verdict` du module 4 veut qu'un `NOT_VERIFIED` applicable suffise à ne pas atteindre un niveau, **même le niveau 0** ; donc tant que 11C n'a pas fourni la référence, **aucune préparation portant un résidu aza n'atteint le niveau 0**, et le message le dit comme attendu, comme il le dit pour les hydrogènes avant l'étape 5. Cela touche le test I de l'étape 10 sur l'analogue aza-β³. Le rapport donne la valeur mesurée **et, à côté, les quatre valeurs de référence de la table de la note, chacune marquée première ou seconde main** : là où l'outil s'abstient, un lecteur humain doit pouvoir juger. Une **borne bloquante dès 11B est refusée**, pour une raison à garder écrite : tirée de deux mesures d'hydrazides **primaires**, que deux valeurs de la même table franchissent déjà, elle produirait des `FAIL` qui n'apprennent rien, et le projet porte assez de règles provisoires. *M11.0 : la plage n'existe dans aucune source joignable depuis le dépôt. Voie proposée en quatre niveaux (Q-M11.0-3, [note, section 6.4](etape-11/m11.0/M11.0-note-bibliographique.md#64-voie-proposée-pour-lever-le-blocage-de-11b-q-m110-3)) : cible = géométrie MP2/6-31G(d) du fragment coiffé avec la fenêtre publiée de 0,03 Å et 3°, qui n'existe qu'après 11C ; réponse recommandée pour 11B aujourd'hui = la liaison est **mesurée et rapportée** et son contrôle rend `Status.NOT_VERIFIED`, « exécuté, sans référence pour juger », jamais compté réussi (M4.1), parce qu'aucune source joignable ne donne la plage et que quatre points n'en font pas une ; la borne bloquante que la note proposait en second recours (1,41 à 1,42 Å, 121 à 123°, tirées des deux seules valeurs de première main) a été **refusée le 26 décembre 2026**, deux valeurs de seconde main de la même table tombant déjà hors d'elle ; le jugement passe à 11C, et le dépôt de Salaün* et al. *2005 (*J. Org. Chem.* 70, 6499-6502, [10.1021/jo050938g](https://doi.org/10.1021/jo050938g), structures cristallographiques d'aza-β³) ou des tables de longueurs de liaison n'avance plus que ce jugement, sans conditionner le statut de 11B. Les coordonnées idéales du CCD ont été mesurées et **écartées** comme source de valeur : 676 liaisons N–N d'hydrazide, de 1,23 à 1,467 Å (étendue 0,237 Å, huit fois la fenêtre de 0,03 Å ; écart-type 0,0294 Å, soit 98 % de la fenêtre à lui seul) — relevé **exploratoire hors dépôt**, lu en flux, sans SHA-256, refaisable et non versionnable en l'état. La phrase « tant que rien n'est déposé, 11B ne peut être déclarée qu'`INCOMPLET` » est **levée par le transfert du jugement à 11C**.*
- [ ] Contrainte héritée, inscrite au cadrage : `Peptide.mutate` refuse déjà une position portant une modification ou un pont disulfure (`PeptideModelError`, `src/pepforge/core/peptide.py:415`). 11B en hérite telle quelle ; l'étape 11E la rencontrera au premier peptide à liaison déclarée.
- [ ] Les contrôles de stéréochimie attendent un Cα chiral sur les résidus α et **aucun carbone stéréogène** sur le résidu aza. *Reformulation décidée le 26 décembre 2026 : l'azote substitué porte trois substituants et un doublet, il est donc **pyramidal**, donc formellement stéréogène. Un contrôle qui affirmerait l'absence de **tout** centre affirmerait du même coup que cet azote est plan, ce qui est faux. Sa stabilité configurationnelle est une **mesure** — la barrière d'inversion — et elle est au programme de 11D.*
- [ ] Chaque substitution est journalisée : position, résidu retiré, template ajouté, **paramètres du choix de conformation** (conformations essayées, celle retenue, verdict stérique de chacune). *« Paramètres de minimisation » est corrigé par le même arbitrage du 28 décembre 2026, et pour la même raison qu'au livrable : il n'y a pas de minimisation.*

**Tests** : U, K, I (séquence → protonation → construction → substitution) ; V : inspection visuelle de chaque peptide de référence substitué, consignée dans la PR.

**M11B.1 (code) livrée le 29 décembre 2026, PR #65.** Les critères ci-dessus restent **décochés** : ils se jugent en M11B.2, sur la validation, et aucun ne l'est au motif que le code s'exécute (règle 5 de la méthode). Quatre faits de M11B.1 à garder écrits, chacun mesuré :

1. **`no_conformation_without_overlap` tombe.** Le refus était calqué sur `no_rotamer_without_overlap` de 5R, qui sort d'un **balayage** ; or la conformation et les trois torsions du résidu aza sont **déclarées**, donc il n'y a aucun balayage dont un refus puisse sortir. Deux refus que la table attendue n'avait pas prévus le remplacent : `aza_side_chain_not_built` et `aza_invertomer_impossible`. Le compte de dix-sept refus nommés tient, ce ne sont pas les mêmes dix-sept.
2. **L'invertomère est une décision déclarée**, que le cadrage n'avait pas nommée : les trois angles en NX étant donnés et CA posé par θ₁, CB n'a que **deux positions, miroir l'une de l'autre** par le plan N–NX–CA. Il est déclaré par résidu dans `BuildSpec`, sur le modèle du pucker de la proline, et jugé au signe du volume orienté, jamais par une lettre R ou S.
3. **`structure.clashes_intrachain` rend `FAIL` sur les trois cas construits** : le méthyle d'`AZAL` chevauche son propre carbonyle de 0,58 Å et celui du résidu précédent de 0,44 Å, en conformation étendue **comme** en hélice α, puisque les torsions du résidu aza sont déclarées et ne suivent pas la conformation des résidus α. Aucun `FAIL` n'est un succès (règle de clôture de l'étape 5) : la levée demande une recherche de conformation que l'absence de minimiseur interdit avant 11C.
4. **La construction de référence doit déclarer sa conformation.** Pour `Ac-RGDS-NH2`, le peptide tout standard qui sert d'étalon aux trois parties du critère 2 **n'est constructible qu'en hélice α avec la forme règle** ; en forme étendue il est refusé (`covalent_contact_possible`, puis `no_rotamer_without_overlap`). Les deux parties qui en dépendent rendent alors `FAIL` « non exécuté » en citant le motif du refus, jamais un `PASS` par défaut.

**Impasse déclarée, décision de périmètre à prendre** (relevée à la revue de code n° 36) : une **décision par résidu** — rotamère déclaré ou pucker de proline — ne peut être portée **ni** par la configuration du peptide substitué, dont le résidu remplacé a disparu et dont la garde refuse une étiquette orpheline, **ni** par la construction de référence, qui le restaure et n'a alors aucune décision pour lui. Les trois parties du critère 2 sont donc **hors d'atteinte pour toute substitution qui retire un résidu à rotamère ou une proline** : la référence est refusée et les deux parties qui en dépendent rendent `FAIL` « non exécuté », en nommant désormais cette cause. La lever demande une **déclaration propre à la construction de référence**, c'est-à-dire un champ de plus dans `BuildSpec` : c'est une décision de périmètre, elle revient à Firas, et M11B.1 ne l'a pas prise. Les trois cas construits de la table attendue n'y tombent pas (`AZAL` remplace une glycine ou un aspartate sans rotamère déclaré).

*Deux termes manquaient au cadrage et sont posés : `NX–CA–C` (113,1°, colonne Glycine d'Engh et Huber), sans lequel le squelette n'est pas fermé, et les **trois directions d'hydrogène** sans source, qui portent le compte de « cinq termes sans source » à **huit clés** et à **dix termes jugés en 11C**. Les en retirer demanderait de les dériver des coordonnées idéales du CCD du résidu α correspondant : une lecture de plus, non faite.*

### Étape 11C — Dérivation des paramètres d'un résidu aza-β³ 🔒

**Décisions requises** : voie de paramétrisation (AMBER + GAFF2 ou CHARMM + CGenFF), méthode de charges et niveau de théorie, logiciel de calcul quantique disponible.

**Modules** : `forcefields` (nouveau sous-module `derivation`), `tools`, `report`.

**Livrables** : chaîne fragment coiffé → programme CGenFF (types, charges initiales, pénalités) → données quantiques cibles → optimisation des seuls termes que la validation désigne → fichier de paramètres réutilisable, avec niveau de confiance et procédure complète. *Ordre arbitré par la condition 3 de Firas du 25 décembre 2026 et vérifié sur les articles d'origine ([note M11.0, section 4](etape-11/m11.0/M11.0-note-bibliographique.md#4-question-2--lordre--le-programme-cgenff-dabord-le-quantique-ensuite)) ; pour la voie AMBER, `parmchk2` tient la place du programme CGenFF.* **Fragment modèle** : `Ac-Ala-aza-Ala-NMe` (X = Y = Ala, Q-M11-7), la coiffe NMe prise au mot, donc clé `n_methylamide` et patch **`CT3`**, jamais `amide` ni `CT2`. **Raison**, relue par Firas dans le toppar figé et revérifiée en M11.0 : `PRES CT3` déclare `CMAP -C N CA C N CA C NT` (ligne 1565 de `top_all36_prot.rtf`) alors que `PRES CT2` (ligne 1532) ne déclare aucune ligne CMAP ; avec NMe le résidu **qui porte le patch** garde donc un terme CMAP complet, `NT` tenant le rôle de `+N`, avec NH2 il le perd — mesuré en M11.0 sur le psfgen figé et le toppar figé (`Ac-Gly-Ala-Gly-X` : 2 termes CMAP avec `last CT2`, 3 avec `last CT3`, le troisième portant sur le résidu patché). Précédent publié dans la famille voisine : les diamides `Ac-X-NHMe` de Wacha *et al.* 2019. **Précision du 26 décembre 2026** : `Ac-X-aza-Y-NMe` est un **tripeptide** dont `X` et `Y` sont les deux **voisins α**, fixés une fois pour toute la bibliothèque afin que les entrées soient comparables ([section 13](ARCHITECTURE.md#13-intégrer-un-résidu-aza-β³-dans-charmm36m)) ; son dernier résidu est donc une alanine α, c'est elle que `CT3` coiffe, et le terme CMAP mesuré lui appartient légitimement — **aucun CMAP ne tombe sur l'aza dans le fragment de référence** (l'ancienne Q-M11.0-7 reposait sur la prémisse inverse et est retirée). Les composés de Wacha *et al.* 2019 sont des **diamides à un seul résidu**, pas des tripeptides : seule la coiffe est la même. **Le cas réel est ailleurs, et il est inscrit ici** : le patch **C-ter aza** s'applique vraiment à un résidu aza dès qu'un peptide se termine par une substitution, et le patch **N-ter aza** à un aza-β³-Gly de tête de chaîne. **Plus** la voie « molécule entière » comme contrôle croisé, décrite en [ARCHITECTURE.md, section 12.2](ARCHITECTURE.md#122-deux-voies-de-paramétrisation-et-pourquoi-la-bibliothèque-reste-la-voie-principale).

**Critères d'acceptation**

- [ ] La charge nette du résidu dérivé est entière, et les atomes de jonction restent compatibles avec les résidus voisins du champ de force protéique.
- [ ] Tout paramètre obtenu par analogie est signalé avec son niveau de confiance (pénalités CGenFF, avertissements `parmchk2`).
- [ ] Aucune torsion manquante autour de la liaison N–N.
- [ ] Les **cinq patches de jonction** existent pour ce type de résidu : `standard → aza`, `aza → standard`, `aza → aza`, `N-ter aza`, `C-ter aza` ([section 13.2](ARCHITECTURE.md#132-stratégie-de-jonction--des-patches-explicites)). Une jonction sans patch lève `MissingParameterError` et n'est jamais rattrapée par le patch peptidique standard.
- [ ] **Énumération depuis le `.psf` réellement produit** de tous les termes liés et impropres impliquant le résidu aza et ses deux jonctions, chacun retrouvé dans les fichiers de paramètres : liaisons de jonction, angles traversant la jonction, dièdres nouveaux (`N–N`, `N–CH2`, `CH2–C(=O)`) et amide `ω`, impropres du carbonyle et de l'azote substitué.
- [ ] Paramètres **1-4 explicites** (`eps14`, `rmin14`) déclarés là où CHARMM36m le fait, et termes `NBFIX` éventuels vérifiés.
- [ ] Neutralité de charge à la jonction après application du patch, à mieux que 0,01 e sur la charge entière attendue.
- [ ] La dérivation est rejouable à l'identique depuis le seul fichier de configuration (règle 8), et le rapport consigne méthode de charges, niveau de théorie, pénalités et versions des outils.
- [ ] **Contrôle croisé** : sur un peptide court (deux à cinq résidus) portant une substitution, les charges et paramètres issus de la bibliothèque sont comparés à ceux obtenus en passant la **molécule entière** dans CGenFF. L'écart est consigné ; un écart important révèle une erreur de traitement des jonctions.
- [ ] Le cas **deux résidus aza-β³ adjacents** a son propre jeu de charges de jonction et son propre test, puisque les deux atomes de jonction qui se font face appartiennent à des résidus dérivés.
- [ ] Limite inscrite dans le rapport : un résidu aza-β³ ne bénéficie d'aucune correction CMAP, celle-ci étant ajustée pour le squelette des acides aminés α.
- [ ] **Aucun patch appliqué à un résidu aza ne porte de ligne CMAP, et ces patches sont dérivés ici, jamais recopiés de `CT3`, `CT2` ou `NTER`.** *Règle qui découle de l'option A, et non une décision de plus (arbitrage du 26 décembre 2026). Elle est rendue nécessaire par la sixième défaillance silencieuse de la série mesurée sur psfgen et NAMD depuis M7.0, mesurée en M11.0 : psfgen écrit un terme CMAP dont le chemin n'est pas connexe sans le moindre avertissement ([note, section 7](etape-11/m11.0/M11.0-note-bibliographique.md#7-vérification-gratuite-du-motif-cmap-condition-8)).*
- [ ] **L'étape ne commence pas sans le programme CGenFF**, sans exception et sans contournement : il ne donne pas seulement les pénalités, mais les **types d'atomes** eux-mêmes (arbitrage du 26 décembre 2026, Q-M11.0-1 (c)).
- [ ] **Une `QuantumSpec` par donnée cible**, l'ensemble étant ce qui est fixé une fois pour toute la bibliothèque, et le rapport recopie l'ensemble avec, pour chaque niveau, la donnée qu'il vise. *Trois lacunes relevées par Firas le 26 décembre 2026 dans `src/pepforge/tools/quantum.py` : un seul `method` et un seul `basis_set`, `label()` qui rend un seul « méthode/base », et `relaxed_scan`/`scan_step_degrees` qui ne savent pas exprimer deux tours dans chaque sens. Décisions associées : la **base diffuse des anions sera réellement employée** et n'est pas « un autre niveau », c'est le protocole qui la prescrit ; les balayages sont **relaxés à 10° en un seul passage pour la bibliothèque**, et **à 5° avec deux tours complets dans chaque sens, soit quatre passages, 864 points pour les trois torsions, sur le seul résidu de référence aza-β³-Ala** ([note, section 5](etape-11/m11.0/M11.0-note-bibliographique.md#5-niveau-de-théorie-proposé)) — lecture tranchée par Firas le 26 décembre 2026, conforme à la formule de **Wacha 2019** relevée en section 3.2 de la note, le protocole CGenFF de la section 5 ne donnant ni pas ni nombre de passages ; le total de la bibliothèque devient 3 240 − 108 + 864 = 3 996 points. Les passages multiples servent à **exposer l'hystérésis**, donc l'**écart entre passages est rapporté angle par angle, sans verdict** (comme la pression, le RMSD et les pénalités), là où l'article extrait ensuite le chemin d'énergie minimale.*
- [ ] **Chaque terme porte au rapport laquelle des deux provenances il a** : analogie CGenFF non réaffinée, ou optimisé contre telle donnée quantique. **Aucun contrôle n'a jamais pour verdict un seuil de pénalité** : la pénalité est reportée à côté de l'écart mesuré, et le seuil de 10 ordonne le travail sans jamais conclure.
- [ ] **Conséquence de la lacune PED**, acceptée comme lacune nommée et sans substitut : les **constantes de force de liaison et d'angle restent celles de l'analogie CGenFF**, avec leurs pénalités reportées, et l'affinement quantique se limite aux **torsions et aux charges** — ce que l'article de CGenFF annonce comme le cas général et ce que Wacha 2019 a fait sur les β-peptides.
- [ ] **Jugement du critère N–N de l'étape 11B**, transféré ici : la géométrie MP2/6-31G(d) du fragment coiffé fournit la référence, avec la fenêtre publiée de 0,03 Å et 3°.
- [ ] **Les charges sont ajustées sur un invertomère déclaré**, le même pour toute la bibliothèque, au même titre que le niveau de théorie ; le **conformère de référence** autour de N–C(=O) est déclaré lui aussi, puisque syn et anti sont tous deux observés dans les structures lues en M11.0. *Rien de tout cela ne se devine.*
- [ ] **À trancher au cadrage de cette étape, et pas avant** (point posé le 26 décembre 2026) : faut-il **en plus** un diamide à la façon de Wacha, `Ac-(aza-Ala)-NHMe`, pour les torsions propres du résidu, le tripeptide servant alors aux termes de jonction ? Un diamide est bien moins cher à balayer, et c'est le budget quantique de Firas qui est en jeu.

**Tests** : U, K ; V : règle 7 (charge nette, aucun paramètre manquant) pour chaque résidu dérivé.

### Étape 11D — Validation conformationnelle des paramètres dérivés 🔒

**Objectif** : sans cette étape, les conformations produites par la simulation ne sont pas interprétables, et les paramètres ne sont pas défendables dans une thèse.

**Décision requise** : logiciel de calcul quantique et **niveau de théorie, fixé une fois pour toute la bibliothèque** ([section 15](ARCHITECTURE.md#15-calcul-quantique--recommandation-et-interface)). Deux entrées dérivées à des niveaux différents ne sont pas comparables.

**Critères d'acceptation**

- [ ] **Vérification préalable, gratuite** : le motif de huit atomes exigé par CMAP peut-il être déclaré sur la suite d'atomes du squelette aza-β³, et quelles torsions le couple ainsi formé décrit-il ? Si non, l'option C tombe et il reste l'option B ([section 16.1](ARCHITECTURE.md#161-lobstacle-nest-pas-le-temps-de-calcul-cest-le-format)). *Faite en M11.0 ([note, section 7](etape-11/m11.0/M11.0-note-bibliographique.md#7-vérification-gratuite-du-motif-cmap-condition-8)), sur les 33 lignes CMAP du toppar figé, dont les 7 motifs distincts couplent chacun deux dièdres partageant exactement trois atomes consécutifs. Réponses, dans les termes de la [section 16.1](ARCHITECTURE.md#161-lobstacle-nest-pas-le-temps-de-calcul-cest-le-format) : **oui**, un motif est déclarable, et de deux façons seulement si l'on s'en tient aux couples formés des **trois torsions du résidu aza** (des couples faisant intervenir un `ω` d'amide sont déclarables aussi, et la note le dit) — `-C N NX CA  N NX CA C`, qui couple θ₁ et θ₂ en laissant dehors θ₃ (autour de CA–C), et `N NX CA C  NX CA C +N`, qui couple θ₂ et θ₃ en laissant dehors θ₁ (autour de la liaison N–N) ; θ₁ et θ₃ ne partagent que deux atomes, donc une grille sur ce couple n'est pas déclarable. **L'option C ne tombe donc pas** : conformément à 16.1, elle n'est possible qu'en 2D, et la vérification gratuite la réduit à deux grilles candidates ; laquelle retenir dépend des torsions dominantes, qui se lisent sur les balayages de cette étape, pas sur le toppar. Seul l'équivalent **exact** — un couplage des trois torsions, donc une grille 3D — est impossible dans le format. Reste le risque distinct, mesurable quand 11C aura produit les types : la recherche d'un CMAP se fait par types d'atomes et le motif du résidu α voisin traverse la jonction. **Arbitrage du 26 décembre 2026** : option **A** accordée comme point de départ, cette correction étant retenue. La raison principale d'A n'est pas la simplicité mais le **précédent** : Wacha 2019 n'ajoute aucun CMAP aux résidus β, à trois torsions comme les nôtres, et porte la correction du squelette par des séries de dièdres. Conséquence méthodologique inscrite maintenant plutôt qu'improvisée ici : puisque la correction repose sur des séries de dièdres, la discussion du **surajustement** du même article s'applique — **multiplicités déclarées et justifiées, phases restreintes à 0 ou 180°** pour que deux stéréoisomères images l'un de l'autre aient la même énergie, et **nombre de termes rapporté**.*
- [ ] **Calibrage avant toute série** : une seule optimisation sous contrainte lancée sur le poste réel, temps de paroi mesuré et multiplié par les nombres de points du tableau 16.2 **corrigés par le pas décidé le 26 décembre 2026** (10° en un seul passage pour la bibliothèque, 5° avec quatre passages sur le résidu de référence, soit 3 996 points au total : voir l'encadré sous 16.2 de l'architecture). Le temps de paroi est mesuré **au niveau retenu, MP2/6-31G(d)** : il remplace les deux colonnes de coût de 16.2, qui décrivent d'autres niveaux et sont périmées. Résultat consigné dans `tests/reference/` avec la description du matériel.
- [ ] Tripeptide de référence `Ac-X-aza-Y-NMe` construit, avec `X` et `Y` fixés pour toute la bibliothèque.
- [ ] Balayages dièdres relaxés **unidimensionnels** sur les torsions critiques : `N–N`, `N–CH2`, `CH2–C(=O)` et l'amide `ω`.
- [ ] Barrière d'inversion de l'azote substitué comparée entre quantique et champ de force : c'est elle qui gouverne la **stabilité configurationnelle** de cet azote. *Précision du 26 décembre 2026 : l'azote substitué est pyramidal, donc formellement stéréogène ; ce qui disparaît par rapport à un résidu α est le **carbone** stéréogène, et c'est cette mesure qui dit si la configuration de l'azote tient ou s'inverse librement.*
- [ ] Courbes champ de force et courbes quantiques comparées, écart maximal consigné, seuil d'acceptation fixé et justifié avec Firas.
- [ ] Courbes et données conservées dans `tests/reference/`.
- [ ] **Connexité des termes CMAP du `.psf` relu** (sixième défaillance silencieuse de cette même série, [catalogue 17.2](ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses)) : les huit entrées d'un terme forment deux dièdres dont le second est le premier **décalé d'un atome**, donc **cinq atomes distincts**, et les **quatre paires consécutives** de ces cinq atomes doivent toutes figurer au bloc `!NBOND`. *Définition vérifiée sur les sept motifs du toppar figé ; un test `PASS` sur `Ac-RGDS-NH2` et un test `FAIL` sur un résidu d'essai de ce type. La topologie d'essai de M11.0 ayant été construite **hors du dépôt**, elle est ici **reconstruite et versée dans `tests/data/`** : sans elle le cas `FAIL` n'a aucun support versionné.*
- [ ] **Volet CMAP** ([section 13.3](ARCHITECTURE.md#133-cmap--ce-qui-sapplique-ce-qui-ne-sapplique-pas)) : vérifier que les références CMAP des résidus **voisins**, qui traversent la jonction, se résolvent vers des atomes existants et typés — un terme omis silencieusement par `psfgen` est le pire des cas. Puis mesurer l'écart et choisir entre l'option A (absence de CMAP documentée), B (torsions réajustées) ou C (grille dédiée). L'option C n'est envisageable qu'**en 2D et sur un seul résidu modèle**, puis transférée aux autres entrées comme CHARMM le fait avec sa correction unique ([section 16.3](ARCHITECTURE.md#163-verdict-et-la-porte-de-sortie)) : 1 à 2 jours de calcul au « niveau modeste » du tableau 16.2, contre 1 à 2 mois pour une grille par entrée — colonne **périmée** depuis le 26 décembre 2026, à recalculer depuis le temps de paroi mesuré à MP2/6-31G(d) au calibrage ci-dessus.
- [ ] L'absence de CMAP sur le résidu modifié est inscrite **dans le rapport de chaque préparation concernée**, pas seulement dans la documentation.
- [ ] Un calcul non convergé lève `ExternalToolError` et n'entre jamais dans une dérivation.
- [ ] **Jokers** (ligne 17.2) : termes résolus par une entrée générique à jokers détectés, comptés et **jugés**, avec test `PASS` et test `FAIL`. Rapporté sans verdict à l'étape X1 (Q-M7.2b.0-6, Q-M7.3-3).
- [ ] **Paramètres 1-4 explicites** (ligne 17.2) : chaque type concerné déclare `eps14` et `rmin14` là où CHARMM36m le fait, **jugé**, avec test `PASS` et test `FAIL`. Rapporté sans verdict à l'étape X1 (Q-M7.3-3).
- [ ] **NBFIX** (ligne 17.2) : `NBFIX` attendus contre actifs, **jugé**, avec test `PASS` et test `FAIL`. Rapporté sans verdict à l'étape X1 (Q-M7.3-3).
- [ ] **Dynamique courte** (`dynamics.short_stability`, niveau 2 ; renvoyé de l'étape 9 par Firas le 22 décembre 2026, Q-M9.3-15 (a), et placé ici le 23 décembre 2026, Q-M9.3.2-5 (a)) : liaison N–N stable et ω proche de la planéité au cours d'une dynamique courte d'un peptide aza-β³, **jugé**, avec test `PASS` et test `FAIL`, critères sourcés, jamais choisis par défaut. À l'étape 9, seule la classe cis/trans de ω après la minimisation est jugée (`geometry.after_minimization`). Le libellé du catalogue, « 11 (aza-β³) », est ajusté avec le code de cette étape.
- [ ] Périmètre des calculs validé avec Firas avant de lancer la moindre série : sur un poste de bureau, les balayages 1D de toute la bibliothèque tiennent en quelques jours, une grille 2D sur un résidu modèle en 1 à 2 jours, mais une grille par entrée demanderait des mois — durées du « niveau modeste » du tableau 16.2, **colonne périmée** depuis le 26 décembre 2026, à recalculer depuis le temps de paroi du calibrage de 11D ([section 16](ARCHITECTURE.md#16-faisabilité-des-calculs-sur-un-poste-de-bureau)).

**Tests** : V, avec relecture scientifique obligatoire de Firas.

### Étape 11E — Bibliothèque complète et scan de positions

**Objectif** : « fonctionner sur tous les acides aminés », c'est-à-dire une entrée par chaîne latérale **et par état de protonation**, soit une trentaine d'entrées, puis la substitution en lot.

**Modules** : `residues/data/`, `pipeline` (mode lot), `cli`.

**Critères d'acceptation**

- [ ] Une entrée de bibliothèque par chaîne latérale et par état de protonation pertinent, chacune avec sa procédure de dérivation et sa version.
- [ ] Les cas particuliers sont traités explicitement, et non ignorés : glycine (pas de chaîne latérale), proline (azote cyclique), cystéine (pont disulfure), chaînes latérales ionisables.
- [ ] Le mode lot prépare un système par position pour i = 1..n, chacun avec son rapport, et accepte aussi des **combinaisons de positions** déclarées explicitement (une, deux ou plus de substitutions, du même type ou de types différents). PepForge n'énumère jamais toutes les combinaisons de lui-même.
- [ ] Les deux extrémités de la gamme sont testées : un dipeptide, et un peptide d'une centaine de résidus portant plusieurs substitutions.
- [ ] Chaque entrée ajoutée passe le test de charge nette et d'absence de paramètre manquant (règle 7) avant d'entrer dans la bibliothèque.

**Tests** : U par entrée ; I sur un scan complet d'un peptide court ; V : relecture par Firas des entrées, chaîne latérale par chaîne latérale.

---

## Étape 11F — Chélateurs et radiomarquage 🔒

**Périmètre retenu : les deux cas**, décidé par Firas le 26 novembre 2026 — le peptide portant son chélateur **sans métal**, et le peptide **marqué**. Le volet sans métal suit la mécanique de l'étape 11A. Le volet métal est d'une autre nature : voir [ARCHITECTURE.md, section 11.4](ARCHITECTURE.md#114-le-centre-métallique--un-problème-de-nature-différente).

**Décision encore requise** : l'approche de paramétrisation du centre métallique (non lié, lié, atomes factices cationiques) et le format retenu pour le système marqué. Elle se prend après la recherche bibliographique, pas avant.

**Contexte** : les peptides de la thèse portent un chélateur greffé à l'extrémité N-terminale ou C-terminale amide, voire sur une chaîne latérale : DOTA (DOTA(tBu)₃), N4 ((Boc)₄-N4), HYNIC (Boc-HYNIC). Radiométaux visés : gallium, rhénium, lutécium, technétium-99m.

**Modules** : `residues/data/` (chélateurs comme `ResidueTemplate`), `forcefields` (dérivation), `checks`.

**Critères d'acceptation, volet chélateur sans métal**

- [ ] Un chélateur est décrit comme un `ResidueTemplate` terminal ou latéral, avec ses points d'ancrage : même mécanique que l'étape 11A, aucun code spécifique.
- [ ] Greffage en N-terminal, en C-terminal amide et sur une chaîne latérale, chacun testé.
- [ ] Forme protégée (tBu, Boc) et forme déprotégée distinguées explicitement : seule la forme présente dans le peptide final est simulée.
- [ ] Charge nette du chélateur conforme à son état de protonation au pH de l'étude.

**Critères d'acceptation, volet radiométal (seulement si la décision de périmètre l'inclut)**

- [ ] Approche de paramétrisation du centre métallique choisie et justifiée avec sa source parmi les trois familles de la section 11.4, avec ses limites écrites dans le rapport.
- [ ] Aucun mélange entre champ de force protéique CHARMM et paramètres métalliques AMBER dans un même système : un contrôle le refuse (règle 4 du projet).
- [ ] Pour un cœur oxo de technétium ou de rhénium, l'hypothèse structurale retenue est énoncée explicitement dans le rapport, puisque la nature du complexe formé au radiomarquage n'est pas toujours établie.
- [ ] Géométrie de coordination contrôlée après construction, **puis de nouveau en fin d'équilibration** : un métal qui se dissocie du chélateur en cours de simulation ne signale rien de lui-même.
- [ ] Charge totale du complexe vérifiée contre la charge théorique attendue.
- [ ] Limites de l'approche signalées dans le rapport de chaque préparation concernée.
- [ ] Une entrée de données par couple métal–chélateur dans `forcefields/data/metals/`, avec `source` **obligatoire** et niveau de confiance ([section 14](ARCHITECTURE.md#14-métaux--données-livrées-et-ajout-manuel)). Ajouter un métal ne demande aucun code.
- [ ] **Ajout manuel** possible par fichier déclaré dans la configuration, soumis aux mêmes contrôles qu'une entrée livrée, et refusé si `source` manque.
- [ ] L'entrée utilisée est recopiée intégralement dans le rapport, pour que la préparation reste rejouable si le fichier d'origine change.
- [ ] Un couple métal–chélateur sans entrée validée lève `MissingParameterError` : aucune complétion par analogie silencieuse.

**Tests** : U, K ; V : comparaison avec une structure de complexe publiée pour le même chélateur et le même métal, relue par Firas.

---

## Étape 12 — Complexe peptide–récepteur

**Objectif** : préparer le récepteur (DCC, TrkC, UNC5, récepteur de la nétrine-1), placer le peptide issu du docking, paramétrer l'ensemble. **Priorité relevée** : le projet de thèse enchaîne docking puis dynamique moléculaire pour évaluer affinité et spécificité, donc le complexe est un cas principal et non une extension.

**Modules** : `core` (plusieurs chaînes), `io`, `build`, `pipeline` (variante de chaîne selon `PrepConfig.goal`).

**Critères d'acceptation**

- [ ] `goal = peptide_receptor_complex` sans récepteur : `ConfigurationError`.
- [ ] Le récepteur passe les mêmes contrôles de structure que le peptide.
- [ ] La taille de boîte et le protocole tiennent compte de l'objectif ; les deux scénarios ne partagent pas de valeurs implicites.

**Tests** : I sur un complexe de référence ; V : relecture de l'interface et des contacts par Firas.

---

## Étape 13 — GROMACS, puis AMBER

**Objectif** : Firas veut pouvoir choisir le moteur selon la méthode. Les deux ajouts n'ont pas le même coût (voir [ARCHITECTURE.md, section 12.4](ARCHITECTURE.md#124-trois-moteurs--ce-qui-est-peu-coûteux-et-ce-qui-lest-beaucoup)), d'où deux sous-étapes dans cet ordre.

### Étape 13A — GROMACS avec le même champ de force

Même champ de force CHARMM36m, autre format de fichiers. Coût modéré : les paramètres ne changent pas.

- [ ] Conversion traitée comme une étape distincte, jamais implicite.
- [ ] Après conversion : nombre d'atomes, charge nette et **énergie en point unique** comparés entre les deux formats, écarts consignés.
- [ ] Vérifier explicitement ce qu'une conversion peut perdre en silence : termes CMAP, paramètres 1-4 explicites, termes `NBFIX`, et charges altérées par un arrondi de format.
- [ ] L'ajout ne modifie ni `core`, ni `build`, ni `forcefields` (vérifiable dans le diff de la PR).

### Étape 13B — AMBER ff19SB + GAFF2 🔒

Coût élevé, à engager en connaissance de cause : un nouvel adaptateur **et la dérivation complète de la bibliothèque aza-β³ une seconde fois** via `antechamber` et `parmchk2`, plus la revalidation des torsions. C'est le travail des étapes 11C à 11E refait en entier.

- [ ] Décision explicite de Firas avant de commencer, le coût étant connu.
- [ ] Chaque entrée de bibliothèque dérivée en GAFF2 passe les mêmes critères qu'en CGenFF (charge entière, aucun paramètre manquant, torsions validées).
- [ ] Aucun mélange de paramètres de champs de force différents dans un même système, quelle que soit la combinaison de moteurs (règle 4).
- [ ] Comparaison croisée des énergies entre champs de force, écarts documentés et expliqués.

**Tests** : K pour la nouvelle implémentation ; V : comparaison croisée des énergies entre moteurs.

---

## Étape 14 — Analyses

**Objectif** : analyses de la section 7 de la spécification (RMSD, RMSF, rayon de giration, structure secondaire, liaisons hydrogène, SASA, contacts d'interface, regroupement).

**Architecture** : nouveau module `analysis`, hors de la chaîne de préparation. Il consomme des trajectoires et le rapport de préparation, et ne dépend que de `core`, `config`, `io` et `report`. À déclarer dans la matrice de dépendances.

**Tests** : U sur des trajectoires synthétiques ; V : comparaison avec un outil d'analyse publié sur une même trajectoire.

## Étape 11E bis — Manifeste et traitement par lots

**Objectif** : traiter un lot de peptides en une commande, décrit par un manifeste CSV ou YAML (architecture, section 20.2).

**Architecture** : le manifeste est lu par `io` et produit une liste de `PrepConfig`. Le mode lot vit dans `cli` et appelle le pipeline une fois par peptide. Aucun module nouveau.

**Critères** : chaque ligne déclare le mode de lecture de sa séquence (colonne `notation`, obligatoire) ; l'échec d'un peptide n'arrête pas le lot ; un dossier par peptide nommé par son `id` ; `summary.csv` et `summary.md` distinguant réussi, échoué et **contrôles non vérifiés** ; code de retour non nul si un seul peptide a échoué.

**Tests** : U sur un manifeste de trois peptides dont un invalide, en vérifiant que les deux autres aboutissent et que le récapitulatif nomme le fautif ; C : le lot ne doit produire aucun fichier dans le dossier d'un autre peptide.

## Étape 15 — Distribution et portabilité

**Objectif** : publier PepForge de façon installable, sur Linux comme sur Windows, sans jamais maintenir deux versions du code (architecture, section 19).

**Architecture** : aucun changement de module. L'étape porte sur l'empaquetage et la CI. Voie normale `pipx`, puis paquet conda, qui est la seule à pouvoir déclarer Psi4 comme dépendance. L'exécutable autonome, si le besoin apparaît, est **une construction par système** produite par la CI depuis le même code, jamais une version séparée.

**Critères** : installation vérifiée depuis zéro sur les deux systèmes ; `pepforge --version` et une préparation courte réussissent sur les deux ; un outil externe manquant produit un message clair nommant l'outil, jamais une trace Python brute ; les règles de portabilité de la section 19.4 respectées (chemins, encodage, fins de ligne).

**Tests** : la CI exécute déjà la suite sur Linux et Windows. À ajouter : un test d'intégration qui installe le paquet construit dans un environnement vierge et lance la CLI, sur les deux systèmes.

## Étape 16 — Interface utilisateur

**Objectif** : une interface web servie localement, utilisable sans compétence en programmation (architecture, section 21).

**Architecture** : nouveau module `ui`, au sommet de la matrice, autorisé à importer `pipeline`, `config`, `checks`, `report`, `io` et `core`. **Aucune logique scientifique** : l'interface est un client du pipeline, exactement comme `cli`. Sa ligne est ajoutée à la matrice de la section 3 et à `ALLOWED` à cette étape.

**Critères** : toute action produit la même configuration YAML que la ligne de commande, et l'interface la montre ; le mode de lecture de la séquence se choisit avant la saisie, sans choix fait d'avance, et un bouton bascule la saisie dans l'autre code (`convert_sequence`) ; le lancement reste impossible tant que `missing_decisions()` n'est pas vide, avec le motif affiché ; aucune trace Python à l'écran, chaque erreur donnant ce qui s'est passé, où, et quoi faire ; les états réussi, échoué, **non vérifié** et **non applicable** sont visuellement distincts et ne reposent pas sur la seule couleur, et le verdict de chaque niveau affiche le nombre de contrôles non applicables ; une préparation lancée depuis l'interface est rejouable depuis la ligne de commande avec le YAML produit, et réciproquement. **Contrôle d'avant lancement de la part chimique** (décision de Firas du 25 décembre 2026, 08 h 35 UTC, étape 10) : l'interface appelle la **même fonction publique du pipeline** que la ligne de commande — celle qui rend tout résidu dont l'état de protonation n'est pas départagé au pH retenu, sans nommer aucun résidu en dur et sans réécrire la règle du pKa du module 2 — et la liste de contrôle visible est alimentée par les `missing_decisions()` (celui de `PrepConfig` et celui de `SolvationSpec`) **et** par elle ensemble, le lancement restant impossible tant que l'une des trois listes n'est pas vide. L'interface n'en porte aucune part scientifique : elle appelle et affiche. **En-tête d'un écran sur le rapport** (constat de Firas du 25 décembre 2026, après sa lecture du `rapport.md` du cas 10, étape 10, limitation 15) : l'interface lit le **même `rapport.yaml`** et en présente, avant tout détail, ce qui a été préparé, les niveaux atteints, ce qui n'est pas vérifié et ce qu'il faut regarder à la main. Elle ne recalcule rien et n'ajoute aucun verdict : chaque élément de l'en-tête est relu dans le rapport, le détail complet restant accessible. Le `rapport.md` reste la trace d'audit, avec ses répétitions.

**Tests** : U sur la traduction exception → message (ce qui s'est passé, où, quoi faire) ; C : pour une même configuration, interface et ligne de commande produisent des fichiers identiques ; I : une préparation complète menée par l'interface sur un peptide court ; U sur le contrôle d'avant lancement appelé par l'interface : un peptide portant une histidine neutre sans état imposé est annoncé **avant** le lancement, et l'interface n'appelle rien d'autre que la fonction du pipeline (décision du 25 décembre 2026). U sur l'en-tête d'un écran : chaque élément affiché (ce qui a été préparé, niveaux atteints, non vérifiés, à regarder à la main) est relu dans le `rapport.yaml` fourni, un rapport dont un niveau n'est pas atteint n'est jamais présenté comme atteint, et l'interface ne recalcule aucun verdict pour cet en-tête (critère du 25 décembre 2026, limitation 15 de l'étape 10).

## Critères en attente d'une étape

Critères ouverts dont l'étape n'est pas encore désignée (décision de Firas, 16 décembre 2026, revue de la PR 49) ; Firas désignera les étapes plus tard.

- [ ] **Proline en voie séquence** (limitation de l'étape 10, décision de Firas du 24 décembre 2026, 14 h 12 UTC) : aucun peptide portant une proline ne va aujourd'hui au bout de la construction 3D. La cause est le constructeur à conformation unique, pas une lacune de paramètre. **Question ouverte, non décidée** : quelle étape lèvera ce point.

- [ ] **Coordonnée aberrante** (ouverte depuis l'étape 4 : ancienne partie de `structure.geometry`, ARCHITECTURE 18.2 point 7) : à définir avec une source, aucun seuil choisi par défaut. Elle porte aussi la partie « distances de liaison dans une plage sourcée » de la ligne 17.2 « coordonnées devinées », jugée sur le `.pdb` produit par psfgen, avec son test `PASS` et son test `FAIL` (constat C2 de M7.3.0 ; à l'étape X1, seule l'occupation `-1.00`/`0.00` est jugée ; [bilan de l'étape X1](bilans/etape-07-topologie-namd.md), limitation 18).
- [ ] **Inventaire `S–S`** (ligne 17.2 « pont disulfure ») : ponts attendus contre liaisons `S–S` présentes dans le `.psf` produit, avec son test `PASS` et son test `FAIL`, à l'étape qui acceptera un pont disulfure (constat C3 de M7.3.0 ; à l'étape X1, tout pont est refusé par son nom).
