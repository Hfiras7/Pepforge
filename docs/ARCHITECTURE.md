# PepForge — Architecture

> Document de référence de l'architecture. Il décrit les modules, ce que chacun a le droit de connaître, les types de données qu'ils échangent, l'enchaînement du pipeline, et la façon dont chaque étape est revue, contrôlée et testée.
>
> Le plan de construction étape par étape est dans [PLAN-CONSTRUCTION.md](PLAN-CONSTRUCTION.md). Les règles de développement sont dans [`CLAUDE.md`](../CLAUDE.md).

## Sommaire

1. [Principes](#1-principes)
    - [1.1 Style d'architecture : monolithe modulaire](#11-style-darchitecture--monolithe-modulaire)
2. [Vue d'ensemble des modules](#2-vue-densemble-des-modules)
3. [Règles de dépendance](#3-règles-de-dépendance)
4. [Types de données échangés](#4-types-de-données-échangés)
5. [Contrat de chaque module](#5-contrat-de-chaque-module)
6. [Flux du pipeline](#6-flux-du-pipeline)
7. [Vérification : revue, contrôles et tests](#7-vérification--revue-contrôles-et-tests)
8. [Modifier un module isolément](#8-modifier-un-module-isolément)
9. [Décisions ouvertes et compromis](#9-décisions-ouvertes-et-compromis)
10. [Cas d'usage central : substitution aza-β³](#10-cas-dusage-central--substituer-un-acide-aminé-par-un-résidu-aza-β³)
11. [Contraintes venues du projet de thèse](#11-contraintes-venues-du-projet-de-thèse)
12. [Portée confirmée le 26 novembre 2026](#12-portée-confirmée-le-26-novembre-2026)
13. [Intégrer un résidu aza-β³ dans CHARMM36m](#13-intégrer-un-résidu-aza-β³-dans-charmm36m)
14. [Métaux : données livrées et ajout manuel](#14-métaux--données-livrées-et-ajout-manuel)
15. [Calcul quantique : recommandation et interface](#15-calcul-quantique--recommandation-et-interface)
    - [15.4 Ajouter concrètement ORCA et Psi4 au projet](#154-ajouter-concrètement-orca-et-psi4-au-projet)
    - [15.5 Automatiser davantage : les briques existantes](#155-automatiser-davantage--les-briques-existantes)
    - [15.6 Travailler avec Psi4 seul](#156-travailler-avec-psi4-seul--oui-et-cest-défendable)
16. [Faisabilité des calculs sur un poste de bureau](#16-faisabilité-des-calculs-sur-un-poste-de-bureau)
17. [Politique d'absence d'erreur silencieuse](#17-politique-dabsence-derreur-silencieuse)
18. [Comment vérifier et valider une sortie](#18-comment-vérifier-et-valider-une-sortie)
    - [18.8 Exemple complet de référence quantique](#188-exemple-complet-de-référence-quantique)
    - [18.9 Choisir le niveau de validation dans l'outil](#189-choisir-le-niveau-de-validation-dans-loutil)
19. [Distribution : un seul code, deux exécutables](#19-distribution--un-seul-code-deux-exécutables)
20. [Entrées, traitement par lots et sorties proposées](#20-entrées-traitement-par-lots-et-sorties-proposées)
21. [Interface utilisateur](#21-interface-utilisateur)

---

## 1. Principes

| # | Principe | Conséquence concrète |
|---|---|---|
| P1 | **Un module, une responsabilité** | Chaque dossier de `src/pepforge/` a un rôle unique (section 5). |
| P2 | **Les modules ne se parlent que par des types déclarés** | Les échanges passent par les types de la section 4 (`Peptide`, `Structure`, `ParameterSet`, `EngineFiles`...). Aucun dictionnaire « fourre-tout ». |
| P3 | **Les dépendances vont dans un seul sens** | Une matrice autorise ou interdit chaque import (section 3). Elle est vérifiée par `tests/test_architecture.py` : un import interdit fait échouer la CI. |
| P4 | **Les interfaces sont des `Protocol`** | Un adaptateur, un moteur, un constructeur ou une étape se remplace sans toucher au reste, tant qu'il respecte son `Protocol` et passe ses tests de contrat (`tests/contracts.py`). |
| P5 | **Chaque étape est contrôlée à sa sortie** | `pipeline.run_stage` exécute l'étape, puis ses contrôles (`checks`) ; un contrôle en échec arrête tout (`QualityCheckError`). |
| P6 | **Rien n'est supposé** | Moteur, champ de force, modèle d'eau, objectif, pH, solvatation, mode de lecture d'une séquence : aucune valeur par défaut (`PrepConfig`, `SolvationSpec`, `SequenceNotation`). Aucun paramètre numérique codé en dur : les données viennent de fichiers sourcés. |
| P7 | **Tout est tracé** | Chaque modification de structure est journalisée (`Journal`), chaque outil externe enregistre sa version, chaque contrôle laisse un résultat dans le rapport. |
| P8 | **Indépendance vis-à-vis du champ de force et du moteur** | `core`, `io`, `residues`, `build` et `checks` ne connaissent aucune nomenclature de champ de force (`NHE`, `HIE`...) ni aucun format moteur (`.prmtop`, `.top`, `.psf`). |

### 1.1 Style d'architecture : monolithe modulaire

Oui, c'est bien un **monolithe modulaire**, et le choix est délibéré. Un seul paquet Python, un seul processus, une seule base de code versionnée ensemble ; mais des frontières internes explicites, déclarées et **vérifiées à la compilation du test** plutôt que seulement documentées :

- les frontières sont les modules de `src/pepforge/`, chacun avec une responsabilité unique (P1) ;
- les contrats sont des `Protocol` typés et les types de données échangés de la section 4 (P2, P4) ;
- la direction des dépendances est une matrice exécutable, `ALLOWED` dans `tests/test_architecture.py`, qui fait échouer la CI sur un import interdit, un import relatif ou un cycle (P3).

C'est ce qui distingue un monolithe modulaire d'un monolithe ordinaire : dans un monolithe ordinaire, rien n'empêche `io` d'importer `forcefields` « juste pour cette fois », et la structure se dissout en un an. Ici, cet import ne passe pas la CI.

**Pourquoi pas des microservices ou des plugins installables séparément.** PepForge est un outil en ligne de commande, mono-utilisateur, qui tourne sur un poste de bureau (section 16). Il n'a ni montée en charge indépendante par composant, ni équipes séparées, ni déploiement continu : les trois seules raisons qui justifieraient le coût d'un découpage en services. Un découpage apporterait de la sérialisation, des versions à synchroniser et des pannes réseau, pour rien.

**Les points d'extension, qui sont la vraie demande.** Les adaptateurs de champ de force, les générateurs par moteur, les constructeurs 3D et les logiciels de calcul quantique sont des `Protocol` avec une implémentation par outil. Ajouter GROMACS, AMBER, Psi4 ou un nouveau chélateur, c'est ajouter un fichier qui respecte le `Protocol` et passe sa fonction de contrat de `tests/contracts.py` : aucune modification du reste. C'est l'indépendance que Firas a demandée, obtenue sans frontière de processus.

**Si cela devait changer un jour.** Les modules les plus susceptibles de sortir du monolithe sont `tools` (lancer un calcul quantique ou une dynamique sur une machine distante) et `engines`. Tous deux sont déjà derrière un `Protocol` et déjà des feuilles ou presque de la matrice de dépendances : les remplacer par un client distant resterait un changement local. C'est la propriété qu'il faut préserver, et elle ne demande pas de découper aujourd'hui.

---

## 2. Vue d'ensemble des modules

```mermaid
flowchart TB
    subgraph L5["Couche 5 — interface"]
        cli["cli<br/>commande pepforge"]
    end
    subgraph L4["Couche 4 — orchestration"]
        pipeline["pipeline<br/>étapes, run_stage, contexte"]
    end
    subgraph L3["Couche 3 — moteurs"]
        engines["engines<br/>EngineWriter → EngineFiles"]
    end
    subgraph L2["Couche 2 — traitements"]
        io["io<br/>séquence, PDB, mmCIF, SMILES, SDF"]
        build["build<br/>construction et correction 3D"]
        forcefields["forcefields<br/>ForceFieldAdapter → ParameterSet"]
    end
    subgraph L1["Couche 1 — services"]
        residues["residues<br/>bibliothèque sourcée"]
        checks["checks<br/>contrôles qualité"]
        report["report<br/>journal, rapport"]
    end
    subgraph L0["Couche 0 — fondations"]
        core["core<br/>Peptide, Structure"]
        config["config<br/>PrepConfig, SolvationSpec"]
        tools["tools<br/>ExternalTool"]
        exceptions["exceptions"]
    end

    cli --> pipeline
    pipeline --> engines & io & build & forcefields
    engines --> forcefields
    io & build & forcefields --> residues
    io & build & forcefields & engines --> report
    build & forcefields & engines --> tools
    report --> checks
    residues & checks & report --> core
    checks & report & forcefields & engines --> config
```

Les flèches indiquent « importe ». Toutes les couches peuvent importer `exceptions` (non dessiné pour la lisibilité). Une flèche ne remonte jamais vers une couche supérieure.

| Module | Rôle | État |
|---|---|---|
| `exceptions` | Hiérarchie d'exceptions dédiées (`PepForgeError` et dérivées) | en place |
| `core` | Représentation interne : `Peptide`, `Residue`, `Terminus`, `Structure`, `Atom` | `Peptide` en place, `Structure` minimale |
| `config` | `PrepConfig`, `SolvationSpec`, `ProtocolSpec` et `SourcedValue` (étape 9), `StructureSelection` (étape B1), `Engine`, `SimulationGoal` ; YAML aller-retour | en place |
| `tools` | `ExternalTool` : exécutable externe, version, détection d'échec dans la sortie | en place |
| `residues` | Bibliothèque de résidus et d'extrémités chargée depuis `residues/data/*.yaml`, avec provenance | acides aminés standards et extrémités usuelles |
| `checks` | Contrôles qualité : fonctions pures `sortie d'étape → CheckResult` | socle + 2 contrôles sur `Peptide` |
| `report` | `Journal` des opérations ; rapport de préparation reproductible | journal en place ; rapport de préparation (`rapport.yaml`, `rapport.md`) et table des éléments exclus (étape 10, M10.1) |
| `io` | Lecture et écriture : séquences, puis PDB, mmCIF, SMILES, MOL/SDF | séquences en place |
| `build` | Construction 3D depuis un `Peptide`, corrections d'une `Structure` | constructeur (étape 5), rotamères (5R), solvatation (étape 8, M8.1) |
| `forcefields` | Adaptateurs de champ de force → `ParameterSet` | CHARMM36m (étape 6, tables de correspondance) |
| `engines` | Écriture des fichiers d'un moteur, solvatation | NAMD : psfgen (M7.1), point unique (M7.2a), solvatation (M8.1) |
| `pipeline` | `Stage`, `StageContext`, `run_stage`, étapes concrètes | socle + étape « séquence » |
| `cli` | Commande `pepforge` | `parse`, `config-template` |

---

## 3. Règles de dépendance

Matrice des imports internes autorisés. La source de vérité exécutable est le dictionnaire `ALLOWED` de [`tests/test_architecture.py`](../tests/test_architecture.py) : les deux doivent rester identiques.

| Module ↓ peut importer → | exceptions | core | config | tools | residues | checks | report | io | build | forcefields | engines | pipeline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **exceptions** | — | | | | | | | | | | | |
| **core** | ✓ | — | | | | | | | | | | |
| **config** | ✓ | | — | | | | | | | | | |
| **tools** | ✓ | | | — | | | | | | | | |
| **residues** | ✓ | ✓ | | | — | | | | | | | |
| **checks** | ✓ | ✓ | ✓ | | | — | | | | | | |
| **report** | ✓ | ✓ | ✓ | | | ✓ | — | | | | | |
| **io** | ✓ | ✓ | | | ✓ | | ✓ | — | | | | |
| **build** | ✓ | ✓ | | ✓ | ✓ | | ✓ | | — | | | |
| **forcefields** | ✓ | ✓ | ✓ | ✓ | ✓ | | ✓ | | | — | | |
| **engines** | ✓ | ✓ | ✓ | ✓ | | | ✓ | | | ✓ | — | |
| **pipeline** | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | — |
| **cli** | ✓ | ✓ | ✓ | | | ✓ | ✓ | ✓ | | | | ✓ |

Points essentiels :

- **`io`, `build` et `forcefields` ne se connaissent pas.** Ils sont reliés uniquement par `pipeline`, à travers les types de `core`. On peut donc remplacer le constructeur 3D sans toucher aux champs de force, et inversement.
- **`forcefields` n'importe jamais `engines`.** Un adaptateur produit des paramètres, il n'écrit pas de fichier moteur (règle 2 de `CLAUDE.md`). `engines` importe `forcefields` uniquement pour le type `ParameterSet`.
- **`tools` est une feuille.** `ExternalTool` est utilisé par `build`, `forcefields` et `engines` ; s'il était resté dans `pipeline`, ces modules auraient dû importer leur propre orchestrateur, ce qui crée une dépendance circulaire. C'est pourquoi il a été déplacé de `pepforge.pipeline.external` vers `pepforge.tools.external`.
- **`cli` ne contient aucune logique scientifique.** Il lit les arguments, appelle `pipeline` (ou `io` pour les commandes d'inspection) et affiche.
- Les imports relatifs (`from .x import y`) sont interdits, pour que la matrice reste vérifiable.
- **Bibliothèques tierces confinées** (étape 3, puis étape 11A). gemmi, qui lit et écrit PDB et mmCIF, n'est importé que par `io/structure_formats.py` ; le reste de PepForge ne voit que `Structure`. **RDKit**, qui lit SMILES et MOL/SDF, n'est importé que par `io/fragment.py` ; le reste ne voit qu'un `ResidueTemplate` (condition 2 de l'arbitrage de M11.0, 26 décembre 2026 : version bornée dans `pyproject.toml`, un seul module, version relevée dans chaque lecture). Changer de bibliothèque ne touche donc qu'un fichier. Le test `test_third_party_library_is_confined` vérifie cette règle, et toute nouvelle bibliothèque tierce s'y déclare avec le fichier qui a le droit de l'importer.

Le test vérifie aussi que la matrice ne contient pas de cycle, et que tout nouveau module y est déclaré.

---

## 4. Types de données échangés

Ce sont les seuls objets qui traversent les frontières entre modules. Chaque type appartient à un module unique, qui seul le modifie.

| Type | Module propriétaire | Produit par | Consommé par | Invariants |
|---|---|---|---|---|
| `PrepConfig` | `config` | utilisateur (YAML), `cli` | `pipeline`, `checks`, `report` | Aucun champ décisionnel n'a de valeur par défaut. `missing_decisions()` liste ce qui manque. Aller-retour YAML sans perte. |
| `SolvationSpec` | `config` | `PrepConfig.solvation` | `engines` | Aucune valeur par défaut ; vérifié par l'étape de solvatation. |
| `ProtocolSpec`, `SourcedValue` | `config` | `PrepConfig.protocol` (étape 9) | `engines` (`plan_protocol`, `write_protocol`), `pipeline` | Aucune valeur par défaut ; chaque champ est une paire `{value, source}`, source non vide (Q-M9-17) ; `purpose` `test` ou `study` déclaré ; vérifié par `plan_protocol`, jamais complété. |
| `Peptide` | `core` | `io` (séquence, structure) ; ses propres opérations (mutation, extrémités, protonation, liaisons, modifications), appelées notamment par `build` | `build`, `forcefields`, `checks` | **Immuable** : chaque opération renvoie un nouveau peptide et l'appelant la journalise. Positions numérotées à partir de 1. Extrémités N et C toujours explicites ; une extrémité par défaut est signalée dans `metadata` (`N_TERMINUS_DEFAULTED`, `C_TERMINUS_DEFAULTED`). Liaisons et modifications rangées dans un ordre canonique, positions dans les bornes, aucun doublon. `metadata` en lecture seule et exclue de l'égalité. Aucun nom propre à un champ de force (vérifié par un test). |
| `Residue`, `Terminus` | `core` | `residues` | tous | Immuables ; identifiants internes stables (`amide`, `acetyl`...) ; code de résidu en majuscules ; `Residue.protonation` et, depuis l'étape 2, `Terminus.protonation` facultatifs, en clé interne neutre (`his_epsilon`, `nterm_protonated`...). |
| `ResidueTemplate`, `TemplateAtom`, `TemplateBond`, `TemplateAnchor`, `StereoCenter` | `core` | `io.read_fragment` (SMILES, MOL/SDF), ou écrit à la main | `checks` (`judge_fragment`), `build` (substitution déclarée dans `BuildSpec`, 11B), `forcefields` (11C) | *Ajouté à l'étape 11A.* Immuables. **Aucun paramètre de champ de force** : éléments, liaisons de Kekulé et charges formelles entières seulement (vérifié par un test sur les champs et sur le texte du module). Les deux ancrages (côté N et côté C) sont déclarés exactement une fois, sur deux atomes distincts ; les atomes partants tiennent à leur ancrage et leur retrait ne coupe pas le fragment ; la charge nette déclarée égale la somme des charges formelles ; un centre stéréogène déclare ses voisins, égaux à ses liaisons — quatre pour un centre tétraédrique, trois pour un centre pyramidal à doublet (soufre de sulfoxyde, azote d'un résidu aza) — et le sens s'y rapporte. La longueur du nom n'est pas jugée dans `core` : c'est une propriété des fichiers écrits (`engines`). |
| `ProtonationResult`, `GroupAssignment`, `IonizationForm` | `core` | `residues.assign_protonation`, via `pipeline.ProtonationStage` | `checks`, `report`, étapes aval | *Ajouté à l'étape 2.* Peptide protoné, pH, un `GroupAssignment` par groupe ionisable (site, état, forme, forme majoritaire, charge, pKa, source, imposé ou non), charge nette **entière** des états retenus et charge moyenne au pH. Placé dans `core` et non dans `residues` pour que `checks` puisse le contrôler sans dépendre de `residues` (section 3, matrice inchangée). |
| `Link`, `LinkKind`, `Modification` | `core` | `Peptide.with_link`, `Peptide.with_modification` | `checks` | **Déclarés**, pas encore pris en charge en aval : une étape qui ne sait pas les traiter lève `UnsupportedFeatureError`. Positions d'une liaison rangées dans l'ordre croissant ; une cyclisation tête-queue relie la première et la dernière position ; une position n'appartient qu'à un seul pont disulfure. |
| `Structure`, `Atom`, `ResidueId`, `Connection` | `core` | `io` (PDB, mmCIF), `build` | `build`, `engines`, `checks` | Immuables ; coordonnées en Å, toujours finies ; nomenclature PDB, jamais celle d'un champ de force. Depuis l'étape 3 : code d'insertion, occupation et facteur B par atome (`None` s'ils ne viennent pas d'un fichier, jamais remplis par défaut), modèle lu, liaisons déclarées par le fichier (`SSBOND`, `LINK`, `struct_conn`) et résidus déclarés non observés (`REMARK 465`, `pdbx_unobs_or_zero_occ_residues`). Un résidu se désigne par chaîne, numéro et code d'insertion de l'auteur. Depuis l'étape C (28 novembre 2026), `Connection` porte aussi les conformations de ses deux atomes, les enregistrements qui la déclarent (`SSBOND`, `LINK`, `struct_conn`, `CONECT`), la distance écrite par le fichier et l'indicateur de liaison vers une copie de symétrie ; ces quatre champs de provenance ont une valeur par défaut et n'entrent pas dans l'égalité. `Peptide` n'est pas modifié. |
| `RetrievedFile`, `DownloadLimits` | `io` | `io.retrieval` | `io.structure` | Contenu exact reçu (disque ou URL), avec origine, taille, SHA-256 des octets reçus et date. Bornes de téléchargement techniques : délai, taille maximale, `http` sur demande seulement. |
| `StructureInventory` | `io` | `io.structure_inventory` | `cli`, rapport ; contrôles de l'étape 4 | Description sans modification : chaînes, eaux, ions, composants non reconnus, hydrogènes, conformations alternatives, codes d'insertion, trous de numérotation, résidus non observés, liaisons déclarées, et liste des décisions à prendre. |
| `ResidueLibrary` | `residues` | `residues.load_default_library()` | `io`, `build`, `forcefields` | Chaque fichier chargé déclare sa source (`sources`). |
| `ParameterSet`, `ParameterSource`, `AppliedPatch` | `forcefields` | un `ForceFieldAdapter` | `engines`, `checks`, `report` | `missing` vide avant toute écriture moteur ; `sources` non vide ; `net_charge` égale à `ProtonationResult.net_charge` ; patches toujours nommés (`patches`) ; noms d'atomes PepForge → champ de force par site (`atom_names`, sites `N` et `C` pour un groupe terminal fusionné dans le résidu voisin). |
| `EngineFiles` | `engines` | un `EngineWriter` | `pipeline`, `checks`, `report` | Charge nette et nombre d'atomes **relus** dans les fichiers produits, pas recopiés de l'entrée (`None` quand aucun outil n'a produit de fichier) ; versions des outils présentes. Depuis M7.1, `notes` dit au rapport ce qu'il faut savoir de ces fichiers : outil non lancé (option désactivée), `SKIPPED` nommé, relecture conforme. |
| `ToolResult` | `tools` | `ExternalTool.run()`, `ExternalTool.capture()` | `build`, `forcefields`, `engines` | `run()` : version de l'outil renseignée ; une sortie contenant un motif d'échec lève `ExternalToolError`. `capture()` (M7.1) : un seul lancement, sortie rendue **sans jugement** (version `None`), pour les outils classés par une table versionnée hors de `tools` (psfgen, NAMD) ; délai dépassé = `ExternalToolError`. |
| `JournalEntry`, `Journal` | `report` | tout composant qui modifie une structure, `run_stage` | `report` | Ajout seulement, jamais de suppression. |
| `CheckResult` | `checks` | `Check` | `pipeline`, `report` | `FAIL` arrête le pipeline ; `WARN` est reporté dans le rapport. |
| `StageContext` | `pipeline` | `pipeline` | les étapes | Contient `config`, `journal`, `workdir`, résultats des contrôles. |

```mermaid
classDiagram
    class Peptide {
        residues: tuple~Residue~
        n_terminus: Terminus
        c_terminus: Terminus
        links: tuple~Link~
        modifications: tuple~Modification~
        metadata: Mapping en lecture seule
    }
    class Link {
        kind: LinkKind
        first: int
        second: int
    }
    class Modification {
        key: str
        position: int
    }
    class Structure {
        atoms: tuple~Atom~
        peptide: Peptide optionnel
        source: str
    }
    class ParameterSet {
        forcefield: str
        residue_names: list~str~
        sources: dict
        parameter_files: list~ParameterSource~
        net_charge: float optionnel
        missing: list~str~
    }
    class EngineFiles {
        engine: Engine
        files: dict
        solvated: bool
        net_charge: float optionnel
        atom_count: int optionnel
        tool_versions: dict
    }
    Peptide --> Link : déclare
    Peptide --> Modification : déclare
    Structure --> Peptide : décrit
    ParameterSet ..> Peptide : paramètre
    EngineFiles ..> Structure : sérialise
    EngineFiles ..> ParameterSet : sérialise
```

---

## 5. Contrat de chaque module

Pour chaque module : ce qu'il reçoit, ce qu'il rend, les erreurs qu'il lève, et ce qu'il ne doit jamais faire.

### 5.1 `core` — représentation interne

- **Entrées / sorties** : aucune entrée externe ; fournit `Peptide`, `Residue`, `Terminus`, `Link`, `LinkKind`, `Modification`, `Structure`, `Atom`, et depuis l'étape 2 `ProtonationResult`, `GroupAssignment`, `IonizationForm` (données seulement : les pKa vivent dans `residues/data/`).
- **Erreurs** : `PeptideModelError` (position hors bornes, liaison d'un résidu à lui-même, cyclisation tête-queue qui ne relie pas les deux extrémités, position engagée dans deux ponts disulfure, liaison ou modification déclarée deux fois, clé interne mal formée, mutation qui rendrait fausse une déclaration).
- **Garanties** (étape 1) : `Peptide` immuable ; `mutate`, `with_n_terminus`, `with_c_terminus`, `with_protonation`, `with_link`, `without_link`, `with_modification` et `without_modification`, et depuis l'étape 2 `with_n_terminus_protonation` et `with_c_terminus_protonation` (qui, eux, conservent la marque d'extrémité supposée), renvoient un nouveau peptide et laissent l'original intact ; positions numérotées à partir de 1. La journalisation revient à l'appelant, puisque `core` ne dépend que d'`exceptions`. Une mutation est **refusée** à une position qui porte un pont disulfure ou une modification, parce qu'elle remplacerait la chaîne latérale dont dépend la déclaration ; la cyclisation tête-queue, qui passe par le squelette, ne l'empêche pas.
- **Ne fait jamais** : lire un fichier, connaître un champ de force ou un moteur (un test cherche leurs noms de résidus et de patches dans `src/pepforge/core/`), contenir une constante physique, juger de la chimie d'une déclaration, qui relève de `checks`.
- **Évolutions prévues** : plusieurs chaînes (complexe) ; prise en charge des liaisons et des modifications par les étapes aval.

### 5.2 `config` — configuration d'une préparation

- **Entrées** : dictionnaire ou fichier YAML. **Sorties** : `PrepConfig`.
- **Erreurs** : `ConfigurationError` (clé inconnue, valeur invalide, décision manquante via `require_complete()`).
- **Garantie** : le YAML écrit par le rapport suffit à relancer la préparation (règle 8).
- **Étape 2** : champ `protonation` (site → état imposé, `"N"`, `"C"` ou une position), vide par défaut, ce qui ne suppose rien. Il est indispensable pour une histidine neutre, dont le pKa ne départage pas les tautomères.
- **Étape B1** (cadrage accepté par Firas le 1er décembre 2026, Q-B1 à Q-B11) : champ `structure_selection` (`StructureSelection`), obligatoire dès que `input_structure` est donné et refusé sans lui ; `input_structure` garde la source. Le bloc porte `sha256` (64 chiffres hexadécimaux), `revision` (dernière révision déclarée par le fichier, ou `undeclared`, écrit explicitement), `model` (toujours déclaré, `1` pour un modèle unique), `chains` (chaînes du peptide), `decisions` (forme YAML de `ChainDecisions`, validée par `io` à l'application, puisque `config` ne dépend que d'`exceptions`), `altlocs` (choix par résidu `B:PRO9` ou par chaîne `B`, jamais les deux pour une même chaîne, jamais déduit de l'occupation) et `mixed_conformations` (jonctions déclarées comme mêlant deux conformations, admises seulement si leurs deux résidus ont chacun un choix par résidu d'étiquettes différentes). Seuls les altlocs des chaînes sélectionnées se choisissent : un choix ou une décision visant une autre chaîne est refusé (décision sans objet), et les altlocs des autres chaînes ne sont ni filtrés ni refusés. Chaque champ absent est une décision manquante de `missing_decisions()`. B1 ne lit aucun fichier : la vérification de l'empreinte, de la révision et du modèle, l'application des choix et les refus « non résolu » et « mélange » relèvent de B2.
- **Voie d'entrée** (module 4, M4.2a, conception acceptée par Firas le 3 décembre 2026, Q-M42-1 et Q-M42-4) : `InputRoute` (`sequence`, `structure_3d`, `chemical_structure`, libellés `INPUT_ROUTE_LABELS`). La voie n'est pas une décision de plus : `PrepConfig.input_route()` la **lit dans le champ d'entrée présent** (`sequence` → voie séquence, `input_structure` → voie structure 3D, aucun → `None`). Elle est inscrite dans le YAML (clé `input_route`, `ROUTE_KEY`, omise quand aucune entrée n'est donnée, pour que le modèle de configuration ne la propose pas comme un choix) et, relue, vérifiée contre le champ d'entrée : une voie inconnue ou contradictoire est une `ConfigurationError`. La voie structure chimique est déclarée dans l'énumération et le catalogue, mais aucun champ ne la porte avant l'étape 11A : toute configuration qui la déclare est refusée. **Règle provisoire** : `sequence` et `input_structure` donnés ensemble sont refusés (`ConfigurationError` nommée), à la construction comme dans `input_route()` et `to_dict()`, puisque la configuration reste modifiable. Le cas principal de la thèse, une substitution aza-β³ dans un peptide tiré d'un complexe, pourra demander une structure **et** une description des modifications : il sera conçu le moment venu, pas contourné.

### 5.3 `tools` — exécutables externes

- **Entrées** : nom de l'exécutable, arguments, motifs d'échec. **Sorties** : `ToolResult`.
- **Erreurs** : `ExternalToolError` (exécutable absent, code de retour non nul, motif d'échec dans la sortie).
- **Garantie** : la version est toujours enregistrée ; le code de retour seul ne suffit pas (tleap retourne 0 même en cas de paramètre manquant).

### 5.4 `residues` — bibliothèque sourcée

- **Entrées** : fichiers `residues/data/*.yaml`, chacun avec un champ `source`. **Sorties** : `ResidueLibrary`.
- **Erreurs** : `UnknownResidueError`, `UnknownTerminusError` ; depuis l'étape 2, `ReferenceDataError` (pKa manquant ou sans source, résidu ou extrémité non classé, fichier incohérent), `ChemistryError` (état qui n'appartient pas au groupe, état sur un site non ionisable, pH égal au pKa ou tautomère d'histidine sans état imposé), `UnsupportedFeatureError` (peptide cyclique ou modifié), `ConfigurationError` (pH hors de 0 à 14).
- **Étape 2** : `ionizable_groups.yaml` (groupes, états, charges formelles, pKa et sources, fenêtre d'alerte justifiée) et `residues.protonation` : `load_ionizable_groups`, `assign_protonation(peptide, ph) -> ProtonationResult`, `theoretical_net_charge(peptide, ph) -> float`. Chaque résidu standard et chaque extrémité est classé ionisable ou non : rien n'est supposé neutre faute d'être cité.
- **Étape 5 (M5.1)** : `hydrogens.yaml` (convention « noyau », longueurs X–H de reduce, règles du H amide, du NH3+ N-terminal et du NH2 terminal, retraits par état, refus d'Arg neutre) et `ccd_hydrogens.yaml` (table dérivée des CIF par `validation/ccd_hydrogens.py`, recomparée par un test). `residues.hydrogens` : `residue_roles(protonation)` et `expected_hydrogens(role)`, l'inventaire attendu des hydrogènes, avec leur porteur et leur règle de placement.
- **Étape 5 (M5.2.1)** : `backbone_geometry.yaml` (valeurs internes du squelette, tableau 18.3.2.3 d'Engh et Huber, éd. 2012 ; règles de construction ; conformations `extended` et `alpha_helix`) et `residues.backbone.load_backbone_geometry()`. Les valeurs de jonction ne sont pas recopiées : elles sont lues dans `structure_geometry.yaml`. `BackboneGeometry.carbonyl(classe)` refuse une colonne dont les trois angles du carbonyle ne font pas 360,0° (`ReferenceDataError`) ; `residue_class` ne classe que les vingt standards.
- **Ne fait jamais** : contenir des paramètres de champ de force (ceux-ci vivent dans `forcefields/data/`).

### 5.5 `checks` — contrôles qualité

- **Entrées** : la sortie d'une étape (`Peptide`, `Structure`, `ParameterSet`, `EngineFiles`). **Sorties** : `CheckResult` (`PASS`, `WARN`, `FAIL`, `NOT_VERIFIED`, et `NOT_APPLICABLE` posé par l'audit seul).
- **Trois issues, jamais confondues** (module 4, M4.1, arbitrage Q-M4-1 de Firas du 2 décembre 2026) : un contrôle **exécuté mais sans référence pour juger** rend `NOT_VERIFIED`, distinct de `WARN` (« à relire ») et jamais compté comme réussi ; un contrôle **non exécuté** reste `FAIL` dans `audit()`. `NOT_VERIFIED` n'arrête pas une étape (`run_stage` ne lève que sur `FAIL`) mais est inscrit au journal (`stage_completed`, clé `not_verified`). Son poids dépend du niveau demandé : voir la section 18.9.
- **Non applicable** (module 4, M4.2a) : `NOT_APPLICABLE` dit qu'un contrôle du catalogue ne s'applique pas à la voie d'entrée de la préparation. Il est distinct des quatre autres états, jamais compté comme réussi, et **seul `audit()` le pose**, à partir de la voie (argument obligatoire) et de `Control.routes` : il ne se déduit jamais d'un résultat absent. `run_stage` refuse comme un échec un contrôle d'étape qui le rendrait. Voir la section 18.9.
- **Contrôles qui lisent `io`** : `checks` n'a pas le droit d'importer `io`. Un contrôle qui lit un statut de `io` (par exemple `not_assessable`) vit donc dans `pipeline` et rend un `CheckResult` ordinaire : `pipeline/structure_checks.py`, `STRUCTURE_INPUT_CHECKS` pour `StructureInputStage` (arbitrage Q-M4-2, matrice de dépendances inchangée).
- **Règles** : un contrôle est une fonction pure, sans effet de bord ni appel externe ; il référence l'item de [04-checklist-qualite.md](04-checklist-qualite.md) qu'il couvre (`checklist_item`).
- **Ne fait jamais** : décider d'arrêter le pipeline (c'est `pipeline.run_stage` qui le fait) ni corriger ce qu'il constate.
- **Erreurs** : `UnsupportedFeatureError`, levée par `expected_from_peptide` quand l'inventaire attendu ne sait pas représenter une déclaration du peptide (cyclisation tête-queue, modification de chaîne latérale). Ce n'est pas un contrôle qui arrête le pipeline : c'est un inventaire qui refuse d'être construit faux (section 17.1).

### 5.6 `report` — journal et rapport

- **Entrées** : opérations (`Journal.record`), résultats de contrôles, `PrepConfig`, versions d'outils. **Sorties** : journal YAML, rapport de préparation, configuration rejouable.
- **Garantie** : un rapport contient tout ce qu'il faut pour refaire la préparation à l'identique.
- **Depuis M10.1** (section 7.19) : `report/preparation.py` écrit le rapport d'une préparation en deux fichiers, `rapport.yaml` (dont la section `1_configuration` se relit par `read_config_section`) et `rapport.md`, et y recopie la table versionnée `report/data/excluded_elements.yaml` des formes de ligne qui varient d'un passage à l'autre, avec leur motif. « À l'identique » veut dire : identique octet pour octet hors de ces formes ; `report` n'importe toujours ni `pipeline` ni `engines` (matrice de la section 3 inchangée), les sections lui sont données par `pipeline.preparation`.

### 5.7 `io` — lecture et écriture

- **Entrées** : texte (séquence), fichiers PDB, mmCIF, SMILES, MOL/SDF. **Sorties** : `Peptide`, `Structure` (et, pour le mode « structure personnalisée », un fragment chimique à définir à l'étape 11 du plan).
- **Erreurs** : `SequenceParseError` (dont les crochets mal formés, le mode de lecture inconnu et la minuscule en code à une lettre), `UnknownResidueError`, `UnknownTerminusError`, `UnsupportedFeatureError` (écriture d'une séquence qui perdrait une déclaration ou ne se relirait pas à l'identique ; structure non représentable dans le format demandé), `StructureError`, et ses sous-classes : `StructureFormatError` (fichier mal formé, format contredit, lecture incomplète, modèle non choisi) et `RetrievalError` (fichier ou URL refusés), de l'étape 3, puis `SelectionRefusedError` (sélection déclarée qui ne s'applique pas au fichier, étape B2, avec tous ses motifs dans `reasons`).
- **Mode de lecture déclaré au départ** (revue du module 1) : `parse_sequence(texte, notation=...)`, avec `SequenceNotation.ONE_LETTER` (code à une lettre, monolitère) ou `SequenceNotation.THREE_LETTER` (code à trois lettres, trilitère). Le paramètre n'a **pas de valeur par défaut**, ni dans l'API, ni dans la CLI (`--notation 1` ou `3`), ni dans `SequenceInputStage`, et `PrepConfig.sequence_notation` est une décision exigée par `missing_decisions()` dès qu'une séquence est donnée. Rien n'est deviné : `ALA` est le tripeptide Ala-Leu-Ala en code à une lettre, l'alanine seule en code à trois lettres. Le mode est inscrit dans `Peptide.metadata` (`SEQUENCE_NOTATION`) et au journal. Une minuscule en code à une lettre est refusée, parce qu'elle désigne d'ordinaire un acide aminé D (le `f` de `c(RGDfK)`), que la bibliothèque ne décrit pas encore. Ce choix explicite remplace la lecture devinée signalée par avertissement, introduite puis retirée pendant la même revue.
- **Conversion entre les deux codes** (revue du module 1) : `convert_sequence(texte, source, cible)` lit la séquence dans son code et la réécrit dans l'autre, à la manière du réglage `seq_view_format` de PyMOL (0 pour les codes à une lettre, 1 pour les noms à trois lettres, [PyMOL Wiki](https://wiki.pymol.org/index.php?title=Seq_view_format)). `format_sequence(peptide, code)` produit la forme canonique : résidus standards selon l'IUPAC (`R`, `Arg`), non standards entre crochets avec leur code de bibliothèque (`[AIB]`), extrémités sous leur forme usuelle (premier alias de `residues/data/termini.yaml`) ; une extrémité non déclarée le reste. Le texte produit est **relu et comparé** au peptide (inventaire attendu contre sortie, section 17.1), et toute différence lève `UnsupportedFeatureError` : une conversion qui changerait la molécule n'est jamais rendue. Une séquence écrite ne porte ni liaison hors squelette, ni modification, ni état de protonation : leur présence est refusée, pas omise.
- **Notation des non standards** (étape 1) : code de la bibliothèque entre crochets, dans les deux notations (`Ac-RG[Aib]S-NH2`, `Ac-Arg-Gly-[Aib]-Ser-NH2`), convention reprise de HELM (Zhang *et al.*, *J. Chem. Inf. Model.* 2012, 52, 2796–2806). La règle de lecture complète est dans la docstring de [`io/sequence.py`](../src/pepforge/io/sequence.py).
- **Structures (étape 3, module 3)** : deux modes d'importation, une seule lecture (demande de Firas, 27 novembre 2026). `read_structure(chemin, journal=..., model=..., fmt=...)` lit un fichier local ; `read_structure_url(url, journal=..., limits=...)` le télécharge sous contrôle (`https` seulement sauf `allow_http`, aucun identifiant dans l'URL, délai, taille plafonnée pendant la lecture, réponse autre que 200 ou HTML refusée, téléchargement tronqué refusé, gzip décompressé sous le même plafond), puis le lit de la même façon. Le journal reçoit la provenance (chemin ou URL, URL finale, date, taille, SHA-256), le format, le modèle et la version de gemmi.
- **Registre de formats** (`io/structure_formats.py`) : chaque format inscrit son lecteur et son écrivain (`READERS`, `WRITERS`), ses extensions et sa signature de contenu. L'extension, le contenu et le format demandé doivent concorder, sinon `StructureFormatError`. Ajouter un format ne touche que ce fichier.
- **Lecture stricte, inventaire attendu contre lecture produite** : PepForge relit lui-même chaque enregistrement d'atome du fichier brut (colonnes du PDB 3.3, table `_atom_site` du mmCIF) et compare la structure de gemmi à cet inventaire, atome par atome (identité et coordonnées). Raison : gemmi 0.7.5 lit `1x.104` comme `1,0` en PDB, `?` comme NaN en mmCIF, et remplit une occupation absente par 1,0 et un facteur B absent par 20,0 (constaté le 27 novembre 2026). Atome en double, modèle sans `ENDMDL`, `NUMMDL` contredit par le nombre de modèles : refus.
- **Modèles** : un fichier multi-modèles exige `model=` (`--model` en ligne de commande) ; le premier n'est jamais pris en silence.
- **Écriture** (`write_structure`) : le fichier écrit sur le disque est relu et comparé atome par atome, liaisons déclarées comprises, avant d'être placé à son chemin final. Ce que le PDB ne sait pas porter (plus de 99 999 atomes, chaîne de deux caractères, numéro hors de [−999, 9 999], liaison hydrogène déclarée) lève `UnsupportedFeatureError` au lieu d'être tronqué.
- **Inventaire** (`io/structure_inventory.py`) : `inventory(structure)` décrit sans modifier et liste les décisions à prendre. Les eaux (`HOH`, `DOD`) et les groupes terminaux (`ACE`, `NH2`, `NME`) viennent de `residues/data/structure_components.yaml`, sourcé sur le dictionnaire des composants chimiques de la wwPDB. Un saut de numérotation y est signalé, jamais pris pour une rupture.
- **Extraction d'un peptide** (`io/peptide_extraction.py`, revue de Firas du 27 novembre 2026) : `analyze_chain` produit toujours un **rapport d'extraction** (`ExtractionReport`) ; `extract_peptides(structure, chaîne, journal=..., decisions=...)` en tire le ou les `Peptide`, ou lève `ExtractionRefusedError`, qui porte le rapport ; `structure_to_peptide` en est la forme stricte (un seul peptide, aucune décision). Chaque **jonction** C(i)–N(i+1) reçoit les résidus, les atomes utilisés (avec leur conformation), la distance mesurée, une catégorie (`continuous`, `numbering_discontinuity`, `break_declared`, `break_undeclared`, `continuity_unmeasurable`) et la décision appliquée. La liaison est présente si la distance ne dépasse pas le seuil de `residues/data/structure_geometry.yaml` (1,8 Å, valeur par défaut de `PPBuilder` de Biopython 1.88, validée par Firas ; longueur de référence 1,336 Å, σ 0,023 Å, Engh et Huber 2001, Tableau 18.3.2.3, colonne Peptide), modifiable par `load_peptide_bond_criterion(valeur)`, la source devenant alors « valeur imposée ». Depuis l'étape A1, le seuil, imposé ou non, doit vérifier `référence < seuil ≤ CovalentCriteria.max_distance("C", "N")` (borne covalente de l'étape C, 1,92 Å avec les données actuelles, calculée et jamais recopiée), sinon `ReferenceDataError`. Chaque **composant** hors squelette est classé : `terminal_cap`, `modified_residue` (atomes N, CA, C, absent de la bibliothèque), `side_chain_modification` (relié à la chaîne, directement ou par d'autres composants, par une liaison covalente **déclarée**, comme un glycane sur Asn), `unbound_ligand` (avec sa plus courte distance à la chaîne, sans seuil), `ion`, `water`. Les résidus déclarés non observés sont placés aux extrémités (`unobserved_termini`) ou dans une rupture ; un résidu déclaré qui n'a pas de place est une contradiction, refusée. Les atomes déclarés non observés (`REMARK 470`, `pdbx_unobs_or_zero_occ_atoms`) et les atomes de squelette absents sont rapportés à part. **Strict par défaut** : rupture, continuité non mesurable, extrémité non observée, résidu modifié, modification de chaîne latérale, liaison non représentable sont refusés ; les décisions explicites sont `split` (ruptures) et `observed_segment` (extrémités non observées), journalisées avec le rapport. Rien n'est jamais reconnecté ni reconstruit. Ligands, ions et eaux sont exclus du peptide et listés, jamais intégrés à la séquence. Le bord d'un segment (`split` ou `observed_segment`) reçoit l'**extrémité non chimique** `unobserved` (`Terminus.chemical = False`, `termini.yaml`, décision de Firas du 27 novembre 2026) : elle n'a pas d'alias, n'est pas classée dans `ionizable_groups.yaml`, et la protonation comme l'écriture d'une séquence la refusent explicitement (`UnsupportedFeatureError`), au lieu de lui supposer une amine ou un acide. Un `OXT` ou un `H1` au bord d'un segment n'en fait pas une extrémité chimique. Un pont disulfure entre deux segments est refusé. Chaque peptide garde l'identifiant d'origine de chacune de ses positions (`Peptide.metadata["structure_residues"]`) : un saut ou un code d'insertion n'est jamais renuméroté. **Décisions par chaîne** (validation finale du 27 novembre 2026) : `ChainDecisions` associe à chaque chaîne ses propres `ExtractionDecisions` (forme YAML `{A: {breaks: split}}`) ; une chaîne absente du tableau reste stricte, une décision pour une chaîne non extraite, une catégorie ou une valeur inconnue est refusée (`ConfigurationError`), et `extract_chains` applique à chaque chaîne sa décision, sans propagation. Les atomes absents sont rapportés sans décision à cette étape : ils relèvent de l'étape 4, sauf `C` ou `N` d'une jonction, qui rendent la continuité non mesurable et donc refusée.
  *Historique, valeur qui n'est plus utilisée : du module 3 à l'étape A1, la longueur de référence était 1,329 Å (Engh et Huber 1991, Acta Crystallographica A47, 392-400). Elle a été remplacée le 28 novembre 2026 par 1,336 Å (arbitrage A0 de Firas), comme régression déclarée : un seuil imposé entre 1,329 et 1,336 Å, accepté auparavant, est désormais refusé.*
- **Écart avec le plan, justifié** : la mesure C–N appartenait au contrôle géométrique de l'étape 4. L'étape 3 n'en avance que ce que l'extraction exige (une distance par jonction), parce qu'une séquence lue à travers une rupture serait fausse. Les autres contrôles de l'étape 4 (atomes manquants comparés au dictionnaire, stéréochimie, chevauchements) y restent.
- **Liaisons covalentes et proximité (étape C, approuvée par Firas le 28 novembre 2026)** : deux natures d'information, jamais confondues. Une **liaison déclarée** (`Connection`) vient seulement du fichier : `SSBOND`, `LINK`, `struct_conn` et, désormais, `CONECT` du PDB, résolus par numéro de série **dans le modèle lu** et fusionnés avec les `LINK`/`SSBOND` qui désignent les mêmes atomes ; un `CONECT` non attribuable (numéro absent ou ambigu) est gardé dans `Structure.metadata["conect_unresolved"]` et fait refuser l'extraction, pas la lecture. Une **liaison possible** (`BondAssessment` de preuve `geometric`, `io/connectivity.py`) vient seulement de la géométrie et n'est **jamais** convertie en `Connection`. Le critère est sourcé dans `residues/data/covalent_geometry.yaml` (`load_covalent_criteria`) : `0,63 Å ≤ d ≤ r1 + r2 + 0,45 Å`, rayons de Cordero *et al.* 2008, tolérance et distance minimale d'Open Babel ; un élément sans rayon sourcé lève `ReferenceDataError`. Les métaux y sont listés à part : un contact métallique est rapporté (`undetermined`), jamais promu en liaison covalente, et l'ion reste un ion. Chaque liaison, déclarée ou possible, est rapportée dans `ExtractionReport.bonds` avec ses deux atomes (résidu, chaîne, atome, conformation), la distance mesurée, la distance limite, la source (`declared`, `geometric`, `undetermined`), le statut (`accepted`, `possible`, `incompatible`, `insufficient_data`, `not_assessed`) et un niveau de certitude (`confirmed`, `declared_unverified`, `contradicted`, `possible`, `overlap`, `undetermined`). La recherche couvre la chaîne, ses composants et **tous les résidus non polymères des autres chaînes** ; le rattachement se fait de proche en proche. Un composant relié par la seule géométrie est `possibly_bound`, refusé par défaut ; les décisions explicites, par chaîne, sont `components: {étiquette: exclude_as_unbound | remove_covalent}` et `contacts: {paire: not_bonded | disulfide}` (`disulfide` n'est admis que pour un contact SG–SG entre deux cystéines de la chaîne, et ajoute un pont au peptide). Une décision sans objet est refusée (`ConfigurationError`). Les composants écartés par décision sont inscrits dans `Peptide.metadata["structure_components_set_aside"]`, jamais supprimés en silence. Chaque composant relié reçoit un site de rattachement (`n_terminal`, `c_terminal`, `backbone_internal`, `side_chain`, `bridging`, `component_only`). Une liaison déclarée contredite par les coordonnées est refusée. Les refus de l'étape C s'ajoutent après ceux du module 3, dont l'ordre est conservé.
- **Références de la géométrie d'une jonction (étape A, section A1, arbitrage A0 de Firas du 28 novembre 2026)** : `residues/data/structure_geometry.yaml`, section `peptide_geometry`, chargée par `load_peptide_geometry` (`PeptideGeometryCriteria`, `GeometryReference`, `OmegaBounds`, dans `residues/structure_components.py`). Elle porte, chacun avec sa source : le seuil d'atypie (écart strictement supérieur à 4σ, MolProbity), les bornes inclusives de ω (cis si |ω| ≤ 30°, trans si |ω| ≥ 150°), la règle de classe (résidu i+1, qui porte N), les références d'Engh et Huber 2001 (Tableau 18.3.2.3) pour les classes générale, glycine et proline, cette dernière avec C–N–CA séparé trans et cis et jamais groupé, la table `GLY`/`PRO` → classe, et la liste des imides avec leur parent (`PRO` → `PRO`, `HYP` → `PRO`). Aucune valeur n'est donnée pour HYP, MSE, les N-méthylés ni les aza-β³ (non évaluables), ni pour C–N–CD (exclu tant que sa référence primaire n'est pas vérifiée). Le chargement refuse (`ReferenceDataError`) toute valeur ou source manquante, un écart type non positif, des bornes de ω incohérentes, une classe incomplète, une mesure inconnue, une convention autre que celles décidées, et toute classe attribuée à un composant non standard ; `imide_residues` est une liste d'entrées `{code, parent}` dont la cohérence est vérifiée (code wwPDB conforme, sans doublon, parent acide aminé standard lui-même déclaré imide, classe proline réservée aux imides déclarés, classe d'un imide standard donnant C–N–CA trans et cis). Toute extraction valide le seuil C–N contre le **même** objet `CovalentCriteria` que celui qu'elle utilise ensuite, y compris quand l'appelant fournit ses propres critères. A1 ne mesure aucune jonction : la mesure (`io/junction_geometry.py`), `Junction.geometry` et la décision `accept_geometry` relèvent de A2 et A3. Les seuils de distance ne sont pas répétés : seuil de 1,8 Å dans `peptide_bond`, recouvrement et borne covalente dans `covalent_geometry.yaml`.
- **Géométrie d'une jonction (étape A, section A2, proposition approuvée par Firas le 28 novembre 2026)** : `io/junction_geometry.py`, `assess_junction((résidu i, atomes), (résidu i+1, atomes), GeometryContext)` → `JunctionGeometry`. Le contexte (`GeometryContext`, `load_geometry_context`) regroupe des données déjà chargées par A1, l'étape C et le module 1 (`PeptideGeometryCriteria`, `PeptideBondCriterion`, `CovalentCriteria`, `StructureComponents`, `ResidueLibrary`) ; sa construction vérifie que les fenêtres ne se recouvrent pas (`min_distance < seuil du module 3 ≤ borne covalente C–N`, `0 < cis < trans ≤ 180`), sinon `ReferenceDataError`. Mesures : distance C(i)–N(i+1), angles CA(i)–C(i)–N(i+1), O(i)–C(i)–N(i+1), C(i)–N(i+1)–CA(i+1), et ω = CA(i)–C(i)–N(i+1)–CA(i+1) dans ]−180°, 180°], en `math` pur. **Zones de distance** : `overlap` (d < 0,63 Å), `candidate` (≤ 1,80 Å), `ambiguous_distance` (≤ 1,92 Å, borne calculée), `beyond_bond_window` ; hors de `candidate`, les valeurs brutes sont gardées à l'état `unclassified`, jamais classées, et A2 ne décide jamais d'une rupture. **Squelette** (`backbone_kind`) : α si le code est un acide aminé standard de la bibliothèque, ou s'il est déclaré dans `imide_residues` avec un parent standard (HYP → PRO) ; groupe terminal d'après `structure_components.yaml` ; sinon inconnu. Les noms d'atomes servent à trouver les atomes, jamais à prouver un squelette. Longueurs et angles ne sont jugés qu'entre deux standards (classe du résidu i+1, C–N–CA de la proline séparé trans et cis, non évaluable pour une jonction tordue ; une référence trans appliquée à une jonction non trans est signalée) ; ω est jugé si les deux squelettes α sont confirmés. Un cis donne `cis_non_imide` (standard non imide), `cis_imide` (PRO), `cis_imide_not_assessable` (imide dérivé déclaré) ou `cis_not_classified` (azote non classé, inatteignable aujourd'hui). **Résultat** : chaque combinaison compatible de conformations (`altlocs_compatible`, occupation nulle exclue par `occupancy_is_evidence`) est une `ConformationGeometry` avec ses valeurs, ses constatations (`Finding`) et son statut, choisi par `DECISION_TABLE` (`overlap`, `ambiguous_distance`, `beyond_bond_window`, `terminal_cap`, `atypical`, `cis_imide_not_assessable`, `cis_not_classified`, `insufficient_data`, `not_assessable`, `cis_imide`, `normal`) : une anomalie mesurable n'est jamais masquée par un manque. Des statuts différents entre conformations donnent `ambiguous_conformations`. `blocks_by_default` est vrai pour `ambiguous_conformations` ou dès qu'une constatation, dans n'importe quelle conformation, est bloquante. A2 seul n'appliquait ce résultat à aucune extraction ; c'est A3 qui le fait (point suivant). Côté étape C, `connectivity.py` expose `altlocs_compatible` (l'ancien `_compatible` en est un alias, même objet) et `occupancy_is_evidence`, utilisé par `assess_declared` à comportement identique ; `find_contacts` est inchangé.
- **Géométrie des jonctions dans l'extraction (étape A, section A3, proposition approuvée par Firas le 28 novembre 2026, arbitrages Q-A3-1 à Q-A3-7, E1 et E2)** : `_analyze` évalue chaque jonction consécutive du squelette avec `assess_junction`, ruptures et jonctions non mesurables comprises, dans un `GeometryContext` construit avec les **mêmes** objets que la continuité (`criterion`, `covalent`, `components`, `library`) et les références `load_peptide_geometry()` (paramètre facultatif `geometry` d'`analyze_chain`, `extract_peptides` et `extract_chains`). Chaque `Junction` porte trois informations distinctes (exigence E2) : `geometry` (le `JunctionGeometry` de A2, dont `geometry_status` est le statut initial, jamais modifié), `geometry_blocking` (`blocks_by_default`, conservé après une acceptation) et `geometry_decision` (`None` si la géométrie ne bloque pas, `reject`, ou `accept_geometry`) ; `Junction.decision` garde son sens de continuité (module 3). Une jonction bloquante refuse l'extraction, sauf décision explicite `ExtractionDecisions.junctions = {"A:LYS457–A:PRO458": "accept_geometry"}` (forme YAML `junctions:` ; CLI `--junction`, répétable), qui ne change ni le statut ni les constatations : une géométrie atypique reste atypique. `overlap` et `ambiguous_distance` ne sont **jamais** levables, cherchés dans chaque constatation de chaque conformation et non dans le seul statut agrégé (exigence E1, `NON_OVERRIDABLE_FINDINGS`) ; `split` ne contourne pas `ambiguous_distance` ; au-delà de la borne covalente (`beyond_bond_window`), la rupture reste décidée par le module 3. Un seuil C–N imposé n'est pas une acceptation géométrique (Q-A3-4). Une décision sans objet (jonction inconnue, non bloquante) ou interdite lève `ConfigurationError`. Les refus géométriques (`jonction A:X–A:Y : géométrie …`) s'ajoutent après ceux du module 3 et de l'étape C. Le rapport et le journal ajoutent `geometry`, `geometry_status`, `geometry_blocking`, `geometry_decision`, `junctions_by_geometry` et `geometry_accepted`, sans retirer ni renommer de clé ; `Peptide.metadata["structure_geometry_accepted"]` liste les seules jonctions du segment acceptées explicitement (`A:LYS457–A:PRO458=atypical/blocking/accept_geometry`) ; `pepforge inspect` affiche une section `géométrie_des_jonctions` à part, les lignes de continuité restant identiques. Q-A3-5 : `_measure` (module 3) ne mesure plus un atome d'occupation nulle (`occupancy_is_evidence`), qui n'est jamais une preuve de continuité ; l'étape C est inchangée. `not_assessable` reste visible et non bloquant ; son branchement sur `checks.levels.audit` est hors du périmètre de A3 (Q-A3-7). Les chaînes synthétiques des tests ont des jonctions trans idéales (`tests/ideal_backbone.py`, Q-A3-1).
- **Sélection dans une structure importée (étape B2, consignes de Firas du 1er décembre 2026)** : la lecture inscrit la **révision** déclarée par le fichier (`Structure.metadata["structure_revision"]`, et au journal) : dernière ligne de `_pdbx_audit_revision_history` en mmCIF (`5 (1.4, 2024-10-30)`), plus grand `REVDAT` en PDB (`5 (30-OCT-24)`, les deux formats ne numérotant pas les mêmes révisions), `undeclared` sinon ; une révision illisible est refusée. `declared_revision(fichier)` la lit sans choisir de modèle. Le **choix des conformations alternatives** vit dans un module à part, `io/altloc_selection.py` (`select_altlocs(structure, chaînes, altlocs, mixed_conformations, journal=...)` → `AltlocSelection`), sans toucher aux fichiers de l'étape A : seuls les altlocs des chaînes sélectionnées sont résolus, ceux des autres chaînes restent intacts ; chaque résidu à conformations alternatives reçoit l'étiquette de son choix par résidu ou par chaîne ; sont refusés avec tous leurs motifs (`SelectionRefusedError`) un résidu sans choix (« non résolu », tous nommés), une étiquette absente d'un résidu même par la forme par chaîne (aucun repli), deux résidus consécutifs d'étiquettes différentes sans déclaration dans `mixed_conformations` (mélange), une décision sans objet et la microhétérogénéité. Sur les atomes retenus, l'étiquette est effacée ; l'étiquette d'origine et l'occupation sont gardées dans `AltlocSelection.retained` et au journal ; une liaison déclarée pour une conformation écartée est retirée avec elle et listée. La sortie est vérifiée sans altloc ni atome en double dans les chaînes sélectionnées. Le choix est appliqué **avant** l'extraction, pour que la géométrie de l'étape A soit jugée sur la conformation retenue (Q-B4, changement du plan).
  **Changement de comportement P-2 (table B0)** : par l'étape B, une chaîne sélectionnée qui garde un altloc ouvert est refusée, même quand l'extraction directe l'accepte. Exemple : `capped_peptide`, chaîne A, dont ALA1 porte un CB en A (0,6) et en B (0,4), est acceptée par `extract_peptides` mais refusée par `StructureInputStage` sans choix pour A:ALA1. **Cause** : décision Q-B7 du cadrage, la propriété « conformations alternatives résolues » porte sur toute la sortie de la sélection, chaînes latérales comprises, et pas seulement sur les atomes que la géométrie juge. `extract_peptides` lui-même n'est pas modifié, et `pepforge inspect` sans option de sélection garde son comportement du module 3.
- **Ne fait jamais** : corriger silencieusement une structure lue. Toute correction est un `StructureModifier` de `build`, journalisé ; le choix d'une conformation alternative n'est pas une correction mais une décision de l'utilisateur, écrite dans `PrepConfig` et journalisée.

### 5.8 `build` — construction et correction 3D

- **Interfaces** : `StructureBuilder.build(peptide, journal) -> Structure` ; `StructureModifier.apply(structure, journal) -> Structure`.
- **Erreurs** : `StructureError`, `ChemistryError` ; depuis M5.2.1, `BuildRefusedError` (sous-classe d'`UnsupportedFeatureError`, refus nommé), `ConfigurationError` (conformation inconnue, protonation d'un autre peptide) et `ReferenceDataError` (donnée de construction absente ou incohérente). Toute erreur est journalisée `build_refused` avant d'être relevée.
- **Garanties** : structure d'entrée jamais modifiée sur place ; extrémités conservées ; chaque transformation journalisée.
- **Étape 5 (M5.1)** : `HydrogenPlacer(sites)`, un `StructureModifier` : les H des résidus du peptide sont retirés puis replacés d'après `expected_hydrogens`, insérés après les atomes lourds de leur résidu, numéros réattribués ; l'écart fichier / placés est rapporté par résidu et journalisé (`place_hydrogens`, `hydrogen_naming_convention`, `renumber_atoms`).
- **Étape 5 (M5.2.1)** : `PeptideBuilder(conformation, protonation)`, un `StructureBuilder` : squelette par coordonnées internes (longueur, angle, dièdre), sans optimisation ; chaînes latérales transportées du CCD idéal (repère CA, N, C) ; hydrogènes par `HydrogenPlacer`. Conformation nommée par l'appelant, jamais par défaut. Pro (M5.2.2) : cycle fermé par la méthode de Ho et al. 2005 au φ demandé, pucker UP ou DOWN déclaré par résidu (`proline_puckers`, `ConfigurationError` s'il manque), données dans `backbone_geometry.yaml` (`proline_ring`) ; sans fermeture, refus nommé « Pro : φ hors de la plage de fermeture du cycle » (forme étendue). CA–C–O avant Pro déduit de la planéité (`rules.carbonyl_ca_c_o_from_planarity`) : la garde de somme à 360,0° reste exécutée mais est satisfaite par construction, aucune borne sur la valeur déduite (point ouvert) ; « PLANAR » rapporté si |χ2| < `planar_chi2` (Ho p. 1012) ; C(i−1)–Cδ, lié par deux liaisons à travers N, hors de la garde de contact. Refus nommés par `BuildRefusedError(message, refusal)` avant tout fichier : Pro sans fermeture, au pucker introuvable ou N-terminal libre, pont disulfure, composant non standard, cyclisation, modification, extrémité non chimique, contact covalent possible entre résidus (garde de toutes les conformations, règle de construction provisoire, borne à sourcer : d ≤ r1 + r2 + tolérance de `covalent_geometry.yaml`, rayons tirés des copies ASE 3.30.0 et RDKit de Cordero et al. 2008, article à lire ; jamais un jugement de chevauchement). Une conformation inconnue est une `ConfigurationError` qui nomme la clé manquante, jamais une `KeyError`. Journal : `build_peptide` (conformation, sources, règles, écarts, trois paires les plus proches de leur borne) puis les entrées du placement des H, ou `build_refused` seul.
- **Étape 5R (M5R.1)** : `PeptideBuilder(..., rotamers=RotamerPolicy...)`, argument nommé **obligatoire**, sans défaut (Q-M5R-4, Q-M5R.0-2) : `RotamerPolicy.declared_rotamers({"LYS1": "mttt"})` (un rotamère par résidu à χ, `ConfigurationError` nommée si une déclaration manque, est en trop, porte sur Gly/Ala/Pro ou un nom inconnu), `RotamerPolicy.rule()` (de N vers C, rotamères par effectif décroissant ; le premier qui passe la garde inter-résidus avec H puis aucun chevauchement sérieux, jugé contre le résidu lui-même, les résidus déjà posés, et parmi les suivants le squelette, les groupes terminaux, tous les atomes des résidus sans rotamère et le CB (3e atome de χ1, sur l'axe, position indépendante des χ ; pas ses HB, qui suivent χ1) des résidus à rotamère, Q-M5R.0-3, Q-M5R.1-1 et arbitrage du 8 décembre 2026 ; sinon refus nommé `no_rotamer_without_overlap` qui nomme le résidu et chaque rotamère essayé avec sa première paire), `RotamerPolicy.ccd_ideal()` (χ du CCD idéal, résultats de l'étape 5). Bibliothèque Top8000 (Hintze et al. 2016), copie octet pour octet du commit `7b0c33d` dans `residues/data/rotamers_top8000/` (CC BY 4.0, SHA-256 contrôlés au chargement par `residues.rotamers.load_rotamer_library`, `ReferenceDataError` sinon), valeur centrale = colonne `chiN_mean` (Q-M5R.0-8), jamais ajustée (Q-M5R.0-5), atomes des χ de cctbx (`rotamers.yaml`). Seuls les χ changent : rotation rigide (`build.rotamers.SideChainRotor`), longueurs et angles du CCD idéal (Q-M5R-3) ; les H sont reposés par `HydrogenPlacer` et coïncident avec les H tournés (test). Garde de contact étendue aux H après leur pose (Q-M5R-5) : paires inter-résidus dont un atome est un H, à plus de `rules.hydrogen_guard_excluded_bonds` liaisons (2, `backbone_geometry.yaml`, « règle de construction (Q-M5R-5), sans source », topologie des noms), même borne ; libellé « règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), tolérance d'Open Babel (O'Boyle 2011) » (Q-M5R.0-6). `build.overlaps.OverlapJudge` construit la topologie une fois et juge des paires sur des positions données (`steric_overlaps` en dérive, résultats inchangés). Journal `build_peptide` : `rotamer_policy`, `rotamers` (choix et écartés), `hydrogen_guard` ; refus de la garde avec H : entrée `hydrogen_contact_guard`. Aucun rotamère n'est appliqué à une structure importée (Q-M5R-8).
- **Ne fait jamais** : utiliser une nomenclature de champ de force.

### 5.9 `forcefields` — adaptateurs de champ de force

- **Interface** : `ForceFieldAdapter` avec `name`, `supported_engines`, `compatible_water_models`, `parametrize(protonation: ProtonationResult) -> ParameterSet` (étape 6, Q-M6-4 de Firas : l'adaptateur **lit** les états du module 2, jamais n'en choisit ; `assert_forcefield_contract` exige une charge nette égale à celle du `ProtonationResult`, et échoue sur un adaptateur qui ignore la protonation).
- **Erreurs** : `MissingParameterError` dès qu'un résidu, un état ou une extrémité manque, chacun nommé avec le fichier lu, sans repli ; `ConfigurationError` pour un modèle d'eau non inscrit ; `ChemistryError` si la charge recalculée depuis les charges du champ de force diffère de celle du module 2 ; `UnsupportedFeatureError` pour une structure hors périmètre (pont, cyclisation, modification).
- **Données** : `forcefields/data/` (correspondances de noms de résidus, fichiers à charger), chacune avec sa source.
- **CHARMM36m** (`Charmm36mAdapter`, étape 6) : toppar `toppar_c36_feb26` versionné octet pour octet dans `forcefields/data/charmm36m/` (SHA-256 contrôlés au chargement, version figée pour la thèse) ; déclarations à la main `charmm36m.yaml` (clé PepForge → `RESI` ou `PRES`, ligne citée, décision) ; table dérivée `charmm36m_names.yaml`, produite par `validation/charmm_toppar.py` et recomparée par un test. Correspondance des noms d'atomes par la **connectivité** (isomorphisme CCD ↔ `RESI` + patches), jamais par la ressemblance des noms ; atomes équivalents de même type et charge : identité si même nom, sinon ordre des noms, convention sans effet sur l'énergie qui ne conserve pas pro-R/pro-S ; deux H d'un azote de charges différentes (Asn, Gln, `CT2`) : par la géométrie, relue des deux côtés. ACE, NH2 et NME (résidus distincts dans PepForge) vont aux atomes de `ACE`/`ACP`, `CT2` et `CT3` du résidu voisin ; la fusion se fait à l'étape 7. Patches toujours nommés, jamais le défaut `DEFA FIRS NTER LAST CTER`. NAMD seul ; eau : `charmm_modified_tip3p` seul. Pas de psfgen ni de fichier produit avant l'étape 7.
- **Ne fait jamais** : écrire un fichier moteur, inventer un paramètre, substituer `NME` à `NHE`.

### 5.10 `engines` — fichiers d'entrée par moteur

- **Interface** : `EngineWriter` avec `engine`, `write_topology(structure, parameters, outdir) -> EngineFiles`, `solvate(files, spec, system, outdir, journal) -> EngineFiles` (depuis M8.1, `system` est le `SolventSystem` construit par `build/solvation.py`). Une méthode `write_protocol` (minimisation, équilibration, production) sera ajoutée à l'étape 9 du plan.
- **Erreurs** : `MissingParameterError` si `parameters.missing` n'est pas vide ; `ConfigurationError` si le couple champ de force / moteur n'est pas pris en charge ; `ExternalToolError`.
- **Garantie** : charge nette et nombre d'atomes relus dans les fichiers produits.
- **NAMD (étape 7, M7.1)** : `NamdWriter(toolchain=None)` écrit les entrées de psfgen (`engines/psfgen.py` : `input.pdb` aux noms CHARMM, occupation `1.00`, copie du `.rtf` nommée par un chemin relatif, script `build.pgn` avec `first none`/`last none`, patches nommés, `regenerate angles dihedrals`, `writepsf x-plor`, jamais `guesscoord`). **Aucun outil externe n'est lancé sans `NamdToolchain`** (arbitrage de Firas, Q-M7.0-7) : sa construction est l'option ; elle déclare la plateforme et les chemins, et vérifie le SHA-256 figé (`engines/data/namd_tools.yaml`) avant tout lancement (`SKIPPED` nommé sinon). Le verdict de l'outil est classé par `classify_output` (catégories construites sur les erreurs provoquées de M7.0, puis `tool_crash` pour un code non nul ou un autre lancement impossible, `unexpected_warning` pour une ligne Warning/ERROR/FATAL hors liste ; outil absent ou non exécutable au lancement : `SKIPPED` nommé, arbitrage de Firas du 9 décembre 2026 sur T14) ; un `FAIL` lève `ExternalRunFailedError` (catégorie, code, ligne exacte, journal, fichiers conservés « non vérifiés »), sans correction, relance ni repli. Les contrôles de relecture (`engines/reread.py`, 15 contrôles) comparent le `.psf` et le `.pdb` produits à la topologie attendue (`forcefields/charmm_rtf.expected_topology`, depuis le seul `.rtf` et le `ParameterSet`) et s'appliquent à tout fichier produit ; `verify_psfgen_outputs` les expose pour des fichiers produits hors de PepForge. NAMD en point unique depuis M7.2a (section 7.16), minimisation à l'étape 9. Solvatation depuis M8.1 (section 7.17) : `NamdWriter.solvate` écrit les entrées de psfgen du système solvaté (`engines/namd_solvation.py`) et ne lance psfgen qu'avec l'option. Depuis M7.2b, `pipeline/topology_checks.py` (`TopologyStage`, `TOPOLOGY_CHECKS`) juge les huit `inventory.*` et les quatre `script.*` sur le `.psf` relu (section 7.15).
- **Ne fait jamais** : convertir implicitement depuis un autre moteur.

### 5.11 `pipeline` — orchestration

- **Interfaces** : `Stage[In, Out]` (`name`, `run(data, context) -> Out`), `StageContext`, `run_stage(stage, data, context, checks)` ; `JudgedOutput` (`stage_results`) : sortie dont chaque résultat doit être jugé par un contrôle passé à `run_stage` (M7.2a.1).
- **Rôle** : choisir les composants d'après `PrepConfig`, les enchaîner, appliquer les contrôles après chaque étape.
- **Étapes** : `SequenceInputStage` (étape 1, mode séquence), `ProtonationStage` (étape 2) et, depuis B2, `StructureInputStage` (étape 1, mode structure) : `PrepConfig.input_structure` (chemin ou URL, `retrieve_input_structure`) et `structure_selection` → `StructureInput` (structure sélectionnée, `AltlocSelection`, résultats d'extraction par chaîne, statut des jonctions avant la sélection). Ordre : bloc complet, SHA-256 du **contenu décompressé** (décision de Firas du 1er décembre 2026, comme le README des structures de référence et la table B0 ; `RetrievedFile.content_sha256`) : un même contenu recompressé autrement est accepté, l'empreinte des octets reçus d'un `.gz` n'est que journalisée (`received_sha256`), et un écart est refusé en disant si la révision a changé, est inchangée ou non déclarée, modèle déclaré (jamais le premier par défaut), révision, statut d'avant la sélection au journal, choix des altlocs, extraction existante avec les décisions par chaîne.
- **Étape 5 (M5.1)** : `HydrogenStage` (`HydrogenInput` : `StructureInput` et `ProtonationResult` du même peptide) → `HydrogenOutput`, contrôlée par `HYDROGEN_CHECKS` (`structure.hydrogens`). L'étape d'entrée tourne alors avec `STRUCTURE_INPUT_CHECKS_BEFORE_HYDROGENS`, pour que l'audit ne reçoive qu'un résultat de `structure.hydrogens`. Un seul peptide par préparation jusqu'à l'étape 12.
- **Ne fait jamais** : contenir de la chimie. Toute logique scientifique vit dans les modules des couches inférieures.

### 5.12 `cli` — interface en ligne de commande

- **Rôle** : traduire des arguments en appels à `pipeline` ou `io`, afficher les résultats, convertir `PepForgeError` en message lisible et code de sortie 1.
- **Commandes actuelles** : `pepforge parse --notation 1|3 SÉQUENCE` (analyse, affichage dans les deux codes) ; `pepforge convert --notation 1|3 SÉQUENCE` (réécriture dans l'autre code, seul le résultat sur la sortie standard, avertissements sur la sortie d'erreur) ; `pepforge config-template` ; `pepforge inspect` (structure, inventaire, extraction), avec, depuis B2, `--altloc CIBLE=ÉTIQUETTE` et `--mixed PAIRE` (qui exigent `--chain` et `--model` explicites), `--write-selection FICHIER` (écrit `input_structure` et le bloc `structure_selection` issus des options) et `--selection FICHIER` (applique un bloc, seul) : les deux voies passent par `StructureInputStage`, donc la CLI et le YAML donnent le même résultat (Q-B9). Sans `--notation`, `parse` et `convert` s'arrêtent sur un message qui dit quoi ajouter.

---

## 6. Flux du pipeline

### 6.1 Les trois modes d'entrée convergent

```mermaid
flowchart LR
    seq["Séquence<br/>Ac-RGDS-NH2"] -->|io.parse_sequence| pep[Peptide]
    pdb["PDB / mmCIF<br/>sortie de docking"] -->|io.read_structure| st0[Structure importée]
    smi["SMILES / MOL / SDF"] -->|io.read_fragment| frag[Fragment chimique]

    st0 -->|inventaire + correspondance| pep
    frag -->|forcefields : dérivation des paramètres| lib[(Bibliothèque locale<br/>de résidus)]
    lib -.-> pep

    pep -->|build.StructureBuilder| st1[Structure construite]
    st0 -->|build.StructureModifier<br/>nettoyage, atomes manquants, H| st1
```

Les trois modes aboutissent au même couple `Peptide` + `Structure`. Un fragment personnalisé n'entre pas directement dans la chaîne : il devient d'abord un résidu de la bibliothèque locale, avec ses paramètres et leur provenance, puis il est utilisé comme n'importe quel résidu.

### 6.2 Chaîne de préparation

```mermaid
flowchart TB
    cfg[/PrepConfig/] --> S1
    S1["1. Entrée<br/>io"] -->|Peptide ou Structure| C1{{contrôles 1}}
    C1 --> S2["2. Normalisation et protonation<br/>residues + build"]
    S2 -->|Peptide protoné| C2{{contrôles 2}}
    C2 --> S3["3. Construction ou correction 3D<br/>build"]
    S3 -->|Structure| C3{{contrôles 3}}
    C3 --> S4["4. Paramétrisation<br/>forcefields"]
    S4 -->|ParameterSet| C4{{contrôles 4}}
    C4 --> S5["5. Topologie dans le vide<br/>engines.write_topology"]
    S5 -->|EngineFiles| C5{{contrôles 5}}
    C5 --> S6["6. Solvatation, ions<br/>engines.solvate"]
    S6 -->|EngineFiles solvatés| C6{{contrôles 6}}
    C6 --> S7["7. Scripts de protocole<br/>engines.write_protocol"]
    S7 -->|EngineFiles + scripts| C7{{contrôles 7}}
    C7 --> S8["8. Rapport reproductible<br/>report"]
    C1 & C2 & C3 & C4 & C5 & C6 & C7 -. FAIL .-> STOP([QualityCheckError :<br/>arrêt + rapport partiel])
```

> **Écart avec l'ordre de la spécification (section 4 de [01-specification-fonctionnelle.md](01-specification-fonctionnelle.md))** : la construction 3D (étape 3 ici) précède la paramétrisation (étape 4). La structure est construite dans une nomenclature neutre, puis le champ de force est appliqué ; on peut ainsi changer de champ de force sans reconstruire. Le « choix du couple champ de force / moteur » de la spécification n'est pas une étape : il est fixé dans `PrepConfig` et vérifié avant le lancement (`require_complete()`).

> **Conversion entre moteurs** (ex. AMBER → GROMACS) : étape optionnelle 5 bis, distincte, avec ses propres contrôles (nombre d'atomes, charge nette, énergie en point unique comparés avant et après). Jamais implicite.

### 6.3 Exécution d'une étape

```mermaid
sequenceDiagram
    participant P as pipeline
    participant S as Stage
    participant J as Journal
    participant C as checks
    P->>S: run(data, context)
    S->>J: record(quoi, pourquoi, paramètres)
    S-->>P: sortie typée
    P->>C: run_checks(contrôles de l'étape, sortie)
    C-->>P: list[CheckResult]
    P->>J: record("stage_completed", avertissements)
    alt au moins un FAIL
        P-->>P: QualityCheckError (résultats conservés pour le rapport)
    else
        P-->>P: étape suivante
    end
```

### 6.4 Tableau des étapes

| # | Étape | Module | Entrée → sortie | Contrôles à la sortie (items de la checklist 04) |
|---|---|---|---|---|
| 1 | Entrée | `io` | texte ou fichier → `Peptide` / `Structure` | résidus reconnus, extrémités déclarées (sinon `WARN`), inventaire de la structure importée |
| 2 | Normalisation, protonation | `residues` (`build` n'intervient pas : aucune géométrie) | `Peptide` + pH → `ProtonationResult` (dont le `Peptide` protoné) | `PROTONATION_CHECKS` : états portés = états décidés, charge nette entière = somme des états, chaque pKa sourcé, état déduit = forme majoritaire ; `WARN` si \|pH − pKa\| < 1 ou si un état imposé est minoritaire |
| 3 | Construction / correction 3D | `build` | `Peptide` ou `Structure` → `Structure` | nombre de résidus, extrémités conservées, aucun atome manquant, hydrogènes présents, stéréochimie, conformations alternatives résolues |
| 4 | Paramétrisation | `forcefields` | `ProtonationResult` → `ParameterSet` | `missing` vide, provenance renseignée, modèle d'eau compatible, fragments obtenus par analogie signalés |
| 5 | Topologie | `engines` | `Structure` + `ParameterSet` → `EngineFiles` | charge nette relue = charge théorique, nombre d'atomes, résidus terminaux (`NHE` et non `NME` pour `-CO-NH2` en AMBER), aucun avertissement de l'outil |
| 6 | Solvatation | `engines` | `EngineFiles` + `SolvationSpec` → `EngineFiles` | système neutre, concentration en sel, marge de boîte, aucun chevauchement |
| 7 | Protocole | `engines` | `EngineFiles` + `ProtocolSpec` → `ProtocolFiles` (configurations, scripts de pilotage, manifeste) | configurations relues contre l'attendu, pas d'intégration cohérent avec les contraintes, électrostatique longue portée déclarée, répliques (niveau 0) ; point unique PME et minimisation (niveau 1) ; journaux, stabilité, pavage et marge de l'équilibration lancée hors de PepForge (niveau 2, section 7.18) |
| 8 | Rapport | `report` | tout ce qui précède → rapport + YAML rejouable | versions d'outils, journal complet, objectif de simulation consigné |

---

## 7. Vérification : revue, contrôles et tests

Chaque étape est vérifiée à quatre niveaux. Les trois premiers sont automatiques et tournent dans la CI à chaque PR ; le quatrième combine automatisation et relecture scientifique.

```mermaid
flowchart LR
    U["1. Tests unitaires<br/>une fonction, un cas"] --> K["2. Tests de contrat<br/>une implémentation respecte son Protocol"]
    K --> I["3. Tests d'intégration<br/>plusieurs étapes enchaînées"]
    I --> V["4. Validation scientifique<br/>peptides de référence, outils réels"]
    A["Test d'architecture<br/>matrice de dépendances"] -.-> U
```

### 7.1 Niveaux de tests

| Niveau | Ce qui est vérifié | Où | Quand il tourne |
|---|---|---|---|
| **Architecture** | Imports conformes à la matrice, pas de cycle, tout module déclaré | `tests/test_architecture.py` | à chaque PR (CI) |
| **Unitaire** | Une fonction : cas nominal, cas limites, erreurs attendues | `tests/test_<module>.py` | à chaque PR (CI) |
| **Contrat** | Une implémentation respecte son `Protocol` et les garanties de la section 5 | `tests/contracts.py` (fonctions réutilisables), appelées par les tests de chaque implémentation | à chaque PR (CI) |
| **Intégration** | Enchaînement d'étapes via `run_stage`, avec composants factices ou réels | `tests/integration/` | à chaque PR ; les tests nécessitant AmberTools, GROMACS ou NAMD sont marqués `@pytest.mark.external` et sautés si l'outil est absent |
| **Validation scientifique** | Résultats comparés à des valeurs de référence établies indépendamment (à la main ou par un outil publié) | `tests/reference/` + relecture | avant chaque version, et à chaque ajout de résidu, de champ de force ou de moteur |

Fonctions de contrat disponibles dans [`tests/contracts.py`](../tests/contracts.py) :

- `assert_forcefield_contract(adapter, peptides)` : `ParameterSet` complet, `missing` vide, provenance présente ;
- `assert_engine_writer_contract(writer, structure, tmp_path)` : refus d'un `ParameterSet` incomplet ;
- `assert_builder_contract(builder, peptide)` : structure produite, extrémités conservées, construction journalisée ;
- `assert_stage_contract(stage, data, tmp_path)` : l'étape a un nom et s'exécute avec un contexte.

`tests/contracts.py` est un module d'aide : pytest ne réécrit pas de lui-même ses `assert`, que l'interpréteur retire sous `python -O` ou `PYTHONOPTIMIZE`. Il est donc déclaré dans `tests/conftest.py` (`pytest.register_assert_rewrite("contracts")`, décision de Firas du 24 décembre 2026), pour que les fonctions de contrat vérifient encore sous `-O` ; un test le démontre dans un sous-processus où `PYTHONOPTIMIZE=1`. Hors ce test, la suite n'est jamais lancée sous `python -O` ni sous `PYTHONOPTIMIZE` ; la seule autre fois fut le relevé unique du 24 décembre 2026 demandé par Firas (suite entière sous `PYTHONOPTIMIZE=1 python -O`, 9 échecs, aucun dû à un `assert` de `src/`). La réécriture ne vaut que dans un lancement de pytest : `validation/module06_charmm36m.py` importe `contracts` directement, sans le crochet d'import de pytest, donc ses `assert` y disparaissent sous `-O` et `assert_forcefield_contract` passerait sans rien vérifier (constat de la revue n° 17, reproduit). Aucun script de validation n'est lancé sous `-O` ni sous `PYTHONOPTIMIZE`, et depuis la décision de Firas du 24 décembre 2026 (18 h 07 UTC) une **garde sur `__debug__` le refuse** : l'aide partagée `validation/assertion_guard.require_assertions(__file__)`, appelée en tête de chaque script de validation dont un verdict dépend d'une assertion, lève l'erreur nommée `AssertionsDisabledError` sans écrire aucun verdict. Huit scripts l'appellent : `etape_a_junctions.py`, `etape_b_selection.py`, `module03_mutations.py`, `module03_structures.py`, `module04_checks.py`, `module05r_rotamers.py` et `module10_prepare.py` pour leurs propres `assert` (type ou comptes, onze au total — le douzième `assert` nu de `validation/` est celui de `module05_pro_figure2a.py` ; sans celui de `module03_mutations.py`, un défaut non injecté serait compté détecté), `module06_charmm36m.py` pour les 26 `assert` des fonctions de contrat qu'il importe. `module05_pro_figure2a.py` est le seul script porteur d'une assertion laissé dehors, et la raison est écrite plutôt que la garde ajoutée : il n'écrit aucun verdict (mesure de l'écart à la figure 2A, texte et superposition, rend toujours 0). `tests/test_validation_assertion_guard.py` déclare ce périmètre et le fige : un script qui gagnerait une assertion sans appeler la garde, ou qui l'appellerait après ses constantes, fait échouer un test ; la dépendance est suivie jusqu'aux aides de `tests/` importées, transitivement (constat de la revue n° 18), les frères de `validation/` n'ayant pas besoin de l'être puisqu'un frère porteur d'une assertion appelle lui-même la garde. `src/pepforge` n'est pas touché (décision du même jour, 14 h 12 UTC).

### 7.2 Peptides de référence

Jeu commun à toutes les étapes de validation, enrichi au fil du plan. Les valeurs attendues sont établies indépendamment de PepForge et documentées avec leur source dans `tests/reference/` avant d'être utilisées.

| Peptide | Ce qu'il exerce |
|---|---|
| `Ac-RGDS-NH2` | extrémités acétylée et amidée (`NHE` en AMBER), charges opposées Arg / Asp |
| `H-RGDS-OH` | extrémités libres, charges terminales |
| `Ac-RGDS-NHMe` | N-méthylamide : vérifie que `NME` n'est pas confondu avec `NHE` |
| Peptide avec His | choix du tautomère et de l'état de protonation selon le pH |
| Peptide avec Cys–Cys | pont disulfure : déclaré dans `core` et inventorié depuis l'étape 1 ; sa présence dans le `.psf` se vérifie à l'étape 7 |
| `Ac-RGDS-NH2` avec une position substituée en aza-β³ | **cas d'usage central** : greffage, paramètres dérivés, torsion N–N (section 10) |
| Le même peptide substitué en chaque position | mode lot, comparaison entre positions |
| Peptide portant deux résidus aza-β³ **adjacents** | charges de jonction entre deux résidus dérivés (section 12.1) |
| Dipeptide, et peptide d'une centaine de résidus | les deux extrémités de la gamme 2 à 100 résidus (section 12.5) |
| Peptide portant un chélateur, avec et sans métal | volet radiomarquage (sections 11.2 et 11.4) |
| Peptides de la thèse (ciblant DCC, TrkC, UNC5) | à fournir par Firas |

### 7.3 Contrôles d'exécution

Les contrôles de `checks` ne sont pas des tests : ils tournent à chaque préparation réelle, sur les données de l'utilisateur. Un contrôle couvre un item de [04-checklist-qualite.md](04-checklist-qualite.md) et l'indique dans `checklist_item`. Objectif : que chaque item automatisable de la checklist ait son contrôle. Les items non automatisables (relecture de la convergence de l'équilibration, par exemple) apparaissent dans le rapport comme « à vérifier manuellement ».

### 7.4 Revue de chaque PR

Le modèle [`.github/pull_request_template.md`](../.github/pull_request_template.md) impose, pour chaque PR :

1. l'étape du plan concernée et ses critères d'acceptation, cochés un à un ;
2. les modules touchés et la confirmation que la matrice de dépendances n'a pas changé (ou la justification de son changement, reportée dans ce document) ;
3. les tests ajoutés à chaque niveau ;
4. la provenance de toute nouvelle donnée scientifique ;
5. la CI verte : `ruff`, `mypy --strict`, `pytest` sur Python 3.11, 3.12 et 3.13.

### 7.5 Défauts injectés de l'étape A

Pour savoir si les tests de l'étape A (A1 à A3 : données de géométrie, `io/junction_geometry.py`, intégration à l'extraction) détectent vraiment une erreur, on injecte des défauts un à un et on vérifie que les tests échouent. Cela a été fait aux étapes A4.1 à A4.4, qui n'ont modifié aucun module de `src/`.

**Fichiers**

| Fichier | Rôle |
|---|---|
| `validation/etape_a_mutations.py` | Exécuteur : campagne, `--check-only`, `--compare` |
| `validation/data/etape_a_mutants.yaml` | Catalogue manuel des défauts : 111 entrées, dont 108 exécutables et 3 équivalents justifiés |
| `validation/results/etape_a_mutations.yaml` | Résultats de référence R (Linux local) |
| `validation/results/etape_a_mutations_linux_ci.yaml` | Résultats L (Linux, CI) |
| `validation/results/etape_a_mutations_windows.yaml` | Résultats W (Windows, CI) |
| `validation/results/etape_a_mutations_comparaisons.md` | Sorties de `--compare` et synthèse R/L/W |
| `.github/workflows/etape-a-mutations.yml` | Workflow lancé à la main seulement (`workflow_dispatch`), sous Linux et Windows |

**Principe** (arbitrages Q-A4-1 à Q-A4-9 et Q-A42-1 à Q-A42-9 de Firas)

- Chaque défaut s'exécute dans une **copie isolée** de `src/`, `tests/` et `pyproject.toml`. Le dépôt réel n'est jamais écrit : l'empreinte SHA-256 de `src/` et `git status` sont relevés avant et après, et tout écart lève `IntegrityError`.
- Chaque défaut a ses **tests désignés d'avance** dans le catalogue, plus un sous-ensemble de fichiers de tests relancé quand aucun test désigné n'échoue.
- Seul fichier de données mutable : `structure_geometry.yaml` (`MUTABLE_DATA`).

**Huit issues**

| Issue | Sens |
|---|---|
| `killed` | Un test désigné échoue sur une assertion, ou sur un échec explicite de pytest. C'est la seule issue comptée comme une détection. |
| `killed_elsewhere` | Seul un test du sous-ensemble échoue ainsi. |
| `crashed` | Les seuls échecs sont d'autres exceptions, ou des arrêts par une garde du code. |
| `invalid` | Erreur d'import, de syntaxe ou de collecte, ou YAML muté illisible. |
| `timeout` | Le délai de 120 s par défaut est dépassé. |
| `survived` | Aucun échec. |
| `equivalent` | Défaut équivalent, avec une justification écrite. Jamais exécuté. |
| `not_evaluable` | Une ressource manque, par exemple le réseau. Jamais exécuté. |

Le bilan de la console ne compte au dénominateur que les défauts exécutés, par exemple « 108/108 exécutés (3 équivalents non exécutés) ». Tout défaut non tué est présenté à Firas sans correction automatique (Q-A4-9).

**Règle de garde**, approuvée par Firas (`67a0e48`)

- On remonte le traceback d'une assertion depuis la frame la plus interne, en ignorant les frames hors de la copie (pytest, dépendances). C'est la **première frame dans la copie** qui décide.
  - Dans `src/` : c'est une garde du code, et l'issue est `crashed`, avec le libellé « arrêté par une garde du code ».
  - Dans `tests/` : c'est une détection.
  - Aucune frame dans la copie : ce n'est jamais une détection.
- Le champ `guarded` nomme chaque test arrêté par une garde, même sur un défaut `killed`. F2-28 est le seul cas, validé par Firas.

**Dépendances tierces**

- Le champ `third_party` nomme tout échec dont le traceback traverse gemmi ou PyYAML.
- Limite : seules les frames Python sont visibles. Une exception levée dans le code compilé de gemmi n'apparaît que par la frame Python qui l'appelle.

**Comparaison** (`--compare A B`, étape A4.4, Q-A44-5)

- **Codes de sortie** :

  | Code | Sens |
  |---|---|
  | 0 | identiques |
  | 1 | écart bloquant : issue différente, défaut présent d'un seul côté, ou motif différent d'un défaut non exécuté |
  | 3 | écarts à présenter seulement : `failing`, `guarded`, `killed_elsewhere` ou `third_party` différents, à issue égale |
  | 2 | fichier illisible |

- Les durées, le commit et la plateforme ne sont jamais comparés. Une version différente est signalée.
- Les identifiants de tests sont normalisés avant d'être comparés :
  - le chemin prend le séparateur `/` ;
  - dans la partie paramétrée, les échappements de pytest sont décodés en une seule passe : `\\` est une barre oblique littérale, puis `\t`, `\n`, `\r`, `\xNN`, `\uNNNN` et `\UNNNNNNNN` ;
  - le texte est ensuite mis en forme NFC.

**Résultats de A4.4** (29 novembre 2026) : R, L et W donnent la même issue pour les 111 défauts (108 `killed`, 3 `equivalent`). La seule garde est F2-28, et il n'y a aucune traversée tierce. Le seul écart est la version de Python sous Windows (3.13.17), accepté par Firas.

**Cause connue d'une empreinte de `src/` différente : les fins de ligne CRLF sous Windows**

- Le checkout de GitHub sous Windows convertit les fins de ligne en CRLF, car `.gitattributes` ne fixe que `tests/data/** -text`.
- L'empreinte de `src/` relevée sous Windows (`c5497c7b…`) diffère donc de celle de Linux (`174202ab…`) pour un même commit. C'est la seule différence : extraire localement `src/` de `d76584a` avec `core.autocrlf=true` redonne exactement `c5497c7b…`.
- La comparaison qui compte est celle d'**avant contre après sur un même système**. Elle était identique sous Linux comme sous Windows.
- Élargir `.gitattributes` est une décision distincte, non prise.

### 7.6 Validation de l'étape A sur structures réelles

Les défauts injectés (section 7.5) montrent que les tests détectent une erreur. Ils ne disent pas si les statuts de A2, appliqués par l'extraction de A3, sont **les bons sur des structures réelles**. C'est l'objet de l'étape A5 (cadrage accepté par Firas le 1er décembre 2026), qui n'a modifié aucun module de `src/`. Bilan : [docs/bilans/etape-a-geometrie-jonctions.md](bilans/etape-a-geometrie-jonctions.md).

**Fichiers**

| Fichier | Rôle |
|---|---|
| `validation/etape_a_junctions.py` | Validation : chaque jonction de chaque modèle comparée à la table attendue |
| `validation/data/etape_a_junctions_expected.yaml` | Table attendue A5.0, approuvée par Firas le 1er décembre 2026 (11 h 06 UTC) avant tout code ; construite une fois depuis la mesure approuvée, jamais régénérée depuis le code |
| `validation/results/etape_a_junctions.yaml` | Résultats : provenance, compte par statut, chaque jonction non `normal` avec ses mesures, ses constatations et son caractère bloquant |
| `tests/data/structures/reference/{1ORC,1G1Z,1KV0,1NLS}.{cif,pdb}.gz` | Structures cis téléchargées de `files.rcsb.org` le 1er décembre 2026, `gzip -n -9` ; SHA-256 et révision dans le README |
| `tests/test_etape_a_reference_structures.py` | Tests hors réseau sur ces structures, non désignés dans le catalogue des défauts injectés |

**Principe**

- **Table écrite avant le code** (Q-A5-6) : mesure hors dépôt avec le code de `main`, relue contre la table de décision de A2, présentée et approuvée. Un écart entre la validation et la table arrête le travail : il est présenté, jamais corrigé en modifiant une attente.
- **Tous les modèles** (Q-A5-5) : chaque modèle de chaque fichier est évalué. L'extraction, elle, ne lit toujours qu'un modèle choisi explicitement.
- **Deux niveaux d'attente** : la table de données, jonction par jonction ; et des attentes recopiées à la main de la table approuvée dans le script (critère du modèle 1 : 9 jonctions bloquantes, 14 occurrences ; jonctions bloquantes de chaque modèle de 1AS5 et de 1G1Z ; jonctions nommées des entrées cis ; compte global par statut).
- **PDB contre mmCIF** (Q-A5-8) : identité stricte des jonctions, statuts, constatations et caractère bloquant ; tout écart de mesure non nul fait échouer le contrôle, pour être expliqué, au lieu d'être couvert par une tolérance.
- **Provenance** : fichiers de Biopython aux mêmes URL et empreintes que `validation/module03_structures.py` ; structures cis vérifiées par SHA-256 avant usage ; versions de Python, gemmi et Biopython, et commit, inscrits dans les résultats ; `src/` vérifié par `tree_digest` jusqu'à B1, puis, depuis le 1er décembre 2026 (décision de Firas), seuls les fichiers de l'étape A (`junction_geometry.py`, `peptide_extraction.py`, `connectivity.py`, `structure_components.py`, `structure_geometry.yaml`) par SHA-256 de chacun, pour que l'évolution d'un autre module ne fasse plus échouer la validation.

**Résultat** (1er décembre 2026, Python 3.13.18, gemmi 0.7.5) : 252 contrôles, aucun échec, 7 164 jonctions. Neuf défauts injectés dans la validation elle-même ont tous été détectés.

### 7.7 Validation de l'étape B (sélection dans une structure importée)

L'étape B3 vérifie que la sélection (`StructureInputStage`, section 5.11) donne, sur des fichiers réels, le résultat de la table B0 acceptée par Firas avant tout code. Elle ne modifie aucun module de `src/`. Bilan : [docs/bilans/etape-b-selection-structure.md](bilans/etape-b-selection-structure.md).

| Fichier | Rôle |
|---|---|
| `validation/etape_b_selection.py` | Chacun des 39 cas passe par `StructureInputStage` (ou par la configuration pour C-1 à C-4) et est comparé à la table |
| `validation/data/etape_b_selection_expected.yaml` | Transcription de B0, versionnée avant la première exécution ; colonne `source` (mesuré, règle, mesuré + règle) ; seules modifications : les trois écarts tranchés par Firas |
| `validation/results/etape_b_selection.yaml` | Résultats : provenance (versions, commit, SHA-256 de la table et des fichiers), contrôles, résultat de chaque cas |

**Principe**

- **Les refus « règle » sont obtenus, jamais recopiés** : le script ne contient aucun motif de refus attendu, seulement la table.
- **Cas `same_as`** : comparaison complète (issue, texte des refus sans le nom du fichier, statuts de toutes les jonctions, constatations, causes, distances, atomes et occupations retenus, statut d'avant la sélection). Seule exception, W-2 : neuf distances C–N impliquant un atome à altloc, nommées dans la table (`same_as_distances_excluded`), chacune vérifiée sur le fichier d'origine (décision de Firas, 1er décembre 2026).
- **Fichiers** : SHA-256 du contenu décompressé vérifié avant usage ; les `.gz` versionnés sont lus tels quels, 1AS5 est téléchargé (Biopython 1.88).

**Résultat** (1er décembre 2026, Python 3.13.18, gemmi 0.7.5) : 149 contrôles, aucun échec. Sur 15 défauts injectés dans `src/`, 13 sont détectés par la validation ; les deux autres (révision ignorée, décision sans objet ignorée), qu'aucun cas de B0 n'exerce, sont détectés par les tests unitaires.


### 7.8 Validation du module 4 (contrôles qualité)

M4.4 vérifie, sur des fichiers réels et synthétiques, que les contrôles du module 4 donnent le résultat de leur table attendue, transcrite avant la première exécution. Bilan : [docs/bilans/module-04-controles-qualite.md](bilans/module-04-controles-qualite.md).

| Fichier | Rôle |
|---|---|
| `validation/module04_checks.py` | Catalogue, 39 cas de B (`run_structure_input`), atomes lourds manquants et chiralité (fonctions du module 4 sur les résidus du rapport d'extraction du modèle 1), groupes terminaux, jonctions sans référence de 1G1Z selon le niveau, bout en bout sur `capped_l_peptide` jusqu'au verdict du niveau 0 |
| `validation/data/module04_checks_expected.yaml` | Table attendue ; colonne `source` (B0, M4.0 mesuré, M4.0 règle, cartes de Firas, A5, M4.2b, M4.3, M4.4) ; empreinte de la table B0 vérifiée (fins de ligne normalisées) |
| `validation/results/module04_checks.yaml` | Résultats : provenance (versions, commit, SHA-256 de la table), contrôles, contrôles sautés, résultat de chaque cas |

**Principe**

- **Résultats obtenus, jamais recopiés** : chaque statut vient du code de PepForge ; la table ne fait que l'attendre.
- **1AS5 seul par le réseau** (Q-M44-3) : s'il est indisponible, chaque contrôle qui en dépend est **sauté et nommé** dans les résultats, jamais compté réussi, et le code de sortie vaut 3 (0 : tout exécuté et réussi ; 1 : un échec).
- **Chaînes refusées par l'extraction** (HYP de 1G1Z et de 1AS5, extrémités non observées) : jugées par les fonctions pures sur les résidus du rapport d'extraction ; le contrôle de bout en bout de HYP reste un critère de l'étape qui étendra la bibliothèque.

**Résultat** (3 décembre 2026, Python 3.13.18, gemmi 0.7.5) : 248 contrôles, aucun échec ; hors réseau, 240 et 6 sautés nommés. Défauts injectés : 30 sur 30 détectés (20 dans `src/`, par les tests, dont 15 aussi par la validation ; 10 dans la table, par la validation).

### 7.9 Hydrogènes (module 5, M5.1)

- **Inventaire attendu** : la table de M5.0, comptée à la main (12 peptides de référence, `capped_l_peptide`, Ac-GGG-NHMe), est rejouée par `expected_hydrogens` sur la sortie réelle du module 2.
- **Géométrie relue** : chaque règle (bissectrice, NH3+ tétraédrique, NH2 terminal, miroir du NH2+ de Pro, direction du CCD à la longueur « noyau ») est mesurée sur la structure produite par des fonctions de test indépendantes du code.
- **Données** : `ccd_hydrogens.yaml` régénérée et recomparée ; valeurs de `hydrogens.yaml` épinglées à leur source par un test.
- **Défauts injectés** (copie isolée, `mutants_m51.py` hors dépôt) : 41 sur 41 tués par une assertion d'un test désigné (16 dans les données, 25 dans `src/`).
- **Sources des longueurs** : chaque longueur X–H porte dans les données, depuis M5.3 (Q-M5.3-8), la source Williams 2018, tableau I, colonne noyau (manuscrit accepté p. 59), lu, avec la provenance d'origine « code de reduce (StdResH.cpp, dist_nuclear, SHA-256) » et la ligne du plan de reduce ; noms H1, H2, H3 du NH3+ N-terminal cités aux lignes 119 à 121 du même fichier.

---

### 7.10 Constructeur 3D (module 5, M5.2.1)

- **Table attendue** : la table de M5.2.0 (13 peptides, deux conformations) est écrite en clair dans `tests/test_peptide_builder.py` : comptes d'atomes, longueurs, angles, φ, ψ, ω, χ du CCD, chiralité, H amide anti à O(i−1), relus sur la structure produite par des fonctions de test indépendantes du code.
- **Bout en bout** : la structure construite est écrite (PDB, mmCIF), relue par l'étape d'entrée puis `HydrogenStage` : inventaire attendu contre fichier produit.
- **Refus** : chaque refus nommé a son test, avec son identifiant stable.
- **Données** : chaque valeur de `backbone_geometry.yaml` est épinglée à sa source ; un fichier mal formé est refusé (tests paramétrés).

### 7.11 Validation et bilan de l'étape 5 (module 5, M5.4)

`validation/module05_builder.py` construit les 28 cas de référence (13 peptides × 2 conformations, Ac-GPG-NH2 en hélice UP et DOWN), les relit en PDB et en mmCIF par l'étape d'entrée puis `HydrogenStage`, et compare statuts, comptes et chevauchements à `validation/data/module05_overlaps_expected.yaml` (calcul indépendant). Critère de clôture (décision de Firas, Q-M5.4-1) : rempli sur les 22 cas construits ; 6 cas refusés par covalent_contact_possible, non construits, donc non jugés. Bilan : [docs/bilans/module-05-construction-3d.md](bilans/module-05-construction-3d.md).

M5.3b (corrections R2 à R7) : le refus `covalent_contact_possible` porte `overlaps_computed` et `overlaps_error` (contrat de `BuildRefusedError`, conservés au pickle) ; le journal de la construction reçoit une entrée `diagnostic_hydrogenation` ; sur une topologie incomplète, `steric_overlaps` ne juge aucune paire et rend les problèmes (atomes ou sites en cause), avant toute lecture de rayon.

M5R.1 (étape 5R) : `validation/module05_builder.py` tourne en `ccd_ideal` ; garde-fou de Firas (Q-M5R.0-7) « identique à module05_builder.yaml, sauf Ac-EEEE-NH2 étendu », vérifié par `tests/test_rotamers.py` contre la copie de main (`validation/results/module05_builder_before_5R.yaml`), seule substitution déclarée : le libellé de la garde (Q-M5R.0-6). `validation/module05r_rotamers.py` construit les 28 cas en forme `rule` contre `validation/data/module05r_rotamers_expected.yaml`, transcrite de la table indépendante de M5R.0 : rotamères retenus et écartés (paires et valeurs au centième), χ mesurés, verdict de `clashes_intrachain` sur les fichiers PDB et mmCIF relus, refus nommés.

### 7.12 Table CHARMM36m (étape 6, M6.1)

`validation/charmm_toppar.py` contrôle les SHA-256 du toppar, relit chaque ligne citée par `charmm36m.yaml`, puis dérive `charmm36m_names.yaml` : isomorphisme CCD ↔ `RESI` (+ patch d'état) pour chaque couple (résidu, état), puis pour chaque extrémité sur **chaque** résidu auquel elle s'applique (la correspondance doit être la même partout, sinon arrêt), et vérifie que la charge recalculée depuis le `.rtf` égale la somme des charges formelles du module 2. Les décisions géométriques (Asn, Gln, `CT2`) sont relues côté CCD (coordonnées idéales, ou règle `amide_cap` de `hydrogens.yaml`) et côté CHARMM (ligne IC et commentaire cités). Des H équivalents de charges différentes sans décision géométrique arrêtent le script. `tests/test_charmm36m.py` régénère la table et la recompare au fichier versionné.

### 7.13 Validation de l'étape 6 (M6.2)

`validation/module06_charmm36m.py` rejoue les peptides de référence de `tests/reference/charges.yaml` contre `validation/data/module06_charmm36m_expected.yaml`, table transcrite avant le script et acceptée par Firas le 7 décembre 2026. Chaque cas est protoné par le module 2 puis paramétré par l'adaptateur ; la charge attendue est celle calculée à la main, recoupée par une somme des charges relue dans le `.rtf` par un lecteur propre au script (ni l'adaptateur ni la table dérivée). Un refus attendu est jugé sur le type exact de l'exception, l'étape qui le lève et les fragments de son message, et n'est jamais compté comme un peptide paramétré. Résultats dans `validation/results/module06_charmm36m.yaml` ; code 0 si tout passe, 1 sinon (écart à présenter, jamais corrigé en changeant une attente).

### 7.14 Topologie NAMD par psfgen (étape 7, M7.1)

`validation/module07_psfgen.py` rejoue les 12 peptides de M7.0 (11 de l'étape 6 en hélice, Ac-GGG-NHMe étendu : conformation déclarée par cas, Q-M7.0-9) contre `validation/data/module07_psfgen_expected.yaml`, table calculée à partir du seul `.rtf` par un générateur hors dépôt qui n'importe rien de PepForge : atomes par résidu, charge (décimales exactes), termes CMAP, nombres et empreintes SHA-256 des liaisons, angles, dièdres et impropres. Option désactivée (défaut) : la topologie attendue de PepForge et les entrées de psfgen sont jugées, le passage psfgen est rapporté **sauté** avec sa raison (code 3, jamais un réussi). Avec `--psfgen CHEMIN` : psfgen figé lancé, relecture de PepForge conforme, et `.psf` relu par un lecteur propre au script contre la table (code 0). Les tests `external` (psfgen réel, chemin dans `PEPFORGE_PSFGEN`) sont exclus par défaut et ne tournent qu'avec `pytest --run-external` (`tests/conftest.py`) ; `tests/test_engines_namd.py` juge chaque contrôle de relecture et chaque catégorie de `FAIL` sur les fichiers et journaux réels de M7.0 (`tests/data/engines/m7_0/`, SHA-256 contrôlés). Quand `PEPFORGE_PSFGEN` est déclaré, un outil `SKIPPED` fait **échouer** les tests `external` au lieu de les sauter (défaut Y01, arbitrage de Firas du 9 décembre 2026). Équivalences acceptées par Firas, avec limitation écrite : F06 (dièdre à premier et dernier atome identiques, équivalent pour les 20 standards seulement, à revoir à l'étape 11) et T07 (catégorie appliquée à l'autre outil, équivalent sur les relevés de M7.0).

### 7.15 Contrôles `inventory.*` et `script.*` sur le `.psf` relu (étape 7, M7.2b)

Arbitrage de Firas du 10 décembre 2026 (Q-M7.2b.0-1 à 9, [document M7.2b](etape-07/m7.2b/M7.2b-inventaire-script.md)). Peptide libre dans le vide, **un seul segment** : un second segment ou l'objectif complexe donnent `UnsupportedFeatureError` « un seul segment peptidique avant l'étape 12 (complexe) ».

- **Relecture** (`engines/psf_inventory.py`, `readback`) : résidus numérotés consécutivement depuis 1, lignes `REMARKS patch`, atomes et charge par résidu, charge nette, atomes et atomes lourds (élément par la masse, `element_from_mass` de `charmm36m.yaml`), liaisons C(i)–N(i+1), ponts S–S, termes CMAP, groupe de chaque extrémité et couverture des paramètres. Aucun jugement ; format inattendu = `StructureFormatError` « psf_format : … ».
- **Paramètres** (`forcefields/charmm_prm.py`, `read_prm`) : chaque terme est classé « exact », « joker seulement » ou « absent », cherché dans les deux sens sauf le CMAP (ordre du `.psf` seulement : lu à rebours, il échange φ et ψ ; règle stricte sans source lue) ; un type sans ligne `NONBONDED` est absent. La convention de recherche par joker n'étant écrite ni dans l'en-tête ni dans les commentaires du toppar versionné, elle est citée « convention CHARMM, source à lire » (Q5) ; l'entrée effectivement retenue par NAMD n'est pas jugée avant M7.2a. Types à colonnes 1-4 et paires `NBFIX` applicables : relevés en notes, sans verdict (Q6).
- **Groupes terminaux** : décrits par éléments et liaisons lourdes ; seules les ancres `N`/`CA` et `C`/`CA` sont nommées ; le même algorithme de coupure s'applique au graphe du CCD (face attendue) et à celui du `.psf` (face produite).
- **Position des extrémités** (Q3, carte de Firas du 10 décembre 2026, 10 h 55 UTC) : `GroupAssignment.site` porte `N`/`C`, pas une position ; la position est lue sur la ligne `REMARKS patch` du `.psf` et doit être le premier résidu (N) ou le dernier (C), sinon `TerminusPositionError`, jamais une attribution par défaut. La charge nette est aussi comparée **par résidu** (`CHARGE_TOLERANCE`) ; NTER/NNEU et CTER/PCTE ne se distinguent que par cette charge (limitation, Q4).
- **Douze contrôles** (`judge_topology`) : les `inventory.*` par `checks.inventory.compare`, les `script.*` contre la face attendue de M4.3 ; deux sources indépendantes, et le rapport énonce une fois qu'« un même défaut peut faire échouer plusieurs contrôles » (Q1). `CT2` : « dernier résidu sans CMAP (CT2, toppar figé) » en note.
- **Non exécuté** (Q2) : sans option psfgen ni fichiers déclarés (`DeclaredFiles`), les douze contrôles sont `FAIL` « non exécuté : option psfgen désactivée, aucun .psf produit ni déclaré », jamais `NOT_VERIFIED` : **le niveau 0 n'est pas atteint**. `run_stage` lève alors `QualityCheckError` ; les résultats restent dans le contexte pour l'audit. Fichiers déclarés et `NamdToolchain` ensemble : `ConfigurationError` ; les fichiers déclarés passent d'abord par les contrôles de relecture de M7.1 (échec = `ExternalRunFailedError`, catégorie `reread`).
- **Validation** : `validation/module07_inventory.py` compare PepForge à `validation/data/module07_inventory_expected.yaml` (transcrite hors dépôt depuis la table de M7.2b.0, sans import de PepForge) sur les 12 `.psf` de M7.0, désormais tous versionnés dans `tests/data/engines/m7_0/peptides/` (SHA-256 identiques aux relevés, Q8).

### 7.16 Énergie en point unique de NAMD (étape 7, M7.2a)

Arbitrages de Firas des 10 et 15 décembre 2026 ([document M7.2a](etape-07/m7.2a/M7.2a-namd-point-unique.md)). Peptide libre **dans le vide**, contrôle et non simulation.

- **Configuration** (`engines/namd_single_point.py`, réglages et sources dans `engines/data/namd_single_point.yaml`, table acceptée par Firas) : écrite par `NamdWriter.write_topology` à chaque passage, option désactivée comprise, avec la copie du `.prm` dont le SHA-256 est comparé à la valeur figée du toppar (`forcefields.charmm36m.frozen_file_sha256`) ; chaque réglage précédé de sa source ; limitations écrites en tête (électrostatique coupée sans PME, quatre peptides plus étendus que la coupure, `fshift` à déterminer, `temperature 0`) ; jamais `1-4scaling` ; sorties de NAMD dans `namd_point_unique/`, SHA-256 rapportés.
- **Lancement** (`NamdWriter.single_point`, `run_single_point`) : `namd3 +p1 point_unique.namd`, une fois, seulement avec `NamdToolchain` et après un `.psf` relu conforme ; verdict classé par `classify_output` (catégories de M7.0, rejouées en M7.2a.0).
- **Lecture du journal** (`read_namd_log`) : comptes du bloc « STRUCTURE SUMMARY » seul (le bloc « SUMMARY OF PARAMETERS », imprimé avant, compte les entrées du `.prm`), `TOTAL CHARGE`, une seule ligne `ENERGY:` au pas 0 ; bloc ou ligne absents = `StructureFormatError` nommée.
- **Verdict** (`pipeline/single_point_checks.py`) : six comptes égaux à la topologie attendue du `.rtf`, `TOTAL CHARGE` à `CHARGE_TOLERANCE` de la charge relue sur le `.psf`, colonnes finies ; aucune borne sur une énergie ; non exécuté = `FAIL` « non exécuté : … », jamais `NOT_VERIFIED` ; un `FAIL` `missing_parameters` de NAMD fait aussi échouer `script.missing_parameters`. `TopologyStage` ne lance NAMD et ne juge `energy.single_point` que si le niveau 1 est demandé (`stage_checks(level)`). **Garde de `run_stage`** (arbitrage de Firas du 15 décembre 2026) : une sortie qui porte ses résultats (`JudgedOutput.stage_results`, ainsi `TopologyOutput`) doit les voir tous jugés par les contrôles passés à `run_stage`, sinon `ConfigurationError` avant tout enregistrement ; au niveau 1, `energy.single_point` est donc jugé ou rendu par l'audit « demandé mais non exécuté », jamais produit puis perdu. `Control.required_option` : `energy.single_point` demande l'option psfgen et NAMD (`NAMD_OPTION`) ; `unavailable(..., enabled_options=...)` l'annonce tant qu'elle n'est pas active, et l'audit la nomme dans le `FAIL` « demandé mais non exécuté ».
- **Validation** : `validation/module07_namd.py` contre `validation/data/module07_namd_expected.yaml` ; test V `external` contre les scripts écrits à la main (`tests/reference/test_v_m7_2a/`).

### 7.17 Solvatation du peptide libre (étape 8, M8.1)

Décisions de Firas du 16 décembre 2026 (cadrage Q-M8-1 à 12, M8.0 Q-M8.0-1 à 15 ; [document M8.1](etape-08/m8.1/M8.1-solvatation.md)). Peptide libre seul (complexe : étape 12), aucun lancement de NAMD (étape 9).

- **Spécification** : douze champs de `SolvationSpec` sans défaut (`missing_decisions()`) ; valeurs vérifiées par `pipeline/solvation_checks.read_settings`, jamais complétées ; cube seul (`UnsupportedFeatureError` sinon), neutralisation obligatoire (`SolvationRefusedError` `not_neutralized`).
- **Données** : `residues/data/solvation.yaml` (règles et sources), `residues/data/water_boxes.yaml` (boîte déclarée : SHA-256, décimales, côté, pavage avec source, limitations) ; **le fichier de la boîte n'est jamais versionné** : désigné par son chemin, refusé si son SHA-256 diffère (`io/water_box.py`, `WaterBoxError`). Fichiers dérivés de `toppar_water_ions.str` dans `forcefields/data/charmm36m_derived/` (`forcefields/charmm_water_ions.py`, recomparés par `validation/charmm_water_ions.py`).
- **Construction** (`build/solvation.py` → `core/solvent.SolventSystem`) : cube = étendue + 2 × marge, centré sur la boîte englobante ; garde côté > 2 × `pairlistdist` ; eaux par découpage direct ou **pavage déclaré** (motif reconstruit à l'exécution, période et motif lus avec leur source, tolérances déduites des décimales du fichier, refus si la reconstruction ne les redonne pas) ; ordre canonique ; retrait par la règle de M5.3 (lecture V2), images comprises ; nombre d'ions par V_cellule − V_soluté ; ions par tirage à graine déclarée, distances minimales, refus nommé sinon.
- **Écriture** (`engines/namd_solvation.py`) : segments d'eau ≤ 9 999 eaux, segments d'ions nommés par leur RESI, `.psf` EXT refusé ; limites dans `engines/data/namd_solvation.yaml`. Exception NAMD des deux lignes de l'eau TIP3 (`engines/namd_water_exception.py`, section 17.3), prête pour l'étape 9.
- **Contrôles** : sept `solvation.*` au niveau 0, jugés par `SolvationStage` sur le système relu ; sans `.psf` du soluté, sans boîte ou sans option psfgen, `FAIL` « non exécuté », jamais `NOT_VERIFIED`.
- **Validation** : `validation/module08_solvation.py` (12 cas, découpage direct et pavage, test V pavage = découpage octet pour octet) contre `validation/data/module08_solvation_expected.yaml` ; code 3 sans psfgen ni boîte.

### 7.18 Protocole NAMD du peptide libre (étape 9, M9.1, M9.2 et M9.3.1)

Décisions de Firas du 21 décembre 2026 (cadrage de l'étape 9, Q-M9-1 à 18 ; présentation M9.0, Q-M9-19 à 30 ; [document M9.1](etape-09/m9.1/M9.1-protocole.md)). Peptide libre seul (complexe : étape 12).

- **Partage des rôles** (Q-M9-1 (A)) : PepForge lance le point unique PME et la minimisation ; il **écrit** les configurations d'équilibration et de production et les scripts qui les lancent, et **juge** leurs sorties (`pepforge check-run`, `pepforge analyse-equilibration`). Production d'étude jamais écrite tant que `nbxmod 5` n'est pas recoupé (Q-M9-16) ; un `ProtocolSpec` de `purpose: test` l'écrit avec l'en-tête TEST.
- **Données** : `ProtocolSpec` (`config`, valeurs d'étude, toutes `{value, source}`) et `engines/data/namd_protocol.yaml` (réglages du moteur avec leur page du guide ou leur arbitrage, règles de construction de Firas, motifs relevés). Depuis M9.3.3 ([document](etape-09/m9.3/M9.3.3-valeurs-et-lacunes.md), consigne de Firas du 23 décembre 2026), les valeurs des phases d'installation (`temperature 0` du point unique et de la minimisation, `run 0` du point unique) sont lues dans sa section `setup_phases` : chaque mot-clé de `SETUP_KEYWORDS` y est exigé au chargement, une fois, avec sa valeur et sa source, aucun autre n'est admis. `PMEInterpOrder` sans valeur = aucune configuration (Q-M9-25). Mots-clés jamais écrits : `margin` (marge relue sur « Info: MARGIN », Q-M9-23), `reassignFreq` (Q-M9-19 (a) : le chauffage est le tirage des vitesses), `1-4scaling`.
- **Écriture** (`engines/namd_protocol.py`, `write_protocol`) : copies du `.psf`, du `.pdb`, du `.prm` du toppar (SHA-256 figé contrôlé) et des paramètres de l'eau ; une configuration par phase (`point_unique`, `minimisation`, puis par réplique `nvt_rK`, `npt_rK`, `production_rK`), chaque mot-clé précédé de sa source ; une graine par réplique et par phase (Q-M9-20), une graine des phases d'installation écrite dans le point unique et la minimisation (`setup_seed`, Q-M9-31 : aucune configuration ne dépend de l'horloge) ; `FFTWEstimate yes` (guide p. 59, Q-M9-33) ; scripts `lancer.sh` et `lancer.ps1` (ASCII, CRLF) qui lancent chaque phase puis `pepforge check-run` et s'arrêtent au premier échec ; manifeste `protocole.yaml` (SHA-256, valeurs, sources, phases, mots-clés, pavage).
- **Contrôles** (`pipeline/protocol_checks.py`, `ProtocolStage`) : niveau 0, quatre `protocol.*` sur les fichiers relus, l'attendu étant **recalculé** depuis le `ProtocolSpec` et la table, jamais relu dans le manifeste contrôlé ; niveau 1, `energy.single_point_pme` (point unique PME du système solvaté, distinct de `energy.single_point` dans le vide) et `energy.minimization` (règle de Firas, Q-M9-26) lancés à `+p1` ; niveau 2, `dynamics.run_logs`, `equilibration.stability`, `equilibration.tiling_erased`, `equilibration.box_margin`, option « sorties d'équilibration déclarées ». Lecture des journaux (`engines/namd_log.py`) : lignes « Info: N pairlist warnings » et « Info: Pairlistdist is too small » comptées à part, sans verdict (Q-M9-21 (c), Q-M9-32 (a)), valeurs écrites relues (Q-M9-28) ; trajectoires (`engines/namd_trajectory.py`, DCD et XST en Python pur).
- **Validation** : `validation/module09_protocol.py` (12 cas solvatés en pavage, `protocol.*`, point unique ordres 4 et 6 contre la table M9.1 octet pour octet et sans tolérance, minimisation de 10 000 pas jugée par la règle) contre `validation/data/module09_protocol_expected_m91.yaml` (table de M9.0 gardée comme archive, `module09_protocol_expected.yaml`, plus comparée : relevée sans `FFTWEstimate`, 11 valeurs diffèrent d'une unité du dernier chiffre) ; code 3 sans psfgen, boîte ou NAMD.
- **M9.3.1** (arbitrages de Firas du 22 décembre 2026, cadrage M9.3 Q-M9.3-1 à 15 et retour sur M9.3.0 Q-M9.3.0-1 à 3, [document M9.3.1](etape-09/m9.3/M9.3.1-geometrie-et-corrections.md)) :
  - `geometry.after_minimization` (`pipeline/geometry_checks.py`), **niveau 2**, option psfgen et NAMD, jugé par `ProtocolStage` après la minimisation qu'il lance : signe du volume orienté des centres R/S du CCD versionné, classe cis/trans de ω entre résidus et des groupes terminaux, déplacement maximal et RMSD des atomes lourds sans superposition ni verdict. Les atomes des dièdres viennent de `engines/data/amide_bonds.yaml` (`engines/amide_bonds.py` : 14 patches, lignes du `.rtf` versionné relues par un test, frontière cis/trans relue dans `amide_cis.yaml`) ; les patches, des lignes « REMARKS patch » du `.psf`. `engines` ne dépend toujours que de ses modules permis : le dièdre y est recalculé avec la convention de `build.rotamers.dihedral`, que `engines` ne peut pas importer.
  - Lecture du `.coor` « namdbin » (`engines/namd_trajectory.py`, `read_namdbin` : boutisme déduit du compte, guide p. 26 et 28) ; coordonnées et cellules non finies refusées à la lecture du `.dcd` et du `.coor`.
  - Borne du pas avec `rigidBonds all` dans `namd_protocol.yaml` (`check_bounds`, guide p. 88) ; scripts : `pepforge analyse-equilibration` après la NPT de chaque réplique, arrêt sur échec ; table de la méthode des blocs à côté de la règle de stabilité, sans verdict ; `equilibration.box_margin` par un calcul exact plus rapide, égal à l'égalité des flottants à la fonction de M9.1 gardée comme référence dans les tests (`tests/box_margin_reference.py`), la condition de signe de l'arrêt du balayage restant dans le code (équivalence de C11 et C12 « argumentée, non démontrée », décision de Firas du 22 décembre 2026) ; `dynamics.short_stability` renvoyé à l'étape 11.
  - Validation : `validation/module09_protocol.py` au niveau 2 ; côté entrée contre `validation/data/module09_geometry_expected.yaml` (table M9.3.0 sans ses valeurs de sortie), côté sortie contre l'oracle versionné `validation/geometry_oracle.py` (sans import de PepForge) relancé sur le `.coor` du même passage, la minimisation n'étant pas reproductible d'un lancement à l'autre.
- **Bilan** (M9.3.2, [bilan de l'étape 9](bilans/etape-09-protocole-namd.md)) : pour un peptide libre, niveau 1 atteignable depuis M9.3.1 (`energy.single_point`, `energy.single_point_pme` et `energy.minimization`, option psfgen et NAMD, niveaux cumulatifs), montré atteint nulle part : aucun test ni aucune validation ne calcule son verdict, et l'enchaînement de toutes les étapes sur une même préparation est l'objet de l'étape 10 ; niveau 2 non atteignable avant les étapes 11 (`dynamics.short_stability`, Q-M9.3-15 (a)) et 11D (`geometry.vs_quantum_fragment`). Pour un complexe, aucun niveau n'est atteignable avant l'étape 12 : `structure.clashes_interface` (niveau 0, complexe seul) y reste indisponible.

### 7.19 Préparation complète, rapport et relance (étape 10, M10.1 et M10.2)

Arbitrages de Firas du 23 décembre 2026 (cadrage de l'étape 10, Q-M10-1 à 9 ; présentation M10.0, Q-M10.0-1 à 6, document `M10.0-presentation.md`, hors dépôt). Voie **séquence** et **peptide libre** seuls : la voie structure 3D (Q-M10-1 (a)) et le complexe sont refusés par une erreur nommée, la substitution aza-β³ est l'étape 11C.

- **Enchaînement** (`pipeline/preparation.py`, `run_preparation`) : séquence, protonation, construction 3D, adaptateur CHARMM36m, topologie NAMD, solvatation NAMD, protocole NAMD. Six de ces sept étapes passent par `run_stage` avec leurs contrôles ; l'adaptateur CHARMM36m est appelé directement (`Charmm36mAdapter.parametrize`), parce qu'il n'a pas de contrôle propre : ses refus sont des erreurs nommées (`MissingParameterError`, `UnsupportedFeatureError`, `ChemistryError` sur la charge), et ce qu'il produit est jugé sur le `.psf` relu par les contrôles `inventory.*` et `script.*` de la topologie. La section 4 du rapport compte donc six étapes, et l'adaptateur figure dans le journal et, s'il échoue, dans la section « échec ». Les outils (psfgen, NAMD, plateforme) et la boîte d'eau viennent de la ligne de commande, jamais du YAML (Q-M10-3 (a)) : `PreparationTools.toolchain()` exige les trois ensemble. Un `PepForgeError` n'est pas relancé : l'enchaînement s'arrête, le rapport nomme l'étape, le type et le message (Q-M10-5 (a)) — l'étape qui échoue n'est jamais la « dernière étape terminée », qui nomme la précédente ou « aucune » —, et `PreparationResult.succeeded` dit si la préparation est allée au bout ; toute autre exception (défaut de PepForge) est nommée dans le rapport partiel, puis remonte telle quelle avec sa trace (revue de code n° 4), et si ce rapport partiel ne s'écrit pas, son erreur est attachée à celle de l'étape (note et contexte), jamais mise à sa place (revue n° 5). Après une étape réussie, un rapport qui ne s'écrit pas est tenté une seconde fois, qui nomme l'échec (étape « rapport après l'étape « … » ») et arrête la préparation ; si la seconde échoue aussi, rien sur le disque ne le dit et `ReportWriteError` est levée (revues n° 7 et 9). Les notes et la section que produit une étape sont versées au rapport dans l'étape elle-même, si bien qu'aucun rapport ne s'écrit hors de cette garde (revue n° 8), et dès que l'étape a produit sa sortie, avant que `run_stage` juge ses contrôles (`_RecordedStage`, revue n° 13) : une topologie, une solvatation ou un protocole dont un contrôle échoue a déjà écrit ses fichiers, et le rapport partiel décrit le système placé (section 7, jamais « non exécuté ») et garde leurs notes sans verdict (section 9), dont « psfgen non lancé (option désactivée) : fichiers non vérifiés » ; l'étape reste en échec, jamais « terminée ». Une solvatation qui ne s'exécute pas (boîte ou soluté absent) rend les fichiers reçus de la topologie, notes comprises, suivis de sa cause : seules les notes qu'elle ajoute sont versées, jamais deux fois celles de la topologie (`_added_notes`, revue n° 14). Quatre gardes nommées remplacent les `assert` ajoutés par M10.1 (décision de Firas du 24 décembre 2026, point 3 : règle 5, et un `assert` disparaît sous `python -O`) : séquence absente derrière le contrôle de la voie (`SEQUENCE_REQUIRED`), audit sans voie ou sans objectif (`AUDIT_IMPOSSIBLE`), conformation et politique de rotamères absentes derrière le contrôle des décisions (`CONFORMATION_ABSENT`, `ROTAMERS_ABSENT`), chacune une `ConfigurationError` avec son message. Le dossier de travail doit être neuf ou vide (`ConfigurationError` sinon, comme pour un dossier impossible à examiner ou à créer, revue n° 8) : l'inventaire des fichiers produits compte tout ce qu'il contient. Le moteur, le champ de force et le modèle d'eau de la configuration sont lus et comparés à ce que déclarent l'écrivain et l'adaptateur enchaînés (`NamdWriter.engine`, `Charmm36mAdapter.name`, `supported_engines`, `compatible_water_models`) : tout autre est refusé avant la première étape par `UnsupportedFeatureError` qui le nomme, jamais préparé avec NAMD et CHARMM36m sous un autre nom (revue de code de M10.1).
- **Étape de construction** (`pipeline/build_checks.py`, `BuildStage`, Q-M10.0-1 (a)) : avant M10.1, aucune étape ne produisait les cinq contrôles `structure.*` applicables en voie séquence, que l'audit rendait tous « demandé mais non exécuté » — **le niveau 0 n'était atteint par aucune préparation** (relevé de M10.0, section 4). `BuildStage` lit ses décisions dans le bloc `build` de la configuration, jamais ne les choisit (`ConfigurationError` nommant la clé manquante), construit le peptide et fait juger `structure.missing_heavy_atoms`, `structure.terminal_caps`, `structure.chirality`, `structure.hydrogens` et `structure.clashes_intrachain`. Aucun contrôle n'est réécrit : ce sont les mêmes fonctions et les mêmes données versionnées ; seule la façon d'obtenir leur sujet change. `structure.terminal_caps` passe par le cœur commun aux deux voies (`judge_peptide_ends`, extrait de `pipeline/structure_checks.py`) avec `declaration_from_name=False` : en voie séquence la déclaration des extrémités vient du `Peptide`, jamais du nom du résidu ; `declaration_from_name=True` reste réservé à la voie structure 3D, où le **nom** du résidu est la déclaration (Q-M42b-2). Le choix est un argument nommé **sans valeur par défaut**, dans `judge_peptide_ends` comme dans `judge_cap` : chaque appelant dit d'où vient la déclaration (consigne de Firas du 23 décembre 2026, point 1, figée par un test de signature et par deux tests où le nom du groupe construit et le `Peptide` divergent, le contrôle suivant le `Peptide`). La jonction entre un groupe terminal et le squelette est **mesurée** sur les coordonnées construites par le même code que l'extraction (`io/peptide_extraction.junction_between`), jamais supposée. Limitation de la proline (décisions de Firas du 24 décembre 2026, 13 h 29 et 14 h 12 UTC) : aucun peptide portant une proline ne va aujourd'hui au bout de la construction 3D en voie séquence ; en forme étendue le refus de fermeture du cycle l'arrête avant tout pucker (φ = 180°, Ho et al. 2005) ; en hélice α ce sont les chevauchements attendus de M5.3 qui l'arrêtent (ψ(i−1) en région α devant Pro, MacArthur et Thornton 1991, p. 401, fig. 5) ; une proline comme premier résidu d'une extrémité N libre a son propre refus de M5.2.2, quelle que soit la conformation. Le rapport partiel porte le refus nommé, sans trace Python. La cause est le constructeur à conformation unique (une seule conformation nommée pour tout le peptide : la proline reçoit le φ de la forme, le résidu qui la précède son ψ), pas une lacune de paramètre. L'étape qui lèvera ce point est une question ouverte, non décidée (section « Critères en attente d'une étape » du plan). Relevé hors dépôt du 24 décembre 2026 (60 préparations portant une proline, aucune au-delà de la construction 3D) : en hélice α, la construction s'arrête aussi sur le refus `no_rotamer_without_overlap` du résidu qui précède la proline (11 des 19 autres résidus standards en position 1 d'Ac-XPG-NH2) et, la proline plus loin dans l'hélice, sur la garde `covalent_contact_possible` (O(i−4), et O(i−3) pour Ac-AAAAPAAAA-NH2, contre les H de Cδ : Ac-GGGGP-NH2, Ac-AAAAPAAAA-NH2).
- **Portée des verdicts** (consigne de Firas du 23 décembre 2026, points 2 et 3) : le rapport écrit, à côté du statut, ce qu'un verdict a réellement jugé (`pipeline.preparation.verdict_scope`, clé `portée` des sections 4 et 5). Un `PASS` de `structure.terminal_caps` qui ne juge aucun groupe (deux extrémités libres, cas 9 `H-CG-OH`) est écrit « aucun groupe terminal à juger », jamais comme un simple `PASS` ; `structure.chirality` dit le nombre de centres jugés (conformes et inversés) et que la borne de planéité reste à déterminer. Les comptes viennent de deux clés que les contrôles calculent (`groupes_jugés`, `centres_jugés`, ajoutées aux détails sans changer ni verdict ni message), jamais du texte d'un message ; un résultat qui ne les porte pas (contrôle « demandé mais non exécuté ») n'a pas de portée écrite. Aucun statut n'est changé.
- **Décisions et notes** (`config.py`) : `BuildSpec` (conformation, politique de rotamères, rotamères déclarés, puckers de proline) sans valeur par défaut, dans `PrepConfig.build` (Q-M10-2 (a)) ; `missing_decisions()` les réclame sauf en voie structure 3D. Un rotamère déclaré sous une autre politique que `declared` est refusé, à la lecture du YAML comme par l'étape (garde de `RotamerPolicy`), jamais ignoré. `missing_notes()` (Q-M10-7 (a), Q-M10.0-6 (a)) réclame une note de `PrepConfig.notes` pour chaque décision **prise** qu'aucune source versionnée ne justifie : le pH, chaque état de protonation imposé, les décisions de construction (puckers et rotamères déclarés compris, choix par résidu), et les quatre valeurs de solvatation sans source. Une note ne vaut jamais source : les distances minimales de placement des ions restent « règle provisoire, à sourcer » dans le rapport, note ou pas. Le bloc `notes` d'un YAML doit être un dictionnaire de textes, et une note vide, nulle ou blanche manque (revue de code n° 3). Limitation de l'histidine (décision de Firas du 24 décembre 2026, 18 h 07 UTC) : aucun peptide portant une histidine neutre ne se prépare sans un état de protonation imposé ; le refus est correct, mais il n'est annoncé qu'à l'étape de protonation et non par `missing_decisions()`. Départager les deux tautomères au pH serait l'invention qu'interdit P6, donc le refus reste tel quel ; ce qui est en cause est le moment où l'exigence est dite, aujourd'hui écrite dans la seule docstring du champ `protonation`, si bien que la liste de contrôle d'avant lancement passe. **Où va la détection avant lancement : décision de Firas du 25 décembre 2026 (08 h 35 UTC)** — dans le **pipeline**, et non dans `config.py` (qui doit rester une feuille, et dont la seule configuration ne permet pas de calculer ce qui manque, puisque cela dépend de la séquence et du pH) ni dans chaque client (ce serait la règle du pKa écrite une fois par client, donc de la logique scientifique dans l'interface, interdite par la section 21). Forme retenue, **pas encore écrite** (aucun code en M10.1, travail porté en critère de l'étape 16 du plan) : `PrepConfig.missing_decisions()` inchangé, contrôle structurel des champs ; la part chimique est une **fonction publique nommée du pipeline**, documentée comme le contrôle d'avant lancement que tout client appelle, jamais noyée dans `run_preparation`, que `run_preparation` appelle lui-même avant la première étape pour qu'aucun client ne puisse la sauter ; elle réutilise la logique de protonation du module 2, qui sait déjà ce que le pKa ne départage pas, et ne nomme aucun résidu en dur : elle rend tout résidu dont l'état n'est pas départagé au pH retenu, l'histidine neutre n'étant que le cas d'aujourd'hui (règle 3). La matrice de dépendances ne change pas : `pipeline` lit déjà `residues` et `core`. Une valeur simple d'un YAML (texte, nombre, entier, booléen) est contrôlée contre l'annotation de son champ dès la lecture (`_check_scalar_types`, revues n° 4 et 6) : `sequence: 1234` ou `solvation.margin_angstrom: "12"` sont refusés par leur nom, un booléen n'est jamais lu comme un nombre, et le domaine des valeurs reste jugé par l'étape qui s'en sert.
- **Rapport** (`report/preparation.py`, Q-M10.0-5 (a)) : `rapport.yaml` (rejouable) et `rapport.md` (lisible), écrits **après chaque étape**, donc présents même quand la préparation s'arrête. Dix sections : configuration, voie et objectif, journal, contrôles par étape, audit et verdict de chaque niveau, outils et matériel, solvatation, contrôles de dernier recours, à vérifier à la main, fichiers produits. `read_config_section` relit la configuration du rapport (ou un fichier de configuration ordinaire) : `pepforge prepare rapport.yaml` rejoue la même préparation (règle 8) ; un fichier illisible, mal formé ou dont le contenu n'est pas de l'UTF-8 est refusé par `ConfigurationError` qui le nomme, jamais par une trace Python ni relu dans un autre encodage (revue de code n° 3). Chaque écriture rend les deux textes, les écrit entiers dans des fichiers `.partiel`, puis les substitue aux précédents : une écriture interrompue ne tronque jamais le rapport (revue n° 7) ; les `.partiel` sont retirés, un retrait qui échoue ne masque jamais l'erreur d'origine (revue n° 9), et un `.partiel` resté n'est jamais compté comme fichier produit (revue n° 8). Section 6 : la tête et l'état du dépôt ne sont relevés que depuis les sources de PepForge elles-mêmes, suivies par git (`<racine>/src/pepforge/…`, fichier `OWN_SOURCE` suivi) : un paquet installé, ou des sources copiées dans un dossier ignoré d'un autre dépôt, donnent « non relevé », jamais la tête du dépôt qui les contient (revue n° 11) ; l'état (`git status`) exclut le dossier de travail, et lui seul, son chemin lu tel quel et compté depuis la racine du dépôt git (`--show-toplevel`, magie `:(top,literal,exclude)`, revues n° 6, 7 et 9) ; un fichier déclaré (outil, boîte d'eau) absent, qui n'est pas un fichier ou illisible est écrit avec sa raison à la place de son SHA-256, et l'étape qui s'en sert échoue ensuite par son nom (revues n° 3 et 4). Section 7 : les règles de construction de la solvatation, recopiées du fichier versionné relu (SHA-256, chaque règle avec le texte de sa décision ou de sa source, lignes de commentaire ; revue n° 3).
- **Éléments variables** (Q-M10-4 (a)) : deux passages d'une même configuration n'écrivent pas des fichiers identiques, et la table versionnée `report/data/excluded_elements.yaml` dit lesquels, par forme de ligne et avec son motif (durées et mémoire, répartition de charge, chemin du dossier de travail, horodatages écrits par PepForge). Elle est recopiée dans chaque rapport. Tout ce qui n'y figure pas est une différence à expliquer : la validation la traite comme un écart.
- **Verdict brut et verdict retenu** (Q-M10.0-4 (a)) : le journal garde le verdict brut de chaque lancement de NAMD, tel que l'outil l'a rendu (la ligne TIP3 rend le point unique PME et la minimisation `FAIL unexpected_warning`), avec une mention qui renvoie au contrôle qui le juge (`pipeline.stage.raw_verdict_mention` : contrôle, issue brute, renvoi) ; le rapport présente, pour chaque lancement, le verdict brut, le verdict **retenu** (statut du contrôle nommé par la mention, jamais déduit du texte du verdict) et l'exception versionnée appliquée, lue dans les détails du contrôle ; un lancement dont le contrôle n'a rendu aucun résultat est écrit « non jugé ». Chaque exception appliquée figure aussi parmi les points à vérifier à la main.
- **Graine du point unique dans le vide** (reprise du périmètre de l'étape X1, Q-M10.0-3 (a)) : `engines/data/namd_single_point.yaml` déclare `seed 7` avec sa source, pour qu'aucune configuration écrite par PepForge ne dépende de l'horloge (règle de Q-M9-31) ; `seed` rejoint `single_point_settings_excluded` de `namd_protocol.yaml`, le protocole écrivant ses propres graines. Relevé avant et après : « Info: RANDOM NUMBER SEED » passe de deux valeurs d'horloge à 7, les colonnes ENERGY sont identiques (temperature 0 et run 0 : aucune vitesse tirée).
- **Commande** (`cli/main.py`) : `pepforge prepare <configuration ou rapport> --workdir … [--psfgen … --namd3 … --platform … --water-box …]` ; sans les options, la préparation s'arrête à la topologie avec « non exécuté : option psfgen désactivée », et le rapport partiel est écrit. Un refus nommé (`PepForgeError`, dont `ReportWriteError`) s'écrit « Erreur : … » suivi des notes de l'erreur, sans trace ; toute autre exception est un défaut et garde sa trace (revue de code n° 9).
- **Validation** : `validation/module10_prepare.py` (deux cas de référence, deux passages chacun — le second depuis le seul `rapport.yaml` du premier) contre `validation/data/module10_prepare_expected.yaml` ; code 3 sans psfgen, NAMD ou boîte d'eau. Tout ce qu'elle compare est lu dans le `rapport.yaml` **relu sur le disque**, et les comptes de l'audit aux niveaux 0 et 1 sont comparés à la projection de M10.0, écrite avant le code et jamais régénérée (`validation/data/module10_levels_projection.yaml`) : un niveau atteint ne s'affirme que d'après l'audit relu, et un écart à la projection fait échouer la validation, en relevé comme en comparaison (consigne de Firas du 23 décembre 2026, point 4). Ces verdicts portent sur **deux** cas, pas sur les douze des étapes X1 à 9.
- **Bilan** (M10.2, [bilan de l'étape 10](bilans/etape-10-preparation-complete.md)) : statut **TERMINÉ MAIS NON VALIDÉ**, retenu par Firas le 25 décembre 2026 (section 9 du bilan), 15 limitations ; les sept critères du plan sont cochés, mais le test V (courte simulation relue par Firas) n'a pas eu lieu, les verdicts portent sur deux cas et non sur les douze, et ni un peptide portant une proline ni un peptide portant une histidine neutre sans état imposé ne se prépare aujourd'hui en voie séquence. Aucun cas n'est déclaré prêt pour une dynamique moléculaire.

### 7.20 Fragment chimique et template de résidu (étape 11A, M11A.1 et M11A.2)

Premier code de l'étape 11, écrit après l'arbitrage de M11.0 (26 décembre 2026). Périmètre rappelé par Firas le même jour : `ResidueTemplate` dans `core`, lecture SMILES et MOL/SDF confinée à **un seul** module de `io`, contrôles de valence, de stéréochimie et de protonation du fragment, noms de résidus dans quatre caractères avec le test d'unicité contre les 64 du toppar, seizième contrôle de relecture, matrice de dépendances et ce document à jour, **aucun paramètre de champ de force dans le template**.

- **`core/residue_template.py`** : `ResidueTemplate`, `TemplateAtom`, `TemplateBond`, `TemplateAnchor`, `StereoCenter`, et les énumérations `AnchorSite`, `BondOrder`, `StereoTag`. Chimie seule : éléments, liaisons sous forme de **Kekulé** (`BondOrder` n'a pas de valeur « aromatique » : une aromaticité est une perception, pas une donnée du fragment) et charges **formelles entières**. Les invariants vérifiés à la construction sont structurels et refusent par `PeptideModelError` : les deux ancrages déclarés exactement une fois sur deux atomes distincts, chaque atome partant relié à son ancrage **par des atomes partants seulement** et dont le retrait ne coupe pas le fragment, fragment d'un seul tenant, aucun atome isolé, aucune liaison en double, charge nette déclarée égale à la somme des charges formelles, centre stéréogène dont les voisins déclarés sont exactement ses liaisons, au nombre de trois ou de quatre (trois pour un centre pyramidal à doublet). Le sens d'un centre se rapporte à **l'ordre de voisins déclaré**, jamais à l'ordre interne d'une bibliothèque, et aucune lettre R ou S n'est employée : PepForge juge la chiralité au signe du volume orienté (M4.2b, M9.3.1). La **longueur** du nom n'est pas jugée dans `core`, qui ne connaît aucun moteur : c'est une propriété des fichiers écrits.
- **`io/fragment.py`**, seul fichier qui importe RDKit (section 3) : `read_fragment` (chaîne SMILES ou bloc MOL/SDF) et `read_fragment_file` (`.mol`, `.sdf`, `.smi` ; un fichier à plusieurs enregistrements est refusé **quelle que soit son extension**, jamais réduit au premier, et tout échec de lecture — fichier absent, répertoire, octets non UTF-8 — est une erreur nommée, jamais une trace Python). Tout est **déclaré** par l'appelant dans un `FragmentDeclaration` : le nom de chaque atome dans l'ordre des atomes lus (RDKit n'en fournit aucun), les ancrages, la charge nette, la politique d'hydrogènes, la politique d'aromaticité, les centres stéréogènes. `ACCEPTED_FROM_RDKIT` et `DECIDED_BY_PEPFORGE`, recopiés dans chaque `FragmentReading` avec la version de RDKit relevée à l'exécution (le rapport ne les porte pas encore : aucun client ne consomme une lecture de fragment avant 11B), disent ce que PepForge accepte de la bibliothèque (lecture du format, modèle de valence, compte des hydrogènes implicites, perception d'aromaticité, sens d'un centre, charges formelles) et ce qu'il décide lui-même (noms, ancrages, charge attendue, centres retenus, refus de toute perception non déclarée).
- **Trois perceptions jamais acceptées en silence** (condition 2 de l'arbitrage) : les **hydrogènes implicites** (politique `EXPLICIT_IN_INPUT`, qui refuse tout hydrogène implicite en nommant les atomes porteurs, ou `IMPLICIT_FROM_FORMAT`, qui les rend explicites, exige un nom déclaré par hydrogène et par atome porteur, et relève l'opération) ; l'**aromaticité** (`NONE_EXPECTED` refuse toute liaison perçue aromatique, `KEKULE_DECLARED` l'attend, écrit la forme de Kekulé et relève la perception ; une aromaticité déclarée que la lecture ne voit pas est refusée aussi) ; la **stéréochimie**, dont la valeur retenue est **toujours** la déclaration, la perception servant de contrôle : sa provenance est écrite (`SMILES_TAGS`, étiquettes de la chaîne ; `COORDINATES_3D`, mesure ; `DRAWING_2D`, déduite d'un dessin, relevée et jamais retenue), un centre perçu non déclaré, un centre déclaré non perçu et un sens contraire sont refusés par une erreur nommée. Un échec de sanitisation lève `FragmentChemistryError` avec le motif rendu par RDKit : **aucun drapeau de sanitisation partielle**, aucune seconde tentative ; `sanitize=False` ne sert qu'à obtenir ce motif, la sanitisation complète décidant ensuite. Tout message écrit par RDKit pendant la lecture **refuse** la lecture, aucune exception n'étant versionnée (section 17).
- **`checks/fragment_checks.py`** (`judge_fragment`, fonctions pures, couche 1) : `fragment.valence` recalcule la cohérence structurelle depuis le template et **nomme la source** du verdict chimique, qui est la bibliothèque de lecture — PepForge ne versionne aucune table de valences publiée, limitation déclarée de 11A ; `fragment.stereochemistry` rend `NOT_VERIFIED` dès qu'un centre est déclaré, parce qu'un template n'a pas de coordonnées, et **nomme l'étape capable de juger** (`structure.chirality` après construction 3D, `geometry.after_minimization` après minimisation) ; `fragment.protonation` recalcule la charge nette depuis les charges formelles, nomme les atomes chargés, donne la charge après greffage et dit que l'état au pH de l'étude est choisi par le module 2 et jugé à l'étape 11C. Chaque résultat écrit sa `portée` (convention de M10.1). Ces trois contrôles **n'entrent pas au catalogue** du module 4 avant 11C (Q-M11-13).
- **Noms de résidus** (`engines/residue_names.py`, `engines/data/residue_names.yaml`) : la limite de quatre caractères est **mesurée**, pas choisie, et le fichier de données porte sa mesure (psfgen figé, M11.0 section 8), les colonnes du `.pdb` concernées et le relevé des 64 noms du toppar. `engines/psfgen.py` l'applique avant toute écriture (`ResidueNameTooLongError`, message nommant l'écriture et disant « Rien n'a été écrit. »), et `reread.pdb_residue_names` compare les noms de résidus du `.pdb` à ceux du `.psf` : les deux contrôles du catalogue 17.2. Le même défaut fait donc échouer deux contrôles de relecture quand le `.psf` seul est changé (`reread.residue_names` contre la topologie attendue, `reread.pdb_residue_names` entre les deux fichiers) : les deux sources indépendantes sont gardées exprès.
- **Validation contre le CCD versionné** (M11A.2, `validation/etape_11a_fragments.py`) : les vingt acides aminés standards sont lus comme fragments et chaque `ResidueTemplate` est comparé au composant du CCD déjà versionné, sur la **topologie** — éléments, liaisons, ordres de Kekulé, charges formelles, comptes, et atomes partants contre `pdbx_leaving_atom_flag` — **plus les étiquettes CIP** du SMILES déclaré contre `pdbx_stereo_config`, qui portent verdict à constitution identique (vingt des soixante contrôles ; la clause « topologie seule » a été corrigée partout le 28 décembre 2026, la clé `basis` du résultat comprise). C'est l'usage que le projet fait du CCD depuis le module 4 ; l'incident des hydrogènes d'amide d'Asn et de Gln (étape 6) portait sur les **coordonnées idéales**, pas sur la topologie. La **base de comparaison est déclarée avant de comparer** et versionnée dans `validation/data/etape_11a_fragments_declaration.yaml` : la **molécule d'acide aminé libre**, c'est-à-dire le composant du CCD avec tous ses atomes, atomes partants compris (`OXT`, `HXT`, `H2` ; `H` pour PRO), parce que pour les vingt standards le composant complet **est** exactement cette molécule — jamais le résidu en chaîne, qui n'existe comme molécule que coiffé. Aucun atome n'est retiré d'un côté ni ajouté de l'autre pour faire coïncider les deux descriptions, et un écart qui viendrait de la base serait un écart, pas une exception. L'état de protonation est **lu** dans le CCD (`_chem_comp_atom.charge`), les noms d'atomes sont la **clé** de la comparaison et ne sont pas comparés, et les coordonnées comme la stéréochimie sont hors du jeu comparé. Une **structure de Kekulé** n'étant pas unique, les ordres sont comparés à l'identique hors des cycles marqués aromatiques et, dans un cycle, par une **équivalence déclarée** : même squelette, même nombre de doubles, une par atome de cycle au plus, **et les mêmes atomes non couverts par une double des deux côtés**. Le TRP en est le cas réel, RDKit kékulisant son cycle benzénique autrement que le CCD ; l'indole ayant neuf atomes, l'atome découvert y est toujours `NE1`, des deux côtés. Cette condition est **nécessaire**, et pas seulement exacte : les neuf appariements fautifs placent tous une double sur `NE1`, qui garde `HE1`, et aucun autre terme de la comparaison ne recalcule de valence depuis le CCD — pas même les hydrogènes par porteur, qui sont **nommés** par la déclaration depuis le CCD et vérifiés à la lecture, et qu'un changement d'ordre de liaison laisse intacts. Le trou n'existe que du côté de la **référence**, RDKit sanitisant la face lue. Mesuré par le onzième défaut injecté, qui change l'appariement des doubles du cycle du TRP sans changer leur nombre (deux doubles déplacées, quatre doubles avant comme après) : avec la condition, écart nommé et code 1 ; sans elle, 60/60 et code 0. Sans elle, la règle admettait **onze écritures là où deux seulement décrivent la molécule** : l'indole admet **onze** appariements de quatre doubles sans atome commun, l'atome découvert tombant sur les neuf atomes (`CG` et `NE1` deux fois chacun, les sept autres une fois) ; seuls les **deux** qui laissent `NE1` décrivent le tryptophane, et ce sont les deux faces comparées, les neuf autres plaçant une double sur `NE1` — mesure du 28 décembre 2026, figée par un test. Les **étiquettes CIP** du SMILES déclaré sont comparées à `pdbx_stereo_config` du CCD et **portent verdict** (arbitrage du 27 décembre 2026) : un contrôle par résidu, glycine comprise, dont le contrôle est qu'aucune des deux faces ne déclare de centre. La comparaison est bien définie parce que les contrôles de topologie établissent déjà la **même constitution**, donc les mêmes priorités ; ce qu'on ne lit pas sur une lettre, c'est L ou D (L-Cys est R, et le `CB` de L-Thr aussi). Quatre bornes l'accompagnent : elle porte sur la **déclaration** à l'intérieur du script, `fragment.stereochemistry` ne bouge pas et **rien n'entre au catalogue** du module 4 ; elle repose sur la constitution identique, et le contrôle échoue sur sa prémisse quand elle n'est pas établie ; deux implémentations de CIP peuvent diverger sur un cas difficile, qu'aucun des vingt n'est ; la configuration d'une structure **construite** reste jugée par `structure.chirality`. Les centres concordent tous : dix-neuf `CA` (un R, celui de CYS, et dix-huit S), plus le `CB` d'ILE (S) et celui de THR (R), soit vingt et un centres, deux R et dix-neuf S. Résultat : **60 contrôles sur 60**, aucun écart.
- **Dépendance** : `rdkit>=2024.3,<2026.1` dans `pyproject.toml`, sur le modèle de gemmi. La plage est **défendue, non héritée** ([bilan de l'étape 11A](bilans/etape-11A-fragment-chimique.md), section 7.2) : RDKit ne produit aucun paramètre, aucune énergie et aucune coordonnée retenue ; les trois perceptions qui peuvent bouger d'une version à l'autre sont celles que la lecture refuse ou exige déclarées, la valeur retenue étant toujours la déclaration ; un changement de version ne peut donc pas changer une **valeur retenue** en silence, seulement faire **refuser** une lecture, ce qui se voit. L'argument a une **asymétrie**, nommée au bilan : le verdict de valence est celui de RDKit et rien d'autre ne le juge avant 11C, donc une version plus permissive accepterait sans rien dire un fragment qu'une version antérieure refusait ; il vaut tant que `ACCEPTED_FROM_RDKIT` reste ce qu'il est, et le typage du programme CGenFF en 11C est le seul second avis sur le cas réel. La version employée pour les validations de l'étape est relevée dans le résultat (rdkit 2025.9.6). RDKit ne livre pas de marqueur `py.typed` : `[[tool.mypy.overrides]]` le déclare pour ce paquet seul, et `io/fragment.py` convertit chaque valeur rendue avant de la garder. Le même bloc porte `follow_imports = "skip"` **et `follow_imports_for_stubs = true`** — le premier seul ne suffit pas, mypy ne l'appliquant pas aux fichiers `.pyi` —, pour un fait **mesuré sur notre propre CI** le 26 décembre 2026 : la roue **Windows** de rdkit 2025.9.6 livre un paquet `rdkit-stubs` dont `Chem/rdmolfiles.pyi` n'est pas du Python valide (ligne 332 : paramètre sans valeur par défaut après un paramètre qui en a une, et paramètre `structstd` en double), ce qui arrête mypy avant tout contrôle (`errors prevented further checking`) sur les deux jobs Windows, alors que les roues Linux du même numéro de version passent — les stubs sont engendrés par plateforme. Le défaut a été **reproduit dans le conteneur** en injectant la ligne fautive dans les stubs Linux, puis les stubs ont été restaurés : `follow_imports` seul laisse l'erreur, les deux réglages ensemble la font disparaître et mypy contrôle de nouveau les 95 fichiers. Les réglages ne relâchent rien du côté de PepForge, qui n'accepte aucun type de RDKit : RDKit devient `Any` sur toutes les plateformes, et les deux valeurs rendues par `_parse` sont converties par un `cast` explicite vers `object | None`.

---

### 7.21 Substitution aza-β³ en voie séquence (étape 11B, M11B.1 à M11B.3)

**Aucun paramètre de champ de force n'est produit par cette étape** : les types d'atomes, les
charges et les patches restent à 11C. 11B pose des **coordonnées**, et rien d'autre.

**La substitution est un paramètre de construction, pas un greffage** (correction de fond de
l'arbitrage du 28 décembre 2026) : le constructeur suppose trois atomes de squelette par résidu,
dans ses règles comme dans sa structure de données, et un résidu aza-β³ en a **quatre**
(`N–NX–CA–C`). Le cœur de 11B est donc d'apprendre ce squelette au constructeur. `BuildOutput`
ne porte pas deux structures, et `MutateResidue` reste à l'étape 5R-b.

- **`residues/data/aza_geometry.yaml`** et son chargeur **`residues/aza_geometry.py`** : chaque
  terme avec sa valeur, sa provenance et **sa classe** parmi quatre — publiée par analogie
  déclarée (Engh et Huber, transféré), convention du projet, **mesure unique** (les deux mesures
  de première main de N–N et C–N–N relevées en M11.0) et **sans source**. `without_source()` en
  rend **huit clés**, `terms_judged_later()` **dix termes jugés à 11C**. Le fichier porte aussi
  les **tolérances de relecture déduites du format `.pdb`** et les quatre valeurs de référence de
  N–N et C–N–N, **chacune marquée première ou seconde main**, dont aucune borne n'est tirée (le
  jugement a été transféré à 11C le 26 décembre 2026). La garde de planéité du carbonyle est
  **lue au module 5** (`planarity_guard()`), jamais recopiée : une même grandeur n'a qu'une
  source.
- **`residues/data/aza_templates.yaml`** et **`io/aza_templates.py`**, seul chemin de lecture :
  les templates sont lus par `read_fragment` de l'étape 11A, et la racine de chaîne latérale est
  **déduite** de la topologie, jamais déclarée deux fois. `AZAL` est le template de 11B ; `AZGL`
  est **déclaré et versionné mais non employé**, sa longueur N–H n'ayant aucune source — la
  déclaration est refusée par une `ReferenceDataError` nommée, jamais par un repli silencieux sur
  la longueur d'une amine plane.
- **`build/aza.py`** : `AzaResidue` et la géométrie de la substitution, sans aucun import de
  `io` (la matrice de la section 3 l'interdit : le template arrive par le pipeline). Les trois
  torsions θ₁, θ₂, θ₃ et l'**invertomère** sont **déclarés** dans `BuildSpec`, sans défaut, sur
  le modèle du pucker de la proline : les trois angles en NX étant donnés et CA posé par θ₁, CB
  n'a que **deux positions, miroir l'une de l'autre** par le plan N–NX–CA, et la valeur retenue
  est le signe du volume orienté, jamais une lettre R ou S. *Accordé par Firas le 30 décembre
  2026 (décision 3), sous deux conditions écrites dans le rapport* (`INVERTOMER_UNDISTINGUISHED`)
  *: **aucun contrôle de PepForge ne distingue les deux invertomères**, puisqu'ils sont images
  exacts l'un de l'autre, de sorte que toute grandeur interne au résidu — chevauchements compris
  — leur est identique, la stabilité configurationnelle de l'azote étant la barrière d'inversion
  mesurée en **11D** ; et **11C dérive toute la bibliothèque sur le même invertomère**, dont la
  valeur est recopiée dans chaque profil produit, comme le niveau de théorie.*
- **`pipeline/aza_substitution.py`** : la substitution est appliquée **avant la protonation**,
  parce que retirer une chaîne latérale ionisable change la charge nette, que le module 2 doit
  **recalculer** et non recopier (`Ac-RGDS-NH2` position 3 : +1, mesuré).
- **`pipeline/aza_checks.py`** : les trois parties du critère 2 et la jonction.
  `structure.upstream_unchanged` exige l'**égalité exacte** en amont, `O(i−1)` **exclu
  nommément** — l'oxygène carbonyle d'un résidu étant posé avec la classe du résidu suivant, une
  substitution le déplace — et mesuré avec la partie 2.
  `structure.substituted_residue_as_declared` relit l'inventaire du template et **22 termes**,
  chacun contre la source qui l'a posé, les termes de *i−1* et de *i* étant nommés par le résidu
  auquel ils appartiennent. `structure.downstream_rigid_body` juge dans cet ordre la rigidité
  (toutes les distances internes homologues), puis le **signe du déplacement**, puis rapporte
  translation et rotation sans verdict. `geometry.aza_junction` rend toujours `NOT_VERIFIED` et
  affiche la mesure à côté des quatre références. Les quatre sont **hors du catalogue du
  module 4 jusqu'à 11C** et ne décident d'aucun niveau.

**Le signe du déplacement est lu avant toute correction** (précision de Firas du 29 décembre
2026) : une routine de superposition toute faite applique `R = V·diag(1, 1, s)·Uᵀ`, ce qui
**force** `det(R) = +1` et rend un RMSD faible même pour une réflexion — le contrôle ne verrait
jamais ce qu'il est censé voir. Il lit donc `det(H)` de la covariance croisée, sans correction ;
mais `det(H)` est en Å⁶ et ne se compare à rien, si bien que le signe se lit sur le **rapport**
`det(H) / det(C)`, où `C` est la covariance de l'aval de référence avec lui-même : pour un
déplacement rigide `H = C·Rᵀ`, donc ce rapport vaut exactement `det(R)`, +1 ou −1. Un aval
**coplanaire** annule les deux déterminants ensemble et le contrôle rend `NOT_VERIFIED` en le
nommant : réfléchir un nuage plan par son propre plan le laisse en place, donc toute réflexion
d'un nuage plan **est** un déplacement propre de ce nuage, et aucun signe ne peut les distinguer.

**Contrats modifiés** (section 8 : ce qu'une substitution déclarée fait bouger) : `BuildSpec`
gagne `aza_substitutions`, `aza_torsions` et `aza_invertomers`, tous **sans défaut** et tous
réclamés par `missing_notes()` ; `BuildOutput` gagne les résidus aza et la **construction de
référence**, dont le refus est **rendu et jamais levé** ; `check_buildable`, `contact_pairs`,
`PeptideBuilder`, `HydrogenPlacer` et `ResidueSite` prennent les résidus aza en argument nommé ;
`build_checks_for(spec)` rend cinq contrôles sans substitution et neuf avec. La matrice des
imports de la section 3 est **inchangée**. Deux des `assert comp is not None` antérieurs à M10.1
deviennent des `ReferenceDataError` nommées, la topologie, les hydrogènes et les chevauchements
d'un résidu aza étant lus dans le **template** et non dans le CCD, qui ne décrira jamais un tel
résidu.

**Ce que 11B ne démontre pas** : rien de chimique, rien d'énergétique, aucun `.psf`, donc aucun
cas prêt pour une dynamique moléculaire et **aucun niveau atteint, le niveau 0 compris**.

**Validé en M11B.2 et M11B.3, et avec quelle portée** ([bilan](bilans/etape-11B-substitution-aza.md),
statut proposé `TERMINÉ MAIS NON VALIDÉ`) : V1, V2, V3 et V5 rendent **87 contrôles, 0 écart** sur
trois cas construits, l'aval étant un déplacement **propre** (`det(H)/det(C) = +1,000000000`) et
les deux liaisons de jonction posées **exactement** aux valeurs d'Engh et Huber. Le triplet de
torsions de chaque cas est la **sortie d'un balayage** dont le critère, la grille (10°,
46 656 triplets), l'ordre de parcours et la règle de choix sont déclarés **avant** de balayer, le
critère portant sur **toutes les paires jugées du peptide** ; le rapport porte les **deux**
verdicts, celui du triplet retenu et celui du triplet tout anti, et dit que choisir la
conformation pour passer le contrôle prive ce contrôle de toute valeur de preuve. **Les six critères
du plan sont remplis depuis M11B.3** : le cinquième l'est par l'extension de `structure.chirality`,
qui reçoit un argument `templates` **optionnel valant « aucun template »** et, sur un résidu couvert
par un template sans **carbone** stéréogène déclaré — le cas d'`AZAL` — rend `PASS` en nommant dans
sa portée la garantie qui le soutient (`read_fragment` refuse un centre perçu non déclaré, étape
11A) ; avec un carbone déclaré il rendrait `NOT_VERIFIED` faute de signe de référence (un
`ResidueTemplate` ne porte aucune coordonnée, 11C le fournira). Le contrôle
`structure.backbone_continuity` annoncé au cadrage **n'existe pas**, mais cela ne fait pas un
second critère non rempli : la continuité est établie autrement et plus fortement. **Les onze défauts
injectés sont tués**, D8 compris depuis que son test exerce, **dans** `downstream_rigid_body`, la
branche du `FAIL` de l'aval réfléchi sur un aval réel non coplanaire. L'écart **0,58 / 0,59** du
triplet tout anti, relevé par Firas dans `etape_11b_sweep.yaml`, a pour cause `carbonyl: following`
(l'oxygène du carbonyle propre de l'aza prend la classe du résidu suivant), **mesuré par une
construction** toutes choses égales par ailleurs (`Ac-GGG-NH2` contre `Ac-GGA-NH2` : `HB1···O`
1,98617 contre 1,97824 Å) : l'énoncé est donc « indépendant de **la conformation du squelette**,
non de l'identité du résidu suivant », second endroit où `carbonyl: following` mord, à côté
d'`O(i−1)`. **Aucun `.pdb` ne peut être produit par `engines` à cette étape**, donc les fichiers du
paquet d'inspection sont écrits par le script de validation et VMD y devine les liaisons par la
distance.

## 8. Modifier un module isolément

| Je veux... | Je touche | Je ne touche pas | Je vérifie |
|---|---|---|---|
| Ajouter un acide aminé non standard | `residues/data/` (+ `forcefields/data/` pour ses paramètres) | le code de `io`, `build`, `engines` | test de charge nette et de paramètres manquants (règle 7) |
| Ajouter un champ de force | un nouvel adaptateur dans `forcefields/` | `engines` (s'il cible un moteur existant) | `assert_forcefield_contract` + validation sur les peptides de référence |
| Ajouter un moteur | un nouveau `EngineWriter` dans `engines/` | `forcefields`, `build` | `assert_engine_writer_contract` + comparaison avec un moteur existant |
| Changer d'outil de construction 3D | un nouveau `StructureBuilder` dans `build/` | `forcefields`, `engines` | `assert_builder_contract` + contrôles de l'étape 3 |
| Lire un nouveau format | `io/` | tout le reste | tests unitaires de lecture, aller-retour lecture / écriture |
| Ajouter un contrôle qualité | `checks/` et la déclaration de l'étape dans `pipeline` | les composants contrôlés | test du contrôle sur un cas `PASS` et un cas `FAIL` |
| Ajouter une commande | `cli/` | toute la logique | test de la commande (`tests/test_cli.py`) |

Si une modification oblige à toucher deux modules qui ne devraient pas se connaître, c'est le signe qu'il manque un type d'échange dans `core` ou un paramètre dans `PrepConfig` : ajouter ce type plutôt qu'un import de contournement.

---

## 9. Décisions ouvertes et compromis

### 9.1 Décisions scientifiques en attente (Firas)

> Mise à jour du 26 novembre 2026 : le descriptif de thèse (section 11) tranche le moteur, le système simulé et la variante pseudopeptidique. Les lignes barrées ci-dessous sont résolues.

| Décision | Bloque | Où elle s'enregistre |
|---|---|---|
| ~~Moteur principal~~ → **NAMD**, d'après le projet de thèse | étapes 7 et suivantes du plan | `PrepConfig.engine = namd` |
| ~~Champ de force principal~~ → **CHARMM36m + CGenFF**, confirmé par Firas le 26 novembre 2026 | étape 6 du plan | `PrepConfig.forcefield` |
| ~~Système simulé~~ → **les deux**, le complexe peptide–récepteur étant le cas principal | étapes 10 et 12 du plan | `PrepConfig.goal` |
| ~~Périmètre du radiomarquage~~ → **les deux** : peptide + chélateur sans métal, **et** peptide marqué (section 11.2) | volet chélateurs | `PrepConfig` (champ à ajouter) |
| Approche de paramétrisation du centre métallique (non lié, lié, atomes factices) et format retenu pour le système marqué (section 11.4) | étape 11F du plan | procédure de dérivation + `PrepConfig.forcefield` |
| Outil de construction 3D | étape 5 du plan | composant de `build` |
| Bibliothèque chimique pour SMILES / SDF (RDKit ou autre) | étape 11A du plan | dépendance optionnelle de `pyproject.toml` |
| Variante aza exacte : aza-β³ `-NH-N(R)-CH2-CO-` ou azapeptide α `-NH-N(R)-CO-` | tout le fil aza (section 10) | `ResidueTemplate` de la bibliothèque |
| Méthode de charges et niveau de théorie quantique | étape 11C du plan | procédure de dérivation, consignée dans le rapport |
| Logiciel de calcul quantique disponible — **non mentionné dans le projet de thèse, reste le principal inconnu** | étapes 11C et 11D du plan | `ExternalTool` dédié |
| ~~Séquences candidates~~ → **tout peptide de 2 à 100 résidus**, pas de liste figée | peptides de référence des tests | — |
| Moteurs : **NAMD d'abord, GROMACS ensuite** (même champ de force), **AMBER en dernier** (coût élevé, section 12.4) | étape 13 du plan | `PrepConfig.engine` |

### 9.2 Compromis d'architecture assumés

- **Construction 3D et paramétrisation séparées.** Des outils comme `tleap` font les deux à la fois. Ici, `build` produit une structure neutre et `engines` peut rappeler `tleap` pour écrire la topologie. Coût : une étape de plus. Bénéfice : changer de champ de force sans reconstruire, et tester chaque étape séparément.
- **`ParameterSet` décrit, il ne contient pas toutes les constantes.** Pour un champ de force publié, il référence les fichiers officiels à charger (`parameter_files`) plutôt que de recopier chaque constante dans des objets Python. Les constantes restent dans leurs fichiers d'origine, ce qui respecte la règle « pas d'invention de paramètres ».
- **`Protocol` plutôt que classes abstraites.** Une implémentation n'hérite de rien : elle est remplaçable par n'importe quel objet de même forme. Les tests de contrat compensent l'absence de vérification à l'héritage.
- **Contrôles séparés des composants.** Un même contrôle (charge nette, extrémités) s'applique à tous les moteurs et champs de force, au lieu d'être réécrit dans chaque implémentation.
- **`solvation` hors de `missing_decisions()`.** Les paramètres de solvatation ne sont exigés qu'au lancement de l'étape de solvatation, pour pouvoir utiliser PepForge sur les premières étapes sans les avoir fixés.

---

## 10. Cas d'usage central : substituer un acide aminé par un résidu aza-β³

Cette section a été ajoutée après la précision de Firas (26 novembre 2026) : la fonction centrale de PepForge est de **remplacer un acide aminé d'un peptide par le résidu pseudopeptidique aza-β³ correspondant, pour n'importe quel acide aminé et n'importe quelle position, puis de produire les fichiers de dynamique moléculaire**. Ce n'est donc pas un cas particulier du mode « structure chimique personnalisée » : c'est le chemin principal, et le reste de l'outil doit le servir.

### 10.1 Chaîne attendue

```mermaid
flowchart LR
    pep["Peptide de départ<br/>séquence ou structure 3D"] --> sub["Substitution<br/>position i → aza-β³"]
    lib[("Bibliothèque aza-β³<br/>un résidu par chaîne latérale<br/>× état de protonation")] --> sub
    sub --> st["Structure 3D du pseudopeptide"]
    st --> par["Paramétrisation<br/>résidu dérivé + champ de force du reste"]
    par --> files["Topologie, paramètres,<br/>coordonnées, scripts"]
    sub -.->|mode lot| scan["Scan de toutes les positions<br/>i = 1..n"]
```

### 10.2 Ce que la substitution change, du point de vue du modèle

> **À confirmer par Firas** : la variante visée est bien l'aza-β³, c'est-à-dire un squelette `-NH-N(R)-CH2-CO-`. L'azapeptide « α » classique (`-NH-N(R)-CO-`, semicarbazide, sans le CH2) est une autre famille. Les conséquences ci-dessous sont écrites pour l'aza-β³ ; elles changent si c'est l'autre variante.

| | Résidu α standard | Résidu aza-β³ |
|---|---|---|
| Squelette | `-NH-CαH(R)-CO-` | `-NH-N(R)-CH2-CO-` |
| Atomes de squelette | 3 (N, Cα, C) | 4 (N, N, CH2, C) |
| Liaison nouvelle | — | **N–N** (hydrazide) |
| Centre stéréogène | Cα (L ou D) | le **carbone** stéréogène disparaît ; l'azote substitué, pyramidal, est formellement stéréogène mais sa **stabilité configurationnelle** est une mesure (barrière d'inversion, étape 11D) |
| Chaîne latérale | portée par Cα | portée par l'azote |
| Torsions du squelette | φ, ψ, ω | φ, ψ, ω **plus** la torsion autour de N–N |

Trois conséquences pour l'architecture :

1. La substitution **allonge le squelette d'un atome**. Le modèle de données ne peut donc pas supposer qu'un résidu vaut trois atomes de squelette ; un contrôle doit vérifier la connectivité après greffage plutôt que de compter des atomes supposés.
2. Elle **supprime un carbone stéréogène** : les contrôles de stéréochimie doivent attendre un Cα chiral sur les résidus α et **aucun carbone stéréogène** sur les résidus aza. L'azote substitué porte trois substituants et un doublet : il est pyramidal, donc formellement stéréogène, et un contrôle qui affirmerait l'absence de **tout** centre affirmerait du même coup qu'il est plan, ce qui est faux (précision du 26 décembre 2026). Conséquence pour les charges : elles sont ajustées sur un **invertomère déclaré**, le même pour toute la bibliothèque, au même titre que le niveau de théorie.
3. Elle **introduit une liaison N–N dans le squelette**, ce qui est le point dur ci-dessous.

### 10.3 Le point dur : aucun champ de force protéique ne couvre le squelette N–N

Les champs de force protéiques (ff14SB, ff19SB, CHARMM36m) décrivent le squelette des acides aminés α ; leurs torsions de squelette sont ajustées sur ce squelette. Un résidu aza-β³ n'y figure pas. Les champs de force généralistes (GAFF2, CGenFF) couvrent les molécules organiques, hydrazides compris, mais par analogie : leurs torsions autour d'une liaison N–N ne sont pas ajustées pour reproduire les préférences conformationnelles d'un pseudopeptide.

En conséquence, pour **chaque** résidu aza-β³ de la bibliothèque :

- les paramètres doivent être **dérivés** (voie GAFF2 via `antechamber` / `parmchk2` pour AMBER, CGenFF pour CHARMM) et non repris d'un champ de force publié ;
- les charges doivent être calculées sur un **fragment coiffé** (type `Ace-X-Nme`), puis ajustées pour que la charge nette du résidu soit entière et que les atomes de jonction restent compatibles avec les résidus voisins du champ de force protéique ;
- les **torsions du squelette, et en particulier celle autour de N–N, doivent être validées** contre des balayages dièdres relaxés en calcul quantique, avant toute simulation de production. Sans cette validation, les conformations obtenues ne sont pas interprétables.
- la **recherche bibliographique** (existe-t-il des paramètres publiés pour des aza-peptides ou des β-peptides réutilisables, et à quel niveau de théorie ?) est une tâche à part entière, préalable à l'étape de dérivation. Aucun jeu de paramètres n'est écrit dans le dépôt sans sa source ou sa procédure de dérivation complète.

### 10.4 Ce que l'architecture actuelle couvre déjà

| Besoin du cas d'usage | Déjà prévu |
|---|---|
| Représenter un peptide dont un résidu n'est pas standard | `core.Residue` a un indicateur `standard`, et `Peptide` n'impose aucune nomenclature |
| Remplacer un résidu dans une structure 3D **importée** | `build.StructureModifier` (mutation), avec structure immuable et journal obligatoire — implémentation `build.MutateResidue` à l'**étape 5R-b**. En **voie séquence**, la substitution d'un résidu aza-β³ n'est pas une modification de structure : c'est un **paramètre de construction** lu dans `BuildSpec`, parce qu'un modificateur qui remplacerait le résidu *i* devrait reposer tout l'aval, donc serait un constructeur (étape 11B, arbitrage du 28 décembre 2026) |
| Bibliothèque de résidus non standards versionnée, avec provenance | `residues/` et `residues/data/`, où chaque fichier déclare sa source |
| Refuser de simuler avec un paramètre manquant | `MissingParameterError`, `ParameterSet.missing` vide exigé, contrôle avant écriture moteur |
| Signaler un paramètre obtenu par analogie | `ParameterSource` et le niveau de confiance prévu à l'étape 11 du plan |
| Charge nette vérifiée | charge théorique (étape 2 du plan) comparée à la charge relue dans les fichiers produits (étape 7) |
| Entrée par SMILES / MOL / SDF pour un fragment | mode d'entrée 2.3 de la spécification, module `io` |

L'ossature est donc la bonne : **rien à reconstruire**. Ce qui manque est ci-dessous.

### 10.5 Ce qu'il faut ajouter

| # | À ajouter | Module | Pourquoi |
|---|---|---|---|
| A1 | Type `ResidueTemplate` : fragment chimique, atomes d'ancrage côté N et côté C, atomes à retirer lors du greffage, charge du fragment | `core` | C'est l'objet qu'échangent la bibliothèque, le greffage et la paramétrisation. Sans lui, `build` et `forcefields` devraient se connaître. |
| A2 | Bibliothèque aza-β³ : une entrée par chaîne latérale **et par état de protonation**, versionnée, avec la procédure de dérivation de chaque entrée | `residues/data/` | « Fonctionner sur tous les acides aminés » veut dire une vingtaine de chaînes latérales, dont sept ionisables, donc une trentaine d'entrées à dériver et valider. |
| A3 | Sous-pipeline de dérivation : fragment coiffé → **programme CGenFF (types, paramètres et charges par analogie, avec leurs pénalités)** → calcul quantique de validation → optimisation des seuls termes qui échouent → fichier de paramètres + niveau de confiance. *L'ordre inscrit ici jusqu'au 25 décembre 2026 était l'inverse (quantique d'abord, CGenFF ensuite) ; il est corrigé d'après les articles d'origine de CGenFF lus en M11.0 ([note, section 4](etape-11/m11.0/M11.0-note-bibliographique.md#4-question-2--lordre--le-programme-cgenff-dabord-le-quantique-ensuite)), et **accordé par Firas le 26 décembre 2026** (Q-M11.0-1) sous trois conditions, inscrites aux critères de 11C : aucun contrôle de PepForge n'a jamais pour verdict un seuil de pénalité, le rapport dit pour chaque terme sa provenance, et 11C ne commence pas sans le programme CGenFF. Les données quantiques cibles restent nécessaires : seule leur place dans l'ordre change.* | `forcefields` (nouveau sous-module `derivation`) | C'est l'étape la plus coûteuse et la plus sensible. Elle doit être reproductible, journalisée et rejouable à l'identique. |
| A4 | Substitution du résidu en position i par un `ResidueTemplate`, **déclarée dans `BuildSpec` comme paramètre de construction**, avec le **squelette à quatre atomes** du résidu aza (N, NX, CA, C), ses deux liaisons de jonction et un **choix de conformation déclaré**. *Trois énoncés de cette ligne ont été retirés par l'arbitrage du 28 décembre 2026 (12 h 43 UTC), et la raison est à garder écrite : « minimisation locale du voisinage » décrivait une opération impossible (le seul minimiseur est NAMD, qui a besoin d'un `ParameterSet` que l'adaptateur CHARMM36m refuse de produire pour un résidu hors toppar, donc d'aucun `.psf`) ; « greffage » et `MutateResidue` supposaient un `StructureModifier`, alors qu'un modificateur qui remplacerait le résidu i devrait reposer tout l'aval, donc serait un constructeur — `MutateResidue` est rattaché à l'**étape 5R-b**, où la structure est importée ; et « conservation du reste de la structure » est faux pour l'aval, qu'un atome de squelette de plus déplace nécessairement (critère 2 reformulé en trois parties au plan).* | `build` | Le cœur de la fonction demandée. C'est une **généralisation du module 5** : son constructeur suppose trois atomes de squelette par résidu, dans sa structure de données autant que dans ses règles. |
| A5 | Mode « scan de positions » : même peptide, substitution en i pour i = 1..n, un système préparé par position | `pipeline` | C'est l'usage réel : comparer les positions entre elles, pas préparer un seul système. |
| A6 | Contrôles propres à la substitution : connectivité du squelette après greffage, longueur et angles de la liaison N–N mesurés et rapportés, contrôle en `Status.NOT_VERIFIED` tant qu'aucune référence ne permet de juger (jugés en 11C, arbitrage du 26 décembre 2026), absence de **carbone** stéréogène attendu sur le résidu aza, charge nette entière du résidu, aucune torsion manquante autour de N–N, chaîne latérale intacte | `checks` | Les contrôles existants supposent un squelette α. |
| A7 | Validation des torsions contre des balayages dièdres quantiques, avec les courbes conservées dans `tests/reference/` | tests + `docs` | Sans elle, les paramètres dérivés ne sont pas défendables dans une thèse. |
| A8 | Journal et rapport étendus : pour chaque résidu dérivé, méthode de charges, niveau de théorie, pénalités d'analogie, version des outils | `report` | Traçabilité exigée par la règle 3 du projet. |

Ces ajouts ne changent **aucune** règle de dépendance de la section 3 : `ResidueTemplate` vit dans `core`, la dérivation dans `forcefields`, le greffage dans `build`, le lot dans `pipeline`. C'est la vérification que l'architecture tient pour ce cas d'usage.

### 10.6 Décisions à prendre avant de coder ce fil

| Décision | Pourquoi elle bloque |
|---|---|
| Variante exacte : aza-β³ (`-NH-N(R)-CH2-CO-`) ou azapeptide α (`-NH-N(R)-CO-`) | Change le template, les contrôles et les paramètres à dériver |
| Voie de paramétrisation : AMBER + GAFF2 ou CHARMM + CGenFF | Change tout le sous-module de dérivation |
| Méthode de charges et niveau de théorie (AM1-BCC, RESP sur HF/6-31G\*, autre) | Doit être fixée une fois pour toute la bibliothèque, sinon les résidus ne sont pas comparables entre eux |
| Logiciel de calcul quantique disponible | Conditionne la faisabilité de A3 et A7 |
| Substitution d'un seul résidu à la fois, ou plusieurs simultanément | Change le constructeur et le mode lot. *11B refuse plus d'une substitution par peptide, par un refus nommé `multiple_substitutions_not_built` : deux résidus aza voisins partagent une jonction dont aucun terme n'est sourcé des deux côtés. La levée est un critère de 11E.* |

---

## 11. Contraintes venues du projet de thèse

Section ajoutée le 26 novembre 2026 après lecture du descriptif de thèse de Firas (« Conception, synthèse, activité et validation in vitro de pseudopeptides théranostiques contenant des acides aminés aza-β³, spécifiques aux récepteurs à dépendance »). Les éléments ci-dessous viennent de ce document et remplacent plusieurs suppositions laissées ouvertes.

### 11.1 Ce que le document tranche

| Point | Ce que dit le projet de thèse | Conséquence pour PepForge |
|---|---|---|
| Variante pseudopeptidique | acides aminés **aza-β³** | confirmée par Firas ; la section 10 s'applique telle quelle |
| Champ de force | déduit du moteur NAMD | **CHARMM36m + CGenFF**, confirmé par Firas le 26 novembre 2026 ; fichiers détaillés en 11.3 |
| Moteur de dynamique moléculaire | **NAMD**, cité pour l'affinement des modèles, la dynamique moléculaire et la minimisation d'énergie, avec **VMD** | le premier `EngineWriter` est NAMD (`psfgen` : `.psf`, `.pdb`, plus `.prm`/`.rtf`/`.str`) |
| Visualisation | PyMOL, VMD | hors périmètre de PepForge, mais les fichiers produits doivent s'ouvrir dans ces outils |
| Système simulé | docking (AutoDock4, Vina, HADDOCK, PatchDock, FireDock) **puis** dynamique moléculaire pour évaluer affinité et spécificité | les **deux** scénarios sont nécessaires, et le **complexe peptide–récepteur** est le cas principal, pas une extension |
| Peptides de départ | régions de la **nétrine-1** et de la **NT-3**, séquences et structures tirées de la PDB et d'UniProt | les peptides de référence doivent venir de ces séquences ; à demander à Firas (deux projets de master déjà réalisés) |
| Récepteurs | DCC, TrkC, UNC5, récepteur de la nétrine-1 | structures à récupérer dans la PDB, à préparer avec les mêmes contrôles que le peptide |
| Structures expérimentales | RMN (CARA, ARIA), validation SAVES 6.0 | `io` doit lire un **ensemble RMN** (PDB multi-modèles) et pas seulement un modèle unique |

### 11.2 Ce que le document ajoute au périmètre : chélateurs et radiométaux

Les peptides de la thèse ne sont pas de simples peptides : ils portent un **chélateur** greffé à l'extrémité N-terminale ou C-terminale amide, et sont **radiomarqués**.

- Chélateurs prévus : DOTA (sous forme protégée DOTA(tBu)₃), N4 (6-carboxy-1,4,8,11-tétraazaundécane, (Boc)₄-N4), HYNIC (acide 6-hydrazinonicotinique, Boc-HYNIC).
- Radiométaux prévus : **gallium, rhénium, lutécium, technétium-99m**.
- Des groupes fonctionnels (DOTA, maléimide ou autres) peuvent être greffés sur la chaîne principale **ou sur une chaîne latérale**.

Conséquences, à trancher avec Firas avant d'écrire du code pour ce volet :

1. Un chélateur est, du point de vue de l'architecture, un **`ResidueTemplate` terminal ou latéral** : même mécanique de greffage et de dérivation que pour un résidu aza-β³ (section 10.5). L'architecture le couvre sans changement.
2. Le **complexe métallique est un problème distinct et plus difficile**. Les champs de force classiques ne décrivent pas les métaux de transition de façon transférable ; paramétrer un complexe Tc, Re, Lu ou Ga demande une approche dédiée (modèle de liaison, modèle de points cationiques factices, ou contraintes), chacune avec ses limites. Rien ne sera écrit sans source ni procédure.
3. **Périmètre tranché par Firas le 26 novembre 2026 : les deux cas.** PepForge doit préparer le peptide **portant son chélateur sans métal** et le peptide **marqué, métal compris**. Le premier cas est une extension directe de la section 10 ; le second est traité en 11.4, parce qu'il pose un problème de nature différente. C'est cohérent avec le projet de thèse, qui teste les peptides « marqués ou non ».

### 11.3 Les fichiers CHARMM et NAMD à produire

Le couple retenu est **CHARMM36m + CGenFF, moteur NAMD** (confirmé par Firas le 26 novembre 2026). Voici ce que PepForge doit produire, et qui le produit. La règle 2 du projet s'applique : l'adaptateur de champ de force décrit les paramètres, le module `engines` écrit les fichiers.

| Fichier | Ce qu'il contient | Produit par |
|---|---|---|
| `.rtf` (*residue topology file*) | pour chaque résidu : noms et types d'atomes, charges partielles, connectivité, et les *patches* (`PRES`) de liaison et d'extrémité | `forcefields` décrit, `engines` écrit |
| `.prm` ou `.par` (*parameter file*) | paramètres liés et non liés **par type d'atome** : liaisons, angles, dièdres, impropres, termes de Lennard-Jones | fourni par CHARMM36m pour les résidus standards ; complété pour les résidus dérivés |
| `.str` (*stream file*) | un fichier qui porte **à la fois** une section de topologie et une section de paramètres, pour une molécule ou un résidu donné. C'est la sortie de CGenFF pour un fragment personnalisé | `forcefields.derivation` |
| `.psf` (*protein structure file*) | la description du système assemblé : tous les atomes, leurs types, leurs charges, et les listes de liaisons, angles, dièdres et impropres | `engines` via `psfgen` |
| `.pdb` ou `.crd` | les coordonnées | `engines` |
| fichier de configuration NAMD | le script de la simulation : minimisation, équilibration, production, traitement de l'électrostatique, rayons de coupure | `engines.write_protocol` |

Deux pièges à éviter, inscrits comme contrôles :

1. **Un `.str` n'est pas un fichier de coordonnées.** La spécification fonctionnelle le signalait déjà ; le contrôle refuse un `.str` présenté comme tel.
2. **La sortie de CGenFF décrit une molécule isolée, pas un résidu de chaîne.** Pour intégrer un résidu aza-β³ dans un peptide, il faut en tirer une entrée `RESI` avec ses atomes de liaison, ou un `PRES`, puis **ajuster les charges pour que le résidu porte une charge entière et que ses atomes de jonction restent compatibles avec les résidus CHARMM36m voisins**. C'est le cœur de l'étape 11C, et c'est là que se joue la qualité du résultat. Les **pénalités CGenFF** (pénalité de charge et pénalité de paramètre) sont conservées et reportées dans le rapport : au-delà d'un seuil à fixer avec Firas, elles imposent une dérivation quantique.

### 11.4 Le centre métallique : un problème de nature différente

Le périmètre inclut le peptide marqué (gallium, rhénium, lutécium, technétium-99m). Il faut dire clairement pourquoi c'est plus difficile que le reste : les champs de force classiques décrivent mal les métaux de transition, parce que la coordination est directionnelle et partiellement covalente, alors que ces champs de force reposent sur des charges ponctuelles et des termes non liés isotropes.

Trois familles d'approches existent, et **le choix doit être documenté avec sa source** ; aucune n'est retenue par défaut :

| Approche | Principe | Limite principale |
|---|---|---|
| Modèle non lié | le métal est un ion ponctuel, charge et termes de Lennard-Jones | ne tient pas la géométrie de coordination : le métal peut quitter le chélateur |
| Modèle lié | liaisons explicites métal–ligand, paramètres ajustés sur un calcul quantique du complexe | demande un calcul quantique par complexe, et interdit tout échange de ligand |
| Atomes factices cationiques | des pseudo-atomes autour du métal imposent la géométrie | paramétrisation délicate, et dépend de la géométrie de coordination supposée |

Deux points d'honnêteté à porter dans la thèse :

- Le **technétium et le rhénium** sous forme de cœurs oxo (typiquement rencontrés avec HYNIC et des co-ligands) sont les cas les plus difficiles : la nature exacte du complexe formé lors du radiomarquage n'est pas toujours établie. Si elle ne l'est pas, le système simulé repose sur une hypothèse structurale qu'il faut énoncer comme telle. Le gallium et le lutécium, cations durs dans un DOTA, sont plus traitables.
- **Tension de format à surveiller.** L'outillage de construction des modèles liés métal–ligand est historiquement plus développé du côté AMBER que du côté CHARMM. Or NAMD lit aussi les topologies AMBER. Si un modèle lié s'avère nécessaire, il y a deux voies acceptables, et une interdite :
  - dériver ou trouver des paramètres **compatibles CHARMM**, et rester en `.psf` / `.prm` ;
  - préparer **tout le système marqué** au format AMBER, lu par NAMD, en traitant cela comme une préparation distincte et vérifiée ;
  - **interdit** : mélanger un champ de force protéique CHARMM et des paramètres métalliques AMBER dans un même système. C'est la règle 4 du projet, et un contrôle doit le refuser.

### 11.5 Cohérence avec le reste de l'architecture

Aucune règle de dépendance de la section 3 ne change :

- le chélateur et le résidu aza-β³ passent tous deux par `core.ResidueTemplate`, la bibliothèque de `residues/` et la dérivation de `forcefields` ;
- NAMD devient une implémentation de `EngineWriter` dans `engines`, sans effet sur `forcefields` ni sur `build` ;
- l'ensemble RMN multi-modèles est une capacité de lecture de `io`, avec un contrôle qui impose le choix explicite du modèle à préparer ;
- le complexe peptide–récepteur reste l'étape 12 du plan, mais devient prioritaire au même titre que le peptide libre.

---

## 12. Portée confirmée le 26 novembre 2026

Firas a précisé quatre points qui élargissent la portée. Chacun est traité ci-dessous avec son coût réel.

### 12.1 Substitutions multiples, en nombre et en types quelconques

Une préparation doit accepter **une, deux ou plus** substitutions aza-β³, sur un **même type** d'acide aminé ou sur **plusieurs types différents**, dans un peptide de **2 à 100 résidus**.

Conséquences :

- La substitution est une opération **répétable**, pas un cas unique : plusieurs positions peuvent être déclarées, chaque substitution étant journalisée séparément. *Elle est déclarée dans `BuildSpec` et construite, non appliquée après coup par un `StructureModifier` (arbitrage du 28 décembre 2026) ; 11B n'en accepte qu'une, 11E lève la limite.*
- Le cas **deux résidus aza-β³ adjacents** est particulier : les deux atomes de jonction qui se font face appartiennent tous deux à un résidu dérivé, et non à un résidu CHARMM36m. Il demande son propre jeu de charges de jonction et son propre test.
- Le mode lot de l'étape 11E ne se limite pas à « une position à la fois » : il doit pouvoir énumérer des **combinaisons** de positions. Le nombre de combinaisons explose avec la taille du peptide, donc l'utilisateur déclare explicitement les combinaisons voulues ; PepForge ne les énumère jamais toutes de lui-même.

### 12.2 Deux voies de paramétrisation, et pourquoi la bibliothèque reste la voie principale

Firas souhaite faire tourner CGenFF sur **la molécule entière** modifiée. C'est faisable, mais ce n'est pas interchangeable avec la voie par bibliothèque de résidus. Voici la comparaison honnête.

| | Voie A — bibliothèque de résidus | Voie B — molécule entière dans CGenFF |
|---|---|---|
| Ce qui passe dans CGenFF | le fragment aza-β³ coiffé, une fois par chaîne latérale | le peptide modifié complet, à chaque nouveau peptide |
| Résidus standards | gardent **CHARMM36m**, avec ses torsions de squelette et sa correction **CMAP** ajustées pour les peptides | reçoivent des paramètres **génériques** CGenFF, sans CMAP |
| Réutilisation | une dérivation sert à tous les peptides et toutes les positions | aucune : chaque peptide, chaque position, chaque combinaison repart de zéro |
| Taille praticable | toute la gamme 2 à 100 résidus | petites molécules seulement ; la limite en nombre d'atomes de la version utilisée est à vérifier, et 100 résidus font plus d'un millier d'atomes |
| Jonctions | travail de charges de jonction à faire, une fois par chaîne latérale | pas de jonction à traiter : CGenFF voit la connectivité réelle |
| Pénalités | calculées sur le fragment, hors contexte de chaîne | calculées dans le contexte réel |

**Recommandation : la voie A est la voie principale, la voie B sert de contrôle croisé.** Deux raisons décisives :

1. La voie B **abandonne CHARMM36m pour les résidus standards**. Pour un peptide de 100 résidus, cela revient à décrire un petit peptide structuré avec un champ de force généraliste, sans la correction CMAP. C'est un recul, pas un progrès.
2. La voie B ne tient pas à l'échelle demandée : chaque combinaison de substitutions exigerait une paramétrisation complète.

En revanche, la voie B a une vraie valeur comme **vérification** : sur un peptide court (deux à cinq résidus) portant une substitution, on compare les charges et les paramètres obtenus par la bibliothèque à ceux obtenus sur la molécule entière. Un écart important révèle une erreur dans le traitement des jonctions. C'est un test de validation à part entière, inscrit à l'étape 11C.

**Limite à écrire dans la thèse** : un résidu aza-β³ ne bénéficie d'aucune correction CMAP, puisque celle-ci est ajustée pour le squelette des acides aminés α. C'est une raison de plus pour valider les torsions du squelette, y compris celle autour de N–N, contre des balayages quantiques (étape 11D).

### 12.3 « Un métal, quelle que soit sa nature »

Le **mécanisme** est générique, et c'est ce que l'architecture garantit : un centre métallique est décrit par un enregistrement de données (élément, état d'oxydation, charge, géométrie de coordination attendue, atomes donneurs du chélateur, approche de paramétrisation retenue), au même titre qu'un `ResidueTemplate`. Ajouter un métal, c'est ajouter une entrée de données, pas du code.

En revanche, et il faut être clair : **les paramètres, eux, ne sont pas génériques**. Pour chaque métal et chaque chélateur, il faut soit des paramètres publiés et cités, soit une dérivation documentée. Un métal sans entrée validée lève `MissingParameterError` ; PepForge ne fabrique jamais un jeu de paramètres métalliques par analogie silencieuse. Les limites propres à chaque approche restent celles de la section 11.4.

### 12.4 Trois moteurs : ce qui est peu coûteux et ce qui l'est beaucoup

Firas veut travailler sur NAMD avec CHARMM, mais pouvoir aussi produire des fichiers AMBER et GROMACS, et choisir selon la méthode. L'architecture est faite pour ça, mais les deux situations n'ont pas le même coût, et il ne faut pas les confondre.

| Situation | Ce que ça demande | Coût |
|---|---|---|
| **Même champ de force, autre moteur** — par exemple CHARMM36m exécuté sous GROMACS | un `EngineWriter` GROMACS, ou une conversion de format traitée comme une étape explicite et vérifiée | modéré : un générateur par moteur, les paramètres ne changent pas |
| **Autre champ de force** — par exemple AMBER ff19SB avec GAFF2 | un nouvel `EngineWriter`, un nouvel adaptateur, **et la dérivation complète de toute la bibliothèque aza-β³ une seconde fois** (GAFF2 via `antechamber` et `parmchk2`), plus la revalidation des torsions | élevé : c'est le travail des étapes 11C à 11E refait en entier |

Ordre de priorité qui en découle, inscrit au plan :

1. **CHARMM36m + NAMD** : la voie de la thèse, développée d'abord.
2. **GROMACS avec le même champ de force** : ensuite, comme conversion vérifiée (nombre d'atomes, charge nette et énergie en point unique comparés avant et après).
3. **AMBER ff19SB + GAFF2** : en dernier, parce que cela double la dérivation et la validation.

Interdit, et contrôlé : mélanger des paramètres de champs de force différents dans un même système, quelle que soit la combinaison de moteurs (règle 4 du projet).

### 12.5 Taille des peptides : de 2 à 100 résidus

Il n'y a pas de liste figée de séquences candidates : tout peptide est admis dans cette gamme. Conséquences :

- Les **peptides de référence** des tests restent des cas illustratifs choisis pour ce qu'ils exercent (section 7.2), et non les séquences de la thèse.
- Les tests doivent couvrir les deux extrémités de la gamme : un dipeptide et un peptide d'une centaine de résidus, ce dernier avec plusieurs substitutions.
- À 100 résidus, on prépare un petit domaine structuré : la correction CMAP de CHARMM36m et la qualité des torsions de squelette comptent davantage, ce qui renforce la conclusion de la section 12.2.

---

## 13. Intégrer un résidu aza-β³ dans CHARMM36m

Firas a posé le point juste, et c'est le vrai risque technique du projet : **paramétrer le fragment aza-β³ séparément ne garantit pas que son insertion dans CHARMM36m soit correcte**. Un aza-β³ n'est pas un acide aminé standard à chaîne latérale modifiée : il modifie le **squelette** lui-même. Tout ce qui, dans CHARMM36m, est ajusté pour le squelette des acides aminés α devient donc une question ouverte à cet endroit de la chaîne.

Cette section décrit la stratégie de jonction, les termes à vérifier un par un, le traitement de CMAP, et le protocole d'acceptation. Elle conditionne les étapes 11C et 11D du plan.

### 13.1 Les cinq familles de termes à vérifier

| Famille | Ce qui est en cause | Comment on le vérifie |
|---|---|---|
| **Liaisons de jonction** | les liaisons entre le résidu aza et ses voisins : `C(i-1)–N(i)` et `C(i)–N(i+1)` | types d'atomes des deux côtés présents dans `.prm` ; longueur d'équilibre comparée à l'optimisation quantique du tripeptide |
| **Angles du squelette** | tout angle dont le sommet ou une branche appartient au résidu aza, y compris ceux qui traversent la jonction | énumération exhaustive depuis le `.psf` produit, puis recherche de chaque triplet de types dans `.prm` |
| **Dièdres du squelette** | les dièdres qui traversent la jonction, l'amide `ω`, et les torsions **nouvelles** propres à l'aza-β³ : autour de `N–N`, de `N–CH2` et de `CH2–C(=O)` | balayages dièdres relaxés quantiques sur un tripeptide `Ac-X-aza-Y-NMe`, comparés au champ de force |
| **Impropres** | planéité du carbonyle, et surtout le caractère **pyramidal ou plan de l'azote substitué** : c'est lui qui gouverne la barrière d'inversion, donc la stabilité configurationnelle de cet azote | barrière d'inversion quantique comparée à celle du champ de force |
| **Non liées** | types de Lennard-Jones issus de CGenFF face à ceux de CHARMM36m, les **paramètres 1-4 explicites** de CHARMM (`eps14`, `rmin14`) et les éventuels termes `NBFIX` | les deux jeux partagent la même forme fonctionnelle et ont été développés pour être combinables, ce qui rend la voie viable ; les paramètres 1-4 du résidu dérivé doivent être déclarés explicitement là où CHARMM36m le fait |

Aucune de ces vérifications n'est facultative, et chacune devient un contrôle de `checks` plutôt qu'une relecture humaine : l'énumération se fait sur le `.psf` réellement produit, pas sur ce qu'on croit avoir écrit.

### 13.2 Stratégie de jonction : des patches explicites

Dans CHARMM, le lien entre résidus consécutifs est porté par des *patches* (`PRES`). Un résidu aza-β³ ne peut pas réutiliser le patch peptidique standard, puisque les atomes de jonction et leurs types diffèrent. Pour **chaque** type de résidu aza-β³, la bibliothèque doit donc fournir cinq patches :

| Patch | Jonction couverte |
|---|---|
| `standard → aza` | résidu α en i-1, résidu aza en i |
| `aza → standard` | résidu aza en i, résidu α en i+1 |
| `aza → aza` | deux résidus aza adjacents (cas signalé en 12.1) |
| `N-ter aza` | résidu aza en première position, avec l'extrémité choisie |
| `C-ter aza` | résidu aza en dernière position, avec l'extrémité choisie |

Deux règles qui en découlent, et qui deviennent des contrôles :

1. **Neutralité de charge à la jonction.** Après application du patch, la somme des charges partielles sur la jonction doit rester telle que le système entier porte la charge entière attendue. Un écart, même de 0,01 e, signale une erreur de redistribution.
2. **Aucune jonction sans patch.** Une combinaison de voisins pour laquelle aucun patch n'existe lève `MissingParameterError`. Elle n'est jamais rattrapée par le patch peptidique standard.

### 13.3 CMAP : ce qui s'applique, ce qui ne s'applique pas

C'est le point le plus délicat, et il faut être précis, parce que CMAP ne se comporte pas comme les autres termes.

Dans CHARMM36m, CMAP est une correction bidimensionnelle sur le couple `φ`/`ψ` du **squelette protéique**, déclarée résidu par résidu dans la topologie, et dont la définition **référence des atomes des résidus voisins** (le carbonyle du précédent, l'azote du suivant). D'où trois constats distincts :

1. **Le résidu aza-β³ ne reçoit aucun CMAP.** Sa suite d'atomes de squelette n'est pas celle d'un acide aminé α : les dièdres `φ`/`ψ` au sens de CMAP n'y sont pas définis, et il porte en plus une torsion que le squelette α ne connaît pas. Aucune grille existante ne lui est applicable. Ce n'est pas un réglage à trouver, c'est une absence.
2. **Les résidus voisins gardent leur CMAP, mais celui-ci traverse la jonction.** Le CMAP du résidu i+1 référence le carbonyle du résidu i, c'est-à-dire un atome du résidu aza. Deux choses à vérifier séparément : que la référence **se résout** vers un atome existant et typé (sinon `psfgen` échoue ou, pire, omet le terme silencieusement), et que la valeur de la correction reste **pertinente**, ce qui ne se décide que par comparaison quantique.
3. **La question « une correction complémentaire est-elle nécessaire ? » est ouverte, et son coût est très asymétrique.**

Trois options, avec leur coût réel :

| Option | Ce qu'elle demande | Quand la retenir |
|---|---|---|
| **A. Pas de CMAP sur le résidu aza, voisins inchangés, limite documentée** | les balayages dièdres de l'étape 11D, pour mesurer et consigner l'écart | voie par défaut : c'est la seule réaliste à l'échelle d'une bibliothèque d'une trentaine d'entrées |
| **B. Torsions du résidu aza réajustées pour compenser** | un ajustement des termes dièdres sur les profils quantiques, par type de résidu | si l'écart mesuré en A dépasse le seuil convenu |
| **C. Dérivation d'une grille de correction propre à l'aza-β³** | un balayage bidimensionnel quantique par type de résidu, soit des centaines de points chacun, puis l'implémentation du terme | hors de portée pour l'ensemble de la bibliothèque ; éventuellement sur **un** résidu de référence, comme contribution méthodologique à part entière |

**Recommandation : commencer par A, mesurer, puis passer à B pour les résidus dont l'écart le justifie.** L'option C ne se décide qu'au vu des chiffres de A, et vaut mieux comme résultat de thèse assumé que comme prérequis à l'outil. Dans tous les cas, **l'absence de CMAP sur le résidu modifié est inscrite dans le rapport de chaque préparation concernée**, pas seulement dans la documentation.

### 13.4 Protocole d'acceptation

Pour chaque type de résidu aza-β³ entrant dans la bibliothèque :

1. Construire le tripeptide de référence `Ac-X-aza-Y-NMe`, avec `X` et `Y` fixés une fois pour toute la bibliothèque afin que les entrées soient comparables.
2. Optimiser sa géométrie en quantique, au niveau de théorie unique retenu pour tout le projet.
3. Énumérer, depuis le `.psf` produit par `psfgen`, **tous** les termes liés et impropres impliquant le résidu aza et ses deux jonctions, puis vérifier que chacun existe dans les fichiers de paramètres. Un terme manquant lève `MissingParameterError`.
4. Lancer les balayages dièdres relaxés sur les torsions de la troisième ligne du tableau 13.1, et comparer les profils champ de force et quantique.
5. Comparer les géométries d'équilibre, la barrière d'inversion de l'azote substitué et la charge nette.
6. Consigner tous les écarts, les seuils appliqués et leur justification dans `tests/reference/`, puis dans le rapport.

Un résidu qui ne passe pas ce protocole n'entre pas dans la bibliothèque : il reste marqué comme non validé et son usage lève une erreur.

### 13.5 Effet sur l'architecture

Rien de tout cela ne change les règles de dépendance de la section 3 :

- les patches de jonction sont des **données** de `residues/data/` et de `forcefields/data/`, avec leur provenance ;
- l'énumération des termes depuis le `.psf` est un **contrôle** de `checks`, appliqué à la sortie de l'étape 5 du pipeline ;
- les balayages quantiques passent par `pepforge.tools`, comme tout exécutable externe ;
- la mention de l'absence de CMAP est une entrée de `report`.

---

## 14. Métaux : données livrées et ajout manuel

Firas demande que l'outil porte les paramètres de chaque métal **et** permette d'en ajouter manuellement. Les deux, et c'est le bon compromis.

### 14.1 Un métal est une entrée de données

Un centre métallique est décrit dans `forcefields/data/metals/<élément>-<chélateur>.yaml` :

| Champ | Contenu |
|---|---|
| `element`, `oxidation_state`, `charge` | identité du centre |
| `chelator` | chélateur auquel l'entrée s'applique (DOTA, N4, HYNIC...) |
| `coordination` | géométrie attendue et atomes donneurs |
| `approach` | `nonbonded`, `bonded` ou `cationic_dummy` (section 11.4) |
| `parameters` | les paramètres eux-mêmes, ou le chemin du fichier à charger |
| `source` | **obligatoire** : publication citée, ou procédure de dérivation complète |
| `confidence` | niveau de confiance et limites connues, repris dans le rapport |

Ajouter un métal ne demande donc **aucun code** : une entrée de données et son test. C'est ce qui rend la promesse « quel que soit le métal » tenable côté mécanisme.

### 14.2 Ce qui est livré, et ce qui ne peut pas l'être

PepForge livrera les entrées pour lesquelles il existe des paramètres publiés et citables, en commençant par les couples de la thèse : gallium et lutécium dans un DOTA, puis technétium et rhénium, plus difficiles (section 11.4). Chaque entrée livrée porte sa source.

Ce qui ne peut pas être livré : un jeu de paramètres pour un couple métal–chélateur qui n'a pas été publié ni dérivé. Dans ce cas, `MissingParameterError`. **L'outil ne complète jamais un métal par analogie silencieuse** : c'est la règle 2 du projet, et c'est aussi ce qui protège la thèse.

### 14.3 L'ajout manuel, avec sa traçabilité

Un utilisateur peut fournir sa propre entrée, par un fichier déclaré dans la configuration. Deux garde-fous, non négociables :

1. **`source` est obligatoire.** Une entrée sans source est refusée, pas acceptée avec un avertissement. Sans cela, la traçabilité du rapport ne vaut plus rien.
2. **Les mêmes contrôles s'appliquent** qu'à une entrée livrée : charge totale du complexe conforme, géométrie de coordination vérifiée après construction, aucun paramètre manquant, et interdiction de mélanger des champs de force (section 11.4).

L'entrée manuelle est recopiée intégralement dans le rapport, avec sa source, pour qu'une préparation reste rejouable même si le fichier d'origine a changé entre-temps.

---

## 15. Calcul quantique : recommandation et interface

Firas demande quel logiciel retenir. Voici la recommandation, puis la façon dont l'outil s'en abstrait.

### 15.1 Ce dont le projet a besoin

| Usage | Exigence |
|---|---|
| Optimisation de géométrie des fragments et tripeptides de référence | courant, aucun besoin exotique |
| Balayages dièdres relaxés, y compris autour de `N–N` (étapes 11D et 13.4) | nombreux calculs, donc **le coût et l'automatisation comptent plus que la fonctionnalité** |
| Barrière d'inversion de l'azote substitué | optimisation sous contrainte |
| Charges, si l'on va au-delà de CGenFF | dépend du protocole retenu, qui doit être fixé une fois pour toute la bibliothèque |

### 15.2 Recommandation

**ORCA en premier, Psi4 en second, Gaussian seulement si le laboratoire en a déjà la licence.**

| Logiciel | Pour | Contre |
|---|---|---|
| **ORCA** | gratuit pour l'usage académique sur enregistrement, très actif, bon rapport performance/précision en DFT et MP2, parallélisation correcte | pas libre au sens des sources ; conditions d'usage à relire |
| **Psi4** | logiciel libre, **interface Python** qui s'automatise parfaitement depuis PepForge, idéale pour les tests reproductibles | moins rapide qu'ORCA sur les gros calculs |
| **Gaussian** | référence historique, beaucoup de protocoles publiés le citent, utile si l'on veut reproduire exactement une procédure publiée | licence commerciale coûteuse ; aucun intérêt à l'acheter pour ce projet s'il n'est pas déjà disponible |

**Prendre en charge ORCA et Psi4 derrière la même interface**, ce qui coûte peu et évite d'être prisonnier d'un choix : si le laboratoire obtient Gaussian plus tard, c'est une troisième implémentation, pas une réécriture.

Le point qui compte davantage que le logiciel : **le niveau de théorie et le protocole sont fixés une fois pour toute la bibliothèque**, et consignés dans le rapport. Deux entrées dérivées à des niveaux différents ne sont pas comparables entre elles, et une bibliothèque hétérogène serait critiquable en soutenance. Le choix du niveau se fait au vu de la bibliographie de l'étape préalable au fil aza, pas avant.

### 15.3 Interface

Un protocole `QuantumTool` dans `pepforge.tools`, avec une implémentation par logiciel :

- `optimize(fragment, level) -> Geometry`
- `scan_dihedral(fragment, atoms, range, level) -> Profile`
- `charges(fragment, method, level) -> Charges`

Chaque appel passe par `ExternalTool` : version du logiciel enregistrée, sortie analysée pour détecter un calcul non convergé plutôt que de se fier au code de retour. Un calcul non convergé lève `ExternalToolError` et n'entre jamais dans une dérivation.

### 15.4 Ajouter concrètement ORCA et Psi4 au projet

Quatre choses à faire, dans cet ordre, et une seule demande du code.

**1. Installer les logiciels.** Ils ne s'installent pas par `pip install -e ".[dev]"`, parce que ce ne sont pas des dépendances Python de PepForge mais des exécutables externes, exactement comme `psfgen` ou `gmx`.

- **ORCA** : compte académique gratuit à créer sur le portail des développeurs, puis téléchargement de l'archive binaire pour la plateforme, extraction, et le dossier `bin` ajouté au `PATH`. Rien à compiler. La licence académique interdit la redistribution : l'archive n'entre jamais dans le dépôt.
- **Psi4** : installation par `conda` depuis son canal, dans un environnement dédié. C'est le plus simple des deux, et le seul qui s'importe aussi comme module Python, ce qui le rend idéal pour les tests reproductibles.

Aucun des deux ne devient une dépendance déclarée du paquet : PepForge les détecte sur le `PATH` au moment où il en a besoin, et lève `ExternalToolError` s'ils manquent.

**Installer ORCA sous Windows, pas à pas.** Compte à créer sur le forum ORCA (voie académique) ou dans l'espace de téléchargement de FACCTs, licence à accepter, puis téléchargement d'une archive `.zip` qui **contient un installateur** `.exe` : ce n'est pas une archive de binaires à poser à la main. L'archive est à décompresser, l'exécutable à lancer, et il faut choisir l'installation **« Custom » ou « Full »**, parce que l'installation « Typical » ne copie que les modules **série** et laisse de côté la partie parallèle. L'installateur écrit lui-même les variables d'environnement, `PATH`, `ORCADIR` et `XTBEXE` : il n'y a rien à régler à la main, mais les changements ne prennent effet que dans une **fenêtre de commande ouverte après** l'installation. Vérification en une commande, `where.exe orca`. Les modules AUTOCI, s'ils sont nécessaires, se décompressent dans le dossier d'installation et doivent correspondre à la variante installée, série ou parallèle.

Trois pièges spécifiques à Windows. Les calculs se lancent dans un dossier de travail séparé, jamais dans le dossier d'installation. En parallèle, ORCA s'appelle avec son **chemin absolu**, et jamais par `mpirun` : le nombre de cœurs se déclare dans le fichier d'entrée (`!PAL4`, ou un bloc `%pal NProcs ... end` au-delà de huit), et ORCA lance lui-même ses processus. Enfin, un éditeur qui ajoute une extension cachée produit un `input.inp.txt` que rien ne lit.

**Le vrai point de décision sous Windows est le parallélisme** — et il ne se pose que si ORCA est conservé (voir 15.6). ORCA 6 s'appuie sur OpenMPI, et la version attendue est celle qu'indique la page de téléchargement du paquet récupéré (4.1.6 pour la série 6). La documentation est explicite sur Linux et beaucoup plus pauvre sur Windows, où elle finit par suggérer un environnement de type Cygwin. Pour le volume de calculs du projet — des milliers de points de balayage (sections 15.5 et 16) —, faire tourner ORCA sous **WSL2** avec la version Linux est plus simple à maintenir qu'une installation parallèle native Windows, et c'est aussi là que Psi4, xtb et `torsiondrive` s'installent sans friction. Le reste de la chaîne, NAMD et `psfgen`, fonctionne nativement sous Windows : seule la partie quantique gagne à passer par WSL2.

**2. Déclarer le niveau de théorie.** `QuantumSpec` (dans `pepforge.tools.quantum`) porte le logiciel, la méthode, la base, le type de balayage et son pas. Il naît **vide** : `missing_decisions()` liste ce qui reste à fixer et `label()` refuse de produire une étiquette tant que la spécification est incomplète. C'est volontaire, puisque deux entrées de la bibliothèque dérivées à des niveaux différents ne sont pas comparables entre elles.

**Trois lacunes relevées le 26 décembre 2026, à traiter en 11C** (relevé de Firas dans `src/pepforge/tools/quantum.py`, après la lecture du protocole publié de CGenFF en M11.0) : `QuantumSpec` ne porte **qu'un seul** `method` et **qu'un seul** `basis_set`, et `label()` ne rend qu'un « méthode/base », alors que le protocole demande au moins **quatre** niveaux selon la donnée cible — MP2/6-31G(d) pour les géométries, les constantes de force et les balayages ; MP2/6-31+G(d) pour les anions ; HF/6-31G(d) pour les complexes avec une eau ; RIMP2/cc-pVTZ en points simples là où la dispersion domine. Ce qui est « fixé une fois pour toute la bibliothèque » est donc l'**ensemble**, pas une valeur, et le rapport recopie l'ensemble avec, pour chaque niveau, la donnée qu'il vise. La **base diffuse des anions sera réellement employée**, puisque la bibliothèque couvre les états de protonation que le module 2 produit : une entrée anionique dérivée en 6-31+G(d) n'est pas une entrée « dérivée à un autre niveau », c'est le protocole qui prescrit la fonction diffuse pour un anion, et la comparabilité s'entend **au sein du protocole**. Enfin `relaxed_scan` (booléen) et `scan_step_degrees` ne savent pas exprimer « deux tours complets dans chaque sens » : décision rendue le 26 décembre 2026 — **balayage relaxé à 10° en un seul passage pour la bibliothèque**, et **5° avec deux tours complets dans chaque sens, soit quatre passages (864 points pour les trois torsions), sur le seul résidu de référence aza-β³-Ala** — lecture tranchée par Firas le 26 décembre 2026, conforme à la formule de **Wacha 2019** relevée en M11.0, section 3.2 — le protocole CGenFF de la section 5 fixe le niveau des balayages relaxés, jamais leur pas ni leur nombre de passages. Les passages multiples existent pour **exposer l'hystérésis** : l'**écart entre passages est rapporté angle par angle, sans verdict**, là où l'article extrait ensuite le chemin d'énergie minimale en gardant la conformation la plus basse à chaque angle. Comme pour la grille CMAP (section 16), un résidu modèle est approfondi et le reste suit par transfert.

La spécification quantique n'est **pas** dans `PrepConfig` : une préparation de dynamique n'appelle jamais de quantique. Elle appartient au flux de construction de la bibliothèque (étape 11D), et la valeur employée est recopiée dans chaque profil produit et dans l'entrée de résidu correspondante.

**3. Écrire une implémentation par logiciel.** Le protocole `QuantumTool` est déjà en place avec `optimize`, `scan_dihedral`, `charges` et `version`. Une implémentation est un fichier dans `pepforge/tools/`, qui construit le fichier d'entrée, passe par `ExternalTool` pour que la version soit enregistrée et la sortie analysée, et retourne un `TorsionProfile`. Le reste de PepForge ne change pas d'une ligne.

Deux règles pour ces implémentations. D'abord, **un calcul non convergé lève `ExternalToolError`** et n'entre jamais dans une dérivation : le code de retour d'ORCA ou de Psi4 ne suffit pas, il faut analyser la sortie, et les motifs d'échec se construisent en provoquant délibérément l'erreur sur le logiciel installé (section 17). Ensuite, chaque implémentation passe `tests/contracts.py::assert_quantum_tool_contract`, qui vérifie ce qui ne dépend pas du logiciel : version déclarée, profil non vide, spécification recopiée dans le profil, et profil lisible en relatif.

**4. Produire les profils avec leur provenance.** `TorsionProfile` embarque le fragment, les quatre indices d'atomes de la torsion, les points, la spécification, la version du logiciel, la date et le matériel, et `relative_energies_kcal()` donne les énergies relatives au minimum, seule grandeur comparable au champ de force. Ces profils vivent dans `tests/reference/` et sont ce qui sera montré en soutenance pour justifier les paramètres (section 18.8).

### 15.6 Travailler avec Psi4 seul : oui, et c'est défendable

Question de Firas le 27 novembre 2026 : peut-on se passer d'ORCA, dont l'installation est plus lourde ? **Oui.** C'est un choix légitime, et il a même un avantage méthodologique que l'option à deux logiciels n'a pas.

**Ce que le projet demande réellement au quantique.** Des optimisations de fragments capés de trente à cinquante atomes, des balayages dièdres relaxés unidimensionnels au niveau fixé, éventuellement des charges, et au plus une grille bidimensionnelle sur **un** résidu modèle (section 16). À cette taille et à ce niveau, Psi4 est parfaitement dimensionné : MP2 avec ajustement de densité y est efficace, et c'est exactement le niveau du protocole publié de CGenFF auquel la bibliothèque doit s'aligner.

**L'avantage méthodologique, qui est le vrai argument.** Deux entrées de la bibliothèque dérivées avec deux programmes différents, même au même niveau nominal, ne donnent pas des nombres strictement identiques : les seuils d'intégration, l'ajustement de densité et les critères de convergence diffèrent. **Un seul programme pour toute la bibliothèque, avec sa version enregistrée, est donc plus homogène et plus facile à défendre** qu'une bibliothèque dérivée pour moitié avec chacun. L'instinct de simplifier va ici dans le sens de la rigueur, pas contre elle.

**Ce que l'on perd.** La vitesse brute sur les gros calculs, où ORCA est devant, et l'accès commode à des références de très haute précision du type DLPNO-CCSD(T) si le niveau de théorie devait monter. Aucun des deux n'est nécessaire au périmètre décrit ci-dessus. Si l'un le devenait, ORCA s'ajoute comme **une implémentation de plus** derrière `QuantumTool`, sans toucher au reste : c'est précisément ce que l'interface protège.

**Conséquence pratique immédiate : plus besoin de WSL2.** Psi4 est distribué par conda-forge pour **win-64** en plus de Linux et macOS, et l'installation native Windows est prise en charge depuis sa version 1.4. La recommandation de passer la partie quantique sous WSL2 (section 15.4) portait sur le parallélisme d'ORCA : en abandonnant ORCA, le problème disparaît. NAMD et `psfgen` étant déjà natifs Windows, toute la chaîne tourne alors sur un seul environnement.

```
conda install conda-forge::psi4
```

**Décision retenue : Psi4 seul**, installé par conda-forge, avec sa version enregistrée dans chaque profil produit. ORCA reste documenté en 15.4 et possible plus tard, sans que cela remette en cause une seule dérivation déjà faite, à condition de ne jamais mélanger les deux au sein d'une même bibliothèque.

### 15.5 Automatiser davantage : les briques existantes

Écrire une implémentation par logiciel (section 15.4) n'est pas la seule voie, et ce n'est pas la plus automatique. Quatre briques existent, toutes libres et installables par `pip` ou `conda`, et trois méritent d'être reprises plutôt que réécrites.

**1. Une seule couche de pilotage au lieu d'une implémentation par logiciel : QCEngine.** QCEngine (écosystème MolSSI / QCArchive) expose **une même API Python** pour ORCA, Psi4, PySCF, xtb, Gaussian et d'autres : on décrit la molécule et le calcul voulu, la couche construit le fichier d'entrée, lance le programme et retourne un résultat structuré, provenance comprise. Conséquence pour PepForge : `QuantumTool` reçoit **un seul** adaptateur, celui de QCEngine, au lieu d'un par logiciel, et l'analyse de sortie — la partie fragile et spécifique à chaque version — n'est plus à notre charge. C'est l'option la plus rentable des quatre.

**2. Les balayages de torsion : torsiondrive, et c'est un vrai problème technique, pas du confort.** Un balayage relaxé naïf avance point par point en partant de la géométrie précédente. Il reste alors piégé dans une branche conformationnelle et retourne une courbe qui dépend du sens de parcours : c'est l'**hystérésis**, et elle donne une barrière fausse. `torsiondrive` résout cela par **propagation de front d'onde** : chaque point est relancé depuis toutes les géométries voisines déjà optimisées, et seule la plus basse est conservée. Pour la torsion `N–N`, dont tout le projet dépend, c'est exactement le piège à éviter. La méthode est publiée, et c'est aujourd'hui la façon correcte de produire un profil de torsion de référence.

**3. Du quantique dans le même processus, sans exécutable à trouver : PySCF.** PySCF s'installe par `pip`, s'importe comme un module et n'a ni fichier d'entrée ni fichier de sortie à analyser ; les optimisations de géométrie passent par `geomeTRIC`, qui est aussi l'optimiseur sous contrainte utilisé par `torsiondrive`. Deux avantages pour ce projet : les tests de PepForge peuvent exécuter un vrai calcul quantique minuscule en CI, ce qu'aucun exécutable sous licence ne permet ; et une variante accélérée sur GPU existe, ce qui fait servir deux fois le GPU qui sera de toute façon acheté pour la dynamique (section 16). L'interface Python de Psi4 offre la même propriété.

**4. Une pré-passe semi-empirique : xtb / GFN2.** Les méthodes de liaison fortes semi-empiriques coûtent quelques secondes là où MP2 coûte des minutes. Elles ne remplacent **jamais** les valeurs de référence, mais elles pré-optimisent les géométries, explorent les conformères et éliminent les points inutiles avant la série au niveau fixé. Pratiquement, cela réduit le coût de la série finale sans rien changer à son niveau de théorie, à condition d'écrire noir sur blanc que les valeurs de référence sont toutes au niveau fixé, et jamais semi-empiriques.

**Ce qu'il ne faut pas attendre de ces briques.** Deux limites honnêtes. D'abord, un gestionnaire de file de calculs avec base de données (`QCFractal`) n'a pas sa place ici tant que les séries tiennent sur un poste de bureau : les fichiers de référence de la section 18.8 suffisent, et une base à administrer serait un coût net. Ensuite, les outils d'**ajustement** automatique de paramètres de cet écosystème (`ForceBalance`, chaîne Open Force Field) sont conçus autour de formats de type AMBER/SMIRNOFF, pas de CHARMM : côté quantique ils sont indifférents au champ de force et donc utilisables, mais l'ajustement des paramètres CHARMM36m reste à faire dans PepForge, où la comparaison de profils vit déjà. Enfin, les jeux de données publics de QCArchive contiennent des milliers de balayages de torsion déjà calculés, mais il est très improbable qu'un squelette aza-β³ y figure : à vérifier en quelques minutes, sans compter dessus.

**Recommandation.** Garder ORCA en exécutable externe, parce que sa licence interdit de le distribuer et qu'aucune couche n'y change rien, mais **piloter par QCEngine** plutôt que d'écrire un adaptateur par logiciel, **produire les balayages par torsiondrive**, et **ajouter PySCF** comme implémentation installable par `pip` qui rend les tests exécutables en CI. La pré-passe `xtb` vient ensuite, si le coût de la série le justifie. L'interface `QuantumTool` de la section 15.4 ne change pas : ces briques sont ce qui se trouve derrière elle, et c'est précisément ce que l'interface protège.

**Point de prudence sur le coût.** Des balayages bidimensionnels pour une trentaine d'entrées représenteraient des centaines de milliers de points de calcul. Le périmètre réaliste est : balayages **unidimensionnels** sur les torsions critiques pour chaque entrée, et traitement approfondi sur **un ou deux résidus de référence**. Ce périmètre est à valider avec Firas avant de lancer la moindre série.

---

## 16. Faisabilité des calculs sur un poste de bureau

Firas a posé deux questions le 27 novembre 2026 : combien coûte l'option C de la section 13.3, et l'outil doit-il tourner sur un PC de bureau plutôt que sur un calculateur ? Réponse : oui, à condition de choisir le bon périmètre. Voici les chiffres et la contrainte qui décide.

### 16.1 L'obstacle n'est pas le temps de calcul, c'est le format

Un acide aminé α a **deux** torsions de squelette, `φ` et `ψ` : c'est pourquoi CMAP est une grille bidimensionnelle. Le squelette aza-β³ `-NH-N(R)-CH2-CO-` en a **trois** : autour de `N–N`, de `N–CH2` et de `CH2–C(=O)`. L'équivalent exact de CMAP pour ce squelette serait donc une grille **tridimensionnelle**.

Or le terme CMAP de CHARMM et de NAMD est une grille **2D** déclarée sur huit atomes couvrant deux dièdres consécutifs — **mesuré en M11.0** sur le toppar figé ([note, section 7](etape-11/m11.0/M11.0-note-bibliographique.md#7-vérification-gratuite-du-motif-cmap-condition-8)) : 33 lignes `CMAP` dans le `.rtf`, 7 motifs distincts, chacun couplant deux dièdres qui partagent exactement trois atomes, et 6 motifs de types dans le `.prm`, tous en grille 24 × 24. **Une correction 3D n'est pas exprimable dans ce format.** Deux vérifications à faire avant toute dépense de calcul, et elles sont gratuites :

1. Le motif de huit atomes exigé par CMAP peut-il être déclaré sur la suite d'atomes du squelette aza-β³ ?
2. Si oui, lesquelles des trois torsions le couple ainsi formé décrit-il réellement ?

Si la réponse à la première est non, l'option C tombe, et il reste l'option B. Si elle est oui, l'option C n'est possible qu'en 2D : on retient les deux torsions dominantes dans la grille, et la troisième est traitée par des termes dièdres ordinaires validés par balayage 1D.

**Les deux vérifications ont été faites en M11.0** ([note, section 7](etape-11/m11.0/M11.0-note-bibliographique.md#7-vérification-gratuite-du-motif-cmap-condition-8)) : le motif se déclare, sur deux couples de torsions et deux seulement parmi les trois du résidu aza, de sorte que **l'option C ne tombe pas** mais se réduit à ces deux candidates, le choix dépendant des balayages de 11D. Les questions restent écrites ci-dessus parce qu'elles sont la méthode ; la réponse mesurée les suit.

### 16.2 Ordres de grandeur

Hypothèses, à calibrer (section 16.4) : résidu aza coiffé à petite chaîne latérale, 25 à 45 atomes ; poste de bureau de 8 à 16 cœurs et 32 à 64 Go ; grille à 15°, soit 24 valeurs par torsion ; « niveau modeste » = DFT en petite base, 2 à 5 min par point optimisé sous contrainte ; « niveau de référence » = DFT dispersive en triple zêta ou RI-MP2, 20 à 60 min par point.

| Travail | Points | Niveau modeste | Niveau de référence |
|---|---|---|---|
| Balayages 1D, 3 torsions, **un** résidu | 72 | 3 à 6 h | 1 à 3 jours |
| Balayages 1D, **toute la bibliothèque** (~30 entrées) | 2 160 | 5 à 8 jours | 1 à 3 mois |
| Grille 2D 24×24, **un** résidu | 576 | 1 à 2 jours | 8 à 24 jours |
| Grille 3D grossière 12×12×12, **un** résidu | 1 728 | 4 à 6 jours | 3 semaines à 2 mois |
| Grille 3D 24×24×24, **un** résidu | 13 824 | 1 à 1,5 mois | 6 mois à 1,5 an |
| Grille 2D × 30 entrées | 17 280 | 1 à 2 mois | 8 mois à 2 ans |

**Le pas de balayage de ce tableau est périmé depuis le 26 décembre 2026** (Q-M11.0-2, lacune (c) de `QuantumSpec`, section 15) : les 24 valeurs par torsion correspondent à un pas de 15°, alors que la décision retient **10° en un seul passage pour la bibliothèque** et **5° avec quatre passages — deux tours complets dans chaque sens — sur le seul aza-β³-Ala de référence**. Les comptes à utiliser, recalculés depuis la décision : 36 points par torsion, soit **108 points pour un résidu** (au lieu de 72) et **3 240 pour une trentaine d'entrées** (au lieu de 2 160), soit une fois et demie les lignes correspondantes. Pour le résidu de référence, 72 points par torsion et par passage, et **quatre passages** — deux tours complets dans chaque sens, lecture tranchée par Firas le 26 décembre 2026, conforme à la formule de Wacha 2019 relevée en M11.0, section 3.2 —, soit **864 points** pour les trois torsions, douze fois la première ligne. Le total de la bibliothèque devient donc 3 240 − 108 + 864 = **3 996 points**, les 108 points de ce résidu à 10° étant absorbés par son balayage à 5° (l'autre lecture donnait 3 564, soit 432 points de moins, 12 % de ce total-là : trop peu pour s'écarter de la méthode publiée sur le seul résidu dont la fonction est de la valider contre elle-même). Les passages multiples servent à **exposer l'hystérésis**, donc l'écart entre passages est rapporté angle par angle **sans verdict**. Les lignes de grille 2D et 3D sont inchangées : elles portent sur la grille CMAP, pas sur les balayages 1D.

**Les deux colonnes de coût sont périmées elles aussi** (même arbitrage) : elles décrivent un « niveau modeste » en DFT à petite base et un « niveau de référence » en DFT dispersive triple zêta ou RI-MP2, alors que la section 15 porte désormais que l'article **écarte lui-même** la fonctionnelle à dispersion corrigée pour un paramètre destiné à cohabiter avec CGenFF, et que le niveau retenu, **MP2/6-31G(d)**, ne correspond à **aucune** des deux. Elles ne décrivent donc plus le niveau du projet. Le calibrage de 11D (section 16.4) produit **un seul temps de paroi par point à MP2/6-31G(d) sur le poste réel**, et les deux colonnes se recalculent depuis ce chiffre : sans cela le critère de calibrage multiplierait des comptes corrects par des temps qui décrivent des niveaux que personne ne lancera.

### 16.3 Verdict, et la porte de sortie

| Scénario | Sur un poste de bureau |
|---|---|
| Options A puis B, balayages 1D sur toute la bibliothèque | **faisable** : quelques jours au niveau modeste, et le travail se découpe en lots indépendants qui tournent la nuit |
| Option C en 2D sur **un** résidu de référence | **faisable** : 1 à 2 jours au niveau modeste, jusqu'à trois semaines au niveau de référence |
| Option C en 3D, même grossière | **à écarter** : des semaines pour un seul résidu, et non exprimable dans NAMD |
| Option C sur toute la bibliothèque | **non**, ni sur un poste de bureau ni sur un calculateur modeste |

**La porte de sortie est méthodologiquement propre** : CHARMM n'a pas une grille par résidu, il utilise pour l'essentiel **une seule correction pour tous les acides aminés standards**, avec des cas particuliers pour la glycine et la proline. La même logique s'applique ici : dériver **une** correction de squelette sur un résidu aza modèle à petite chaîne latérale, la transférer aux autres entrées, et valider chaque entrée par des balayages 1D. Le coût total tombe à une grille 2D plus les balayages 1D par résidu — **108 points** depuis la décision du 26 décembre 2026, et non les 72 du pas d'origine (encadré sous 16.2) —, ce qui tient sur un poste de bureau. Les durées de ce verdict et de son tableau se recalculent, elles aussi, depuis le temps de paroi mesuré à MP2/6-31G(d) au calibrage de 11D, puisque les deux colonnes de coût de 16.2 décrivent d'autres niveaux. Cas particuliers à prévoir : l'aza-glycine et tout résidu cyclique.

### 16.4 Calibrer avant d'engager

Les chiffres de 16.2 sont des ordres de grandeur, pas des mesures. Première tâche de l'étape 11D, avant toute série : lancer **une seule** optimisation sous contrainte sur le poste réel, au niveau de théorie envisagé, mesurer le temps de paroi, et multiplier par les nombres de points du tableau, **corrigés par le pas décidé le 26 décembre 2026** (encadré sous 16.2) et non par les 15° d'origine. Ce temps de paroi est mesuré **au niveau retenu, MP2/6-31G(d)**, et c'est lui qui remplace les deux colonnes de coût de 16.2, qui décrivent d'autres niveaux. Une heure de travail qui remplace toutes les estimations par un chiffre. Le résultat est consigné dans `tests/reference/` avec la description du matériel.

### 16.5 Le vrai poste de calcul, c'est la dynamique

À ne pas perdre de vue : le quantique n'est pas le gros consommateur du projet. Un peptide de 100 résidus solvaté représente 30 000 à 50 000 atomes. Sur un poste sans accélérateur graphique, la production se compte en quelques nanosecondes par jour ; avec un GPU correct, plutôt en dizaines de nanosecondes par jour. **Pour NAMD, le GPU pèse bien plus lourd que le nombre de cœurs.** Conséquences pratiques :

- l'investissement matériel utile est un GPU, pas un processeur à grand nombre de cœurs ;
- les durées de production et le nombre de répliques (`ProtocolSpec`, étape 9 du plan) doivent être choisis en connaissance de ce débit, et non copiés d'articles utilisant des calculateurs ;
- le rapport consigne le matériel utilisé, pour que les durées de simulation soient interprétables.

### 16.6 Produire les fichiers ne coûte rien ; les défendre coûte

Point à ne pas confondre, parce que la confusion est facile : **les options A, B et C de la section 13.3 ne concernent que la correction CMAP, pas la production des fichiers.** Aucune n'est un prérequis pour obtenir un `.str`, un `.prm`, un `.psf` et un `.pdb` de pseudopeptide.

| Travail | Ce qu'il demande | Coût sur un poste de bureau |
|---|---|---|
| `.str` du fragment aza par CGenFF | CGenFF attribue les types et les charges **par analogie**, avec des pénalités. Ce n'est pas un calcul quantique | secondes à une minute |
| Transformation en résidu de chaîne : `RESI`, patches `PRES`, charges de jonction entières | travail de **développement** (étape 11C), pas de calcul | aucun calcul |
| `.prm` | CHARMM36m fourni, plus les ajouts dérivés | aucun calcul |
| `.psf` et `.pdb` par `psfgen` | assemblage du système | secondes |
| **Valider** que ces fichiers donnent la bonne énergétique de squelette | balayages 1D, options A puis B | heures à jours par résidu |
| Option C, grille CMAP | voir 16.2 et 16.3 | 1 à 2 jours pour un résidu modèle, au « niveau modeste » du tableau 16.2 — colonne périmée depuis le 26 décembre 2026, à recalculer depuis le temps de paroi mesuré à MP2/6-31G(d) au calibrage de 11D |

Autrement dit : produire les fichiers est immédiat, et c'est précisément le danger. **Un `.psf` incorrect s'assemble et se simule sans rien signaler** ; la trajectoire aura l'air normale alors que les préférences conformationnelles du squelette modifié seront fausses. C'est pour cela que la validation existe, et que les contrôles de la section 13 énumèrent les termes depuis le `.psf` réellement produit : un paramètre manquant doit lever une erreur, jamais être omis en silence.

Ordre de travail recommandé, qui va du moins coûteux au plus coûteux :

1. produire les fichiers (minutes) ;
2. faire passer les contrôles d'intégration de la section 13.1 (aucun calcul) ;
3. lancer les balayages 1D et mesurer l'écart (heures à jours) ;
4. **au vu des chiffres seulement**, décider si l'option B suffit ou si l'option C se justifie.

---

## 17. Politique d'absence d'erreur silencieuse

Exigence posée par Firas le 27 novembre 2026 : **aucune erreur silencieuse, ni dans le `.psf` ni dans les autres fichiers**. C'est la plus importante du projet, parce qu'une erreur silencieuse ne se voit pas à la lecture d'une trajectoire : elle se voit à la soutenance.

### 17.1 Le principe : ne jamais croire l'outil sur parole

Un code de retour nul ne prouve rien, et un avertissement affiché dans un flot de sortie de plusieurs centaines de lignes n'est pas un signalement. La seule méthode fiable est l'**inventaire attendu contre fichier produit** :

1. Avant d'écrire quoi que ce soit, PepForge construit, à partir du `Peptide` et du `ParameterSet`, un **inventaire attendu** : nombre d'atomes par résidu, résidus dans l'ordre, liaisons du squelette, extrémités, ponts disulfure, charge nette, nombre de termes CMAP attendus.
2. Après écriture, PepForge **relit le fichier réellement produit** et en extrait le même inventaire.
3. Les deux inventaires sont comparés terme à terme. Toute différence lève `QualityCheckError`.

Cette méthode ne dépend ni de la version de `psfgen`, ni de la façon dont il formule ses avertissements. C'est ce qui la rend robuste.

**Ce mécanisme est implémenté** dans [`pepforge.checks.inventory`](../src/pepforge/checks/inventory.py), avec ses tests dans [`tests/test_inventory.py`](../tests/test_inventory.py) : un test par piège du catalogue 17.2. Deux décisions de conception y portent toute la valeur :

1. **Un champ non vérifiable est un échec, jamais un succès.** Si l'une des deux faces ignore une valeur, le résultat est `FAIL` avec la mention « non vérifiable ». « Je n'ai pas pu contrôler » ne doit jamais se lire comme « tout va bien » : c'est exactement par là qu'une erreur silencieuse s'installe.
2. **La comparaison ne s'arrête pas au premier écart** : un résultat par champ, pour qu'un rapport montre tous les problèmes d'un coup.

L'extraction de l'inventaire d'un fichier produit est propre à chaque moteur et vit dans `engines` ; la comparaison, elle, est pure, et se teste donc sans aucun outil externe installé.

**Depuis l'étape 1**, les ponts disulfure de l'inventaire attendu viennent des liaisons déclarées sur le `Peptide`. Une déclaration qui n'a pas de champ dans l'inventaire (cyclisation tête-queue, modification de chaîne latérale) fait **refuser** la construction de l'inventaire attendu (`UnsupportedFeatureError`) : un inventaire qui l'omettrait laisserait écrire un fichier sans elle, et la comparaison ne pourrait pas s'en apercevoir. Le champ correspondant s'ajoutera avec la prise en charge de la déclaration, pas avant.

### 17.2 Catalogue des défaillances silencieuses

Ce catalogue est à compléter au fil des outils réellement utilisés. Chaque ligne devient un contrôle nommé dans `checks`, avec son test `PASS` et son test `FAIL`.

| Étape | Ce qui se passe sans contrôle | Contrôle qui l'attrape |
|---|---|---|
| Lecture PDB | conformations alternatives non résolues : un atome sur deux est retenu arbitrairement | inventaire : aucun `alt_loc` restant |
| Lecture PDB | résidus manquants dans la structure, donc **rupture de chaîne** au milieu du peptide | continuité de la numérotation et des liaisons du squelette |
| `psfgen` | un nom de résidu absent de la topologie : le résidu peut être **ignoré**, et le `.psf` sort amputé | comparaison du nombre de résidus et d'atomes attendus contre produits |
| `psfgen` | un atome du PDB absent de la topologie, ou l'inverse : écarté ou régénéré | comparaison atome par atome, par nom et par résidu |
| `psfgen` | coordonnées manquantes devinées automatiquement, parfois mal placées | aucun atome à une position dupliquée ou aberrante ; distances de liaison dans une plage sourcée |
| `psfgen` | patch non appliqué ou appliqué au mauvais résidu : extrémités fausses, jonction absente | les extrémités produites correspondent à celles du `Peptide` ; chaque jonction attendue porte sa liaison |
| `psfgen` | pont disulfure non déclaré : deux cystéines libres au lieu d'un pont | inventaire des ponts attendus contre liaisons `S–S` présentes |
| `psfgen` | **terme CMAP absent** pour un résidu standard, parce qu'une référence traversant la jonction ne s'est pas résolue | comptage des termes CMAP du `.psf` contre le nombre de résidus standards attendus (section 13.3) |
| Paramètres | un dièdre sans paramètre propre est capté par une **entrée générique à jokers** : un paramètre s'applique, mais ce n'est pas le bon | détection et comptage des termes résolus par joker, listés dans le rapport |
| Paramètres | paramètres 1-4 explicites non déclarés : les valeurs non liées ordinaires s'appliquent à la place | vérification que chaque type concerné déclare `eps14` et `rmin14` là où CHARMM36m le fait |
| Paramètres | termes `NBFIX` non appliqués parce que les types diffèrent | liste des `NBFIX` attendus contre ceux effectivement actifs ; pour l'eau et les ions (relevé R4 de M8.0 : le bloc 1 seul perd `NBFIX SOD–OC` sans message), `solvation.nbfix` exige actif chaque `NBFIX` du bloc 2 dont les deux types sont dans le `.psf` |
| Charges | redistribution de jonction approximative : charge nette non entière de quelques centièmes | charge nette relue dans le `.psf`, comparée à la charge théorique, tolérance stricte |
| Solvatation | chevauchement atomique, ou marge de boîte insuffisante | distance minimale entre atomes non liés ; marge mesurée sur le système produit (`solvation.clashes`, `solvation.box_margin`, M8.1) |
| Solvatation | le soluté interagit avec sa propre image quand la cellule est trop petite : code 0, énergie changée, **aucune ligne signalée** (relevé R1 de M8.0 : côtés 20 et 16 Å ; message fatal seulement à 12 Å) | garde côté > 2 × `pairlistdist` à la construction et contrôle mesuré sur la cellule relue (`solvation.box_margin`, Q-M8.0-3) |
| Protocole | une phase relancée avec une configuration modifiée à la main : code 0, résultats d'un autre protocole | `pepforge check-run` compare chaque configuration relue aux mots-clés du manifeste ; `protocol.files` recalcule l'attendu depuis le `ProtocolSpec` (M9.1) |
| Protocole | valeur écrite mal lue par NAMD (graine, température, pression, pas, ordre PME) : rien ne le signale | chaque valeur écrite relue sur sa ligne « Info: » du journal (`dynamics.run_logs`, `energy.minimization`, Q-M9-28) |
| Protocole | sans graine écrite, NAMD en tire une de l'horloge (relevé M9.1), code 0, aucune ligne : la configuration lancée n'est pas celle que le rapport décrit | graine des phases d'installation déclarée dans le `ProtocolSpec`, écrite dans le point unique et la minimisation et relue dans leurs journaux (Q-M9-31 : aucune valeur tirée de l'horloge) |
| Protocole | choix du plan FFTW par mesure du temps : le dernier chiffre imprimé d'ELECT et de POTENTIAL du point unique change d'un lancement à l'autre, même à `+p1`, sans aucune ligne signalée (essai du 22 décembre 2026) | `FFTWEstimate yes` écrit (guide p. 59) ; égalité octet pour octet gardée sans tolérance, cinq validations complètes comparées valeur par valeur, table M9.1 relevée avec ce réglage (Q-M9-33 ; cause non établie ; point unique seulement, jamais une minimisation longue) |
| Protocole | cellule qui rétrécit sous la grille de patchs : FATAL seulement quand la grille ne tient plus (relevé M9.0, cas 10 à 16 Å) | garde côté / patchs > PATCH DIMENSION / k sur chaque ligne du `.xst` (interprétation du guide p. 197, Q-M9-22) et catégorie `cell_too_small` |
| Solvatation | eau ou ion mal formé, ion renommé, soluté déplacé par l'assemblage (relevé R6 de M8.0, preuve de la ligne : OH2 et H1 permutés dans la première eau du `.pdb`, noms gardés : code 0, **aucune ligne**, énergie changée, BOND 14,32 → 153,90 ; famille « `.pdb` dans un autre ordre » de M7.0) | `solvation.inventory`, `solvation.coordinates` (géométrie de chaque eau relue : seul contrôle qui voit R6), `solvation.ion_count` |
| Solvatation | numéro de résidu au-delà de 9 999 : psfgen écrit le résidu 10000 comme `0` (et 10001 comme `1`) dans le `.pdb`, code 0, **aucune ligne**, et passe le `.psf` au format `PSF EXT` (relevé R7 de M8.0) | garde : 9 999 eaux au plus par segment, numérotation redémarrée à chaque segment (Q-M8.0-9, `engines/data/namd_solvation.yaml`) ; `.psf` au format `PSF EXT` refusé dès la sortie de psfgen (`engines/namd_solvation.py`) et à la relecture (`solvation.inventory`) |
| `psfgen` | nom de résidu de plus de quatre caractères : le `.psf` X-PLOR garde le nom entier en décalant les colonnes, mais **`writepdb` le tronque silencieusement à quatre caractères** — code 0, aucune ligne `Warning` ni `ERROR`, journal terminé par `Info: pdb file complete.` (mesuré en M11.0 sur le psfgen figé, noms de 3 à 8 caractères) | double : **prévention**, l'écriture refuse un nom de plus de quatre caractères par une erreur nommée ; **détection**, la relecture compare les noms de résidus du `.pdb` à ceux du `.psf` (seizième contrôle de `engines/reread.py`) — la détection attrape aussi une troncature venue d'ailleurs. **Écrits en M11A.1** : `engines/residue_names.py` lit la limite dans `engines/data/residue_names.yaml` (mesure et source) et `engines/psfgen.py` l'applique avant toute écriture (`ResidueNameTooLongError`, « Rien n'a été écrit. ») ; `reread.pdb_residue_names` compare les deux fichiers **atome par atome** (même clé que `reread.pdb_order`, qui reste seul juge de la présence et de l'ordre) et dit quand l'écart **est** exactement la troncature mesurée |
| `psfgen` | **terme CMAP écrit sur un chemin qui n'est pas connexe** : psfgen vérifie que les huit atomes du motif existent, jamais que le chemin en est un. Sur un résidu de squelette `N–NX–CA–C` sans liaison `N–CA`, `last CT3` fait écrire le terme `… N CA C …`, code 0, « total of 3 cross-terms », aucun avertissement (mesuré en M11.0) | chaque terme CMAP du `.psf` relu vérifié **connexe** : ses huit entrées forment deux dièdres dont le second est le premier décalé d'un atome, donc cinq atomes distincts, et les quatre paires consécutives de ces cinq atomes figurent toutes au bloc `!NBOND` (définition vérifiée sur les sept motifs du toppar ; test `PASS` sur `Ac-RGDS-NH2`, test `FAIL` sur un résidu d'essai de ce type ; à écrire en 11D) — le `.rtf` d'essai de M11.0 a été construit **hors du dépôt** et n'y a pas été versé, donc 11D le reconstruit et le verse dans `tests/data/` avec le test |
| Protonation | état choisi par un outil tiers sans que ce soit demandé | chaque état de protonation du système produit est comparé à celui décidé à l'étape 2 |
| Conversion entre moteurs | perte des termes CMAP, des paramètres 1-4 ou altération des charges | nombre d'atomes, charge nette **et énergie en point unique** comparés avant et après |
| Métal | centre métallique dissocié du chélateur en cours de simulation sans que rien ne le signale | géométrie de coordination vérifiée après construction, puis contrôlée en fin d'équilibration |

### 17.3 Les avertissements sont des erreurs

Règle par défaut : **toute ligne d'avertissement d'un outil externe fait échouer l'étape.** Une exception ne s'obtient qu'à trois conditions, cumulatives :

1. le motif exact est inscrit dans une liste d'exceptions versionnée, dans les données du projet ;
2. la raison est écrite, avec la version de l'outil concernée ;
3. l'exception est reportée dans le rapport de chaque préparation où elle s'applique, et non seulement dans le code.

La liste des motifs d'échec de `ExternalTool` ne peut pas être devinée : elle doit être **construite et vérifiée contre les outils réellement installés**, en provoquant délibérément chaque erreur pour observer ce que l'outil affiche. C'est un travail d'étape, pas une liste écrite d'avance.

Première exception inscrite (étape 8, M8.1, Q-M8.0-12) : `engines/data/namd_water_exception.yaml`, deux lignes exactes de NAMD 3.0.3 avec l'eau TIP3 du toppar figé (SHA-256 du `.str`) ; « Ignored N bonds with zero force constants » n'est acceptée que si N = nombre d'eaux du `.psf` relu et BONDS de NAMD = liaisons du `.psf` − eaux, sinon `FAIL` `water_exception` ; « Will get H-H distance in rigid H2O from H-O-H angle » est sans effet numérique (2 × 0,9572 × sin(104,52°/2) = 1,5139 Å, distance H–H du toppar, l. 240).

Deuxième exception (étape 9, M9.1) : la ligne exacte « Info:         ERROR TOLERANCE : 1e-08 », imprimée par NAMD 3.0.3 dans chaque journal avec `rigidBonds` (relevés M9.0 et M9.1), contient le mot ERROR sans signaler d'erreur ; elle est inscrite dans `accepted_flagged_lines` de `engines/data/namd_tools.yaml`. Les résumés « Info: N pairlist warnings in past M steps » ne sont pas signalés (le mot n'est pas « Warning: ») : ils sont comptés et rapportés dans chaque phase (point unique, minimisation et dynamiques), sans verdict (arbitrage Q-M9-21 (c), guide p. 198 : les interactions restent calculées correctement), comme les lignes « Info: Pairlistdist is too small for N computes during timestep T. », comptées à part (Q-M9-32 (a)) ; un compte non nul est écrit à côté de `pairlistdist` et de l'écart documenté avec les 16 Å de Huang 2017, et rouvre Q-M9-8 en production sans être un échec. Une violation de marge (p. 196) reste un échec, mais son motif n'a pas été provoqué, après deux essais (limitation, Q-M9-27 (b)).

### 17.4 Contrôles de dernier recours

Même avec tout ce qui précède, trois contrôles numériques attrapent ce que l'inventaire ne voit pas :

- **Charge nette relue** dans les fichiers produits, jamais recopiée de l'entrée.
- **Énergie en point unique** calculée sur le système produit : une valeur aberrante révèle un paramètre absurde ou un chevauchement, là où les comptages sont tous corrects.
- **Minimisation courte qui doit converger** : un système mal paramétré diverge ou stagne.

Ces trois valeurs sont consignées dans le rapport, avec le matériel et les versions d'outils, pour qu'une préparation reste comparable à une autre.

### 17.5 Ce que cela impose au code

- `EngineFiles` porte `net_charge` et `atom_count` **relus dans les fichiers produits** (section 4) : c'est déjà le contrat, et cette section explique pourquoi.
- Chaque contrôle du catalogue 17.2 est une fonction pure de `checks`, avec son test `PASS` et son test `FAIL` (règle 7 du projet).
- `ExternalTool` analyse la sortie et non le seul code de retour : c'est déjà son contrat, la liste de motifs reste à construire.
- Un échec arrête le pipeline par `QualityCheckError` et produit un **rapport partiel lisible** : savoir où ça s'est arrêté fait partie de l'absence d'erreur silencieuse.

---

## 18. Comment vérifier et valider une sortie

La section 7 décrit comment on teste le **code**. Celle-ci décrit comment on contrôle une **sortie scientifique** : les fichiers d'un pseudopeptide donné. Question posée par Firas le 27 novembre 2026.

D'abord, deux mots qu'il ne faut pas confondre, parce qu'ils coûtent des choses très différentes :

- **Vérifier** : le fichier dit-il ce que je voulais dire ? C'est une question de conformité. Gratuit, automatisable, et c'est ce qui attrape les erreurs silencieuses.
- **Valider** : le modèle décrit-il correctement la molécule ? C'est une question de pertinence physique. Coûteux, et cela exige une référence extérieure, quantique ou expérimentale.

Un fichier peut être parfaitement vérifié et complètement invalide. C'est le cas le plus dangereux, et c'est précisément celui du résidu aza-β³ paramétré par analogie.

### 18.1 L'échelle, du moins coûteux au plus coûteux

| Niveau | Ce qu'on contrôle | Coût | Ce qu'il attrape |
|---|---|---|---|
| 0 | conformité des fichiers | minutes | erreurs silencieuses de construction |
| 1 | cohérence numérique | minutes | paramètres absurdes, chevauchements |
| 2 | cohérence structurale | heures | géométrie fausse du résidu modifié |
| 3 | cohérence énergétique | jours | énergétique de squelette fausse |
| 4 | accord expérimental | la thèse | le modèle décrit-il le vrai peptide |

Un niveau ne se saute pas : chacun attrape des défauts que le suivant masquerait.

### 18.2 Niveau 0 — conformité des fichiers

À faire pour **chaque** sortie, sans exception. C'est ce que `pepforge.checks.inventory` automatise, et que l'on peut aussi contrôler à la main.

1. **Charge nette** : sommer les charges partielles du `.psf` et comparer à la charge théorique attendue au pH retenu. Dans VMD, la somme pondérée par la charge d'une sélection donne cette valeur directement. Tolérance stricte : un écart de quelques centièmes trahit une redistribution de jonction approximative.
2. **Nombre d'atomes et de résidus**, comparés à ce qui était voulu, résidu par résidu. Un résidu ignoré par l'outil se voit ici, et nulle part ailleurs.
3. **Le résidu modifié existe** sous le nom attendu, avec son nombre d'atomes attendu.
4. **Les liaisons de jonction existent.** Visuellement, dans VMD, une liaison de squelette absente apparaît comme une rupture dans la chaîne. Par script, on vérifie que les deux atomes de jonction figurent bien dans la liste des liaisons l'un de l'autre.
5. **Les extrémités** produites correspondent à celles demandées.
6. **Les termes croisés** : la section du `.psf` qui porte les termes CMAP (`NCRTERM`) doit en compter autant qu'il y a de résidus standards attendus. Un terme manquant ne provoque aucune erreur à l'exécution (section 13.3).
7. **Aucune coordonnée aberrante** : pas d'atome à l'origine, pas deux atomes au même endroit. C'est la trace d'une coordonnée devinée par l'outil. *Contrôle automatique à définir avec une source* (module 4, M4.2b, Q-M42b-7) : l'ancien contrôle `structure.geometry` est retiré du catalogue, sa partie recouvrement devenant `structure.clashes_intrachain` ; aucun seuil n'est choisi sans source.

### 18.3 Niveau 1 — cohérence numérique

8. **Charger le système dans NAMD pour zéro pas** et lire les énergies initiales. C'est le test le plus rentable du lot : un paramètre lié absent fait échouer NAMD bruyamment, et une énergie absurde ou non finie saute aux yeux. Quelques secondes.
9. **Minimisation courte** : l'énergie doit décroître régulièrement puis se stabiliser. Une divergence, une stagnation immédiate ou un atome qui part à l'infini signalent un paramètre faux ou un chevauchement.
10. **Comparer la géométrie avant et après minimisation.** Si le déplacement est concentré sur le résidu modifié, ses paramètres sont en cause ; si tout bouge, c'est la structure de départ.

### 18.4 Niveau 2 — cohérence structurale

11. **Dynamique courte**, puis contrôle que la chimie du résidu modifié tient : longueurs de liaison stables, liaison `N–N` qui ne s'allonge pas anormalement, amide `ω` restant proche de la planéité, chiralité des autres résidus préservée.
12. **Inspection visuelle** du voisinage modifié dans VMD ou PyMOL. À ne pas négliger : l'œil repère des choses qu'aucun contrôle ne cherche.
13. **Comparer la géométrie du résidu aza** obtenue en champ de force à la géométrie **optimisée en quantique** du fragment coiffé. C'est la première confrontation à une référence extérieure.

### 18.5 Niveau 3 — cohérence énergétique

14. **Profils de torsion** champ de force contre quantique sur les torsions critiques, dont `N–N` (étapes 11D et 13.4).
15. **Répliques indépendantes** : deux simulations aux vitesses initiales différentes doivent converger vers les mêmes populations conformationnelles. Si elles divergent, l'échantillonnage est insuffisant, et aucune conclusion n'est permise — ce n'est pas nécessairement une erreur de paramètres, mais cela interdit de conclure.
16. **Peptide témoin, et c'est le contrôle le plus rentable de toute la liste.** Simuler le peptide **non modifié**, en CHARMM36m pur, dans exactement les mêmes conditions. S'il se comporte conformément à ce qui est publié pour lui et que la version aza part dans tous les sens, le problème est dans les paramètres dérivés, pas dans le protocole. Et inversement : si le témoin se comporte déjà mal, inutile d'accuser le résidu modifié. Ce témoin coûte une simulation et sépare proprement les deux sources d'erreur.

### 18.6 Niveau 4 — accord expérimental

17. **Confrontation aux données RMN** du peptide, que le projet de thèse prévoit de produire (CARA, ARIA) : distances issues des NOE, couplages, déplacements chimiques secondaires. Pour un peptide, c'est la validation décisive, et elle sera disponible en interne.
18. Pour le complexe, confrontation du comportement simulé aux mesures d'affinité et de spécificité.

### 18.7 Deux règles de méthode

- **Les seuils se fixent avant de regarder les résultats**, et s'écrivent. Un seuil choisi après coup transforme la validation en justification.
- **Les valeurs de référence vivent dans `tests/reference/`**, avec leur provenance et le matériel utilisé, afin qu'une sortie reste comparable à une autre et qu'un contrôle puisse être rejoué des mois plus tard.

### 18.8 Exemple complet de référence quantique

Une « référence quantique » n'est pas un nombre isolé : c'est une **courbe d'énergie** calculée sur un fragment défini, à un niveau de théorie fixé, que le champ de force doit reproduire. Voici l'exemple de bout en bout pour la torsion la plus critique du projet, la liaison `N–N` du squelette aza-β³.

**1. Le fragment, et non le peptide.** On ne fait pas de quantique sur un peptide de 20 résidus. On construit le plus petit fragment qui porte la torsion avec son environnement électronique réel : le résidu aza-β³ **capé** des deux côtés par des groupes acétyle et *N*-méthylamide, soit `CH₃-CO-NH-N(R)-CH₂-CO-NH-CH₃`. Les capes imitent les liaisons peptidiques voisines ; sans elles, la torsion mesurée serait celle d'une amine terminale, pas celle d'un squelette.

**2. Le balayage.** Balayage **relaxé** de la torsion `C(=O)–N–N–CH₂` : on contraint l'angle à une valeur, on optimise tout le reste, on relève l'énergie, et on recommence. 36 points tous les 10°, soit un tour complet. Relaxé et non rigide : un balayage rigide attribue à la torsion le coût de recouvrements stériques qu'une molécule réelle évite en se réarrangeant.

**3. Le niveau de théorie, fixé une fois pour toute la bibliothèque.** Deux entrées dérivées à des niveaux différents ne sont pas comparables (section 15). Le protocole publié de CGenFF utilise des balayages au niveau MP2 avec une base de type 6-31G(d) : s'aligner sur lui est l'option la plus défendable, puisque les paramètres dérivés doivent cohabiter avec les siens. **Confirmé en M11.0 sur la publication de référence, lue page par page** ([note, section 5](etape-11/m11.0/M11.0-note-bibliographique.md#5-niveau-de-théorie-proposé)) : MP2/6-31G(d) pour les géométries et les balayages relaxés, HF/6-31G(d) pour les complexes avec une eau TIP3P, et les facteurs d'échelle associés. L'alternative d'une fonctionnelle à dispersion corrigée est **écartée par l'article lui-même** pour un paramètre destiné à cohabiter avec CGenFF : un niveau plus élevé décrirait d'autres interactions que celles sur lesquelles le champ de force a été construit. **Accordé par Firas le 26 décembre 2026** (Q-M11.0-2) comme protocole de toute la bibliothèque ; reste à inscrire dans la configuration, avec les trois lacunes de `QuantumSpec` relevées le même jour (section 15) : une spécification par donnée cible, la base diffuse des anions assumée, et le pas de balayage décidé — 10° en un seul passage pour la bibliothèque, 5° avec **deux tours complets dans chaque sens, soit quatre passages et 864 points pour les trois torsions**, sur le seul aza-β³-Ala de référence, l'écart entre passages étant rapporté angle par angle **sans verdict** pour exposer l'hystérésis (section 16.2).

**4. L'entrée, concrètement.** Avec ORCA, le balayage ci-dessus s'écrit ainsi (les indices d'atomes sont ceux du fichier de géométrie, et sont écrits par PepForge, jamais à la main) :

```
! MP2 6-31G(d) Opt TightSCF
%geom Scan
  D 1 2 3 4 = 0.0, 350.0, 36
  end
end
* xyzfile 0 1 fragment_aza.xyz
```

Avec Psi4, le même balayage se pilote depuis Python, ce qui est la raison de le garder en second outil derrière la même interface `QuantumTool` : la boucle sur les 36 points, l'extraction des énergies et l'écriture du fichier de référence tiennent dans le même script que le reste de PepForge.

**5. Ce à quoi on compare.** Le même balayage est refait **avec le champ de force**, sur le même fragment, dans NAMD : même torsion contrainte, mêmes 36 valeurs, minimisation à chaque point. On obtient deux courbes. Pour l'**ajustement** du paramètre dièdre, ce n'est pas la courbe quantique qu'on reproduit directement mais la **différence** entre la courbe quantique et la courbe du champ de force calculée *sans* le terme dièdre en cours d'ajustement : le reste des termes (angles, non liées, 1-4) contribue déjà au profil, et l'ignorer reviendrait à compter deux fois la même énergie.

**6. Le critère de réussite, écrit avant de regarder.** Trois conditions, à fixer avec Firas puis à inscrire dans `tests/reference/` :

- les **minima** des deux courbes au même endroit, à une tolérance angulaire près ;
- l'**ordre** des minima préservé, c'est-à-dire que le conformère le plus stable en quantique reste le plus stable avec le champ de force ;
- l'**écart quadratique moyen** sur la fenêtre énergétique réellement peuplée à température ambiante sous un seuil donné, exprimé en kcal/mol.

Le troisième critère ne se juge que sur la fenêtre peuplée : reproduire le sommet d'une barrière à 15 kcal/mol n'a aucune conséquence sur une trajectoire, alors qu'une erreur de 1 kcal/mol entre deux minima proches change les populations.

**7. Ce que le fichier de référence contient.** Pour chaque entrée de la bibliothèque, un fichier versionné portant : la géométrie du fragment, la torsion balayée par ses indices d'atomes, le niveau de théorie, le logiciel et sa version, les 36 énergies, la date, et le matériel. C'est ce qui rend le contrôle rejouable des mois plus tard, et c'est ce qui sera montré en soutenance pour justifier les paramètres.

### 18.9 Choisir le niveau de validation dans l'outil

Le niveau est un **choix de l'utilisateur**, porté par `PrepConfig.validation_level` (`pepforge.config.ValidationLevel`), parce que le coût varie d'un facteur énorme d'un palier à l'autre. Les propriétés suivantes sont garanties par le code (`pepforge.checks.levels`, testé par `tests/test_levels.py`, `tests/test_module04_socle.py` et `tests/test_module04_applicabilite.py`) :

1. **Les niveaux sont cumulatifs.** Demander le niveau 3 exige aussi les niveaux 0, 1 et 2. Un contrôle énergétique sur un fichier dont la conformité n'a pas été vérifiée ne veut rien dire.
2. **Un contrôle demandé et non exécuté est une erreur.** `audit()` confronte le catalogue des contrôles du niveau demandé aux résultats réellement produits, et rapporte un `FAIL` pour chaque contrôle manquant, en distinguant deux cas : « pas encore implémenté dans PepForge », avec l'étape du plan qui le fournira, et « demandé mais non exécuté par cette préparation ». Sans ce mécanisme, un niveau de validation serait une promesse : l'utilisateur demanderait le niveau 3, l'outil ferait ce qu'il sait faire, et le rapport ne dirait pas que les profils de torsion n'ont jamais été calculés.
3. **Un niveau supérieur ne masque jamais un échec inférieur.** Les résultats des paliers bas sont repris tels quels dans l'audit.

4. **Un résultat « non vérifié » pèse selon le niveau** (module 4, M4.1, arbitrage Q-M4-3 de Firas du 2 décembre 2026). Un contrôle du catalogue peut porter un seuil `not_verified_fails_from`. En dessous, `NOT_VERIFIED` est repris tel quel, non bloquant ; à partir de ce seuil, `audit()` le rapporte en `FAIL` s'il reste des objets **sans décision explicite** (clé `non_décidées` des détails, `UNDECIDED_DETAIL`) ; une clé absente est un échec fermé, jamais lue comme « tout est décidé ». Seul usage aujourd'hui : `structure.junction_assessment` (item `structure.junction_geometry`), qui traduit les jonctions `not_assessable` (HYP, MSE, N-méthylés, aza-β³ : aucune référence publiée) ; elles sont « non vérifiées » aux niveaux 0 et 1 et en échec à partir du niveau 2. La décision explicite est `structure_selection.accept_not_assessable` (`{"A:LYS5–A:HYP6": "justification"}`), sur le modèle d'`accept_geometry` : justification obligatoire (texte non vide), chaîne sélectionnée, jonction réellement non jugée des chaînes analysées (celles que juge le contrôle), sinon `ConfigurationError` ; elle est journalisée, rapportée dans l'audit avec sa justification, et **ne change jamais le statut**, qui reste `NOT_VERIFIED`. Les groupes terminaux (`terminal_cap`) relèvent du contrôle des extrémités (M4.2), pas de ce contrôle. Aucune valeur de référence n'est créée pour ces résidus. Le résultat nomme, pour chaque jonction non jugée, l'**étape capable de la juger** (détail `jugeable par <jonction>`, table `JUDGING_STEPS` de `pipeline/structure_checks.py`, lue d'après le squelette de la bibliothèque, jamais d'après le nom) : 11D pour un aza-β³ ; aucune pour HYP, pour les autres résidus non standards (MSE, N-méthylés, D-acides aminés, résidus modifiés) ni pour une jonction de squelettes standards sans référence (ω tordu devant PRO), qui n'ont que la décision explicite. Tant que la bibliothèque aza-β³ n'existe pas (étape 11), un aza-β³ (`unknown`) n'est pas distinguable des autres résidus non standards, et le texte nomme les deux cas.

5. **Un contrôle peut ne pas s'appliquer à la voie d'entrée** (module 4, M4.2a, conception acceptée par Firas le 3 décembre 2026, Q-M42-1 à 5). Chaque contrôle déclare ses voies (`Control.routes`, obligatoire, sans valeur par défaut, au moins une `InputRoute`). Aujourd'hui, seuls `structure.junction_assessment` et `structure.altlocs_resolved` sont propres à la voie structure 3D (`STRUCTURE_3D_ONLY`) ; les 28 autres (27 en M4.2a, puis `structure.geometry` remplacé par les deux contrôles de chevauchement en M4.2b ; 38 depuis l'entrée au catalogue des dix contrôles d'étape en M4.4, point 9) s'appliquent aux trois voies (`ALL_ROUTES`), y compris les contrôles de structure, puisque la voie séquence aura une structure à l'étape 5 (Q-M42-2) : d'ici là, ils restent en échec. `audit(level, produced, route)` reçoit la voie lue dans la configuration (`PrepConfig.input_route()`) et rend, pour un contrôle hors de la voie, `NOT_APPLICABLE` (« non applicable (voie séquence) », détails `voie` et `voies_du_contrôle`) ; un résultat **produit** pour un tel contrôle est un `FAIL` « incohérent », jamais ignoré, et un `NOT_APPLICABLE` produit par un contrôle d'étape l'est aussi. Un contrôle applicable non exécuté reste `FAIL` : l'état ne se déduit jamais d'un manque. Plusieurs résultats produits pour un même contrôle donnent un `FAIL` « incohérent » qui les nomme tous, jamais « le dernier gagne ». Une voie absente (configuration sans entrée) est une `ConfigurationError`, jamais une trace Python ; `unavailable(level, route)` peut filtrer par voie l'avertissement d'avant lancement. Seule la voie est traitée en M4.2a (Q-M42-3) ; l'objectif l'est en M4.2b (point 6) ; le contenu (contrôles de 11D seulement en présence d'un aza-β³) s'ajoutera par le même mécanisme.

6. **Un contrôle peut ne pas s'appliquer à l'objectif** (module 4, M4.2b, Q-M42b-8 de Firas du 3 décembre 2026). Sur le modèle des voies, chaque contrôle déclare ses objectifs (`Control.goals`, obligatoire, au moins un `SimulationGoal` ; `ALL_GOALS` ou `COMPLEX_ONLY`). L'objectif est **lu dans la configuration** (`PrepConfig.goal`) et passé à `audit(level, produced, route, goal)` et `level_verdict(...)` ; absent, c'est une `ConfigurationError`, jamais une valeur déduite. `structure.clashes_interface` et `experiment.affinity` sont propres au complexe peptide–récepteur : `NOT_APPLICABLE` pour un peptide libre (« non applicable (objectif peptide libre) », détails `objectif` et `objectifs_du_contrôle`), `FAIL` « pas encore implémenté » pour un complexe. Un contrôle « non vérifié » qui ne peut être jugé qu'à une étape ultérieure le dit dans ses détails (`AWAITING_STEP_DETAIL`, par exemple « 5 ») ; le message du verdict en tire « non atteint avant l'étape 5, comportement attendu ».

7. **Contrôles de structure** (module 4, M4.2b, conception acceptée par Firas le 3 décembre 2026, Q-M42b-1 à 9). Ils vivent dans `pipeline/structure_checks.py` (`STRUCTURE_INPUT_CHECKS`, à passer à `run_stage` avec `StructureInputStage`, ou `run_structure_input`), matrice de dépendances inchangée. Atomes et centres R/S viennent du **CCD versionné** : 25 CIF (20 standards, ACE, NH2, NME, HYP, MSE) dans `residues/data/ccd/`, octet pour octet, avec `SHA256SUMS` et la provenance (`files.rcsb.org/ligands/download`, jamais `files.wwpdb.org`), et la table dérivée `residues/data/ccd_components.yaml` produite par `validation/ccd_components.py` et recomparée aux CIF par un test (`pepforge.residues.ccd`).
   - `structure.altlocs_resolved` (voie structure 3D) : relecture indépendante de la sortie de B, aucun altloc ni atome en double dans les chaînes sélectionnées ; altlocs hors sélection rapportés sans échec. Un refus de B se traduit par sa **catégorie typée** (`RefusalCategory`, portée par `SelectionRefusedError.categories`, une par motif), jamais par son texte : `non_résolu` ou `sortie_non_résolue` → `FAIL` « altloc ouvert », toute autre catégorie → `FAIL` « non exécuté » avec la cause. Un modèle absent (`StructureFormatError`) et une configuration incomplète (`ConfigurationError`) ne sont pas des refus de sélection : le contrôle n'a alors aucun résultat, et l'audit le rend « demandé mais non exécuté ». Un refus d'extraction **après** une sélection réussie ne perd pas le jugement de la sélection (M4.4, carte de Firas du 3 décembre 2026, 13 h 55 UTC) : `StructureInputStage` lève `SelectedExtractionRefusedError` (sous-classe d'`ExtractionRefusedError`, qui porte les atomes de la structure sélectionnée et les chaînes), `run_structure_input` exécute `structure.altlocs_resolved` sur la sélection, l'inscrit au journal et dans les résultats, puis relève le refus tel quel ; les autres contrôles, qui jugent le peptide extrait, ne sont pas exécutés.
   - `structure.missing_heavy_atoms` : atomes lourds du CCD hors atomes partants (OXT non jugé, reconstruit à l'étape 5) ; résidu absent du CCD versionné (N-méthylés…) → `NOT_VERIFIED`.
   - `structure.terminal_caps` : groupe terminal reconnu par ses **atomes lourds et leurs liaisons** (éléments et liaisons du CCD, liaisons observées par les critères covalents sourcés de `covalent_geometry.yaml`, sans nouveau seuil), et par sa liaison au résidu voisin lue dans la jonction de l'extraction (C–N présente, atome de liaison du groupe = C carbonyle de l'ACE ou N de NH2/NME). En voie structure 3D la déclaration vient du nom : atomes non conformes = `FAIL` quel que soit le nom ; `WARN` réservé à une déclaration d'une autre source (atomes conformes, nom discordant). Extrémité non observée → `NOT_VERIFIED` ; extrémité libre : aucun groupe à juger.
   - `structure.chirality` : signe du volume orienté `(a-c)·((b-c)×(d-c))` de chaque centre de `pdbx_stereo_config` comparé au signe des coordonnées idéales du CCD ; **signe seul**, borne de planéité « à déterminer » ; voisin absent, volume nul ou résidu hors CCD → `NOT_VERIFIED`. HYP et MSE servent aux atomes et à la chiralité seulement : leur géométrie de jonction reste `not_assessable`.
   - `structure.hydrogens` et `structure.clashes_intrachain` : `NOT_VERIFIED` sans l'étape des hydrogènes ; jugés par `HydrogenStage` depuis l'étape 5 (M5.1 pour les hydrogènes ; M5.3 pour les chevauchements : `build/overlaps.py` et `residues/data/steric_overlap.yaml`, rayons de Williams et al. 2018, tableau II, colonne noyau, borne ≥ 0,4 Å de Word et al. 1999a p. 1718, paires à plus de trois liaisons, liaison H selon Word p. 1715, calcul par paires sur une topologie tirée du CCD et des sites). `structure.clashes_interface` : complexe seul, étape 12.
7 bis. **Face attendue des contrôles de fin de script** (module 4, M4.3, conception acceptée par Firas le 3 décembre 2026, 13 h 03 UTC, Q-M43-1 à 3). `pipeline/script_expectations.py` (`script_expectations(chains, config)`, une `ScriptChain` par chaîne : étiquette, `Peptide`, `ProtonationResult`) calcule la face attendue des quatre contrôles `script.*`, dans `pipeline` parce qu'elle lit le CCD versionné (matrice inchangée). La face produite est jugée depuis M7.2b sur le `.psf` relu (section 7.15) ; sans `.psf`, chaque résultat est un `FAIL` « non exécuté : … aucun .psf produit ni déclaré » dont les détails portent la face calculée (`face_attendue_calculée`), et l'audit le garde tel quel.
   - `script.atom_count` : **atomes lourds seulement**, depuis le CCD : atomes lourds non partants de chaque résidu, plus les atomes partants lourds du dernier résidu pour un acide C-terminal libre (OXT, lié à C ; la table dérivée porte désormais `leaving_heavy_atoms` et `leaving_heavy_bonds`, et OXT doit coïncider avec `free_c_terminus_atoms`), plus les atomes lourds du groupe terminal déclaré (ACE, NH2, NME) ; par chaîne puis au total. Les hydrogènes sont renvoyés à l'étape 6 (protonation et patches du champ de force), mention écrite dans la face.
   - `script.net_charge` : charge du module 2 au pH **lu dans la configuration**, chaque groupe ionisable et chaque extrémité détaillés avec leur somme ; complexe : par chaîne, puis au total, l'objectif étant lu dans la configuration. pH ou objectif absent, ou nombre de chaînes incohérent avec l'objectif (peptide libre : une chaîne ; complexe : au moins deux) : `ConfigurationError` ; protonation absente, calculée à un autre pH ou pour un autre peptide (résidus, extrémités, ponts disulfure, modifications) : `FAIL` « face attendue incohérente ».
   - `script.termini` : chaque extrémité décrite par ses atomes lourds (avec élément), ses liaisons et sa liaison au résidu écrite `atome ajouté–atome du résidu` (`C–N` pour ACE, `N–C` pour NH2 et NME, `OXT–C`), règle de M4.2b, jamais par un nom de résidu. Un code de groupe terminal du CCD (ACE, NH2, NME) n'est jamais un résidu de la chaîne : « non calculable (11) ».
   - `script.missing_parameters` : « aucun paramètre manquant », sans calcul ; depuis M7.2b, chaque terme du `.psf` est cherché dans le `.prm` (exact, joker seulement, absent).
   - Un peptide que la bibliothèque ne sait pas encore décrire (résidu absent du CCD versionné, aza-β³ compris, modification, cyclisation) donne un `FAIL` « non calculable (11) » qui nomme les éléments en cause (`non_calculable`, `en_cause`), distinct de « non exécuté » (avant M7.2b : « pas encore implémenté (7) »). Une extrémité non observée donne un `FAIL` « non calculable » sans étape (aucune étape ne lui donne aujourd'hui un état chimique).

8. **Verdict d'un niveau** (précisions de Firas du 3 décembre 2026) : **un niveau est atteint si et seulement si chaque contrôle applicable à la voie est `PASS` ou `WARN`** ; un `NOT_VERIFIED` ou un `FAIL` applicable le rend non atteint, y compris au niveau 0. `NOT_APPLICABLE` n'est jamais compté réussi, mais il ne bloque pas le niveau, faute de quoi une préparation partie d'une séquence ne passerait jamais le niveau 0. « Niveau non atteint » et « bloqué » sont distincts : l'**audit est bloqué** (`LevelVerdict.blocked`) quand il compte un `FAIL` parmi les contrôles exigés (contrôle échoué, manquant ou pas encore implémenté, résultat incohérent, « non vérifié » sans décision à partir de son seuil) ; une **étape a été arrêtée** quand un `FAIL` a été produit, y compris hors du verdict (`stage_failures`). Un `NOT_VERIFIED` resté non vérifié (niveaux 0 et 1, point 4) rend le niveau non atteint **sans** bloquer ni l'étape ni l'audit, et le message le dit : « non atteint, sans blocage de l'étape ni de l'audit », à distinguer de « non atteint, audit bloqué par N échec(s) », de « non atteint, audit sans échec, mais étape arrêtée par N échec(s) hors verdict » et de « non atteint : aucun contrôle applicable ». `level_verdict(level, produced, route, goal)` refait l'audit (il ne peut donc pas porter sur une liste tronquée) et rend un `LevelVerdict` dont le message compte séparément les réussis, les avertissements, les non vérifiés, les échecs et les non applicables. `reached`, `blocked` et les décomptes sont calculés depuis les résultats, jamais stockés à part. Un niveau sans aucun contrôle applicable n'est jamais atteint. Le verdict porte sur les contrôles **du catalogue** : les résultats produits sous un autre identifiant (aucun contrôle de PepForge depuis M4.4) ne le décident pas, mais sont conservés (`outside_catalogue`) et comptés dans le message ; un `FAIL` hors catalogue figure **en tête** de l'audit avec la mention « hors catalogue, non pris en compte dans le verdict » (détail `hors_catalogue`). Il en va de même pour un `FAIL` d'un contrôle du catalogue au-dessus du niveau demandé (« contrôle d'un niveau non demandé, non pris en compte dans le verdict », `outside_level`) et pour un `NOT_APPLICABLE` produit hors du verdict, placé en tête comme `FAIL` incohérent.

9. **Contrôles d'étape au catalogue** (module 4, M4.4, Q-M44-1 et Q-M44-2 de Firas du 3 décembre 2026). Les dix contrôles d'étape de l'entrée (`checks.peptide_checks` : `peptide.non_empty`, `peptide.termini_declared`, `peptide.links_chemistry`, `peptide.modifications_verifiable`) et de la protonation (`checks.protonation_checks` : `protonation.states_recorded`, `protonation.net_charge`, `protonation.sources`, `protonation.deduced_states_follow_ph`, `protonation.near_pka`, `protonation.imposed_minority`) sont au catalogue, niveau 0, disponibles, toutes voies et tous objectifs, chacun avec son `checklist_item` et sa face attendue : leur résultat décide du verdict. Le catalogue compte 40 contrôles, dont 38 aux trois voies. Les huit `inventory.*` (comparaison de l'inventaire attendu à l'inventaire relu dans les fichiers produits, section 17.1) sont au catalogue (carte de Firas du 3 décembre 2026, 13 h 47 UTC) et sont jugés depuis M7.2b sur le `.psf` relu, comme les `script.*` (section 7.15) ; leur recouvrement est réglé par Q-M7.2b.0-1 : les deux familles sont gardées. Puisque ces résultats décident du verdict, `run_stage` refuse (`ConfigurationError`) une étape déjà exécutée dans le même contexte au lieu d'en remplacer les résultats en silence ; deux peptides audités ensemble (complexe, chaîne scindée) donnent un `FAIL` « incohérent » par contrôle d'étape, échec fermé, jusqu'à la fusion par chaîne de l'étape 12.

Chaque contrôle du catalogue déclare sa **face attendue** (`Control.expected_face`, obligatoire) : ce contre quoi le résultat produit est comparé et d'où vient cette attente (représentation interne, module, donnée sourcée), jamais une valeur numérique. Elle est reprise dans les détails de chaque échec rapporté par l'audit (`face_attendue`), y compris l'échec d'un « non vérifié » sans décision à partir du niveau 2.

`unavailable(level, route, goal, enabled_options=...)` permet d'avertir **avant** de lancer une préparation longue, et non de le découvrir dans le rapport final. État actuel du catalogue (M4.2b) : le niveau 0 est entièrement outillé (depuis M7.2b, les quatre contrôles de fin de script de la règle de travail 5 et les huit `inventory.*` sont jugés sur le `.psf` relu, « non exécuté » sans `.psf`), sauf `structure.clashes_interface` (complexe seul), « pas encore implémenté dans PepForge (12) » ; `structure.hydrogens` et `structure.clashes_intrachain` sont exécutés mais rendent `NOT_VERIFIED` sans l'étape des hydrogènes, si bien qu'**aucune préparation n'atteint le niveau 0 avant l'étape 5**, comportement attendu que le message du verdict dit explicitement (depuis M5.1 et M5.3, `HydrogenStage` les juge tous deux) ; les niveaux 1 à 3 sont déclarés et refusés tant que les étapes 9, 11D et 14 ne sont pas écrites (`energy.single_point`, niveau 1, est disponible depuis M7.2a, avec l'option psfgen et NAMD seulement : `unavailable` l'annonce sans elle) ; le niveau 4 est hors de l'outil par nature, la confrontation aux données RMN restant manuelle.

Jusqu'où est-ce faisable sur un poste de bureau ? **Le niveau 3 est atteignable**, à deux conditions : le palier 3 n'est exécuté que sur **un ou deux peptides de référence**, pas sur chaque préparation, et le peptide témoin de la section 18.5 est simulé une seule fois par protocole, pas une fois par peptide. Le niveau 0 tourne en quelques secondes et peut rester actif en permanence ; les niveaux 1 et 2 coûtent de quelques minutes à quelques heures et se justifient à chaque nouvelle entrée de la bibliothèque ; le niveau 3 coûte des jours, et c'est le palier qui rend les paramètres défendables en soutenance.

---

## 19. Distribution : un seul code, deux exécutables

Question de Firas le 27 novembre 2026 : faut-il une version exécutable qui tourne sous Linux **et** Windows, ou deux versions, une par système ?

### 19.1 La réponse en une ligne

**Un seul code source, jamais deux.** PepForge est du Python pur : le même dépôt tourne sous Linux, Windows et macOS sans la moindre variante de code. En revanche, **un exécutable autonome est propre à un système par nature** : aucun binaire unique ne s'exécute sur les deux. Donc, si exécutable autonome il y a, ce sont deux **constructions** du même code, produites automatiquement par la CI sur chaque système, et non deux versions à maintenir.

Maintenir deux versions du code serait la pire option : deux fois la correction de chaque bogue, et la garantie qu'elles divergent.

### 19.2 Le vrai obstacle n'est pas PepForge, ce sont les outils externes

C'est le point qu'il faut voir avant de choisir un format de distribution. PepForge ne fait pas le calcul : il pilote `psfgen`, NAMD, Psi4 et, plus tard, `gmx` ou les outils AMBER. Ces logiciels ont leurs propres installateurs, leurs propres licences, et une disponibilité qui varie selon le système. PepForge **ne peut pas les embarquer** : les licences l'interdisent pour certains, et le volume l'interdirait pour les autres.

Conséquence directe : **un `.exe` ne dispense pas d'installer les outils externes.** Un exécutable autonome rendrait seulement Python invisible, ce qui est le problème le plus petit de la chaîne. C'est pourquoi la distribution ne commence pas par l'empaquetage mais par la **détection** : `ExternalTool` cherche chaque exécutable sur le `PATH`, enregistre sa version et échoue clairement s'il manque, au lieu de se taire.

### 19.3 Les quatre voies, et laquelle choisir

| Voie | Ce que l'utilisateur fait | Pour | Contre |
|---|---|---|---|
| **`pipx install pepforge`** | une commande, puis `pepforge ...` | la plus simple à publier et à mettre à jour, environnement isolé, fonctionne identiquement sur les deux systèmes | demande Python installé |
| **Paquet conda** | `conda install pepforge` dans un environnement | peut **déclarer Psi4 et xtb comme dépendances** et les installer avec, ce qu'aucune autre voie ne sait faire | demande conda ; ne couvre ni NAMD ni VMD, absents des canaux usuels |
| **Exécutable autonome** (PyInstaller ou Nuitka) | télécharger un fichier et le lancer | ne demande pas Python ; utile pour confier l'outil à un collègue | un binaire **par système**, construit sur ce système ; démarrage plus lent ; masque l'environnement Python, donc diagnostic plus difficile ; ne dispense pas des outils externes |
| **Image conteneur** | `docker run ...` | reproductibilité maximale, utile pour qu'un rapporteur rejoue une préparation des années plus tard | sous Windows, s'appuie sur WSL2 ; les licences de NAMD et VMD interdisent de redistribuer une image qui les contient, donc l'image se construit chez l'utilisateur avec ses propres archives |

**Recommandation pour ce projet** : `pipx` comme voie normale, **paquet conda** ensuite parce que c'est la seule qui installe Psi4 en même temps, et exécutable autonome **seulement si** le besoin apparaît de confier l'outil à quelqu'un qui n'installera pas Python. Le conteneur vient en dernier, et sous forme de recette plutôt que d'image publiée, pour la reproductibilité de la thèse.

### 19.4 Ce que la portabilité exige dans le code

Elle s'obtient par des règles simples, appliquées dès maintenant plutôt que réparées à la fin :

- **Chemins** : `pathlib.Path` partout, jamais de concaténation de chaînes ni de séparateur écrit à la main.
- **Appels externes** : `subprocess` avec une liste d'arguments, jamais `shell=True` ; découverte par `shutil.which`, jamais un chemin codé en dur.
- **Encodage explicite** : `encoding="utf-8"` à chaque lecture et écriture, parce que la valeur par défaut de Windows n'est pas UTF-8.
- **Fins de ligne** : les fichiers destinés à un outil externe (`.pdb`, `.inp`, scripts NAMD) s'écrivent en `\n`, donc avec `newline="\n"` explicite. Un fichier en `CRLF` passe souvent, mais pas partout, et l'échec est précisément du genre silencieux que la section 17 interdit.
- **Casse des noms de fichiers** : jamais deux fichiers ne différant que par la casse, le système de fichiers de Windows ne les distinguant pas.
- **Chemins longs** : garder les dossiers de travail courts, la limite historique de Windows frappant les arborescences profondes.

### 19.5 Comment on s'assure que c'est vrai

**La CI tourne sur les deux systèmes** (`.github/workflows/tests.yml`) : Linux sur les trois versions de Python prises en charge, Windows sur la plus ancienne et la plus récente, là où les écarts de portabilité se voient. La portabilité est ainsi **vérifiée à chaque poussée**, et non supposée. C'est la même logique que la matrice de dépendances : une règle qui n'est pas exécutée n'est pas une règle. S'y ajoute un workflow lancé à la main, `.github/workflows/etape-a-mutations.yml` : il rejoue sur les deux systèmes la campagne des défauts injectés de l'étape A, puis les résultats sont comparés défaut par défaut ([section 7.5](#75-défauts-injectés-de-létape-a)). Une empreinte de `src/` relevée sous Windows diffère de celle de Linux par les seules fins de ligne CRLF (même section).

L'empaquetage proprement dit est une étape tardive du plan (étape 15), après que la chaîne fonctionne de bout en bout : empaqueter un outil incomplet n'apporte rien, alors que tester sur les deux systèmes dès maintenant évite d'accumuler des dettes de portabilité.

---

## 20. Entrées, traitement par lots et sorties proposées

Questions de Firas le 27 novembre 2026 : quelles entrées accepter, y compris pour traiter un lot de peptides d'un coup, et quelles sorties proposer au-delà de `.prm`, `.str`, `.psf` et `.pdb` ?

### 20.1 Ce que chaque format d'entrée porte réellement

Le point à retenir : ces formats ne sont pas des syntaxes interchangeables, ils portent des **informations différentes**. Choisir le mauvais format fait perdre de l'information en silence.

| Format | Porte | Ne porte pas | Usage juste dans ce projet |
|---|---|---|---|
| **Séquence / notation** (`Ac-RGDS-NH2`) | enchaînement des résidus, extrémités, modifications déclarées | aucune coordonnée | la voie principale de conception, et **la seule qui passe à l'échelle d'un lot** |
| **PDB** | coordonnées, noms de résidus, chaînes | ordres de liaison ; limité à un identifiant de chaîne d'un caractère et à 99 999 atomes | récepteur, poses de docking, modèles RMN |
| **mmCIF** | tout ce que porte le PDB, sans ses limites de taille, plus les métadonnées et les modèles multiples | ordres de liaison | **à préférer au PDB** pour tout ce qui vient de la PDB ou dépasse une chaîne simple |
| **SDF / MOL** | liaisons avec leurs ordres, hydrogènes explicites, plusieurs molécules par fichier | notion de résidu et de chaîne | fragments : chélateur, résidu nouveau, soumission à CGenFF. **Pas** un peptide de 100 résidus |
| **MOL2** | liaisons, **types atomiques et charges partielles** | — | utile, mais ses types atomiques sont ceux du programme qui l'a écrit, **jamais des types CHARMM** : les adopter serait exactement l'erreur silencieuse de la section 17 |
| **SMILES** | connectivité, stéréochimie si elle est écrite | aucune coordonnée, aucune conformation | définir compactement une chaîne latérale ou un chélateur |

Deux pièges à traiter explicitement dans `io`. D'abord, un fichier **multi-modèles** (les structures RMN à venir en produiront) : le lecteur exige que le modèle soit choisi, et ne prend jamais le premier en silence. Ensuite, les **conformations alternatives** : une occupation partielle non résolue est au catalogue des pièges silencieux (section 17.2).

### 20.2 Deux entrées supplémentaires que je propose

**1. Un manifeste, pour le lot.** C'est la vraie réponse au traitement par lots. Un dossier de deux cents fichiers PDB n'est pas la description d'un lot, parce que les substitutions, les extrémités et le pH ne sont pas dans ces fichiers. Un manifeste CSV ou YAML porte une ligne par peptide :

```
id,sequence,notation,substitutions,n_terminus,c_terminus,ph,goal
P001,Ac-RGDS-NH2,one_letter,,acetyl,amide,7.4,free_peptide
P002,Ac-RGDS-NH2,one_letter,3:aza,acetyl,amide,7.4,free_peptide
P003,Ac-Arg-Gly-Asp-Ser-NH2,three_letter,"1:aza,3:aza",acetyl,amide,7.4,free_peptide
```

La colonne `substitutions` est ce qui fait de PepForge autre chose qu'un convertisseur de fichiers : elle décrit le balayage de positions de l'étape 11E. La colonne `notation` est obligatoire : le mode de lecture d'une séquence n'est jamais deviné (section 5.7).

**2. La notation HELM**, en second format textuel. Elle a été conçue pour les biopolymères à **monomères non naturels**, c'est-à-dire exactement le cas de ce projet, et elle fait l'aller-retour sans perte. Elle vaut d'être lue en entrée, même si la notation interne reste celle de la séquence.

Et la configuration YAML de PepForge est elle-même une entrée : le rapport la régénère (règle 8), donc rejouer une préparation à l'identique ne coûte rien.

### 20.3 Comment un lot doit se comporter

```
pepforge prepare --manifest peptides.csv --outdir runs/
```

Quatre propriétés, et la première est la plus importante :

1. **Isolement** : l'échec d'un peptide n'arrête jamais le lot. Sinon un lot de cinquante s'arrête au septième et la nuit de calcul est perdue.
2. **Un dossier par peptide**, nommé par son `id`, contenant l'intégralité de ses sorties et de son rapport.
3. **Un récapitulatif** `summary.csv` et `summary.md` : par peptide, l'état (réussi, échoué, **contrôles non vérifiés**), la charge nette, le nombre d'atomes, le nombre de substitutions, et les identifiants des contrôles en échec. Les états sont distincts : « non vérifié » n'est pas « réussi » (section 18.9), et le nombre de contrôles non applicables à la voie d'entrée est donné à part (M4.2a).
4. **Code de retour non nul si un seul peptide a échoué**, pour que le lot s'enchaîne dans un script sans qu'on ait à lire la sortie.

### 20.4 Les sorties que je propose, au-delà de `.prm`, `.str`, `.psf` et `.pdb`

**Ce qu'il faut pour lancer réellement le calcul.**

1. **Les scripts NAMD, un par phase** : minimisation, chauffage, équilibration NVT puis NPT avec relâchement progressif des contraintes, production. *Étape 9 (Q-M9-19 (a), 21 décembre 2026)* : départ direct à la température de l'étude, le « chauffage » est le **tirage des vitesses** au début de la NVT, écrit comme tel (`reassignFreq` non repris) ; contraintes de position en attente du job Solution Builder (Q-M9-6), seule `none` est acceptée. Avec le **fichier de référence des contraintes** qu'ils utilisent, sans lequel ils ne tournent pas.
2. **Le `.crd` CHARMM** à côté du `.pdb` : il porte plus de précision et certains chemins de `psfgen` et de VMD le préfèrent.
3. **Le système sec et le système solvaté comme deux jeux distincts**, pour pouvoir revenir en arrière sans refaire la paramétrisation.

**Ce qu'il faut pour pouvoir y faire confiance — la partie sur laquelle j'insisterais.**

4. **Le rapport de vérification en deux formes** : lisible (Markdown) et exploitable (JSON), une entrée par contrôle avec son niveau, son état, son message et les deux inventaires comparés. Le JSON se **compare d'une exécution à l'autre**, et c'est ainsi qu'on voit une régression apparaître.
5. **Le journal** des modifications : quoi, pourquoi, avec quels paramètres (`Journal`).
6. **La configuration YAML régénérée**, suffisante à elle seule pour rejouer la préparation.
7. **Les empreintes** de chaque fichier d'entrée et de sortie, et la **version de chaque outil externe**. Sans cela, « la même préparation » ne veut rien dire six mois plus tard.
8. **La table de correspondance des numérotations** : numéro interne du résidu contre numéro dans les fichiers produits. `psfgen` et le format PDB renumérotent ; une correspondance fausse ruine **silencieusement** toutes les analyses ultérieures. Cette sortie coûte presque rien et évite une erreur particulièrement vicieuse.
9. **L'inventaire des termes extrait du `.psf` réellement produit** : liaisons, angles, dièdres, impropres et termes CMAP traversant chaque jonction aza (section 13). C'est déjà une exigence de vérification ; ce doit être un fichier, pas seulement un contrôle, parce que c'est la pièce qui prouve l'intégration.

**Ce qui sert directement la thèse.**

10. **Le fichier des sources** (`.bib` ou liste) : champ de force et sa version, modèle d'eau, chaque entrée de paramètre avec sa source et son niveau de confiance, chaque version d'outil, le niveau de théorie quantique. Il alimente le chapitre méthodes sans recopie manuelle.
11. **Un brouillon de paragraphe « méthodes »** en français, engendré depuis la configuration et le journal. À relire, jamais à publier tel quel, mais il évite les oublis.
12. **Un script VMD** qui charge le système et met en évidence les résidus aza et leurs jonctions, pour l'inspection visuelle du niveau 2 (section 18.4).

**Plus tard.** Le lot de conversion vers GROMACS puis AMBER, comme étape explicite et vérifiée (étapes 13A et 13B), jamais comme sortie implicite.

### 20.5 Quand ces sorties arrivent

Les sorties 1 à 3 viennent avec les étapes 7 à 9. La table de correspondance (8) et l'inventaire des termes (9) viennent avec l'étape 7, parce que c'est là que le `.psf` naît. Le rapport, le journal, la configuration et les empreintes (4 à 7) viennent avec l'étape 10, qui est précisément l'étape du rapport reproductible. Le fichier des sources et le brouillon de méthodes (10, 11) viennent avec l'étape 11E, quand la bibliothèque est complète. Le manifeste et le mode lot s'ajoutent à l'étape 11E également, puisque c'est le balayage de positions qui les rend nécessaires.

---

## 21. Interface utilisateur

Exigence de Firas le 27 novembre 2026 : une interface simple, intuitive, utilisable sans compétence en programmation, au design professionnel, moderne, épuré et cohérent, avec une navigation claire, des formulaires simples, des messages d'erreur explicites, un affichage lisible des résultats et une identité visuelle sobre.

### 21.1 Le principe qui conditionne tout le reste

**L'interface est un client du même pipeline que la ligne de commande, jamais un second chemin de code.** Ni `ui` ni `cli` ne contiennent de logique scientifique : les deux lisent des choix, appellent `pipeline`, et affichent ce qu'il retourne. Une interface qui appellerait `psfgen` directement, ou qui court-circuiterait les contrôles de la section 17 pour « aller plus vite », produirait exactement les erreurs silencieuses que tout le reste de cette architecture s'emploie à rendre impossibles.

Conséquence pratique : **toute action dans l'interface se traduit par la même configuration YAML** que la ligne de commande consomme, et l'interface la montre. La reproductibilité (règle 8) survit ainsi au passage à l'interface graphique, au lieu d'être perdue dans des clics non tracés.

**Dépendances** : un module `ui` au sommet de la matrice, autorisé à importer `pipeline`, `config`, `checks`, `report`, `io` et `core`, et rien d'autre. Sa ligne est ajoutée à la matrice de la section 3 et à `ALLOWED` au moment où le module est créé (étape 16).

### 21.2 La tension à nommer honnêtement

Firas demande que l'utilisateur n'ait pas à comprendre la complexité technique interne. C'est juste, et c'est faisable pour **la mécanique** : personne n'a besoin de savoir qu'un `PRES` est appliqué par `psfgen`, ni qu'un inventaire est relu dans le `.psf`.

Mais une interface ne peut pas rendre la **science** plus simple qu'elle n'est. Le champ de force, le modèle d'eau, le pH, l'objectif de simulation et le niveau de validation changent le résultat scientifique, et le principe P6 interdit d'en inventer une valeur par défaut. Masquer ces choix reviendrait à les prendre à la place de l'utilisateur, en silence.

La règle est donc : **la complexité d'implémentation est cachée, les décisions scientifiques ne le sont jamais.** Le rôle de l'interface est de les rendre **lisibles** — une par écran, formulée en français, avec sa conséquence —, pas de les supprimer. C'est aussi ce qui la rend utilisable par un non-programmeur : il n'a pas à écrire du YAML, il répond à des questions claires.

### 21.3 Technologie retenue : interface web servie localement

| Option | Pour | Contre |
|---|---|---|
| **Web servie en local** (`pepforge ui` ouvre le navigateur) | une seule base pour Windows et Linux, design moderne et responsive sans effort, s'installe par la même voie que le reste, suivi naturel des traitements longs (journal et progression en flux), déployable plus tard sur un serveur de laboratoire | le navigateur ne voit pas les chemins du disque : PepForge doit servir son propre explorateur de fichiers |
| **Bureau Qt** (PySide6) | boîtes de dialogue de fichiers natives, aucune dépendance au navigateur | empaquetage plus lourd sur deux systèmes, et l'aspect « moderne et épuré » demande nettement plus de travail |
| **Tkinter** | inclus dans Python | ne répond pas à l'exigence de design |

**Retenu : interface web servie localement.** L'exigence de responsive design que Firas mentionne la désigne, et c'est la seule option qui donne un résultat identique sur les deux systèmes sans double empaquetage. Le serveur ne quitte jamais la machine : il écoute sur l'interface locale uniquement.

### 21.4 Navigation : le pipeline est le modèle mental

L'interface suit l'ordre du traitement, parce que c'est l'ordre dans lequel l'utilisateur pense. Un assistant linéaire, avec les étapes visibles en permanence et la possibilité de revenir en arrière :

1. **Entrée** — séquence, fichier de structure, ou manifeste pour un lot (section 20).
2. **Peptide** — séquence relue, résidus affichés un par un, extrémités, pH, charge nette recalculée en direct.
3. **Substitutions aza-β³** — on clique une position, elle devient aza. C'est l'écran central de l'outil.
4. **Champ de force et moteur** — les choix, avec leur conséquence écrite.
5. **Solvatation** — boîte, sel, neutralisation.
6. **Vérification** — le niveau de validation 0 à 3, avec son coût annoncé avant de lancer.
7. **Résultats** — rapport, contrôles, fichiers.

À côté de l'assistant, trois espaces seulement : **Préparations** (l'historique, rejouable d'un clic), **Bibliothèque de résidus** (les entrées et leur provenance), **Outils** (les logiciels externes détectés, leur version, et ce qui manque).

### 21.5 Les écrans qui comptent

**Saisie de la séquence.** Le mode de lecture se choisit **avant** la saisie : code à une lettre ou code à trois lettres, deux boutons exclusifs dont aucun n'est choisi d'avance (section 5.7). Un bouton de bascule réécrit la saisie dans l'autre code (`convert_sequence`), comme le réglage `seq_view_format` de PyMOL, et change le mode en conséquence ; une conversion refusée laisse la saisie intacte et dit pourquoi. Le champ accepte la notation complète (`Ac-RGDS-NH2`, `Ac-Arg-Gly-Asp-Ser-NH2`). Validation en direct, caractère fautif surligné. Sous le champ, les résidus apparaissent en pastilles numérotées ; cliquer une pastille ouvre ce qu'on peut faire à cette position, substitution aza-β³ comprise. Les extrémités sont deux listes déroulantes, jamais un texte libre. La charge nette au pH choisi s'affiche en permanence et change en direct : c'est le retour qui apprend le plus vite à l'utilisateur.

**Les décisions ouvertes, visibles.** `PrepConfig.missing_decisions()` et `SolvationSpec.missing_decisions()` existent déjà et retournent la liste de ce qui reste à décider. L'interface les affiche comme une liste de contrôle permanente, et le bouton de lancement reste désactivé tant qu'elle n'est pas vide, avec le motif écrit. L'utilisateur ne peut donc pas lancer une préparation incomplète sans le savoir. À ces deux listes, structurelles, s'ajoute le **contrôle d'avant lancement de la part chimique** (décision de Firas du 25 décembre 2026, 08 h 35 UTC) : une fonction publique nommée du `pipeline`, la même que la ligne de commande et que `run_preparation` appellent, qui rend tout résidu dont l'état de protonation n'est pas départagé au pH retenu — l'histidine neutre aujourd'hui. L'interface **appelle et affiche** ; elle ne porte aucune part de cette règle, qui vit dans le module 2 et n'est écrite qu'une fois. La liste de contrôle visible est alimentée par les `missing_decisions()` **et** par elle ensemble, et le lancement reste impossible tant que l'une des trois listes n'est pas vide.

**Messages d'erreur.** Trois règles. Jamais de trace Python à l'écran. Chaque exception de `pepforge.exceptions` est traduite en trois éléments : ce qui s'est passé, où (le champ ou le fichier concerné), et **quoi faire**. Et pour un outil externe manquant, le message nomme l'outil, donne sa version attendue et renvoie à la procédure d'installation — pas « FileNotFoundError ».

**Résultats.** Le rapport de vérification en tableau, groupé par niveau, avec des états distincts et visuellement distincts : réussi, échoué, **non vérifié** et **non applicable** (module 4, M4.2a). Ni le troisième ni le quatrième ne doivent jamais ressembler au premier (section 18.9) ; le verdict de chaque niveau affiche le nombre de contrôles non applicables. Les fichiers produits sont listés avec leur rôle en français, pas seulement leur extension, et le YAML de configuration est téléchargeable pour rejouer la préparation. **En tête, un résumé d'un écran** (constat de Firas du 25 décembre 2026, limitation 15 de l'[étape 10](bilans/etape-10-preparation-complete.md)) : ce qui a été préparé, les niveaux atteints, ce qui n'est pas vérifié et ce qu'il faut regarder à la main, relus dans le **même `rapport.yaml`** que le détail, sans recalcul ni verdict ajouté. Le `rapport.md` reste la trace d'audit : 1 879 lignes de listes imbriquées au cas 10, dont 722 pour les 41 résultats que les sections 4 et 5 portent deux fois (361 de chaque côté).

**Mode lot.** Le manifeste est déposé, un tableau montre une ligne par peptide et son état, et une ligne en échec reste consultable sans interrompre les autres.

### 21.6 Identité visuelle

Sobre et professionnelle, au service de la lisibilité : fond clair, une seule couleur d'accent, le rouge et le vert réservés aux états de contrôle et à rien d'autre, polices système, espacement généreux, aucune ombre ni dégradé décoratif. Les tableaux et les nombres sont l'essentiel du contenu : ils passent avant tout effet. Les états « non vérifié » et « non applicable » se distinguent aussi par leur forme et leur texte, et non par la seule couleur, l'un de l'autre comme des états réussi et échoué, pour rester lisible en cas de daltonisme et à l'impression.

**Progressive disclosure.** Deux niveaux : l'essentiel visible, l'avancé replié. Rien de ce qui change le résultat scientifique n'est replié, et tout ce qui est replié apparaît malgré tout dans le rapport final. C'est ainsi qu'on évite l'interface surchargée sans rien cacher.

### 21.7 Quand la construire

**Après que la chaîne fonctionne de bout en bout** (étape 10), sinon on habille un outil qui ne produit rien. L'interface est l'étape 16 du plan. En revanche, rien n'empêche de valider le **design** dès maintenant sur une maquette, ce qui est sans risque et évite de découvrir tardivement un désaccord sur l'ergonomie.
