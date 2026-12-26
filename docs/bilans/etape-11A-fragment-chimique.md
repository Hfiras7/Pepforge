# Bilan de l'étape 11A : fragment chimique et template de résidu

> Bilan des sous-étapes **M11A.1** (code, tests) et **M11A.2** (validation contre le CCD, ce bilan), 26 décembre 2026, branche `claude/project-thread-izapqg`, base `main` `dafa15e044d1ae1778ae2c87ed8753d46edd0477` (fusion de la PR [#61](https://github.com/Hfiras7/Pepforge/pull/61), vérifiée par Firas). Portées par la PR [#62](https://github.com/Hfiras7/Pepforge/pull/62). Arbitrages de Firas : cadrage de l'étape 11 (Q-M11-1 à 13, 25 décembre 2026), note M11.0 (Q-M11.0-1 à 7, 26 décembre 2026), ouverture de M11A.1 à périmètre rappelé (26 décembre 2026, 16 h 18 UTC), revue de la PR 62 et instruction de M11A.2 (26 décembre 2026, 20 h 46 UTC).

L'étape 11A porte la **chimie seule** d'un fragment : ce qui entre dans PepForge depuis un SMILES ou un bloc MOL/SDF, et ce qu'un résidu non standard est avant toute paramétrisation. Aucun paramètre de champ de force n'y figure, et aucun n'y figurera : les types d'atomes et les charges partielles viennent de 11C, après le programme CGenFF. Le greffage dans un peptide est l'étape 11B.

**Statut proposé : TERMINÉ ET VALIDÉ, avec limitations.** Le statut en vigueur est la décision de Firas (section 9), qui n'est pas écrite ici.

## Limitations

| N° | Limitation | Étape qui la lèvera |
|---|---|---|
| 1 | Le **modèle de valence n'est pas versionné** : la cohérence chimique d'un fragment est celle de RDKit, nommée dans le verdict de `fragment.valence` (version comprise). PepForge ne versionne aucune table de valences, et le refus d'en dériver une du CCD est motivé en section 7 | 11C, par le typage du programme CGenFF (second avis sur le cas réel) |
| 2 | RDKit **ne perçoit pas** la configuration d'un azote pyramidal (inversion de l'amine), alors qu'il perçoit celle d'un soufre de sulfoxyde : le centre d'un résidu aza ne peut pas être déclaré à la lecture, et le refus le dit | 11D (barrière d'inversion mesurée) |
| 3 | `fragment.stereochemistry` rend `NOT_VERIFIED` dès qu'un centre est déclaré : un template n'a **aucune coordonnée**, et PepForge juge la chiralité au signe du volume orienté | 11B puis `structure.chirality` (après construction 3D) |
| 4 | Les trois contrôles `fragment.*` sont **hors du catalogue** du module 4 (Q-M11-13) : ils ne comptent dans aucun niveau et ne décident d'aucun verdict d'audit | 11C, qui les inscrit avec le code qui les rend applicables |
| 5 | La limite de **quatre caractères** est mesurée sur l'**écriture** de psfgen (`writepdb` tronque en silence). La **lecture** d'un nom de quatre caractères par NAMD et par VMD dans un système réel n'est pas mesurée, et ne le sera pas avant 11C, faute de paramètres pour construire ce système. Le critère du plan est rempli ; cette mesure-là ne l'est pas | 11C (premier système aza-β³ réel) |
| 6 | La structure de **Kekulé** d'un cycle aromatique n'est pas unique : la validation compare donc les ordres hors cycle à l'identique, et dans un cycle par une **équivalence déclarée** (même squelette, même nombre de doubles, une par atome de cycle au plus). Le TRP en est le cas réel. L'équivalence n'est pas une égalité et ne dit rien de la structure que 11C retiendra pour un résidu aza | 11C (la structure écrite dans le `.rtf` est un choix de paramétrisation) |
| 7 | La **configuration** des vingt fragments déclarés n'est pas mesurée par la validation (topologie seule, instruction du 26 décembre 2026) : la note sans verdict rapporte les étiquettes CIP de RDKit à côté de `pdbx_stereo_config` du CCD, sans en faire un verdict | `structure.chirality`, après construction 3D |
| 8 | La borne `rdkit>=2024.3,<2026.1` couvre près de deux ans de versions, là où le projet fige NAMD, psfgen, VMD et le toppar pour la thèse. L'argument qui la défend est en section 7 ; la version employée pour les validations est **2025.9.6** | aucune prévue (borne défendue, pas héritée) |
| 9 | Aucun client ne consomme encore une lecture de fragment : `ACCEPTED_FROM_RDKIT` et `DECIDED_BY_PEPFORGE` sont écrits dans chaque lecture, mais le rapport ne les porte pas | 11B (premier client de `read_fragment`) |

## 1. Nom et numéro

Étape 11A du [plan de construction](../PLAN-CONSTRUCTION.md#étape-11a--fragment-chimique-et-template-de-résidu), premier maillon du fil aza-β³ (11A à 11E). Sous-étapes : **M11A.1** (code et tests, 26 décembre 2026) et **M11A.2** (validation contre le CCD versionné et ce bilan, 26 décembre 2026).

## 2. Fonctionnalités

1. **`core/residue_template.py`** — la chimie d'un fragment : éléments, liaisons sous forme de **Kekulé** (`BondOrder` n'a aucune valeur « aromatique » : une aromaticité est une perception), charges **formelles entières**, ancrages côté N et côté C avec leurs atomes partants, centres stéréogènes déclarés. Invariants structurels refusés par `PeptideModelError` ; le sens se rapporte toujours à **l'ordre de voisins déclaré**, et aucune lettre R ou S n'est employée.
2. **`io/fragment.py`** — seul fichier de `src/` qui importe RDKit (test d'architecture `CONFINED_THIRD_PARTY`). Lecture d'un SMILES, d'un bloc ou d'un fichier MOL/SDF ; **trois perceptions jamais acceptées en silence** (hydrogènes implicites, aromaticité, stéréochimie) ; un fichier à plusieurs enregistrements est refusé quelle que soit son extension ; tout message écrit par RDKit refuse la lecture.
3. **`checks/fragment_checks.py`** — `fragment.valence` (cohérence structurelle recalculée, source du verdict chimique nommée), `fragment.stereochemistry` (`NOT_VERIFIED` dès qu'un centre est déclaré), `fragment.protonation` (charge nette recalculée, charge après greffage, état au pH renvoyé au module 2 et à 11C). Chaque résultat porte sa **portée**.
4. **Noms de résidus** — limite **mesurée** dans `engines/data/residue_names.yaml`, jamais codée ; prévention (`ResidueNameTooLongError` avant toute écriture) et détection (`reread.pdb_residue_names`, seizième contrôle de relecture, atome par atome), les deux contrôles de la cinquième défaillance silencieuse du [catalogue 17.2](../ARCHITECTURE.md#172-catalogue-des-défaillances-silencieuses).

## 3. Critères d'acceptation du plan

Les **cinq** critères de l'étape 11A sont cochés, chacun avec sa justification au plan. M11A.2 n'en ajoute aucun : elle mesure la fidélité de la lecture contre une source indépendante, ce qu'aucun critère n'exigeait et sans quoi le statut resterait « TERMINÉ MAIS NON VALIDÉ » (règle 5 de la méthode de travail).

## 4. Validation contre le CCD versionné (M11A.2)

`validation/etape_11a_fragments.py` lit les **vingt acides aminés standards** comme fragments et compare chaque `ResidueTemplate` obtenu au composant du CCD déjà versionné (`src/pepforge/residues/data/ccd/`, SHA-256 relevé par résidu dans le résultat), **sur la topologie seule** : éléments, liaisons, ordres de Kekulé, charges formelles, comptes, et atomes partants contre `pdbx_leaving_atom_flag`.

**Base de comparaison, déclarée avant toute mesure** (condition impérative de l'instruction) : la **molécule d'acide aminé libre**, c'est-à-dire le composant du CCD pris avec **tous** ses atomes, atomes partants compris (`OXT`, `HXT`, `H2` ; `H` pour PRO). Raison : pour les vingt standards, le composant complet **est** exactement cette molécule, donc les deux objets coïncident sans qu'aucun soit amputé. Le résidu en chaîne (composant moins atomes partants) n'existe comme molécule que coiffé, ce qui ajouterait deux groupes terminaux que le CCD ne décrit pas dans le même composant. Aucun atome n'est retiré d'un côté ni ajouté de l'autre pour faire coïncider les deux descriptions. La déclaration est versionnée dans `validation/data/etape_11a_fragments_declaration.yaml` (SMILES écrits à la main, noms d'atomes dans l'ordre du SMILES, ancrages, charge, centres), et l'état de protonation y est **lu** dans le CCD (`_chem_comp_atom.charge` : neutre, sauf `NZ` +1 pour LYS, `NH2` +1 pour ARG et `ND1` +1 pour HIS).

**Résultat : 40 contrôles sur 40** — vingt lectures et vingt comparaisons, **aucun écart**, sur `1730fc6`, RDKit 2025.9.6, Python 3.13.18. Un seul résidu diffère par sa structure de Kekulé, le **TRP** : RDKit kékulise le cycle benzénique autrement que le CCD (six liaisons échangées deux à deux), ce que l'équivalence déclarée accepte et que le résultat rapporte comme **équivalence**, jamais comme une égalité. PHE, TYR et HIS (imidazolium) sont kékulisés à l'identique du CCD.

Hors du jeu comparé, la **note sans verdict** : les étiquettes CIP calculées par RDKit sur le graphe concordent avec `pdbx_stereo_config` du CCD pour les vingt-deux centres (vingt `CA` moins la glycine, plus les `CB` d'ILE et de THR), CYS compris, qui est **R** quand les dix-huit autres sont **S**. Elle montre que les SMILES déclarés sont bien les formes L ; les lettres ne sont pas comparées, puisqu'elles dépendent des priorités CIP et non de la configuration.

## 5. Tests, défauts injectés et revues de code

**Tests** : 83 ajoutés en M11A.1 (25 sur le template, 35 sur la lecture, 12 sur les contrôles, 11 sur les noms) et 7 en M11A.2 — 6 dans `tests/test_validation_etape_11a_fragments.py` (la déclaration porte les vingt standards ; chaque SMILES décrit le bon nombre d'atomes lourds ; un composant du CCD est lu tel quel, charge comprise ; un ordre qui diffère hors cycle est un écart ; l'équivalence de Kekulé accepte le cas du TRP et **refuse** un cycle auquel il manque une double) et 1 dans `tests/test_fragment_checks.py` (la portée du `PASS` nomme la lecture qui la garantit).

**Défauts injectés** (campagne hors dépôt, copie isolée, le dépôt réel n'est jamais écrit) : neuf défauts et un témoin, pour montrer que la validation attrape une lecture fautive et non seulement qu'elle s'exécute. Chacun est tué par un **résultat nommé**, aucun par une trace Python : noms d'atomes permutés dans la déclaration, charge nette déclarée fausse, élément changé dans le SMILES, chaîne latérale linéaire au lieu de ramifiée, ordre de liaison changé dans le CCD hors cycle, double du cycle retirée dans le CCD, marque d'atome partant retirée, charge formelle changée dans le CCD, atome retiré du CCD. Quatre sont tués par un **refus de lecture** nommé, cinq par un **écart** de la comparaison ; le témoin rend 40/40.

> **Fait à ne pas embellir** : la première forme du défaut « double du cycle retirée » ne changeait rien au fond — l'aide de la campagne réécrivait l'espacement de la ligne, si bien que le fichier différait sans que l'ordre de liaison change. C'était un **leurre**, pas un survivant. L'aide refuse désormais une mutation qui n'altère pas la valeur visée, et le défaut, réinjecté sur une liaison réellement double (`CG=CD1` de PHE), est tué par l'écart « cycle (CD1, CD2, CE1, CE2, CG, CZ) : structures de Kekulé non équivalentes ».

**Revues de code** : revue n° 27 sur la PR 62 (`/code-review high`, 8 constats, tous réels, tous corrigés) et le sous-agent `verificateur` (9 écarts, tous corrigés), détaillés dans le corps de la PR. Deux défauts de plateforme trouvés par la CI Windows et corrigés : les stubs RDKit de la roue Windows ne sont pas du Python valide (mypy s'arrête avant tout contrôle ; corrigé par `follow_imports_for_stubs`, défaut reproduit localement puis stubs restaurés), et lire un répertoire y lève `PermissionError` et non `IsADirectoryError` (le cas est reconnu par `path.is_dir()`, jamais par le type d'exception).

## 6. Fichiers touchés

**M11A.1** : 11 fichiers créés dans `src/` et les tests associés, plus `exceptions.py`, `engines/psfgen.py`, `engines/reread.py`, `pyproject.toml`, `tests/test_architecture.py`, `tests/test_engines_namd.py`, la documentation et le plan — la liste complète est dans le corps de la PR 62. **M11A.2** : `validation/etape_11a_fragments.py`, `validation/data/etape_11a_fragments_declaration.yaml`, `validation/results/etape_11a_fragments.yaml`, `tests/test_validation_etape_11a_fragments.py`, ce bilan, le plan, `ARCHITECTURE.md`, `CLAUDE.md`, et **une seule ligne de `src/`** : la portée du `PASS` de `fragment.stereochemistry` (point 2 de l'arbitrage du 26 décembre 2026), avec son test.

## 7. Deux décisions argumentées

### 7.1 Refus d'une table de valences dérivée du CCD

Proposée en M11A.1 comme second avis sur le modèle de valence, elle est **refusée par Firas le 26 décembre 2026**, et la raison est une mesure de M11.0 : **aucun composant polymère du CCD ne porte d'hydrazide de squelette**. Une table de triplets (élément, somme des ordres, charge formelle) dérivée du CCD serait donc **muette — `NOT_VERIFIED` — exactement sur les fragments pour lesquels 11A existe**, tout en coûtant un fichier de données de plus, sa provenance, ses tests et son entretien. Le vrai second avis arrive **gratuitement en 11C** : si le programme CGenFF ne sait pas typer un atome du fragment, c'est une lecture chimique indépendante de ce fragment-là, sur le cas réel. Ce refus est écrit ici pour que l'idée ne revienne pas sans sa réfutation.

### 7.2 Pourquoi une plage de versions pour RDKit, là où tout le reste est figé

Le projet fige NAMD 3.0.3, psfgen 2.0, VMD et le toppar CHARMM36m pour la thèse, avec un SHA-256 par fichier, parce qu'un changement y déplacerait une **énergie** ou un **paramètre**, c'est-à-dire un résultat scientifique. RDKit n'est pas dans ce rôle : il ne produit **aucun** paramètre, aucune énergie et aucune coordonnée retenue. Il lit une description chimique et PepForge n'en accepte que ce que `ACCEPTED_FROM_RDKIT` énumère ; les trois perceptions qui pourraient bouger d'une version à l'autre — aromaticité, sanitisation, stéréochimie — sont précisément celles que la lecture **refuse ou exige déclarées**, et la valeur retenue est toujours la déclaration, la perception servant de contrôle. Un changement de version ne peut donc pas changer un résultat en silence : il ne peut que faire **refuser** une lecture, ce qui se voit. S'y ajoutent deux garanties : `FragmentReading.library` relève la version exacte et la recopie dans chaque lecture, et un template reste de la chimie **vérifiable à l'œil** — ce que la validation de M11A.2 fait sur vingt molécules dont la topologie est connue par ailleurs. Enfin, borner RDKit comme gemmi obligerait à relancer cette validation à chaque relèvement, ce qui est justement le contrôle qu'on veut garder. **La plage est donc défendue, non héritée** ; la version employée pour les validations de cette étape est **rdkit 2025.9.6**, relevée dans le résultat.

## 8. Conséquence sur les niveaux de vérification

À écrire une fois en clair, parce qu'elle décide un calendrier (vérifié dans le code avec Firas le 26 décembre 2026 : `checks/levels.py` rend un niveau **non atteint** dès qu'un contrôle applicable est `NOT_VERIFIED` ou `FAIL`, **y compris au niveau 0**) :

> **L'analogue aza-β³ de `Ac-RGDS-NH2` n'atteindra le niveau 0 qu'après le programme CGenFF, Psi4 sur le poste de Firas et le calibrage. Ni 11A ni 11B ne raccourcissent cette chaîne.** Un résidu aza déclaré mais non paramétré laisse des contrôles applicables sans référence pour juger ; « non atteint » n'est pas « bloqué », mais ce n'est jamais un niveau atteint.

## 9. Revue de Firas

*(à recopier telle quelle quand elle viendra ; le statut en vigueur de l'étape 11A est sa décision, et n'est pas écrit à sa place.)*
