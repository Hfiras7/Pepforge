# Bilan de l'étape 11B : substitution d'un résidu aza-β³ en voie séquence

**Statut proposé : TERMINÉ MAIS NON VALIDÉ.** Le statut en vigueur est la décision de Firas,
section 9, laissée vide jusqu'à son inspection visuelle du paquet déposé. Aucun cas n'est déclaré
prêt pour une dynamique moléculaire, et aucun niveau de vérification n'est atteint, niveau 0
compris.

## Portée exacte de ce que l'étape établit

À écrire avant tout statut (exigence 5 de Firas du 30 décembre 2026), sur le modèle de la portée
de l'étape 11A. Cinq phrases, chacune une borne :

1. **11B établit que la substitution fait exactement ce qui est déclaré, et rien d'autre.** C'est
   une propriété de mécanique, mesurée : l'amont est inchangé au bit près, le résidu posé est la
   chimie du template aux valeurs déclarées, l'aval est un déplacement rigide propre.
2. **Dix des termes géométriques du résidu aza sont des valeurs de construction posées qu'aucune
   référence lue ne juge avant 11C**, dont deux reposent sur une **mesure cristallographique
   unique de première main** (N–N 1,413 (2) Å et C–N–N 121,34 (14)°, Liu et Gao 2012). Les huit
   autres n'ont **aucune source** et sont déclarés comme tels dans `aza_geometry.yaml`.
3. **Aucun niveau n'est atteint, niveau 0 compris, et ce n'est pas un manque** : c'est la
   conséquence écrite du transfert du jugement de N–N à 11C. `geometry.aza_junction` rend
   `NOT_VERIFIED`, et la règle `level_verdict` du module 4 veut qu'un `NOT_VERIFIED` applicable
   suffise à ne pas atteindre un niveau, même le niveau 0.
4. **La conformation du résidu aza est DÉCLARÉE et ne porte aucune affirmation
   conformationnelle.** Les trois torsions et l'invertomère viennent de la configuration, jamais
   d'un calcul ni d'une bibliothèque : aucune bibliothèque de conformations aza-β³ n'existe.
5. **Le `PASS` de `structure.clashes_intrachain` au triplet retenu n'établit que la cohérence
   interne de la déclaration, puisque le triplet a été choisi pour cela.** La préférence
   conformationnelle de l'aza-β³ se mesure à l'étape 11D, nulle part avant.

## Limitations

| # | Limitation |
|---|---|
| 1 | Dix termes géométriques attendent 11C : deux de première main (`n_nx`, `c_n_nx`), huit sans aucune source (`nx_ca`, `nx_cb`, `n_nx_ca`, `n_nx_cb`, `ca_nx_cb`, `h_ca_h`, `nx_cb_h`, `side_chain_root_h_dihedral`). Le fichier déclare la classe de chaque terme ; il n'en invente aucun. |
| 2 | `AZGL` est **refusé à la déclaration** (`ReferenceDataError`) : aucune longueur N–H sourcée pour une amine secondaire pyramidale. 11B porte sur `AZAL` seul. Le template reste versionné, non employé. |
| 3 | `side_chain_root_h_dihedral` est une valeur déclarée rattachée à la limitation du module 5 sur les groupes tournants (aucune optimisation), et c'est **lui** qui porte le pire chevauchement au triplet tout anti. |
| 4 | **Les deux invertomères sont images exactes l'un de l'autre, donc aucun contrôle ne distingue laquelle des deux déclarations décrit la molécule.** PepForge vérifie seulement que la structure construite porte l'invertomère déclaré. La stabilité configurationnelle de l'azote est la barrière d'inversion, mesurée en 11D ; 11C dérive toute la bibliothèque sur le même invertomère. |
| 5 | **Aucun `.pdb` n'est produit par `engines` à l'étape 11B** : l'adaptateur CHARMM36m lève `MissingParameterError` sur un résidu hors toppar, donc aucun `ParameterSet` n'existe et `engines` n'a rien à sérialiser (règle de code 2). Les `.pdb` du paquet d'inspection sont écrits par le script de validation, et V3 relit ce que ce script a écrit : la chaîne d'écriture du projet n'est donc pas éprouvée ici, seulement la pose et la relecture au format à trois décimales. |
| 6 | **Le critère 5 n'est pas rempli, et la moitié qui manque est nommée.** `structure.chirality` affirme bien les centres α (P4 : 3 jugés, 3 conformes ; P6 : 2 et 2 ; P2 : aucun, ses résidus α étant des glycines), mais il **ne dit rien du résidu aza** : il rend `NOT_VERIFIED` avec « A:AZAL*n* (AZAL) hors CCD versionné ». C'est exactement le défaut relevé au cadrage, et il n'a pas été corrigé : « aucun carbone stéréogène sur le résidu aza » reste une affirmation du template, qu'aucun contrôle ne porte. |
| 7 | **Le critère 2 est hors d'atteinte pour une substitution qui retire un résidu dont la forme de rotamères exige une conformation déclarée** (rotamère déclaré, ou proline quelle que soit la forme), parce que la construction de référence est alors refusée et qu'il n'y a plus de quoi mesurer l'empreinte. La limitation est étroite : les trois cas construits emploient `ccd_ideal` sans proline. Aucun champ n'est ajouté à `BuildSpec` (la référence est une préoccupation de validation) ; le point se rouvre en 5R-b ou 11E. |
| 8 | Aucun rotamère n'est posé sur un résidu aza ; sa chaîne latérale est celle du template, sans rotamère. |
| 9 | Une seule substitution par peptide, et jamais en première ni en dernière position (refus nommés). |
| 10 | **Un défaut injecté n'est pas tué** (D8, section 6), et aucun test n'a été écrit pour lui : la règle des défauts injectés veut qu'il soit présenté à Firas avant tout test et toute équivalence déclarée. |
| 11 | Le contrôle annoncé au cadrage sous le nom `structure.backbone_continuity` **n'existe pas**. La continuité est établie autrement, et plus fortement (section 3, critère 1) : les deux liaisons de jonction sont mesurées contre leur valeur déclarée, à 0,000000 Å près, là où le cadrage proposait un seuil de 1,8 Å. Le nom du cadrage ne doit pas être cherché dans le code. |
| 12 | Les verdicts portent sur **trois** cas construits, pas sur une famille : P2 (`Ac-GGG-NH2`), P4 et P6 (`Ac-RGDS-NH2`). Un quatrième cas, P6E, est balayé mais **absent de la table attendue**, pour la raison mesurée de la section 4.3. |
| 13 | L'aide VMD du paquet d'inspection **n'a pas pu être exécutée** : le conteneur où elle a été écrite n'a ni VMD ni `tclsh`. Chaque nombre qu'elle demande est mesuré côté PepForge et déposé à côté d'elle. |

## 1. Nom et numéro

Étape 11B, « Substitution d'un résidu aza-β³ dans le peptide ». M11B.0 (table attendue, hors
dépôt, PR #64), M11B.1 (code, PR #65, fusionnée le 30 décembre 2026 → `main`
`b2655981e66fef1ff0470cfed6aac8671277d31c`), M11B.2 (validation, campagne, paquet d'inspection,
ce bilan).

## 2. Fonctionnalités

La substitution est un **paramètre de construction** lu dans `BuildSpec` (`aza_substitutions`,
`aza_torsions`, `aza_invertomers`, tous sans défaut), jamais un greffage, et elle est appliquée
**avant la protonation** : retirer une chaîne latérale ionisable change la charge nette, que le
module 2 recalcule (mesuré : `Ac-RGDS-NH2` position 3 → +1). Le constructeur apprend un squelette
de **quatre** atomes (`N`, `NX`, `CA`, `C`) et **trois** torsions ; la topologie des
chevauchements, la pose des hydrogènes et le transport des coordonnées de chaîne latérale lisent
tous le **template versionné**, jamais le CCD, qui ne décrira jamais un résidu aza. Quatre
contrôles propres, hors catalogue du module 4 jusqu'à 11C : `structure.upstream_unchanged`,
`structure.substituted_residue_as_declared`, `structure.downstream_rigid_body` et
`geometry.aza_junction`.

## 3. Critères d'acceptation du plan

Six critères. **Cinq sont remplis, un ne l'est pas**, et aucun ne l'est au motif que le code
s'exécute (règle 5 de la méthode). *Les documents de cette livraison ont d'abord annoncé « quatre
sur six » : relevé par le vérificateur, c'était faux de deux façons. Le compte est de cinq cases
cochées contre une, et le « second » critère que j'avais compté comme non rempli — l'absence du
contrôle `structure.backbone_continuity` — relève du critère 1, qui est bel et bien rempli,
établi autrement et plus fortement. Le seul critère non rempli est le 5.*

| # | Critère | État | Ce qui l'établit, mesuré |
|---|---|---|---|
| 1 | Squelette continu | **rempli** | `structure.substituted_residue_as_declared` mesure les **deux** liaisons de jonction et les quatre angles qui les entourent contre leur valeur déclarée, écart 0,000000 ; V3 les relit sur le fichier produit. Le contrôle `structure.backbone_continuity` du cadrage n'existe pas (limitation 11). |
| 2 | Portée en trois parties | **rempli**, avec la limitation 7 | V1 : (a) égalité **exacte** des coordonnées en amont, `O(i−1)` exclu nommément parce qu'il est posé avec la classe du résidu suivant ; (b) V2, la chimie déclarée du template ; (c) déplacement **propre** par `det(H)/det(C) = +1,000000000` sur les trois cas. |
| 3 | N–N mesurée et rapportée, `NOT_VERIFIED` | **rempli** | `geometry.aza_junction` rend `NOT_VERIFIED` sur les trois cas et rapporte N–NX 1,4130 Å et C(i−1)–N–NX 121,340°, avec les quatre valeurs de référence marquées première ou seconde main. Jugement en 11C. |
| 4 | Contrainte héritée de `Peptide.mutate` | **rempli** | `substitute_aza_residues` passe par `Peptide.mutate` (`pipeline/aza_substitution.py:131`), et deux tests paramétrés ajoutés en M11B.2 figent le refus **au niveau de l'étape** : modification déclarée et pont disulfure, chacun refusé par `PeptideModelError` nommée. |
| 5 | Stéréochimie | **NON rempli** | Les centres α sont affirmés, le résidu aza ne l'est pas : `structure.chirality` rend `NOT_VERIFIED` « hors CCD versionné » (limitation 6). |
| 6 | Journalisation | **rempli** | L'entrée `substitute_residue` porte depuis M11B.2 la position, le résidu retiré, le template, **les trois torsions et l'invertomère**, avec un test qui échoue si l'un d'eux manque (exigence 1). Le verdict stérique du triplet déclaré est celui de `structure.clashes_intrachain`, porté par les contrôles de l'étape et par le rapport. |

## 4. Validation scientifique (M11B.2)

### 4.1 Le balayage des triplets, déclaré avant d'être lancé

Exigence 3 de Firas. Tout est déclaré dans `validation/etape_11b_sweep.py` **avant** de balayer :
le critère (`PASS` de `structure.clashes_intrachain` sur le peptide **entier**, et non sur les
cinq paires du résidu aza ; une construction refusée ne dégage pas), la grille (pas de **10°**,
le même que les balayages dièdres de la bibliothèque, domaine [−180, 180), soit **46 656**
triplets), l'ordre de parcours (θ₁ externe, puis θ₂, puis θ₃, chacune croissante depuis −180°) et
la règle de choix (le triplet dont le pire chevauchement jugé est le plus petit ; à égalité
exacte, le premier dans l'ordre de parcours). Le balayage **entier** est rapporté, pas le seul
triplet retenu, et il est mesuré **avec le constructeur de PepForge**.

Huit balayages, un par cas et par invertomère :

| Cas | Conformation | Invertomère | Triplets qui dégagent | Refusés avant jugement | Triplet retenu | Pire chevauchement | Tout anti |
|---|---|---|---|---|---|---|---|
| P2 | étendue | positive | 5 500 / 46 656 | 11 509 | −160 / 50 / −150 | 0,05 Å | `FAIL`, 0,58 Å |
| P2 | étendue | negative | 5 500 / 46 656 | 11 509 | 90 / −120 / −180 | 0,05 Å | `FAIL`, 0,58 Å |
| P4 | hélice α | positive | 3 274 / 46 656 | 21 421 | −170 / 50 / 70 | 0,26 Å | `FAIL`, 0,59 Å |
| P4 | hélice α | negative | 3 187 / 46 656 | 21 787 | 70 / −170 / −120 | 0,26 Å | `FAIL`, 0,59 Å |
| P6 | hélice α | positive | 3 144 / 46 656 | 18 229 | −170 / 90 / 20 | 0,27 Å | `FAIL`, 0,59 Å |
| P6 | hélice α | negative | 4 881 / 46 656 | 18 391 | 60 / −110 / −180 | 0,27 Å | `FAIL`, 0,59 Å |
| P6E | étendue | positive | **0 / 46 656** | 11 551 | aucun | — | `FAIL`, 0,71 Å |
| P6E | étendue | negative | **0 / 46 656** | 11 551 | aucun | — | `FAIL`, 0,71 Å |

La colonne « tout anti » est le verdict du triplet 180 / 180 / 180, que Firas a demandé de mettre
à côté du retenu. Elle n'est juste que depuis la revue de code n° 38 : le résumé cherchait ce
triplet à (180, 180, 180), qui **n'est pas dans la grille** — le domaine déclaré est [−180, 180) —
et rendait donc « hors de la grille balayée » pour les huit balayages, c'est-à-dire qu'il cachait
exactement ce qui avait été demandé. Le point de grille est (−180, −180, −180). La valeur de P2,
0,58 Å, est celle du diagnostic de Firas (0,584 Å), mesurée ici par le constructeur.
**Aucun triplet qui dégage ne le fait sans paire jugée** (compte mesuré : 0 sur les huit
balayages), donc la clause correspondante de la règle de choix n'a jamais eu à jouer.

Les triplets retenus des cas déclarés sont ceux de l'invertomère `positive`, déclaré pour les
trois. Les comptes diffèrent entre invertomères : les deux formes ne sont images l'une de l'autre
que **localement**, le contexte du peptide n'étant pas symétrique.

**Écart aux chiffres de Firas, à écrire.** Son diagnostic de la veille annonçait 19 344 triplets
dégageant (41 %) et un dégagement de 1,06 Å, mesurés **sur les cinq paires du résidu aza**. Mes
comptes portent sur **tout le peptide** et excluent les triplets refusés avant tout jugement par
la garde de contact covalent : ce ne sont pas les mêmes quantités. Par son instruction, ce sont
les miennes qui font foi, et l'écart est celui de la grandeur mesurée, non d'un calcul.

Le balayage est mémorisé pour tenir : une mémorisation des fichiers de données rend une **copie
profonde** à chaque lecture, et l'option `--verify-cache` recalcule un échantillon sans elle. Dans
la mesure du 30 décembre 2026, **40 triplets sur 40 sont identiques, 0 écart**.

### 4.2 Le refus d'`Ac-RGDS-NH2` en forme étendue : la substitution n'y est pour rien

Exigence 2 de Firas, tranchée par une construction et non par un raisonnement. Mesure :
`Ac-RGDS-NH2` **tout standard**, forme étendue, `ccd_ideal`, est **refusé** par
`covalent_contact_possible` sur `A:GLY2:O–A:ASP3:OD1` à 1,19 Å (borne 1,77 Å), avec six
chevauchements rapportés sans la garde. Le même peptide substitué en position 2 est refusé sur
`A:AZAL2:O–A:ASP3:OD1` à 1,19 Å, **mêmes six paires, mêmes valeurs au centième**, plus les deux
contacts propres au résidu aza. **La substitution n'y est pour rien** : le fait se rattache à la
limitation existante du module 5 (chaînes latérales du CCD idéal, sans rotamère), que ce bilan
**cite** au lieu de la revendiquer. C'est pourquoi P4 et P6 sont déclarés en hélice α, où le
peptide tout standard se construit.

### 4.3 P6E : zéro triplet sur 46 656, et la cause est la même

P6E est `Ac-RGDS-NH2` substitué en position 3, en forme **étendue**. Contrairement à ce que
M11B.1 avait annoncé, il **se construit** (la substitution retire l'OD1 fautif), mais **aucun de
ses 46 656 triplets ne dégage**, pour les deux invertomères. Cause mesurée : la paire
`A:AZAL3:O–A:SER4:OG` chevauche de **0,710 Å**, et c'est **une seule valeur distincte sur tout le
balayage** — invariante, parce que l'oxygène du carbonyle tourne avec N(i+1) autour de CA–C, de
sorte que θ₃ ne change pas leur géométrie relative. C'est **exactement** la paire et la valeur du
peptide tout standard (`A:ASP3:O–A:SER4:OG`, 0,710 Å) : même cause, même limitation du module 5.
P6E est donc balayé et rapporté, mais **absent de la table attendue**, faute de triplet à y
déclarer.

### 4.4 V1, V2, V3 et V5

`validation/etape_11b_substitution.py`, table attendue déclarée avant de comparer
(`validation/data/etape_11b_expected.yaml`, empreinte
`34959a2ca9a65906eb502b988e978cb2e5c9f8e5f348a22b5c2c35faf60d8667`), résultat
`validation/results/etape_11b_substitution.yaml`, empreinte
`05552a78d291f2a9eabebab091b8f370f6b27c9db608e77afe6ccc8efc9db6f4`. **87 contrôles, 0 écart.**

- **V1** — coordonnées hors du résidu substitué contre la construction **toute standard** du même
  peptide : égalité **exacte** en amont (`O(i−1)` exclu nommément), chimie déclarée pour le résidu
  *i*, et pour l'aval un déplacement **propre**, `det(H)/det(C) = +1,000000000` sur les trois cas,
  le signe étant lu **sans correction** ; un aval coplanaire, que nul signe ne distingue, rendrait
  « non vérifié », jamais réussi.
- **V2** — **atomes et éléments** du résidu greffé contre le `ResidueTemplate` déclaré : 12 atomes
  du template, atomes partants absents de la chaîne. *Ce que V2 ne compare pas, relevé à la revue
  n° 38 et corrigé partout : une `Structure` construite ne porte **aucune liste de liaisons** ni
  aucune charge formelle, donc les liaisons, leurs ordres de Kekulé et les charges formelles ne
  peuvent pas être comparés à ce qui a été posé. Les deux vérifications qui les touchent portent
  sur la **déclaration** du template et sont nommées ainsi. La topologie des liaisons du template
  est, elle, éprouvée là où elle sert : la pose des hydrogènes et le calcul des chevauchements la
  lisent.*
- **V3** — N–N, les deux liaisons de jonction et les trois torsions relues sur le fichier produit :
  **18 termes** (trois distances et trois torsions par cas, sur trois cas). **Posé = déclaré à
  0,000000** sur les dix-huit ; **relu − posé** de 9,36 × 10⁻⁶ à **6,448 × 10⁻⁴ Å** (P6, `ca_c`)
  et de 0,0074 à **0,0550°** (P4, θ₃), soit au plus **37 %** des bornes déduites du format
  (1,732 × 10⁻³ Å et 0,15°, M11B.0 section 4). *Les chiffres annoncés d'abord — 23 termes,
  4,0 × 10⁻⁴ Å, 0,034°, 23 % — étaient ceux de la **seule ligne de P2**, et « 23 termes » était le
  compte de `structure.substituted_residue_as_declared`, non celui de V3 : trois erreurs relevées
  à la revue n° 38 et corrigées d'après le fichier de résultat.*
- **V5** — les deux liaisons de jonction contre Engh et Huber : `c_n` et `ca_c` sont posées
  **exactement** aux valeurs publiées (écart 0,0 Å, soit 0,0 σ). C'est le seul terme du résidu
  comparable à une référence publiée. Les deux valeurs publiées sont lues **hors**
  d'`aza_geometry.yaml`, dans `backbone_geometry.yaml` : sinon V5 comparerait la valeur posée à la
  copie que la construction a elle-même employée, et une valeur abîmée dans le fichier de 11B
  déplacerait les deux côtés de la comparaison sans qu'aucun écart paraisse.

## 5. Le défaut latent d'ω, à dire et non à sous-entendre

La revue de code n° 37 de M11B.1 a trouvé qu'ω de la jonction C(i−1)–N était sourcé **deux fois**
(dans `aza_geometry.yaml` et dans la conformation), et le correctif a retiré ω du YAML. Le fait
que ce bilan doit écrire, parce qu'il décide s'il faut refaire quelque chose : **le défaut était
latent**. Les deux conformations versionnées portent toutes deux ω = 180,0°, donc les deux sources
donnaient la même valeur. **Aucun résultat antérieur ne change, et aucune campagne n'est à
rejouer.** Ce qui aurait été invisible, c'est une conformation future à ω ≠ 180° : la seule
jonction précédant un résidu aza serait restée en trans sans qu'aucun contrôle le voie.

## 6. Tests, défauts injectés et revues de code

Suite complète : **3 151 réussis, 32 sautés** (`external`, exclus par défaut). `ruff check`,
`ruff format --check` et `mypy` propres. **49 tests** dans `tests/test_aza_substitution.py` (46 en
M11B.1, plus celui du journal et les deux du critère 4 en M11B.2).

**Campagne de défauts injectés** (copie isolée, dépôt réel jamais écrit) : témoin sans défaut,
code 0 ; **10 défauts tués sur 11**, aucun arrêté par une garde, aucun tué par une trace Python.
**Six** sont tués par un **écart nommé** de la validation (D1, D2, D4, D5, D6 et D7 : V3, V5, ou un
verdict qui diffère de la table) et **quatre** par un **test désigné** (D3, D9, D10 et D11).
*Répartition corrigée d'après le journal de la campagne, après un relevé du vérificateur ; le
total de dix sur onze, lui, était juste.*

**D8 n'est pas tué, et il est présenté à Firas sans test écrit ni équivalence déclarée.** Le
défaut remplace `if ratio < 0.0:` par `if abs(ratio) < 0.0:` dans
`src/pepforge/pipeline/aza_checks.py`, ce qui rend **morte** la branche qui signale une réflexion
de l'aval. Aucun test ne l'attrape : les deux tests désignés de la réflexion
(`test_u_a_reflection_is_seen_only_by_the_sign_read_before_correction` et
`test_u_a_coplanar_downstream_cannot_be_judged_by_any_sign`) n'exercent que les **aides**
(`cross_covariance_determinant`, `pairwise_deviation`, `rigid_motion`) et jamais la branche du
contrôle lui-même ; et la validation ne l'exerce pas non plus, puisque aucun des trois cas ne
porte de réflexion. C'est un trou de **couverture**, pas une erreur de calcul : le contrôle rend
le bon verdict sur tout ce qui a été mesuré. Un test de la branche serait d'une ligne, mais la
règle veut qu'il soit décidé par Firas et non par moi.

**Une attente déclarée était fausse, et sa correction est gardée écrite.** J'avais déclaré D5
(signe d'invertomère inversé) comme `survived`, en lisant trop largement la décision 3 du
30 décembre. La mesure le **tue** : `structure.substituted_residue_as_declared` vérifie bien que
l'invertomère **construit** est celui qui a été **déclaré**, au signe du volume orienté. Ce
qu'aucun contrôle n'établit, c'est **laquelle des deux déclarations** décrit la molécule
(limitation 4) — ce n'est pas la même chose, et la confusion était mienne.

## 6 bis. Revue de code n° 38 (niveau high) : neuf constats, tous réels, tous corrigés

Aucun ne touche la seule ligne de `src/` de M11B.2, que la revue a vérifiée. Les neuf portent sur
les deux scripts de validation et sur la prose de ce bilan, et quatre d'entre eux auraient faussé
ce qui est rapporté à Firas :

1. Le résumé du balayage cherchait le triplet tout anti à **(180, 180, 180)**, absent de la grille
   déclarée : les huit balayages rendaient « hors de la grille balayée » au lieu du verdict que
   Firas avait demandé de mettre à côté du retenu. Point de grille corrigé en (−180, −180, −180).
2. **Trois chiffres faux dans ce bilan** : V3 porte sur **18** termes et non 23 (ce dernier est le
   compte d'un autre contrôle), et les écarts cités étaient ceux de la seule ligne de P2.
3. Les comptes de refus des invertomères `negative` recopiaient ceux de `positive` (P4 : 21 787 et
   non 21 421 ; P6 : 18 391 et non 18 229) et P6E affichait « — » là où 11 551 refus sont mesurés.
4. **V2 annonçait plus qu'elle ne compare** : les liaisons, les ordres de Kekulé et les charges
   formelles ne peuvent pas être comparés à une `Structure` construite, qui n'en porte aucun. Un
   des 87 contrôles passait donc sans vérifier ce qu'il annonçait. La portée réelle est désormais
   écrite dans le module, dans les écarts et ici.
5. Un `.pdb` tout anti était écrit sans vérifier que sa construction avait réussi : une
   construction refusée finissait en **trace Python**, ce que la méthode de ces scripts interdit.
6. L'écriture du `.pdb` omettait la colonne de chaîne, donc décalait d'un caractère le numéro de
   résidu et les coordonnées par rapport aux colonnes relues : la relecture ne retombait juste que
   tant que les coordonnées restaient sous 100 Å. Colonnes rendues standard, et le fichier est du
   même coup lisible par VMD comme un `.pdb` ordinaire.
7. Un triplet qui dégage sans aucune paire jugée était rangé **en queue** au lieu d'être le
   meilleur candidat (compte mesuré : 0, donc sans effet sur les résultats, mais la règle codée
   était l'inverse de la règle écrite).
8. La règle de choix écrite disait « à égalité exacte » là où le code départage sur la valeur
   **imprimée par le contrôle**, arrondie au centième d'ångström. La règle écrite dit désormais ce
   que le code fait, puisque recalculer avec plus de chiffres demanderait une seconde
   implémentation du chevauchement, qui ne serait plus ce que le contrôle a jugé.
9. « contrôles − écarts » n'a pas de sens, V2 émettant un écart par atome et V3 deux par terme :
   les deux comptes sont donnés tels quels.

**Les mesures n'ont pas changé.** Les corrections ne touchent que les résumés : `_measure_case`,
`_triplets` et `_overlap_of` sont inchangés, et les relevés par triplet de P2 sont **identiques
octet pour octet** avant et après, dans les deux invertomères. Les huit résumés ont donc été
régénérés depuis les relevés déjà produits, par une entrée `--from-listings` ajoutée pour que
l'opération soit reproductible et non faite à la main. La validation, elle, a été **relancée
entièrement** : 87 contrôles, 0 écart.

## 7. Le paquet d'inspection (hors dépôt)

`/mnt/project-files/etape-11/m11b/paquet-inspection/` : les `.pdb` des trois cas au **triplet
retenu** et au **triplet tout anti**, la construction de **référence** toute standard de chacun,
l'aide VMD `aide-inspection-M11B.2.tcl`, le relevé `valeurs-attendues-M11B.2.txt` (chaque nombre
que l'aide demande, mesuré par PepForge par le même chemin que la validation), la liste cas par
cas de ce qu'il faut regarder dans `LISEZ-MOI.md`, et `SHA256SUMS` vérifié. Quatre points par cas :
la continuité du squelette aux deux jonctions, la pyramide de l'azote substitué et le côté où
tombe la chaîne latérale, la position du méthyle par rapport aux deux carbonyles **aux deux
triplets**, et le déplacement de l'aval par rapport à la construction de référence.

Le point central est le troisième. Pour P2, `HB1···O(2)` passe de **1,986 Å** au triplet tout anti
(chevauchement sérieux de 0,58 Å) à **4,639 Å** au triplet retenu, et `HB2···O(1)` de 2,129 Å
(0,44 Å) à 2,605 Å. Un point à ne pas lire comme un défaut : pour P2, la jonction aval vaut
1,326 Å et non 1,336 Å, parce que le résidu suivant est une glycine et que la jonction prend la
classe du résidu *i+1*, comme pour tout résidu du projet.

## 8. Fichiers touchés

`src/pepforge/pipeline/aza_substitution.py` (journal), `tests/test_aza_substitution.py`
(trois tests), `validation/etape_11b_sweep.py` et `validation/etape_11b_substitution.py`
(nouveaux), `validation/data/etape_11b_sweep.yaml` et `validation/data/etape_11b_expected.yaml`
(nouveaux), `validation/results/etape_11b_substitution.yaml`, `docs/PLAN-CONSTRUCTION.md`,
`docs/ARCHITECTURE.md`, `CLAUDE.md`, ce bilan. La table attendue M11B.0 a été corrigée hors dépôt
(exigence 6) : nouvelle empreinte
`9183407bf0519750c14966702d7e3b6f899763cc5e3e256a08f474624f2fbda2`.

Les deux scripts de validation ne portent **aucune assertion** : ils sont donc hors du périmètre
de la garde `require_assertions`, pour la même raison que `module05_pro_figure2a.py`, et ils le
disent dans leur docstring.

## 9. Revue de Firas

*(à remplir par Firas)*
