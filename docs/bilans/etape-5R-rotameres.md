# Bilan de l'étape 5R : rotamères des chaînes latérales construites

> Bilan ouvert à la sous-étape M5R.1 (8 décembre 2026, branche `m5r.1-rotameres`, partie de `main` à `9bc6f6e` ; PR #39 fusionnée le 8 décembre 2026 à 8 h 42 UTC, commit `23145ed`), complété en M5R.2 (branche `m5r.2-bilan`, partie de `main` à `23145ed`). Cadrage 5R accepté par Firas le 7 décembre 2026 à 17 h 30 UTC (Q-M5R-1 à 10) ; M5R.0 arbitrée le 8 décembre 2026 à 1 h 30 et 1 h 33 UTC (Q-M5R.0-1 à 8) ; M5R.1 à 3 h 19 et 7 h 03 UTC ; cadrage M5R.2 accepté le 8 décembre 2026 à 8 h 42 UTC (Q-M5R.2-1 à 7). Méthode imposée par Firas le 27 novembre 2026 : cycle de sept étapes, bilan, puis arrêt.

Validé porte sur la forme règle des 28 cas de référence : 20 `PASS`, 2 `FAIL` (Ac-GPG-NH2, hors 5R), 6 refus nommés `no_rotamer_without_overlap` ; aucun cas n'est déclaré prêt pour une dynamique moléculaire.

**Statut : TERMINÉ ET VALIDÉ, avec limitations** (accepté par Firas le 8 décembre 2026 après son inspection visuelle, section 9 ; Q-M5R.2-4). *Historique : jusqu'à cette inspection, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.*

Périmètre : rotamères des chaînes latérales construites seulement. La correction d'une structure importée (atomes lourds manquants) et la mutation forment l'entrée à part **5R-b** du plan (Q-M5R.2-2), cadrée quand Firas le décidera, au plus tard avant l'étape 12 ; d'ici là, un atome lourd manquant reste un refus nommé et aucune mutation n'est faite.

## Limitations

| Limitation | Étape qui la lèvera |
|---|---|
| **Ac-ACTIG-NH2 hélice, ILE4 mt refusé par ILE4 C–HG23 0,40281 Å (seuil 0,4 Å, Word 1999a p. 1718) ; marge 0,0028 Å, sous la résolution du CSV (χ entiers) ; seuil franchi vers χ1 ≈ −62,75°** (texte de Firas, 8 décembre 2026, 1 h 33 UTC). Refus accepté avec χ1 = −63° tel que publié, sans ajustement, sans repli sur le CCD, sans tolérance ajoutée. Cas et valeur figés par `tests/test_rotamers.py` | aucune prévue |
| **Groupes OH, SH et NH3+ au dièdre du CCD idéal**, sans optimisation : Word et al. 1999b (doi 10.1006/jmbi.1998.2401) non déposé (Q-M5R.0-1) ; 5R est close sans lui (décision de Firas, Q-M5R.2-1, 8 décembre 2026). Méthyles décalés, comme reduce (Word 1999a p. 1726 ; Williams 2018, manuscrit p. 10) : ceux du CCD idéal le sont déjà. **Cas nommé** : Ac-ACTIG-NH2 étendu, où HG1 (H du OH de THR3) est en jeu : le rotamère `t` est écarté par THR3:HG1–ILE4:H (0,67 Å) ; le verdict est tenu par THR3:C–HG23 (0,42 Å, H de méthyle, hors de cette limitation), relevé en construisant `t` en forme déclarée. **Non démontré** : une orientation optimisée pourrait créer un chevauchement dans un cas aujourd'hui `PASS`. Parmi les paires relevées dans les 28 résultats (la pire paire de chaque cas construit, la première paire de chaque rotamère écarté), les seules autres mettant en jeu un H tournant sont H3–H(2) du NH3+ (0,13 et 0,19 Å, non sérieuses) ; les paires moins fortes ne sont pas relevées. Le `FAIL` de `capped_l_peptide` (ILE4 HG22–HD13, structure importée, aucun rotamère appliqué, Q-M5R-8) reste en l'état | M5R.0 bis, cadrée après le dépôt de Word 1999b (relevés, table attendue, 28 cas relancés, addendum daté à ce bilan, Q-M5R.2-7) |
| **Cinq refus en forme étendue**, attendus (Q-M5R.0-4) : Ac-KDEY-NH2 (ASP2), H-GDG-OH (ASP2), Ac-RGDS-NH2 et H-RGDS-OH (ASP3), Ac-ACTIG-NH2 (THR3), refus `no_rotamer_without_overlap`. φ = ψ = 180° (IUPAC 1970) n'est pas une conformation de brin β ; une conformation β sourcée est hors 5R | à proposer quand une conformation de départ autre que l'hélice ou la forme étendue sera demandée (Q-M5R.2-5) |
| **Ac-GPG-NH2 en hélice (UP et DOWN)** : `FAIL` de `clashes_intrachain` hors 5R. Cause : ψ(i−1) en région α devant Pro (MacArthur et Thornton 1991, p. 401, fig. 5), pas un rotamère (Pro suit Ho et al. 2005, pucker déclaré) | hors 5R |
| **Bibliothèque indépendante du squelette** : Top8000 (Hintze et al. 2016) donne une fréquence sans φ ni ψ ; ses auteurs la destinent à la validation. La fréquence ordonne les essais, les contrôles décident (Q-M5R-2) | aucune prévue |
| **Départage des effectifs égaux** (ARG, LYS, MET) par le nom du rotamère : règle sans source, écrite dans `rotamers.yaml` | aucune prévue |
| **Garde de contact toujours provisoire** : rayons lus (Cordero 2008, tableau 2, p. 2835), tolérance de 0,45 Å d'Open Babel (O'Boyle 2011), convention logicielle et non constante physique (Q-M5R.0-6) | à décider |
| **Coût quadratique** de la garde étendue aux H (toutes les paires inter-résidus du peptide hydrogéné) et de la forme règle (paires déplacées × contexte, pour chaque rotamère) : un peptide de 100 résidus prendrait plusieurs minutes (constat R-c de la revue high, inscrit par décision de Firas Q-M5R.1-2) | filtre par distance, dans une PR à part, plus tard |
| **Ordre des erreurs** (constat R-b, laissé en l'état, Q-M5R.1-2) : en forme règle ou déclarée, les H provisoires sont posés et la topologie construite avant la garde des atomes lourds ; un échec à ce stade (`StructureError`) passe donc avant un refus `covalent_contact_possible` que `ccd_ideal` aurait levé | aucune prévue |
| **Borne « plus de deux liaisons »** de la garde étendue aux H : `rules.hydrogen_guard_excluded_bonds` = 2 dans `backbone_geometry.yaml`, « règle de construction (Q-M5R-5), sans source » (Q-M5R.1-2) | à sourcer |
| **Ac-EEEE-NH2 étendu** désormais refusé en `ccd_ideal` par la garde étendue aux H (O(i−1)–HG3 1,31 Å ≤ 1,42 Å, quatre paires) : seul changement des résultats de l'étape 5 (garde-fou Q-M5R.0-7). En forme règle, il est construit (Glu `pt0` ×4) et `PASS` | aucune prévue |

### Tableau χ1 → chevauchement ILE4 C–HG23 (Q-M5R.0-5)

Ac-ACTIG-NH2 en hélice, CYS2 `m`, THR3 `m`, ILE4 `mt` avec χ2 = 169° publié ; seul χ1 varie, pour ce calcul seulement (le constructeur ne modifie jamais une valeur publiée). Tableau remis à Firas le 8 décembre 2026, repris tel quel :

| χ1 | Chevauchement |
|---|---|
| −64° | 0,414 Å |
| −63,5° | 0,409 Å |
| −63° | 0,403 Å |
| −62,5° | 0,397 Å |
| −62° | 0,391 Å |

**Correction à signaler** : recalculée par le constructeur de M5R.1, la valeur à −63,5° est 0,408455 Å, soit **0,408** au millième, et non 0,409 : erreur d'arrondi dans le tableau remis. Les autres lignes sont confirmées : 0,414028 ; 0,402812 ; 0,397101 ; 0,391321 Å. À −62,75°, 0,399965 Å : le seuil de 0,4 Å est franchi entre −62,80° (0,400536 Å) et −62,75°. Valeurs non arrondies figées par `tests/test_rotamers.py::test_actig_helix_ile4_chi1_scan`.

---

## 1. Nom et numéro

Étape 5R du plan, **rotamères des chaînes latérales construites** (la correction d'une structure importée et la mutation sont cadrées à part, 5R-b, Q-M5R-1).

| Sous-étape | Contenu | Livraison |
|---|---|---|
| M5R.0 | relevés (Top8000, Cordero 2008, Word 1999a, atomes des χ), table attendue des 28 cas, sans code | `/mnt/project-files/etape-5R/m5r.0/`, arbitrée le 8/12 |
| M5R.1 | données, code, tests, validation, défauts injectés, revue high, vérificateur | PR #39, fusionnée le 8/12 à 8 h 42 UTC (`23145ed`, parents `9bc6f6e` et `35eb42c`, arbre = `35eb42c`) |
| M5R.2 | bilan, inspection de Firas, statut ; `src/` inchangé | branche `m5r.2-bilan`, PR présentée sans fusion ; paquet d'inspection hors dépôt `/mnt/project-files/etape-5R/m5r.2/` |

## 2. Fonctionnalités (M5R.1)

- `PeptideBuilder(..., rotamers=RotamerPolicy...)` : argument nommé obligatoire, trois formes, aucune par défaut (`declared_rotamers`, `rule`, `ccd_ideal`).
- Bibliothèque Top8000 versionnée (`residues/data/rotamers_top8000/`, 18 CSV et LICENSE, commit `7b0c33d`, CC BY 4.0), `rotamers.yaml` (source, SHA-256, atomes des χ de cctbx `sidechain_angles.props`, commit `347159c`).
- Rotation rigide des χ ; H reposés par `HydrogenPlacer`.
- Garde de contact étendue aux H après leur pose, entre résidus ; libellé de Q-M5R.0-6.
- Refus nommé `no_rotamer_without_overlap`.
- `OverlapJudge` : topologie construite une fois, paires jugées à la demande.

## 3. Validation (M5R.1)

- `validation/module05r_rotamers.py` : 28 cas en forme règle contre `validation/data/module05r_rotamers_expected.yaml` (transcrite de la table indépendante de M5R.0, SHA-256 de la source inscrit) ; 20 `PASS`, 2 `FAIL` (GPG), 6 refus `no_rotamer_without_overlap` ; résultats dans `validation/results/module05r_rotamers.yaml`.
- `validation/module05_builder.py` en `ccd_ideal` : identique aux résultats de `main`, sauf Ac-EEEE-NH2 étendu ; seule substitution déclarée, le libellé de la garde (Q-M5R.0-6) dans les messages de refus.

## 4. Tests, défauts injectés et revue (M5R.1)

**Arbitrage de Firas (8 décembre 2026, 3 h 19 UTC, Q-M5R.1-1 à 4)** : contexte de la forme règle élargi à tous les atomes des résidus suivants sans rotamère (position définitive), conforme à Q-M5R.0-3, les 28 cas restant identiques à la table de M5R.0 ; R-b documenté, R-c en limitation, R-d dans `backbone_geometry.yaml` ; tests pour les survivants R08, R09, R11, B12, P08, O03, P09, P26 et O06 ; arrêts sans assertion par une exception non nommée (B03, P01, P28, F01) tués par une assertion ; R07, R13 et R14 (arrêtés par `ReferenceDataError`) acceptés ; tableau χ1 cité tel quel, suivi de sa correction. **Défauts déclarés équivalents** (décision de Firas) : B11, équivalent pour les 20 résidus standards, à revoir à l'étape 11 ; C06 (8 décembre 2026), « équivalent pour les 20 résidus standards (3e atome de χ1 toujours CB), à revoir à l'étape 11 » ; P23 (filtre inter-résidus refait par `hydrogen_contact_pairs`) ; P24 (`>` contre `>=` à la borne, égalité exacte jamais atteinte). **Arbitrage de Firas (8 décembre 2026, 7 h 03 UTC)** : B12 déclaré équivalent ; le CB des résidus suivants qui ont un rotamère est ajouté au contexte de la forme règle, sa position ne dépendant d'aucun χ (les HB, qui suivent χ1, n'y sont pas ajoutés) ; codé comme le 3e atome de χ1 de la bibliothèque (CB pour les 20 standards). Les 28 cas restent identiques à la table de M5R.0 (129/129). Test synthétique : Ac-RGGS-NH2 en hélice avec une bibliothèque où ARG commence par `tpm170` (test seulement) ; ARG1 l'écarte contre SER4:CB (0,64 Å) et prend `mtt180`, alors que sans CB dans le contexte ARG1 gardait `tpm170` et SER4 était refusé (`no_rotamer_without_overlap`). Aucun des 1 734 constructions naturelles essayées hors dépôt (Ac-XY-NH2, Ac-XGY-NH2, Ac-XGGY-NH2, 17 résidus, hélice et étendue) ne change.


- Tests : 2 232 passent, 4 sautés (jonctions Windows), dont `tests/test_rotamers.py` (50), après les arbitrages de Firas (2 213 et 33 à la première présentation).
- Défauts injectés, hors dépôt (`/mnt/project-files/etape-5R/m5r.1/defauts/`), même exécuteur et même règle que M5.3 : premier passage, 69 défauts sur le code d'avant la revue, 49 tués par une assertion, 6 arrêtés sans assertion, 14 survivants ; second passage sur le code final, 23 défauts (zone corrigée par la revue, P29 réécrit, F01 à F04 nouveaux), 15 tués, 2 arrêtés, 5 survivants, 1 invalide (P27, ligne disparue). Survivants et arrêtés présentés à Firas, aucun test ajouté ni équivalence déclarée avant son accord. Troisième passage, après l'arbitrage de Firas, sur les survivants et les arrêtés (P14 et P26 réécrits pour les lignes changées, RA et RD nouveaux : contexte des résidus sans rotamère, borne du YAML) : 22 défauts, 18 tués par une assertion (dont B03, P01, P28, F01, R07, R13 et R14), 0 arrêté, 4 survivants : B11, P23 et P24, déclarés équivalents par Firas, et B12 (parcours des atomes tournés commencé au 4e atome du χ au lieu du 3e) : le 4e atome est lié au 3e, le parcours, qui évite l'origine de l'axe, rend exactement le même ensemble ; aucun test ne peut le tuer ; déclaré équivalent par Firas (8 décembre 2026, 7 h 03 UTC : « le 4e atome du χ est toujours lié au 3e, donc l'ensemble des atomes tournés est identique »). Quatrième passage, sur les lignes changées par la seconde revue (borne et source dans le refus de la garde avec H, clés typées de `backbone.py`) : 6 défauts, 6 tués par une assertion. Cinquième passage, sur les lignes du CB (après l'arbitrage du 8 décembre, 7 h 03 UTC, et la troisième revue) : 7 défauts, 6 tués par une assertion (dont C08 et C09 sur la garde nommée d'une bibliothèque fournie sans `chi_atoms`), 1 survivant, C06, déclaré équivalent par Firas (voir ci-dessus) : C06 (nom du 3e atome de χ1 pris sur le résidu en cours de choix au lieu du résidu suivant : CB pour les 20 standards, mêmes noms).
- Revue de code high : 8 constats ; 4 corrigés (diagnostic de la garde avec H enveloppé comme celui de M5.3b, métal nommé dans la garde avec H, validation robuste à un cas inattendu, portée du test du garde-fou écrite) ; 4 présentés à Firas (contexte de la forme règle sans les chaînes latérales fixes des résidus suivants, ordre des erreurs avant la garde lourde, coût quadratique, borne « deux liaisons » sans fichier de données). Seconde revue high, après l'arbitrage (`5a645e6..`) : 5 constats ; 4 corrigés (borne lue et sa source dans le refus et le journal de la garde avec H, texte « deux liaisons » remplacé par la clé dans la docstring et dans `contact_guard_source`, comptes de tests du bilan, clés de la borne séparées de celles de la planéité) ; 1 présenté à Firas (CB d'un résidu suivant à rotamère, de position définitive, absent du contexte de la forme règle : jugé seulement au choix de ce résidu, qui ne peut plus le déplacer), tranché par Firas le 8 décembre, 7 h 03 UTC : CB ajouté au contexte). Troisième revue high (`7dd8158..`) : aucun défaut de correction, 4 constats mineurs ; 3 corrigés (erreur nommée `ReferenceDataError` pour une bibliothèque fournie au constructeur sans `chi_atoms`, au lieu d'une `IndexError` ; docstrings du contexte dans `rotamers.py` et `CHAIN_BACKBONE_NAMES` ; ordre des passages dans ce bilan) ; le quatrième, la provenance de `module05_builder.yaml` qui citait l'autre fichier de résultats comme modifié (les deux validations lancées l'une après l'autre), est corrigé à la demande de Firas (8 décembre, 7 h 46 UTC) : chaque validation relancée sur un arbre propre, le résultat de l'autre mis de côté ; les deux fichiers citaient alors le commit 9d67039, `working_tree_modified: []`, et ne différaient des précédents que par la provenance (relancés de la même façon sur `main` à `23145ed` en M5R.2, section 5).

## 5. Effet de 5R sur les 28 cas (M5R.2)

Relevé sur `validation/results/` (les deux validations relancées sur `main` à `23145ed`, chacune sur un arbre propre : 129/129 et 217/217, provenance exacte). Colonne `ccd_ideal` : étape 5 avec la garde étendue aux H.

| Cas | `ccd_ideal` | forme règle |
|---|---|---|
| H-GGG-OH, Ac-GGG-NH2, Ac-GGG-NHMe (étendu et hélice, 6 cas) | `PASS` | `PASS` |
| Ac-KDEY-NH2 étendu | refus garde | refus `no_rotamer_without_overlap` (ASP2) |
| Ac-KDEY-NH2 hélice | `FAIL` | **`PASS`** |
| Ac-EEEE-NH2 étendu | refus garde (garde avec H) | **`PASS`** |
| Ac-EEEE-NH2 hélice | `PASS` | `PASS` |
| H-GDG-OH pH 2 étendu | refus garde | refus `no_rotamer_without_overlap` (ASP2) |
| H-GDG-OH pH 2 hélice | `PASS` | `PASS` |
| Ac-GHG-NH2 pH 5 et ε, étendus | `FAIL` | **`PASS`** |
| Ac-GHG-NH2 pH 5 et ε, hélices | `PASS` | `PASS` |
| H-CG-OH (étendu et hélice) | `PASS` | `PASS` |
| H-CGC-OH étendu | refus garde | **`PASS`** |
| H-CGC-OH hélice | `PASS` | `PASS` |
| Ac-RGDS-NH2 et H-RGDS-OH étendus | refus garde | refus `no_rotamer_without_overlap` (ASP3) |
| Ac-RGDS-NH2 et H-RGDS-OH hélices | `PASS` | `PASS` |
| Ac-ACTIG-NH2 étendu | refus garde | refus `no_rotamer_without_overlap` (THR3) |
| Ac-ACTIG-NH2 hélice | `FAIL` | refus `no_rotamer_without_overlap` (ILE4 `mt` à 0,40281 Å) |
| Ac-GPG-NH2 hélice UP et DOWN | `FAIL` | `FAIL` (hors 5R) |
| **Total** | 15 `PASS`, 6 `FAIL`, 7 refus | **20 `PASS`, 2 `FAIL`, 6 refus** |

À l'étape 5, 13 cas sur 28 étaient en `FAIL` ou refusés ; en forme règle, 8 (2 `FAIL`, 6 refus). Les 20 `PASS` ne sont pas déclarés prêts pour autant : aucun cas n'est déclaré prêt pour une dynamique moléculaire.

## 6. Références

- Hintze B. J., Lewis S. M., Richardson J. S., Richardson D. C. (2016), Proteins 84(9), 1177-1189, DOI 10.1002/prot.25039 : PDF déposé par Firas le 7 décembre 2026 (SHA-256 `b56406ea…`), lu p. 3 à 9 ; données Top8000, dépôt `rlabduke/reference_data`, commit `7b0c33d`, CC BY 4.0.
- Cordero B. et al. (2008), Dalton Trans., 2832-2838 : PDF déposé (SHA-256 `68b572de…`), lu, tableau 2, p. 2835 (rayons de la garde).
- O'Boyle N. M. et al. (2011), J. Cheminform. 3:33 : tolérance de 0,45 Å d'Open Babel, telle que citée dans `covalent_geometry.yaml` (convention logicielle).
- Word J. M. et al. (1999a), J. Mol. Biol. 285, 1711 : seuil 0,4 Å (p. 1718), paires à plus de trois liaisons (p. 1714), méthyles décalés (p. 1726).
- Williams C. J. et al. (2018), manuscrit accepté : rayons (tableau II) et méthyles (p. 10).
- Atomes des χ : cctbx, `sidechain_angles.props`, commit `347159c`.
- MacArthur M. W., Thornton J. M. (1991), p. 401, fig. 5 : cause des `FAIL` d'Ac-GPG-NH2 (hors 5R).
- Word J. M. et al. (1999b), J. Mol. Biol. 285, 1735 (doi 10.1006/jmbi.1998.2401) : **cité, non déposé, non lu** (limitation OH, SH et NH3+).

## 7. Problèmes connus et limitations

Toutes en tête de ce bilan (tableau « Limitations »), chacune avec l'étape qui la lèvera (Q-M5R.2-5). Aucune n'est masquée ; `src/` n'a pas changé en M5R.2.

## 8. Statut final

**TERMINÉ ET VALIDÉ, avec limitations**, accepté par Firas le 8 décembre 2026 après son inspection visuelle (section 9), avec la phrase de portée en tête de ce bilan (Q-M5R.2-4, acceptée telle quelle). Jusqu'à cette inspection, le statut en vigueur était TERMINÉ MAIS NON VALIDÉ.

## 9. Inspection visuelle de Firas

Texte de Firas (8 décembre 2026, 12 h 56 UTC), repris mot pour mot ; seules les alternatives qu'il n'a pas gardées sont retirées, à sa demande. Paquet inspecté : `/mnt/project-files/etape-5R/m5r.2/` (22 structures en forme règle sur `main` à `23145ed`, `inspection.pml`, `inspection.cxc`, mesures, liste de contrôle).

> Inspection visuelle de Firas, 8 décembre 2026 (logiciel : PyMOL, version ___).
> Fichiers inspectés : /mnt/project-files/etape-5R/m5r.2/inspection/ (22 cas construits en forme règle, sur main à 23145ed ; SHA-256 dans SHA256SUMS).
> 1. Rotamères retenus : conformes.
> 2. Cas changés par 5R (EEEE étendu, CGC étendu, KDEY hélice, GHG étendu ×2) : conformes.
> 3. Chiralité L, ω trans, extrémités conservées, H amide dans le plan : conformes.
> 4. Ac-GPG-NH2 hélice UP et DOWN : conformes au FAIL attendu.
> 5. Six refus no_rotamer_without_overlap : pris acte.
> 6. OH, SH et NH3+ au dièdre du CCD, levée par M5R.0 bis : pris acte.
> 7. Autre remarque : aucune.
> Conclusion : statut accepté, TERMINÉ ET VALIDÉ, avec limitations.

*Note datée du 8 décembre 2026 (14 h 09 UTC), hors citation : version de PyMOL précisée par Firas, 3.1.8 (build Schrödinger, Windows, 8 décembre 2026). Le « version ___ » de la citation est laissé tel qu'il l'a écrit.*
