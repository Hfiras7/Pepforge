# Structures synthétiques de test

Fichiers écrits pour les tests de PepForge, sans lien avec une entrée de la Protein Data
Bank. Les structures réelles sont dans [`reference/`](reference/README.md). Tout le
répertoire `tests/data/` est marqué `-text` (`.gitattributes`) : les octets, donc les
empreintes, sont les mêmes sous Linux et sous Windows.

| Fichier | SHA-256 | Contenu |
|---|---|---|
| `capped_peptide.pdb` | `9fb54606b05ed3ba04c564390d0f91234b55fa10cae1ba067c1d737535d599ed` | Ac-ALA-CYS-GLY-GLY(3A)-CYS-NH2, pont disulfure CYS2–CYS4, altlocs A/B sur ALA1:CB, une eau et un ion Zn (module 3, étape C) |
| `capped_peptide.cif` | `76f2b7bf45f5f1fa05fd5fedf881d1677141613eb0e28f849dd04d0314f89aee` | même molécule en mmCIF |
| `capped_l_peptide.pdb` | `eea6e14e0b3e624b61c449614fa4ffa21a5f79cd96068ac25cdaca3f5e3b583a` | Ac-ALA-CYS-THR-ILE-GLY-NH2, en L partout (module 4, M4.1) |
| `capped_l_peptide.cif` | `cbc74d6617e23a56d891407864973f6f31569e66480acbce92be646de9a8d11f` | même molécule en mmCIF |
| `nmr_two_models.pdb` | — | ensemble de deux modèles (chaîne B), lecture d'un modèle choisi (module 3) |

## `capped_peptide` : défaut de chiralité connu

**Cα de configuration D involontaire (CYS2 ; ALA1 en conformation B), mesuré en M4.0.**

- Ce fichier a été écrit à la main au module 3, sans contrainte de chiralité. Comparé à
  `pdbx_stereo_config` du CCD de la wwPDB (CYS : CA R ; ALA : CA S), CYS2:CA est inversé
  dans les deux conformations, et ALA1:CA dans la conformation B. CYS4:CA est conforme.
- La même mesure ne trouve aucune inversion sur les 2 145 centres des neuf fichiers réels
  de la table M4.0 : la méthode n'est pas en cause.
- Décision de Firas (2 décembre 2026, 14 h 55 UTC) : le fichier est **gardé tel quel, sans
  modification**, pour que la table B0 et les validations des étapes A et B ne changent
  pas. Il devient le cas `FAIL` réel de `structure.chirality` (module 4, M4.2).
- **Il ne doit jamais servir de référence de structure correcte.** Pour un cas `PASS`,
  utiliser `capped_l_peptide`.

## `capped_l_peptide` : peptide coiffé en L partout

Généré le 2 décembre 2026 par un script hors dépôt (`genere_capped_l_peptide.py`, fichiers
de travail du module 4, M4.1), sous Python 3.13.18, gemmi 0.7.5 et NumPy 2.5.3 :

- chaque résidu est la copie rigide (rotation propre, jamais de miroir) des atomes lourds
  idéaux du CCD versionné en M4.0 (`pdbx_model_Cartn_*_ideal`, atomes partants exclus),
  superposée sur N, CA et C : chaque centre garde la configuration du CCD ;
- O est replacé dans le plan peptidique ;
- jonctions : C–N, CA–C–N, O–C–N et C–N–CA d'Engh et Huber 2001 (tableau 18.3.2.3,
  classe générale, et glycine pour ILE4–GLY5), recopiées de
  `src/pepforge/residues/data/structure_geometry.yaml` ; ω = 180° ;
- φ = −120° et ψ = 130° sont choisis pour le test (brin β) : ils ne viennent d'aucune
  référence et aucun contrôle ne les juge ;
- groupes terminaux ACE (C, O, CH3) et NH2 (N seul), longueurs C=O et C–CH3 lues dans
  `ACE.cif` du CCD ; aucun hydrogène ; occupation 1, B = 10.

**Chiralité vérifiée avant usage**, par la même mesure qu'en M4.0 (volume signé contre
`pdbx_stereo_config` du CCD) : 6 centres conformes (CA d'ALA1, CYS2 (R), THR3, ILE4 ;
CB de THR3 et ILE4), 0 inversé, dans les deux formats. Aucun atome lourd manquant.
L'extraction l'accepte (4 jonctions `normal`, 2 `terminal_cap`), avec le même rapport en
PDB et en mmCIF.
