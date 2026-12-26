# Fragments d'essai de l'étape 11A

Ces fichiers servent aux tests de `src/pepforge/io/fragment.py`. Ce sont des **entrées
de test**, pas des données scientifiques : aucun paramètre, aucune géométrie et aucune
charge n'en est tirée. Les paramètres du résidu aza-β³ viennent de l'étape 11C (programme
CGenFF puis calcul quantique), jamais d'ici.

## `l_alanine_2d.mol`

L-alanine dessinée en **2D**, hydrogènes explicites, un coin de liaison sur le Cα. Elle
sert au seul cas que les autres entrées ne couvrent pas : une stéréochimie **déduite d'un
dessin 2D**, que PepForge relève et ne retient jamais (la valeur retenue est la
déclaration de l'appelant).

Produit le 26 décembre 2026, dans le conteneur de la session, par :

```python
from rdkit import Chem
from rdkit.Chem import rdDepictor

m = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](C)C(=O)O"))
rdDepictor.Compute2DCoords(m)
Chem.AssignStereochemistry(m, cleanIt=True, force=True)
Chem.WedgeMolBonds(m, m.GetConformer())
block = Chem.MolToMolBlock(m, kekulize=True, includeStereo=True)
```

L'en-tête du fichier porte « RDKit 2D », écrit par la bibliothèque. Ordre des atomes du
bloc : `N CA CB C O OXT` puis les hydrogènes `H1 H2` (sur N), `HA` (sur CA),
`HB1 HB2 HB3` (sur CB) et `HXT` (sur OXT) — c'est l'ordre dans lequel le test déclare
leurs noms.
