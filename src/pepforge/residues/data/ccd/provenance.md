# Provenance des 25 composants du CCD (module 4, M4.2b)

Source : Chemical Component Dictionary (wwPDB), fichiers individuels téléchargés depuis
`https://files.rcsb.org/ligands/download/<ID>.cif` (domaine autorisé par Firas), avec `curl`.
`files.wwpdb.org` n'a jamais été appelé. Les fichiers sont versionnés octet pour octet, sans
aucune modification (`.gitattributes` : `-text`, aucune conversion de fin de ligne).

- 23 composants téléchargés le 2 décembre 2026 entre 12:59:45 et 12:59:49 UTC (M4.0) :
  20 acides aminés standards, ACE, NH2, NME.
- 2 composants ajoutés le 3 décembre 2026 à 11:31:56 UTC (M4.2b, décision Q-M42b-4 de Firas) :
  HYP (trans-4-hydroxy-L-proline ; `pdbx_stereo_config` : CA `S`, CG `R`, vérifiés avant usage)
  et MSE (sélénométhionine ; CA `S`). Ils servent aux atomes et à la chiralité seulement :
  leur géométrie de jonction reste `not_assessable` (décision explicite par jonction au niveau ≥ 2).
- Chaque fichier : réponse HTTP 200, `_chem_comp.pdbx_release_status REL`.
- Par fichier (URL, date-heure UTC du téléchargement, `_chem_comp.pdbx_modified_date`, SHA-256,
  taille, code HTTP) : `provenance.tsv`. Empreintes au format `sha256sum -c` : `SHA256SUMS`.

## Version du CCD

Les fichiers individuels ne portent pas de numéro de version global du CCD ; aucun n'est inventé.
La datation disponible par composant est `_chem_comp.pdbx_modified_date`, complétée par la date de
téléchargement et le SHA-256.

## Table dérivée

`../ccd_components.yaml` est produite par `validation/ccd_components.py` (lecture par gemmi,
hors du paquet) et recomparée aux CIF par `tests/test_ccd_components.py`. Elle ne contient que
des données lues dans ces fichiers : atomes lourds non partants et leurs liaisons, hydrogènes non
partants, atomes partants, centres R/S avec leurs trois voisins lourds et le signe du volume
orienté calculé sur les coordonnées idéales (`pdbx_model_Cartn_*_ideal`).
