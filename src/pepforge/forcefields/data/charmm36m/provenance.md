# Provenance des fichiers CHARMM36m (étape 6, M6.1)

Trois fichiers du toppar CHARMM36m, versionnés **octet pour octet**, sans aucune modification
(`.gitattributes` : `-text`, aucune conversion de fin de ligne). Empreintes au format
`sha256sum -c` : `SHA256SUMS`.

## Archive

- Nom : `toppar_c36_feb26.tgz`, déposée par Firas le 5 décembre 2026 (21 h 36 UTC) telle que
  téléchargée, ni décompressée ni renommée (Q-M6-1).
- SHA-256 de l'archive : `7d4d21ebdb216a48f600fadee862dc77d369a10d5753150635f35e09c3209e08`
  (13 764 993 octets ; 272 entrées).
- Téléchargement : le 5 décembre 2026, depuis la page « CHARMM force field files » du
  laboratoire MacKerell. **URL non fournie** : le message de Firas porte le gabarit « [URL] »,
  non rempli. Aucune URL n'est inventée.
- `mackerell.umaryland.edu` est refusé par le proxy de l'environnement de développement (403) :
  le SHA-256 n'a pas pu être recontrôlé à la source.

## Version (Q-M6-2, Q-M6.0-9, décision de Firas du 5 décembre 2026)

La version est identifiée par le nom de l'archive `toppar_c36_feb26` et son SHA-256. Elle est
**figée pour toute la thèse** ; tout changement passe par une décision écrite.

Dates rapportées telles quelles, sans interprétation :

| Fichier | Taille (octets) | Date dans l'archive | Date de l'en-tête |
|---|---|---|---|
| `top_all36_prot.rtf` | 73 028 | 17 février 2026 | « May 2011 » |
| `par_all36m_prot.prm` | 181 133 | 17 février 2026 | « Jan. 2016 » |
| `toppar_water_ions.str` | 12 987 | 17 février 2026 | aucune date |

Les fichiers sont extraits du chemin `toppar/` de l'archive. Les autres fichiers de l'archive
(streams, `non_charmm/`…) ne sont pas versionnés.

## Ce que PepForge en lit

`../charmm36m.yaml` déclare, à la main et avec leurs sources, les correspondances entre les clés
de PepForge (résidus, états du module 2, extrémités de `termini.yaml`) et les `RESI` et `PRES` du
toppar. `../charmm36m_names.yaml` est une table **dérivée** : produite par
`validation/charmm_toppar.py` depuis ces fichiers, le CCD versionné et ces déclarations, et
recomparée par `tests/test_charmm36m.py`. Aucun paramètre de champ de force n'est recopié à la main.
