# Structures de référence pour les tests d'extraction (module 3 et étape A5)

Trois fichiers réels, compressés (`gzip -n -9`) sans aucune modification de leur
contenu, pour que les tests d'extraction tournent sans réseau. Ils viennent de la
suite de tests de Biopython 1.88, elle-même copie d'entrées de la Protein Data Bank
(données PDB en CC0 1.0) :
`https://raw.githubusercontent.com/biopython/biopython/biopython-188/Tests/PDB/<fichier>`.
Ce sont les mêmes octets que ceux de la validation (`validation/module03_structures.py`,
`validation/results/module03_structures.yaml`).

| Fichier | SHA-256 du fichier décompressé | Cas couvert |
|---|---|---|
| `4ZHL.cif.gz` | `b40655504ff4982cf8df49911019ada322d410a93d9bf66c65a9000e2531f60f` | numérotation chymotrypsine (saut ARG217 → GLY219 avec liaison C–N), codes d'insertion |
| `6WQA.cif.gz` | `484ff1689177aee680604631b9139199db8064f7de783e267f51cdfdf1769e6f` | protéine de fusion (sauts +793 et −887 avec liaison), rupture non déclarée ALA1043 → ASP1060, ligand non lié `ZMA` |
| `7DDO.pdb.gz` | `d6f4f7bacd3a8c8d21c4ec9d2543d74887a38fe469fd9840f8b9275f4039dd50` | glycanes `NAG` liés aux Asn (`LINK`), ion Zn coordonné, résidus non observés aux extrémités (chaîne C) |

Les tests vérifient l'empreinte de chaque fichier décompressé avant de s'en servir.

## Structures cis de l'étape A5 (géométrie des jonctions)

Huit fichiers téléchargés de la Protein Data Bank (données en CC0 1.0) le
**1er décembre 2026 à 10 h 57 UTC**, à l'adresse canonique
`https://files.rcsb.org/download/<fichier>`, puis compressés par `gzip -n -9`
(sans nom ni date dans l'en-tête gzip) sans aucune modification de leur contenu.
Ce sont les mêmes octets que ceux de la table attendue de l'étape A5.0 et de la
validation `validation/etape_a_junctions.py`. Les copies mmCIF de 1G1Z, 1KV0 et
1NLS conservées le 28 novembre 2026 avaient la même empreinte ; seuls les
téléchargements du 1er décembre sont versionnés.

Révision : dernière ligne de `_pdbx_audit_revision_history` (mmCIF) ou premier
enregistrement `REVDAT` (PDB). Les numéros diffèrent entre les deux formats, qui
ne comptent pas les mêmes révisions ; la date de la dernière révision concorde.

| Fichier | SHA-256 du fichier décompressé | Révision (dernière) | Cas couvert |
|---|---|---|---|
| `1ORC.cif.gz` | `761ef55499ef3d4ef70d314327d3b4d14c4f23fd1d35f48279b5c41f0228a2eb` | 4 : 1.3 du 2024-02-14 | rayons X ; cis A:PHE58–A:PRO59 (`cis_imide`, non bloquant) |
| `1ORC.pdb.gz` | `19696c7c5eea487a537560a29382b8969e60e133836ed54acf2ec5896de089c1` | REVDAT 3 du 14-FEB-24 | même entrée en PDB |
| `1G1Z.cif.gz` | `91a3b682e50962f9477ac4d116e42ee01428d9d9de4883e9c3aea990228ec298` | 4 : 1.3 du 2022-02-23 | RMN, 18 modèles ; cis LEU12–PRO13 dans tous les modèles ; HYP ; ω tordu ASP1–ASP2 au modèle 15 ; groupe terminal NH2 |
| `1G1Z.pdb.gz` | `724017d7d9a2710d49d306a1f2e1550dc558e3c6f08e4f1e2427e7f607e4bb5a` | REVDAT 5 du 23-FEB-22 | même entrée en PDB |
| `1KV0.cif.gz` | `207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd` | 5 : 1.4 du 2024-10-30 | rayons X ; cis non-imide A:PRO9–A:HIS10 ; altlocs divergents B:PRO9–B:HIS10 (`ambiguous_conformations`) |
| `1KV0.pdb.gz` | `0d1f2c14ecc10f425b0c88dfd1e4bbf5074561ab1628980b8f5d6b3a197996ac` | REVDAT 5 du 30-OCT-24 | même entrée en PDB |
| `1NLS.cif.gz` | `d79c6bdf4e5f2abb8e21a3ca76a2dd8830144c7f69bc9c10b678b032bead979b` | 4 : 1.3 du 2024-02-14 | rayons X ; trois cis non-imides, dont A:THR120–A:HIS121 (C–N–CA +13,8 σ) |
| `1NLS.pdb.gz` | `a6a6c366632a1f335ecf377ea361406fad7ef132d559d4662f51508afb40e1ff` | REVDAT 3 du 14-FEB-24 | même entrée en PDB |

Les tests (`tests/test_etape_a_reference_structures.py`) et la validation vérifient
l'empreinte de chaque fichier décompressé avant de s'en servir.
