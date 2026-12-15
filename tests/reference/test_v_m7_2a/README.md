# Test V de M7.2a : côté écrit à la main

Scripts écrits à la main hors de PepForge (`etape-07/m7.2/m7.2a/test-v/` des fichiers du
projet), relus et acceptés par Firas le 15 décembre 2026, lancés le même jour avec psfgen 2.0
et NAMD 3.0.3 multicore Linux-x86_64 (SHA-256 figés), `temperature 0` :

- entrées : `.pdb` d'inspection du module 5 (Ac-GGG-NHMe étendu, Ac-RGDS-NH2 en hélice, pH
  7,4, `RotamerPolicy.rule()`) ;
- `gggnme_v.psf`/`.pdb`, `rgds_v.psf`/`.pdb` : produits par psfgen ;
- `namd_gggnme.log`, `namd_rgds.log` : journaux de NAMD en point unique.

Le test `test_v_pepforge_equals_the_hand_written_scripts` (marqueur `external`) compare la
sortie de PepForge à ces fichiers : égalité des chaînes de la ligne `ENERGY:`, des six comptes,
de `TOTAL CHARGE` et de la section des atomes du `.psf` ; une différence est un échec, jamais
un ajustement. Les journaux portent le dossier de travail du lancement, jamais comparé.

Empreintes dans `SHA256SUMS` (fins de ligne normalisées en LF).
