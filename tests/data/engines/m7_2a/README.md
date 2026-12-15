# Journaux de NAMD 3.0.3 et sorties du test V pour les tests de M7.2a

`releves/` : copies octet pour octet des relevés de M7.2a.0 (15 décembre 2026), lancés dans
le cloud avec NAMD 3.0.3 multicore Linux-x86_64 (SHA-256 figé `44635739…`, `+p1`) et la
table des réglages acceptée par Firas le 15 décembre 2026 : configuration (`.namd`), journal
(`.log`) et code de retour (`.rc`) de `cas01_a` et `cas10_a` (H-GGG-OH et Ac-RGDS-NH2, `.psf`
de M7.0), `E00_temoin_gggnme`, des erreurs provoquées E12 à E18 rejouées avec la table, et de
`temperature_absente_cas01` (mot-clé `temperature` retiré). Le journal `cas01_a.log` porte les
deux blocs « SUMMARY OF PARAMETERS » et « STRUCTURE SUMMARY » (piège accepté par Firas, point
4 de l'accord M7.2a.0).

Le côté écrit à la main du test V est dans `tests/reference/test_v_m7_2a/` (plan de
construction, étape X1 : « consigné dans `tests/reference/` »).

Empreintes dans `SHA256SUMS`.
