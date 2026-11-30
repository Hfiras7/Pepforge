# Étape A4.4 : comparaison des campagnes R, L et W

Campagnes comparées, toutes sur un catalogue et des tests identiques (condition 1 de Firas, vérifiée le 29 novembre 2026) :

| | Système | Commit | Python | Fichier |
|---|---|---|---|---|
| R | Linux (local) | `12960a6` | 3.13.18 | `etape_a_mutations.yaml` |
| L | Linux (CI, run 46316641099) | `d76584a` | 3.13.18 | `etape_a_mutations_linux_ci.yaml` |
| W | Windows (CI, run 46316641099) | `d76584a` | 3.13.17 (écart accepté par Firas le 29 novembre 2026, 22 h 50 UTC) | `etape_a_mutations_windows.yaml` |

- **L et W, rapatriement** : faute d'accès à l'artifact (refusé par le proxy du conteneur), L et W ont été extraits du journal de leur job. Chaque SHA-256 est vérifiée contre celle que le job a écrite :
  - L : `11e752bb43af80c4e9fde8166520474b30891663044b630504b3abde4bd54fd0` ;
  - W : `4a821398be392436ea158dbc4d2a251199b01a2b15ea8018973d8693ddbbcfee`.
- **Sorties ci-dessous** : elles sont reproduites telles quelles, avec la commande et le code de sortie. Les comparaisons ont été faites le 29 novembre 2026 avec l'exécuteur de `d76584a`, sur les fichiers extraits dans le répertoire de travail. Rejouées avec l'exécuteur de A4.4b, qui corrige la barre oblique inverse, sur les fichiers de ce répertoire, elles donnent des sorties identiques.

## R contre L

```
$ python validation/etape_a_mutations.py --compare validation/results/etape_a_mutations.yaml /mnt/project-files/etape-a/a4/a4.4/lancement/etape_a_mutations_linux_ci.yaml
commit         12960a6c8510a0b41843395b1ea74c890bd8824e     | d76584adc5db6b50ad08b27d6ccd66493cfb3530
platform       linux                                        | linux
platform_detail Linux-6.18.44-fc-v880-x86_64-with-glibc2.39  | Linux-7.0.0-1020-azure-x86_64-with-glibc2.43
durée totale   80.1                                         | 116.6
111 défauts comparés : 0 écarts bloquants, 0 écarts à présenter
```

Code de sortie : 0 (aucun écart).

## L contre W

```
$ python validation/etape_a_mutations.py --compare /mnt/project-files/etape-a/a4/a4.4/lancement/etape_a_mutations_linux_ci.yaml /mnt/project-files/etape-a/a4/a4.4/lancement/etape_a_mutations_windows.yaml
commit         d76584adc5db6b50ad08b27d6ccd66493cfb3530     | d76584adc5db6b50ad08b27d6ccd66493cfb3530
platform       linux                                        | win32
platform_detail Linux-7.0.0-1020-azure-x86_64-with-glibc2.43 | Windows-2025Server-10.0.26100-SP0
durée totale   116.6                                        | 113.5
(en-tête)    version python    à présenter 3.13.18 | 3.13.17
111 défauts comparés : 0 écarts bloquants, 1 écarts à présenter
```

Code de sortie : 3 (un seul écart à présenter : la version de Python, déjà acceptée par Firas).

## Synthèse R/L/W

Le tableau donne, pour chaque famille, les défauts `killed`, puis `equivalent`, puis les autres issues :

```
Synthèse par famille et par système (killed / equivalent / autres)
famille                 R                 L                 W
EQ              0 / 3 / 0         0 / 3 / 0         0 / 3 / 0
F1             14 / 0 / 0        14 / 0 / 0        14 / 0 / 0
F2             35 / 0 / 0        35 / 0 / 0        35 / 0 / 0
F3             20 / 0 / 0        20 / 0 / 0        20 / 0 / 0
F4             15 / 0 / 0        15 / 0 / 0        15 / 0 / 0
F5             23 / 0 / 0        23 / 0 / 0        23 / 0 / 0
F6              1 / 0 / 0         1 / 0 / 0         1 / 0 / 0
Total         108 / 3 / 0       108 / 3 / 0       108 / 3 / 0

Durées
R : linux, Python 3.13.18, total 80.1 s ; défaut tué 0.66 s en moyenne, au plus 1.06 s ; gardes nommées ['F2-28'] ; traversées tierces []
L : linux, Python 3.13.18, total 116.6 s ; défaut tué 0.93 s en moyenne, au plus 1.34 s ; gardes nommées ['F2-28'] ; traversées tierces []
W : win32, Python 3.13.17, total 113.5 s ; défaut tué 0.94 s en moyenne, au plus 2.30 s ; gardes nommées ['F2-28'] ; traversées tierces []
```
