# A4.4 : lancement du workflow, écart de Python et intégrité (29 novembre 2026)

Le workflow a été lancé **une seule fois**, le 29 novembre 2026 à 22 h 14 UTC, sur le commit de fusion `d76584a` de `main` (run 46316641099). Les deux jobs ont réussi.

**Aucune comparaison n'a été faite.** Python 3.13.18 n'était pas disponible sous Windows, et la condition de Firas est de lui présenter cet écart avant toute comparaison.

## 1. Écart de Python (Windows seulement)

| | R (référence) | L (Linux, CI) | W (Windows, CI) |
|---|---|---|---|
| Python | 3.13.18 | **3.13.18** | **3.13.17** (écart) |
| pytest | 9.1.1 | 9.1.1 | 9.1.1 |
| gemmi | 0.7.5 | 0.7.5 | 0.7.5 |
| PyYAML | 6.0.3 | 6.0.3 | 6.0.3 |

Message de `setup-python` sous Windows, tiré du journal : « The version '3.13.18' with architecture 'x64' was not found for Windows 2025 ». Le second `setup-python` a alors installé CPython 3.13.17, et le résumé du job porte la ligne « ÉCART : Python 3.13.18 indisponible sur ce runner, version installée : Python 3.13.17 ».

Aucun job n'a échoué à l'installation : la roue gemmi 0.7.5 existe sous Windows. La référence non mutée a réussi des deux côtés, puisque la campagne s'est déroulée en entier.

## 2. Paquets installés (en attendant le `pip freeze` de A4.4b)

Ligne « Successfully installed » de chaque journal, la même des deux côtés, à une différence près : `colorama-0.4.6` est en plus sous Windows. C'est une dépendance de pytest propre à Windows.

`PyYAML-6.0.3 ast-serialize-0.13.1 coverage-7.18.0 gemmi-0.7.5 iniconfig-2.3.1 librt-0.17.0 mypy-2.4.1 mypy_extensions-1.2.0 packaging-26.4 pathspec-1.1.1 pepforge-0.1.0 pluggy-1.7.0 pygments-2.21.0 pytest-9.1.1 pytest-cov-7.1.0 ruff-0.17.6 types-pyyaml-6.0.12.20261122 typing_extensions-4.16.0`

## 3. Mode de rapatriement : le journal, pas l'artifact

- Les deux artifacts existent : 9 310 et 9 336 octets.
- Leur téléchargement est **refusé** : le lien de téléchargement mène à un stockage de blobs Azure, et ce conteneur n'a pas le droit de l'atteindre (erreur 403 du proxy).
- Le journal complet de chaque job a donc été lu par l'outil GitHub. Le YAML a été extrait entre les marqueurs `=== DÉBUT` et `=== FIN`, et les horodatages de ligne ont été retirés.

| Fichier | SHA-256 annoncée dans le journal | SHA-256 du fichier extrait |
|---|---|---|
| `etape_a_mutations_linux_ci.yaml` | `11e752bb43af80c4e9fde8166520474b30891663044b630504b3abde4bd54fd0` | identique |
| `etape_a_mutations_windows.yaml` | `4a821398be392436ea158dbc4d2a251199b01a2b15ea8018973d8693ddbbcfee` | identique |

Les deux journaux complets (`journal-linux.txt`, `journal-windows.txt`) sont dans le dossier du projet `etape-a/a4/a4.4/lancement/`, hors du dépôt.

## 4. Intégrité après, vérifiée depuis le journal (remarque 3)

| | HEAD | Empreinte de `src/` avant | après | `git status` après |
|---|---|---|---|---|
| L | `d76584a` | `174202ab…c6a194` | identique | seul le nouveau fichier de résultats (`??`) |
| W | `d76584a` | `c5497c7b…6f9e0c` | identique | seul le nouveau fichier de résultats (`??`) |

- Sous Linux, l'empreinte est **la même que celle de R** (`174202ab…`).
- **Sous Windows, elle diffère de R.** La cause est établie, pas supposée.
  - Le checkout de GitHub sous Windows convertit les fins de ligne en CRLF : `.gitattributes` n'exclut que `tests/data/**`.
  - En extrayant localement `src/` de `d76584a` avec `core.autocrlf=true`, `tree_digest` donne exactement `c5497c7ba79fbb058a047735b829e382c39b9f893cb314fa6b5279317c6f9e0c`.
  - Le code exécuté sous Windows est donc celui de `d76584a`, en CRLF. Aucun fichier n'a été modifié.
- Avant contre après, sur chaque système : identiques, et l'exécuteur lève `IntegrityError` dans le cas contraire.

## 5. Ce que j'ai vu sans comparer

- La dernière ligne de la console des deux jobs : « 108/108 exécutés (3 équivalents non exécutés) ».
- Les durées :

  | Campagne | Durée | Estimation |
  |---|---|---|
  | R (Linux local) | 80,1 s | |
  | L (Linux, CI) | 116,6 s | |
  | W (Windows, CI) | 113,5 s | 3 à 35 min |

La comparaison défaut par défaut (`--compare`, R contre L puis L contre W) n'a **pas** été lancée.

## 6. Condition 1 (faite, indépendante de l'écart)

Voir `verification-condition-1.txt`.
- **(a)** Le diff entre `12960a6` et `d76584a` est vide pour `src/`, `validation/data/` et `tests/`, hors des deux fichiers de l'exécuteur.
- **(b)** `test_etape_a_mutations.py` gagne 17 fonctions de test, par 228 lignes ajoutées et aucune retirée. `test_etape_a_mutation_catalogue.py` est inchangé.
  - Le catalogue et le sous-ensemble sont identiques.
  - Les 76 tests désignés sont dans trois fichiers couverts par (a), et aucun n'est dans les fichiers de l'exécuteur.

## 7. Étape `pip freeze` (ajoutée en A4.4b)

- **Origine** : remarque 2 de Firas. L'étape « Versions installées » du workflow écrit maintenant `pip freeze` dans le journal du job et dans l'artifact (`pip-freeze.txt`).
- **Elle n'a jamais tourné en CI.** Le run 46316641099 est antérieur à cette étape, et Firas a décidé de ne pas relancer le workflow : les résultats commis restent ceux de ce run.
- **Pour ce run**, la liste des paquets installés est la ligne « Successfully installed » de chaque journal (section 2).
- **Mise en service** : l'étape s'appliquera au prochain lancement du workflow.
- **Vérification** : un test statique du YAML du workflow (`test_the_dispatch_workflow_is_manual_read_only_and_pinned_to_the_reference`) vérifie sa présence et le chemin dans l'artifact. Aucun lancement n'a été fait pour la tester.
