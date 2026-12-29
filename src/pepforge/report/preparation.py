"""Rapport d'une préparation : `rapport.yaml` et `rapport.md` (étape 10, Q-M10.0-5 (a)).

Deux fichiers, le même contenu :

- `rapport.yaml` porte tout, relisible par la machine, **configuration rejouable comprise** :
  la règle 8 du projet veut qu'une préparation se relance à partir du seul fichier produit par
  le rapport, et l'interface de l'étape 16 lira ce même YAML ;
- `rapport.md` est la même chose en lecture humaine, section par section.

Le module ne juge rien et ne calcule rien : il écrit les sections que l'enchaînement lui donne
(`pepforge.pipeline.preparation`). C'est voulu — `report` ne dépend pas de `pipeline` (matrice
de dépendances, `tests/test_architecture.py`), donc aucun contrôle ne peut être rendu ici.

Le rapport est réécrit après **chaque** étape : à un échec, le fichier sur le disque est le
rapport partiel, avec la dernière étape terminée et la cause de l'arrêt (Q-M10-5 (a)).
"""

from __future__ import annotations

import contextlib
import os
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.exceptions import ConfigurationError, ReferenceDataError

REPORT_YAML = "rapport.yaml"
REPORT_MARKDOWN = "rapport.md"
REPORT_FILES: tuple[str, ...] = (REPORT_YAML, REPORT_MARKDOWN)
"""Fichiers du rapport, exclus de l'inventaire : un fichier ne porte pas sa propre empreinte."""

EXCLUDED_FILE = Path(__file__).with_name("data") / "excluded_elements.yaml"
"""Table versionnée des éléments exclus de la comparaison de deux passages (Q-M10-4 (a))."""

CONFIG_KEY = "1_configuration"
"""Section qui porte la configuration rejouable ; `pepforge prepare` la relit telle quelle."""

EXCLUDED_KEY = "éléments_exclus_de_la_comparaison"

SECTION_TITLES: dict[str, str] = {
    "1_configuration": "Configuration complète (rejouable telle quelle)",
    "2_voie_et_objectif": "Voie d'entrée et objectif",
    "3_journal": "Journal des opérations",
    "4_contrôles_par_étape": "Résultats de tous les contrôles, par étape",
    "5_audit_et_niveaux": "Audit et verdict par niveau",
    "6_outils_et_matériel": "Versions des outils et matériel",
    "7_solvatation": "Solvatation",
    "11_substitution_aza": "Substitution aza-β³ (étape 11B)",
    "8_contrôles_de_dernier_recours": "Contrôles de dernier recours",
    "9_à_vérifier_à_la_main": "Points à vérifier à la main",
    "10_fichiers_produits": "Fichiers produits",
    "notes_obligatoires": "Notes obligatoires et décisions sans source",
    EXCLUDED_KEY: "Éléments exclus de la comparaison de deux passages",
    "échec": "Échec : la préparation s'est arrêtée",
    "dernière_étape_terminée": "Dernière étape terminée",
}
"""Les dix sections de la table attendue de M10.0, plus la section 11 de l'étape 11B (écrite
seulement quand une substitution aza-β³ est déclarée), les notes et l'échec éventuel.

La section 11 est rangée ici, après la solvatation, et non à la fin : sans son titre, `_ordered`
l'aurait écrite après l'échec et la dernière étape terminée, sous sa clé brute en guise de titre
(revue de code n° 34 de M11B.1).
"""

_PREAMBLE = (
    "Rapport écrit par PepForge. Les sections suivent la table attendue de M10.0 "
    "(étape 10). Le YAML du même dossier (`rapport.yaml`) porte le même contenu et "
    "la configuration rejouable."
)


@cache
def load_excluded_elements() -> dict[str, Any]:
    """Table versionnée des éléments exclus de la comparaison, relue telle quelle.

    Le rapport la porte pour que personne n'ait à la retrouver : ce sont les seules différences
    relevées entre deux passages d'une même préparation, et aucune n'est une valeur scientifique
    (M10.0 puis M10.1, deux passages réels par cas).
    """
    data = yaml.safe_load(EXCLUDED_FILE.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or "families" not in data:
        raise ReferenceDataError(f"{EXCLUDED_FILE} : table des éléments exclus illisible")
    return data


def write_report(sections: dict[str, Any], directory: Path) -> dict[str, Path]:
    """Écrit `rapport.yaml` et `rapport.md` dans `directory` ; retourne les deux chemins.

    Les sections sont écrites dans l'ordre de `SECTION_TITLES`, puis toute section supplémentaire
    dans son ordre d'arrivée : une section inconnue du titre est écrite quand même, jamais
    perdue.
    """
    directory.mkdir(parents=True, exist_ok=True)
    ordered = _ordered({**sections, EXCLUDED_KEY: load_excluded_elements()})
    yaml_path = directory / REPORT_YAML
    md_path = directory / REPORT_MARKDOWN
    _replace_together(
        {
            yaml_path: yaml.safe_dump(ordered, allow_unicode=True, sort_keys=False, width=1000),
            md_path: _markdown(ordered),
        }
    )
    return {"yaml": yaml_path, "markdown": md_path}


PARTIAL_SUFFIX = ".partiel"
"""Fichier écrit à côté du rapport, puis substitué à lui (revue de code n° 7 de M10.1)."""


def _replace_together(texts: dict[Path, str]) -> None:
    """Écrit chaque fichier entier à côté, puis les substitue aux anciens.

    Revue de code n° 7 de M10.1 : une écriture interrompue (disque plein) tronquait
    `rapport.yaml`. Les deux textes sont rendus puis écrits en entier dans des fichiers
    `.partiel` avant qu'aucun rapport ne soit remplacé ; un échec d'écriture laisse le rapport
    précédent intact, les deux fichiers ensemble. Revue n° 8 : un remplacement qui échoue
    (fichier verrouillé sous Windows) est relevé tel quel ; le YAML peut alors être déjà neuf
    et le Markdown, son rendu, l'ancien (limitation). Les fichiers `.partiel` sont retirés ;
    revue n° 9 : un retrait qui échoue (fichier tenu par un antivirus) ne remplace jamais
    l'erreur d'origine ni n'arrête le retrait des autres, et un `.partiel` resté n'est jamais
    compté comme fichier produit (section 10).
    """
    partial = {path: path.with_name(path.name + PARTIAL_SUFFIX) for path in texts}
    try:
        for path, text in texts.items():
            partial[path].write_text(text, encoding="utf-8")
        for path, temporary in partial.items():
            os.replace(temporary, path)
    finally:
        for temporary in partial.values():
            with contextlib.suppress(OSError):
                temporary.unlink(missing_ok=True)


def read_config_section(path: Path) -> dict[str, Any]:
    """Configuration rejouable lue dans un rapport (`rapport.yaml`), pour relancer la préparation.

    Accepte aussi un fichier de configuration ordinaire : si la section du rapport n'y est pas,
    le document entier **est** la configuration. Un fichier illisible, un contenu qui n'est pas
    de l'UTF-8 (un YAML enregistré en Latin-1 ou en ANSI de Windows, par exemple), un YAML mal
    formé, un document qui n'est pas un dictionnaire, ou dont la section de configuration n'en
    est pas un, est refusé par `ConfigurationError` qui nomme le fichier, sans être deviné ni
    relu dans un autre encodage.
    """
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except OSError as error:
        raise ConfigurationError(
            f"{path} : fichier illisible ({error.strerror or error})"
        ) from error
    except UnicodeDecodeError as error:
        # Revue de code n° 3 de M10.1 : `UnicodeDecodeError` est une `ValueError`, pas une
        # `OSError`, et traversait la CLI sous forme de trace.
        raise ConfigurationError(
            f"{path} : fichier illisible, contenu non UTF-8 (octet {error.start} : "
            f"{error.reason}) ; la configuration s'enregistre en UTF-8"
        ) from error
    except yaml.YAMLError as error:
        raise ConfigurationError(f"{path} : YAML illisible ({error})") from error
    if not isinstance(data, dict):
        raise ConfigurationError(f"{path} ne contient pas un dictionnaire YAML")
    if CONFIG_KEY not in data:
        return data
    config = data[CONFIG_KEY]
    if not isinstance(config, dict):
        raise ConfigurationError(f"{path} : la section `{CONFIG_KEY}` n'est pas un dictionnaire")
    return config


def _ordered(sections: dict[str, Any]) -> dict[str, Any]:
    known = [key for key in SECTION_TITLES if key in sections]
    extra = [key for key in sections if key not in SECTION_TITLES]
    return {key: sections[key] for key in (*known, *extra)}


def _markdown(sections: dict[str, Any]) -> str:
    lines = ["# Rapport de préparation PepForge", "", _PREAMBLE, ""]
    for key, value in sections.items():
        lines.append(f"## {SECTION_TITLES.get(key, key)}")
        lines.append("")
        lines.extend(_render(value, 0))
        lines.append("")
    return "\n".join(lines) + "\n"


def _render(value: Any, depth: int) -> list[str]:
    """Rend une valeur en Markdown : listes à puces et paires clé-valeur, sans rien résumer."""
    pad = "  " * depth
    if isinstance(value, dict):
        lines: list[str] = []
        for key, item in value.items():
            if isinstance(item, dict | list) and item:
                lines.append(f"{pad}- **{key}** :")
                lines.extend(_render(item, depth + 1))
            else:
                lines.append(f"{pad}- **{key}** : {_scalar(item)}")
        return lines
    if isinstance(value, list):
        lines = []
        for item in value:
            if isinstance(item, dict | list) and item:
                lines.append(f"{pad}-")
                lines.extend(_render(item, depth + 1))
            else:
                lines.append(f"{pad}- {_scalar(item)}")
        return lines
    return [f"{pad}{_scalar(value)}"]


def _scalar(value: Any) -> str:
    if value is None:
        return "aucun"
    if isinstance(value, bool):
        return "oui" if value else "non"
    if isinstance(value, list | dict) and not value:
        return "aucun"
    return str(value)
