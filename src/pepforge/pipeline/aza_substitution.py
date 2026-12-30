"""Substitution d'un résidu aza-β³ déclarée dans la configuration (étape 11B, M11B.1).

La substitution n'est **pas** un greffage sur une structure déjà construite : c'est un
paramètre de construction, lu dans `BuildSpec`, qui change le peptide à préparer (correction de
fond de Firas, 28 décembre 2026). Elle est appliquée **avant la protonation**, et pas plus
tard : retirer un Asp d'`Ac-RGDS-NH2` change la charge nette du peptide, et c'est le module 2
qui la recalcule. Une substitution appliquée après lui laisserait la charge de l'ancien résidu.

Ce module est dans `pipeline` parce qu'il est le seul endroit qui réunit les trois sources :
la configuration (`config`), la lecture du template (`io`, où RDKit est confiné) et le modèle de
peptide (`core`). `build` ne peut importer ni `io` ni `config` (matrice de dépendances).
"""

from __future__ import annotations

import re

from pepforge.build.aza import TORSION_NAMES, AzaResidue, three_torsions
from pepforge.config import BuildSpec
from pepforge.core.peptide import Peptide, Residue
from pepforge.exceptions import ConfigurationError
from pepforge.io.aza_templates import aza_template
from pepforge.report.journal import Journal

KEY = "aza_substitutions"
"""Nom de la clé de configuration, cité tel quel dans chaque refus."""

LABEL = re.compile(r"(?P<code>[A-Za-z][A-Za-z0-9_]*?)(?P<position>[0-9]+)")
"""Étiquette `<CODE><position>` du résidu **remplacé** (`GLY2`), comme `proline_puckers`."""


def parse_label(label: str, key: str) -> tuple[str, int]:
    """Code et position lus dans une étiquette ; forme invalide : refus nommé."""
    match = LABEL.fullmatch(label)
    if match is None:
        raise ConfigurationError(
            f"`build.{key}` : étiquette {label!r} invalide ; attendue sous la forme "
            "`<CODE><position>` du résidu remplacé, par exemple `GLY2`"
        )
    return match.group("code").upper(), int(match.group("position"))


def declared_aza_residues(spec: BuildSpec) -> tuple[AzaResidue, ...]:
    """Résidus aza-β³ déclarés, dans l'ordre des positions, templates lus et vérifiés.

    Rien n'est complété : une substitution dont les torsions ou l'invertomère manquent est
    refusée par `ConfigurationError` qui **nomme le résidu**, comme un pucker de proline absent.
    """
    out: list[AzaResidue] = []
    for label, code in sorted(
        spec.aza_substitutions.items(), key=lambda item: parse_label(item[0], KEY)[1]
    ):
        _, position = parse_label(label, KEY)
        template = aza_template(code)
        torsions = spec.aza_torsions.get(label)
        if torsions is None:
            raise ConfigurationError(
                f"`build.aza_torsions` : les trois torsions du squelette aza de {label} "
                f"(remplacé par {code}) ne sont pas déclarées ; aucune valeur d'équilibre n'est "
                "publiée dans une source lue, et aucune n'est choisie par défaut"
            )
        invertomer = spec.aza_invertomers.get(label)
        if template.side_chain_root is None:
            if invertomer is not None:
                raise ConfigurationError(
                    f"`build.aza_invertomers` : invertomère déclaré pour {label} ({code}), dont "
                    "l'azote substitué ne porte aucune chaîne latérale ; décision sans objet"
                )
            # Sans chaîne latérale, l'azote n'a pas deux positions à départager : la valeur
            # inscrite ne sert qu'à la forme du journal.
            invertomer = "positive"
        elif invertomer is None:
            raise ConfigurationError(
                f"`build.aza_invertomers` : invertomère de l'azote substitué de {label} "
                f"(remplacé par {code}) non déclaré ; l'azote NX est pyramidal et sa chaîne "
                "latérale a deux positions, images l'une de l'autre par le plan N–NX–CA. Le "
                "choix se déclare, comme le pucker d'une proline, et ne se déduit jamais"
            )
        out.append(
            AzaResidue(
                position=position,
                template=template.template,
                side_chain_root=template.side_chain_root,
                torsions=three_torsions(label, torsions),
                invertomer=invertomer,
                source=template.source,
                accepted_from_library=template.reading.accepted_from_library,
                decided_by_pepforge=template.reading.decided_by_pepforge,
                perceptions=template.reading.perceptions,
            )
        )
    return tuple(out)


def substitute_aza_residues(peptide: Peptide, spec: BuildSpec, journal: Journal) -> Peptide:
    """Applique les substitutions déclarées au peptide lu, avant la protonation.

    L'étiquette porte le code du résidu **remplacé** : il est vérifié contre la séquence, pour
    qu'un décalage de position soit refusé au lieu de substituer un autre résidu.
    """
    if not spec.aza_substitutions:
        return peptide
    out = peptide
    by_position: dict[int, str] = {}
    for key in spec.aza_substitutions:
        position = parse_label(key, KEY)[1]
        earlier = by_position.get(position)
        if earlier is not None:
            # Deux étiquettes pour une position : la seconde écrasait la première en silence,
            # et le doublon n'était relevé que plus loin, par un autre message (revue n° 36).
            raise ConfigurationError(
                f"build.{KEY} : les étiquettes {earlier!r} et {key!r} nomment toutes deux la "
                f"position {position} ; une position ne porte qu'une substitution"
            )
        by_position[position] = key
    for residue in declared_aza_residues(spec):
        label = by_position[residue.position]
        declared_code, position = parse_label(label, KEY)
        if not 1 <= position <= len(peptide.residues):
            raise ConfigurationError(
                f"`build.aza_substitutions` : position {position} hors du peptide "
                f"(positions valides de 1 à {len(peptide.residues)})"
            )
        replaced = peptide.residues[position - 1]
        if replaced.code != declared_code:
            raise ConfigurationError(
                f"`build.aza_substitutions` : l'étiquette {label} nomme {declared_code} en "
                f"position {position}, où la séquence porte {replaced.code} ; la substitution "
                "n'est pas appliquée à un autre résidu que celui qui est déclaré"
            )
        out = out.mutate(position, Residue(code=residue.code, standard=False))
        journal.record(
            "substitute_residue",
            "résidu remplacé par un résidu aza-β³ déclaré dans la configuration, avant la "
            "protonation : la charge nette est recalculée par le module 2 sur le peptide "
            "substitué",
            position=position,
            replaced=f"{replaced.code}{position}",
            code=residue.code,
            label=residue.label,
            template_label=residue.template.label,
            net_charge_of_template=residue.template.net_charge,
            grafted_charge=residue.template.grafted_charge,
            # Les paramètres de l'opération, et non seulement son objet (règle de code 4 :
            # « quoi, pourquoi, avec quels paramètres »). Sans eux, un lecteur du journal ne
            # peut pas voir quelle conformation du résidu aza a été construite, alors que c'est
            # elle qui décide du verdict stérique (décision de Firas du 30 décembre 2026,
            # exigence 1). La configuration les porte déjà, donc la relance par le seul
            # fichier de configuration n'était pas en cause : c'est la lisibilité du journal.
            **{name: value for name, value in zip(TORSION_NAMES, residue.torsions, strict=True)},
            invertomer=residue.invertomer,
        )
    return out
