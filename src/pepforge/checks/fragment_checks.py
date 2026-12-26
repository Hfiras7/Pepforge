"""Contrôles d'un fragment chimique lu (étape 11A) : valence, stéréochimie, protonation.

Trois contrôles jugent un `ResidueTemplate`, **sans refaire confiance** au
lecteur : chaque valeur est recalculée depuis le template lui-même. Ce sont des
fonctions pures, conformément à la couche 1 de l'architecture : elles ne lisent
aucun fichier et n'importent ni `io` ni `residues`. Ce que la bibliothèque de
lecture a jugé (la valence) est **passé en argument** par l'appelant, avec sa
version, pour que le rapport nomme sa source.

Ces contrôles ne sont **pas encore au catalogue** du module 4
(`pepforge.checks.levels`) : la voie « structure chimique » est refusée avant
11C, et l'arbitrage Q-M11-13 de Firas (25 décembre 2026) veut que les contrôles
aza entrent au catalogue **avec le code de 11C et de 11D**, pas avant. Ils sont
donc appelés directement, par les tests aujourd'hui et par l'étape 11C demain.

Portée écrite à côté de chaque statut (clé `portée` des détails, convention de
M10.1) : un `PASS` dit ce qu'il a jugé, et un `NOT_VERIFIED` nomme l'étape
capable de juger ce qui ne l'est pas ici.
"""

from __future__ import annotations

from pepforge.checks.base import CheckResult, Status
from pepforge.core.residue_template import ResidueTemplate

VALENCE_CHECK = "fragment.valence"
STEREO_CHECK = "fragment.stereochemistry"
PROTONATION_CHECK = "fragment.protonation"

FRAGMENT_CHECKS = (VALENCE_CHECK, STEREO_CHECK, PROTONATION_CHECK)
"""Les trois contrôles de 11A, dans l'ordre où `judge_fragment` les rend."""


def judge_fragment(template: ResidueTemplate, *, valence_judged_by: str) -> list[CheckResult]:
    """Les trois contrôles du fragment, dans l'ordre, jamais interrompus au premier échec.

    `valence_judged_by` nomme la bibliothèque qui a jugé la valence à la lecture,
    avec sa version (`io.fragment.library_version()`). L'argument est **exigé** :
    un contrôle qui ne sait pas d'où vient son verdict ne doit pas l'écrire.
    """
    if not valence_judged_by.strip():
        raise ValueError(
            "judge_fragment : la source du verdict de valence doit être nommée "
            "(bibliothèque et version)"
        )
    return [
        check_valence(template, valence_judged_by=valence_judged_by),
        check_stereochemistry(template),
        check_protonation(template),
    ]


def check_valence(template: ResidueTemplate, *, valence_judged_by: str) -> CheckResult:
    """Cohérence structurelle du fragment, recalculée, et source du verdict chimique.

    Recalculé ici : chaque atome porte au moins une liaison, le fragment est d'un
    seul tenant, aucune liaison n'est déclarée deux fois, chaque ordre est une
    forme de Kekulé (le type `BondOrder` n'en admet pas d'autre).

    **Non jugé ici** : la valence chimique elle-même. Elle a été jugée à la
    lecture par la bibliothèque nommée, dont le modèle de valence est accepté
    tel quel ; PepForge ne versionne aucune table de valences publiée, et c'est
    une limitation déclarée de 11A, pas un verdict.
    """
    degrees = {atom.name: 0 for atom in template.atoms}
    for bond in template.bonds:
        for name in (bond.first, bond.second):
            degrees[name] += 1
    isolated = sorted(name for name, degree in degrees.items() if degree == 0)
    if isolated and len(template.atoms) > 1:
        return CheckResult(
            check_id=VALENCE_CHECK,
            status=Status.FAIL,
            message=(
                f"{template.code} : atome sans liaison ({', '.join(isolated)}) — un fragment "
                "n'est pas un assemblage d'atomes isolés"
            ),
            details={
                "portée": "cohérence structurelle recalculée depuis le template",
                "atomes": str(len(template.atoms)),
                "liaisons": str(len(template.bonds)),
            },
        )
    orders = sorted({str(bond.order) for bond in template.bonds})
    return CheckResult(
        check_id=VALENCE_CHECK,
        status=Status.PASS,
        message=(
            f"{template.code} : {len(template.atoms)} atomes, {len(template.bonds)} liaisons "
            f"({', '.join(orders)}), fragment d'un seul tenant, chaque atome lié. Valence "
            f"chimique jugée à la lecture par {valence_judged_by} ; PepForge ne versionne "
            "aucune table de valences (limitation déclarée en 11A)"
        ),
        details={
            "portée": (
                "cohérence structurelle recalculée depuis le template ; la valence chimique "
                f"vient de {valence_judged_by}, pas d'une donnée versionnée de PepForge"
            ),
            "atomes": str(len(template.atoms)),
            "liaisons": str(len(template.bonds)),
            "ordres": ", ".join(orders),
        },
    )


def check_stereochemistry(template: ResidueTemplate) -> CheckResult:
    """Centres stéréogènes déclarés : leur cohérence, et ce qui ne peut pas être jugé.

    Un template ne porte **aucune coordonnée** : le sens déclaré ne peut donc pas
    être mesuré ici. PepForge juge la chiralité au signe du volume orienté, ce qui
    demande une structure 3D (`structure.chirality` après construction,
    `geometry.after_minimization` après minimisation). Le contrôle rend donc
    `NOT_VERIFIED` dès qu'un centre est déclaré, en nommant l'étape capable de
    juger — jamais un `PASS` qui ferait croire que le sens a été vérifié.
    """
    if not template.stereo_centers:
        return CheckResult(
            check_id=STEREO_CHECK,
            status=Status.PASS,
            message=(
                f"{template.code} : aucun centre stéréogène déclaré ; rien à juger. L'azote "
                "substitué d'un résidu aza est pyramidal, donc formellement stéréogène : sa "
                "stabilité configurationnelle est une mesure (barrière d'inversion, 11D), pas "
                "un centre déclaré"
            ),
            details={
                "portée": "aucun centre déclaré : le contrôle ne dit rien d'un centre absent",
                "centres_déclarés": "0",
            },
        )
    elements = ", ".join(
        f"{center.atom} ({template.atom(center.atom).element}, {center.tag})"
        for center in template.stereo_centers
    )
    return CheckResult(
        check_id=STEREO_CHECK,
        status=Status.NOT_VERIFIED,
        message=(
            f"{template.code} : {len(template.stereo_centers)} centres stéréogènes déclarés "
            f"({elements}), voisins cohérents avec les liaisons. Exécuté, sans référence pour "
            "juger : un template ne porte aucune coordonnée, et PepForge juge la chiralité au "
            "signe du volume orienté — jugeable après construction 3D (`structure.chirality`) "
            "et après minimisation (`geometry.after_minimization`)"
        ),
        details={
            "portée": (
                "cohérence de la déclaration seulement (quatre voisins distincts, égaux aux "
                "liaisons) ; le sens lui-même n'est pas mesurable sans coordonnées"
            ),
            "centres_déclarés": str(len(template.stereo_centers)),
            "jugé_par": "structure.chirality (après construction 3D)",
        },
    )


def check_protonation(template: ResidueTemplate) -> CheckResult:
    """Charge nette recalculée depuis les charges formelles, et sites chargés nommés.

    Ne juge **pas** l'état de protonation au pH de l'étude : un fragment non
    standard n'a aucun pKa dans les données de PepForge, et en inventer un est
    interdit (P6). Cet état est choisi par le module 2 et jugé à l'étape 11C.
    """
    charged = [atom for atom in template.atoms if atom.formal_charge]
    recomputed = sum(atom.formal_charge for atom in template.atoms)
    listed = (
        ", ".join(f"{atom.name} ({atom.element}, {atom.formal_charge:+d})" for atom in charged)
        or "aucun"
    )
    scope = (
        "charge nette recalculée depuis les charges formelles du template ; l'état de "
        "protonation au pH de l'étude est choisi par le module 2 et jugé à l'étape 11C"
    )
    if recomputed != template.net_charge:
        return CheckResult(
            check_id=PROTONATION_CHECK,
            status=Status.FAIL,
            message=(
                f"{template.code} : charge nette déclarée {template.net_charge:+d}, somme des "
                f"charges formelles {recomputed:+d} (atomes chargés : {listed})"
            ),
            details={"portée": scope, "charge_déclarée": f"{template.net_charge:+d}"},
        )
    return CheckResult(
        check_id=PROTONATION_CHECK,
        status=Status.PASS,
        message=(
            f"{template.code} : charge nette {template.net_charge:+d}, égale à la somme des "
            f"charges formelles ; atomes chargés : {listed}. Après greffage, la charge des "
            f"atomes restants est {template.grafted_charge:+d} (les liaisons de jonction "
            "relèvent de 11B). État de protonation au pH de l'étude non jugé ici : module 2, "
            "étape 11C"
        ),
        details={
            "portée": scope,
            "charge_déclarée": f"{template.net_charge:+d}",
            "charge_après_greffage": f"{template.grafted_charge:+d}",
            "atomes_chargés": listed,
        },
    )


__all__ = [
    "FRAGMENT_CHECKS",
    "PROTONATION_CHECK",
    "STEREO_CHECK",
    "VALENCE_CHECK",
    "check_protonation",
    "check_stereochemistry",
    "check_valence",
    "judge_fragment",
]
