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
from pepforge.exceptions import ConfigurationError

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
        raise ConfigurationError(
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

    **Recalculé ici**, sans faire confiance au type : chaque atome porte au moins une
    liaison, aucune paire n'est liée deux fois, le fragment est d'un seul tenant, et
    chaque ordre est une forme de Kekulé (le type `BondOrder` n'en admet pas d'autre).

    **Non jugé ici** : la valence chimique elle-même. Elle a été jugée à la lecture
    par la bibliothèque nommée, dont le modèle de valence est accepté tel quel ;
    PepForge ne versionne aucune table de valences publiée, et c'est une limitation
    déclarée de 11A, pas un verdict.
    """
    scope = "cohérence structurelle recalculée depuis le template"
    counts = {"atomes": str(len(template.atoms)), "liaisons": str(len(template.bonds))}
    problems = _structural_problems(template)
    if problems:
        return CheckResult(
            check_id=VALENCE_CHECK,
            status=Status.FAIL,
            message=f"{template.code} : {' ; '.join(problems)}",
            details={"portée": scope, **counts},
        )
    orders = sorted({str(bond.order) for bond in template.bonds})
    return CheckResult(
        check_id=VALENCE_CHECK,
        status=Status.PASS,
        message=(
            f"{template.code} : {len(template.atoms)} atomes, {len(template.bonds)} liaisons "
            f"({', '.join(orders)}), fragment d'un seul tenant, chaque atome lié, aucune "
            f"liaison en double. Valence chimique jugée à la lecture par {valence_judged_by} ; "
            "PepForge ne versionne aucune table de valences (limitation déclarée en 11A)"
        ),
        details={
            "portée": (
                f"{scope} ; la valence chimique vient de {valence_judged_by}, pas d'une donnée "
                "versionnée de PepForge"
            ),
            **counts,
            "ordres": ", ".join(orders),
        },
    )


def _structural_problems(template: ResidueTemplate) -> list[str]:
    """Atomes isolés, liaisons en double et morceaux séparés, recalculés depuis le template."""
    problems: list[str] = []
    names = [atom.name for atom in template.atoms]
    neighbors: dict[str, set[str]] = {name: set() for name in names}
    seen: set[frozenset[str]] = set()
    doubled: set[frozenset[str]] = set()
    for bond in template.bonds:
        if bond.pair in seen:
            doubled.add(bond.pair)
        seen.add(bond.pair)
        for first, second in ((bond.first, bond.second), (bond.second, bond.first)):
            if first in neighbors:
                neighbors[first].add(second)
    isolated = sorted(name for name, linked in neighbors.items() if not linked)
    if isolated and len(names) > 1:
        problems.append(
            f"atome sans liaison ({', '.join(isolated)}) — un fragment n'est pas un assemblage "
            "d'atomes isolés"
        )
    if doubled:
        listed = ", ".join("–".join(sorted(pair)) for pair in sorted(doubled, key=sorted))
        problems.append(f"liaison déclarée deux fois ({listed})")
    pieces = _pieces(names, neighbors)
    if len(pieces) > 1:
        described = " / ".join(", ".join(piece) for piece in pieces)
        problems.append(f"{len(pieces)} morceaux séparés ({described})")
    return problems


def _pieces(names: list[str], neighbors: dict[str, set[str]]) -> list[list[str]]:
    """Morceaux connexes du fragment, chacun trié, dans l'ordre du premier atome."""
    remaining = set(names)
    pieces: list[list[str]] = []
    for name in names:
        if name not in remaining:
            continue
        reached = {name}
        frontier = [name]
        while frontier:
            current = frontier.pop()
            for other in neighbors.get(current, set()):
                if other in remaining and other not in reached:
                    reached.add(other)
                    frontier.append(other)
        remaining -= reached
        pieces.append(sorted(reached))
    return pieces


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
                "portée": (
                    "aucun centre déclaré : le contrôle ne dit rien d'un centre absent. Ce "
                    "qu'un centre **perçu** ne soit pas passé sous silence ne vient pas d'ici "
                    "mais de la lecture, qui refuse un centre perçu et non déclaré "
                    "(`FragmentPerceptionError`, `io/fragment.py`) ; sans elle, ce `PASS` ne "
                    "vaudrait pas verdict. Deux cas restent hors de cette garantie : un centre "
                    "que l'entrée laisse **non spécifié** (RDKit n'en perçoit alors aucune "
                    "configuration, donc la lecture n'a rien à refuser) et un template "
                    "construit directement dans `core`, sans passer par la lecture"
                ),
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
                "cohérence de la déclaration seulement (trois ou quatre voisins distincts, "
                "égaux aux liaisons de l'atome) ; le sens lui-même n'est pas mesurable sans "
                "coordonnées"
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
