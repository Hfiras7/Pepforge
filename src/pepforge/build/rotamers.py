"""Rotamères des chaînes latérales construites (étape 5R, M5R.1).

Décisions de Firas (7 et 8 décembre 2026, Q-M5R-1 à 10, Q-M5R.0-1 à 8) :

- bibliothèque Top8000 (Hintze et al. 2016), valeurs centrales telles que publiées (colonne
  `chiN_mean`, degrés entiers) : aucune valeur de χ n'est ajustée, aucun repli sur le CCD,
  aucune tolérance ajoutée (Q-M5R.0-5) ;
- seuls les χ changent : rotation rigide autour de la liaison centrale de chaque χ, longueurs
  et angles du CCD idéal inchangés (Q-M5R-3) ;
- trois formes, **aucune par défaut** (Q-M5R-4), argument obligatoire du constructeur comme
  `proline_puckers` (Q-M5R.0-2) : `declared` (rotamère nommé par résidu), `rule` (résidus de
  N vers C, rotamères par effectif décroissant ; le premier qui passe la garde inter-résidus
  étendue aux H puis aucun chevauchement sérieux est retenu), `ccd_ideal` (χ du CCD idéal,
  résultats de l'étape 5) ;
- pendant le choix d'un résidu, ses atomes déplacés sont jugés contre son propre résidu, les
  résidus déjà posés, et, parmi les résidus suivants, le squelette, les groupes terminaux, tous
  les atomes des résidus sans rotamère et le CB (3e atome de χ1, sur l'axe) des résidus à
  rotamère, dont les autres atomes de chaîne latérale ne sont pas encore choisis (Q-M5R.0-3,
  Q-M5R.1-1, arbitrage du 8 décembre 2026) ;
- aucun rotamère ne passe : refus nommé `no_rotamer_without_overlap`, qui nomme le résidu et,
  pour chaque rotamère essayé, sa première paire de garde ou de chevauchement ;
- groupes OH, SH et NH3+ au dièdre du CCD (Word 1999b non déposé, Q-M5R.0-1), méthyles
  décalés (déjà décalés dans le CCD idéal ; Word 1999a p. 1726) : limitation nommée.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType

from pepforge.exceptions import ConfigurationError
from pepforge.residues.rotamers import Rotamer, RotamerLibrary

Vec = tuple[float, float, float]

DECLARED = "declared"
RULE = "rule"
CCD_IDEAL = "ccd_ideal"
KINDS = (DECLARED, RULE, CCD_IDEAL)

NO_ROTAMER_REFUSAL = "no_rotamer_without_overlap"

ROTATABLE_GROUPS_LIMITATION = (
    "groupes OH, SH et NH3+ au dièdre du CCD idéal, sans optimisation (Word et al. 1999b non "
    "déposé, décision de Firas Q-M5R.0-1 du 8 décembre 2026 ; règle à cadrer après dépôt) ; "
    "méthyles décalés, comme reduce (Word et al. 1999a p. 1726 ; Williams et al. 2018, "
    "manuscrit p. 10)"
)
ROTAMER_LIMITATION = (
    "rotamères Top8000 (Hintze et al. 2016), valeurs centrales publiées au degré entier, sans "
    "ajustement ; bibliothèque indépendante du squelette, destinée par ses auteurs à la "
    "validation (Q-M5R-2)"
)


@dataclass(frozen=True)
class RotamerPolicy:
    """Politique de rotamères, obligatoire et sans défaut (Q-M5R-4, Q-M5R.0-2).

    Construire par `declared`, `rule` ou `ccd_ideal` ; `declared` porte un rotamère Top8000
    par étiquette `<CODE><position>` (`{"LYS1": "mttt"}`), comme `proline_puckers`.
    """

    kind: str
    declared: Mapping[str, str] = field(default_factory=lambda: MappingProxyType({}))

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ConfigurationError(
                f"politique de rotamères {self.kind!r} inconnue : à nommer parmi "
                + ", ".join(KINDS)
            )
        if self.kind != DECLARED and self.declared:
            raise ConfigurationError(
                f"politique de rotamères {self.kind!r} : aucun rotamère ne se déclare hors de "
                "la forme declared"
            )

    @classmethod
    def declared_rotamers(cls, rotamers: Mapping[str, str]) -> RotamerPolicy:
        return cls(DECLARED, MappingProxyType(dict(rotamers)))

    @classmethod
    def rule(cls) -> RotamerPolicy:
        return cls(RULE)

    @classmethod
    def ccd_ideal(cls) -> RotamerPolicy:
        return cls(CCD_IDEAL)

    def describe(self) -> str:
        if self.kind == DECLARED:
            return "déclarée (" + ", ".join(f"{k} {v}" for k, v in self.declared.items()) + ")"
        if self.kind == RULE:
            return "règle (N vers C, effectif décroissant, garde avec H puis chevauchements)"
        return "ccd_ideal (χ du CCD idéal, sans rotamère)"


@dataclass(frozen=True)
class RotamerChoice:
    """Rotamère posé sur un résidu, et ceux écartés avant lui (forme `rule`)."""

    label: str
    rotamer: Rotamer
    rejected: tuple[str, ...] = ()

    def as_dict(self) -> dict[str, object]:
        return {
            "residue": self.label,
            "rotamer": self.rotamer.name,
            "count": self.rotamer.count,
            "frequency_percent": self.rotamer.frequency_percent,
            "chi": list(self.rotamer.chi),
            "rejected_before": list(self.rejected),
        }


def dihedral(p0: Vec, p1: Vec, p2: Vec, p3: Vec) -> float:
    """Dièdre p0–p1–p2–p3 en degrés (convention IUPAC, ]−180, 180])."""
    b0 = (p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2])
    b1 = (p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2])
    b2 = (p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2])
    n1 = math.sqrt(b1[0] ** 2 + b1[1] ** 2 + b1[2] ** 2)
    u = (b1[0] / n1, b1[1] / n1, b1[2] / n1)
    d0 = b0[0] * u[0] + b0[1] * u[1] + b0[2] * u[2]
    d2 = b2[0] * u[0] + b2[1] * u[1] + b2[2] * u[2]
    v = (b0[0] - d0 * u[0], b0[1] - d0 * u[1], b0[2] - d0 * u[2])
    w = (b2[0] - d2 * u[0], b2[1] - d2 * u[1], b2[2] - d2 * u[2])
    x = v[0] * w[0] + v[1] * w[1] + v[2] * w[2]
    c = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    y = c[0] * w[0] + c[1] * w[1] + c[2] * w[2]
    return math.degrees(math.atan2(y, x))


def _rotate(point: Vec, origin: Vec, axis: Vec, angle: float) -> Vec:
    """Rotation de Rodrigues de `point` d'un angle (radians) autour de (origin, axis unitaire)."""
    p = (point[0] - origin[0], point[1] - origin[1], point[2] - origin[2])
    c, s = math.cos(angle), math.sin(angle)
    dot = p[0] * axis[0] + p[1] * axis[1] + p[2] * axis[2]
    cross = (
        axis[1] * p[2] - axis[2] * p[1],
        axis[2] * p[0] - axis[0] * p[2],
        axis[0] * p[1] - axis[1] * p[0],
    )
    return (
        origin[0] + p[0] * c + cross[0] * s + axis[0] * dot * (1 - c),
        origin[1] + p[1] * c + cross[1] * s + axis[1] * dot * (1 - c),
        origin[2] + p[2] * c + cross[2] * s + axis[2] * dot * (1 - c),
    )


class SideChainRotor:
    """Rotation des χ d'un résidu sur des positions indexées.

    `index` donne l'indice d'un atome par (numéro de résidu, nom) ; `graph` les liaisons
    (topologie des noms, jamais des distances). Les atomes déplacés par un χ sont ceux du
    résidu atteints depuis le troisième atome du χ sans repasser par le deuxième.
    """

    def __init__(self, index: Mapping[tuple[int, str], int], graph: Mapping[int, set[int]]):
        self.index = index
        self.graph = graph
        self.residue_of = {i: number for (number, _), i in index.items()}

    def _atom(self, number: int, name: str, label: str) -> int:
        i = self.index.get((number, name))
        if i is None:
            raise ConfigurationError(f"{label} : atome {name} absent, χ non défini")
        return i

    def moved(self, number: int, quad: tuple[str, str, str, str], label: str) -> set[int]:
        axis_start = self._atom(number, quad[1], label)
        start = self._atom(number, quad[2], label)
        seen, todo = {start}, [start]
        while todo:
            k = todo.pop()
            for n in self.graph.get(k, ()):
                if n == axis_start or n in seen or self.residue_of.get(n) != number:
                    continue
                seen.add(n)
                todo.append(n)
        return seen

    def chi(
        self, positions: Sequence[Vec], number: int, quad: tuple[str, str, str, str], label: str
    ) -> float:
        a, b, c, d = (self._atom(number, name, label) for name in quad)
        return dihedral(positions[a], positions[b], positions[c], positions[d])

    def apply(
        self,
        positions: list[Vec],
        number: int,
        quads: Sequence[tuple[str, str, str, str]],
        values: Sequence[float],
        label: str,
    ) -> set[int]:
        """Pose chaque χ à sa valeur, dans l'ordre χ1, χ2… ; rend les atomes déplacés."""
        moved_all: set[int] = set()
        for quad, target in zip(quads, values, strict=True):
            moved = self.moved(number, quad, label)
            origin = positions[self._atom(number, quad[1], label)]
            end = positions[self._atom(number, quad[2], label)]
            vector = (end[0] - origin[0], end[1] - origin[1], end[2] - origin[2])
            norm = math.sqrt(vector[0] ** 2 + vector[1] ** 2 + vector[2] ** 2)
            axis = (vector[0] / norm, vector[1] / norm, vector[2] / norm)
            delta = math.radians(target - self.chi(positions, number, quad, label))
            for k in moved:
                positions[k] = _rotate(positions[k], origin, axis, delta)
            moved_all |= moved
        return moved_all


def declared_choices(
    policy: RotamerPolicy,
    residues: Sequence[tuple[int, str]],
    library: RotamerLibrary,
) -> dict[int, RotamerChoice]:
    """Rotamères de la forme `declared`, vérifiés contre les résidus et la bibliothèque.

    `residues` : (position, code) des acides aminés du peptide. Toute déclaration manquante,
    en trop, sur un résidu sans χ ou au nom inconnu lève `ConfigurationError` nommée.
    """
    labels = {f"{code}{position}": (position, code) for position, code in residues}
    problems: list[str] = []
    for label in policy.declared:
        if label not in labels:
            problems.append(f"{label} : aucun résidu du peptide ne porte cette étiquette")
        elif library.get(labels[label][1]) is None:
            problems.append(
                f"{label} : résidu sans rotamère Top8000 (Gly, Ala sans χ ; Pro : cycle de Ho "
                "et al. 2005, pucker déclaré par proline_puckers)"
            )
    choices: dict[int, RotamerChoice] = {}
    for label, (position, code) in labels.items():
        entry = library.get(code)
        if entry is None:
            continue
        name = policy.declared.get(label)
        if name is None:
            problems.append(f"{label} : rotamère non déclaré (forme declared, aucun défaut)")
            continue
        rotamer = entry.get(name)
        if rotamer is None:
            problems.append(
                f"{label} : rotamère {name!r} absent de Top8000 pour {code} ; à nommer parmi "
                + ", ".join(r.name for r in entry.rotamers)
            )
            continue
        choices[position] = RotamerChoice(label, rotamer)
    if problems:
        raise ConfigurationError("rotamères déclarés : " + " ; ".join(problems))
    return choices
