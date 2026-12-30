"""Configuration d'une préparation.

Le moteur, le champ de force, le modèle d'eau et l'objectif de simulation ne
sont pas encore arrêtés pour le projet : ils restent optionnels ici, et aucune
valeur n'est supposée par défaut. `missing_decisions()` liste ce qui manque
avant de pouvoir lancer une préparation.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
from enum import IntEnum, StrEnum
from pathlib import Path
from typing import Any, ClassVar, get_type_hints

import yaml

from pepforge.exceptions import ConfigurationError

SEQUENCE_NOTATIONS: tuple[str, ...] = ("one_letter", "three_letter")
"""Modes de lecture d'une séquence : code à une lettre ou code à trois lettres.

Ce sont les valeurs de `pepforge.io.sequence.SequenceNotation`, recopiées ici
parce que `config` ne dépend que d'`exceptions` ; `tests/test_config.py`
vérifie que les deux listes restent identiques.
"""


class Engine(StrEnum):
    """Moteurs de dynamique moléculaire visés."""

    AMBER = "amber"
    GROMACS = "gromacs"
    NAMD = "namd"


class SimulationGoal(StrEnum):
    """Les deux scénarios de simulation, à ne jamais confondre."""

    FREE_PEPTIDE = "free_peptide"
    """Peptide libre en solution : stabilité conformationnelle."""

    PEPTIDE_RECEPTOR_COMPLEX = "peptide_receptor_complex"
    """Complexe peptide–récepteur (DCC, TrkC, UNC5)."""


class InputRoute(StrEnum):
    """Voie d'entrée d'une préparation (module 4, M4.2a ; arbitrage Q-M42-1 de Firas).

    La voie n'est **jamais** une décision de plus : elle se lit dans le champ d'entrée
    présent dans `PrepConfig` (`PrepConfig.input_route`). Elle fixe l'applicabilité des
    contrôles du catalogue (`pepforge.checks.levels.Control.routes`) : un contrôle propre à
    une structure importée est « non applicable » à une préparation partie d'une séquence,
    ce qui ne se déduit jamais de l'absence d'un résultat.
    """

    SEQUENCE = "sequence"
    """Séquence (`sequence` et `sequence_notation`) : la structure sera construite (étape 5)."""

    STRUCTURE_3D = "structure_3d"
    """Structure 3D importée (`input_structure` et `structure_selection`, étape B)."""

    CHEMICAL_STRUCTURE = "chemical_structure"
    """Structure chimique (SMILES, MOL/SDF). Déclarée au catalogue dès M4.2a (Q-M42-4), mais
    aucun champ ne la porte avant l'étape 11A : une configuration qui la déclare est refusée."""


INPUT_ROUTE_LABELS: dict[InputRoute, str] = {
    InputRoute.SEQUENCE: "voie séquence",
    InputRoute.STRUCTURE_3D: "voie structure 3D",
    InputRoute.CHEMICAL_STRUCTURE: "voie structure chimique",
}
"""Libellés français des voies, pour les messages de l'audit et du rapport."""

SIMULATION_GOAL_LABELS: dict[SimulationGoal, str] = {
    SimulationGoal.FREE_PEPTIDE: "peptide libre",
    SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX: "complexe peptide–récepteur",
}
"""Libellés français des objectifs, pour les messages de l'audit (module 4, M4.2b)."""

_TWO_ROUTES = (
    "`sequence` et `input_structure` donnés ensemble : une préparation part d'une seule voie "
    "d'entrée (séquence ou structure 3D), règle provisoire de M4.2a"
)

ROUTE_KEY = "input_route"
"""Clé du YAML où la voie lue est inscrite (`PrepConfig.to_dict`), et relue pour vérification."""


class ValidationLevel(IntEnum):
    """Jusqu'où pousser la vérification d'une sortie (`docs/ARCHITECTURE.md`, section 18).

    Les niveaux sont **cumulatifs** : demander le niveau 2 exige aussi les
    niveaux 0 et 1. Le coût croît d'un facteur considérable à chaque palier,
    d'où le choix laissé à l'utilisateur. Un niveau demandé dont un contrôle
    n'a pas pu être exécuté est rapporté en échec, jamais passé sous silence
    (`pepforge.checks.levels.audit`).
    """

    FILE_CONFORMITY = 0
    """Conformité des fichiers : le fichier dit-il ce que la représentation interne disait ?

    Gratuit, automatisable, entièrement hors ligne. C'est ce palier qui attrape
    les erreurs silencieuses du catalogue de la section 17.2.
    """

    NUMERIC_COHERENCE = 1
    """Cohérence numérique : énergie en point unique, minimisation courte qui converge."""

    STRUCTURAL_COHERENCE = 2
    """Cohérence structurale : dynamique courte, géométrie comparée au fragment quantique."""

    ENERGETIC_COHERENCE = 3
    """Cohérence énergétique : profils de torsion contre quantique, répliques, peptide témoin."""

    EXPERIMENTAL_AGREEMENT = 4
    """Accord expérimental (RMN, affinité). Hors de l'outil : la confrontation est manuelle."""


@dataclass(frozen=True)
class SolvationSpec:
    """Paramètres de solvatation et de neutralisation, tous à décider.

    Aucune valeur par défaut : la marge de boîte et la concentration en sel
    dépendent de l'objectif (peptide libre ou complexe) et doivent être
    justifiées dans la configuration (`PrepConfig.notes`).

    Champs ajoutés à l'étape 8 (décision de Firas Q-M8-11 du 16 décembre 2026 : « tous les champs
    sans défaut et listés par missing_decisions() ») : nature des ions, méthode de calcul de leur
    nombre, boîte d'eau et pavage, distances minimales de placement des ions (deux champs, pour
    `min_distances`) et graine. Les valeurs admises sont vérifiées par l'étape de solvatation
    (`pipeline.solvation`), jamais complétées.
    """

    box_shape: str | None = None
    """Forme de la boîte périodique ; seule `cube` est prise en charge (Q-M8-3)."""

    margin_angstrom: float | None = None
    """Distance minimale soluté–bord de boîte, en angströms."""

    salt_concentration_molar: float | None = None
    """Concentration en sel visée, en mol/L."""

    neutralize: bool | None = None
    """Neutralisation par contre-ions ; `False` est refusé jusqu'à l'étape 9 (Q-M8-10)."""

    cation: str | None = None
    """Clé du cation du sel et des contre-ions (`sodium`), traduite en `RESI` par le manifeste
    des fichiers dérivés de l'eau et des ions."""

    anion: str | None = None
    """Clé de l'anion (`chloride`)."""

    ion_count_method: str | None = None
    """Méthode du nombre de paires de sel ; seule `cell_minus_solute_volume` (Q-M8-6 (a))."""

    water_box: str | None = None
    """Clé de la boîte d'eau déclarée dans `residues/data/water_boxes.yaml` ; le fichier est
    désigné au lancement par son chemin, refusé si son SHA-256 diffère."""

    water_box_tiling: bool | None = None
    """Pavage déclaré de la boîte par son motif (Q-M8.0-15 (b)) ; jamais implicite."""

    ion_solute_min_angstrom: float | None = None
    """Distance minimale ion–soluté au placement (règle de construction provisoire)."""

    ion_ion_min_angstrom: float | None = None
    """Distance minimale ion–ion au placement (règle de construction provisoire)."""

    seed: int | None = None
    """Graine du tirage des eaux remplacées par des ions (Q-M8-7)."""

    def missing_decisions(self) -> list[str]:
        labels = {
            "box_shape": "forme de la boîte",
            "margin_angstrom": "marge de la boîte",
            "salt_concentration_molar": "concentration en sel",
            "neutralize": "neutralisation",
            "cation": "cation",
            "anion": "anion",
            "ion_count_method": "méthode du nombre d'ions",
            "water_box": "boîte d'eau",
            "water_box_tiling": "pavage de la boîte d'eau",
            "ion_solute_min_angstrom": "distance minimale ion–soluté",
            "ion_ion_min_angstrom": "distance minimale ion–ion",
            "seed": "graine du placement des ions",
        }
        return [label for key, label in labels.items() if getattr(self, key) is None]


ROTAMER_POLICIES: tuple[str, ...] = ("declared", "rule", "ccd_ideal")
"""Politiques de rotamères admises (étape 5R).

Ce sont les valeurs de `pepforge.build.rotamers.KINDS`, recopiées ici parce que `config` ne
dépend que d'`exceptions` ; `tests/test_config.py` vérifie que les deux listes restent
identiques.
"""


SOLVATION_NOTE_LABELS: dict[str, str] = {
    "margin_angstrom": "la marge de la boîte",
    "salt_concentration_molar": "la concentration en sel",
    "ion_solute_min_angstrom": "la distance minimale ion–soluté (règle provisoire, à sourcer)",
    "ion_ion_min_angstrom": "la distance minimale ion–ion (règle provisoire, à sourcer)",
    "seed": "la graine du placement des ions",
}
"""Champs de `SolvationSpec` sans source versionnée, pour lesquels une note est obligatoire.

Les sept autres champs n'en demandent pas : `box_shape`, `ion_count_method`, `water_box_tiling`,
`neutralize`, `cation`, `anion` et `water_box` n'ont qu'une valeur admise, vérifiée par l'étape
de solvatation contre ses données versionnées (M8.1).
"""


@dataclass(frozen=True)
class BuildSpec:
    """Décisions de construction 3D (étape 10, Q-M10-2 (a)), toutes à prendre.

    Aucune valeur par défaut : la conformation de départ et la politique de rotamères sont des
    choix scientifiques de l'utilisateur, pas des réglages de l'outil (le constructeur les exige
    déjà comme arguments, sans défaut, depuis M5.2.1 et M5R.1). Les porter dans la configuration
    est ce qui permet de relancer la même préparation depuis le seul YAML (règle 8).

    Les valeurs admises sont vérifiées par l'étape de construction elle-même
    (`pepforge.pipeline.build_checks`), jamais complétées ici : `config` ne dépend que
    d'`exceptions` et ne connaît ni les conformations publiées ni la bibliothèque de rotamères.
    """

    conformation: str | None = None
    """Conformation de départ nommée (`extended`, `alpha_helix`) ; jamais par défaut (Q-M5.2.0)."""

    rotamers: str | None = None
    """Politique de rotamères : `rule`, `ccd_ideal` ou `declared` (étape 5R, Q-M5R-4)."""

    declared_rotamers: dict[str, str] = field(default_factory=dict)
    """Rotamère Top8000 par étiquette `<CODE><position>` (`{"LYS1": "mttt"}`), pour `declared`
    seulement ; refusé avec une autre politique par `RotamerPolicy`."""

    proline_puckers: dict[str, str] = field(default_factory=dict)
    """Pucker du cycle déclaré par résidu de Pro (`{"PRO2": "UP"}`), jamais déduit (M5.2.2).

    Vide ne veut pas dire « aucun » mais « aucun déclaré » : un peptide qui porte une proline
    sans pucker déclaré est refusé par le constructeur, qui nomme le résidu en cause.
    """

    aza_substitutions: dict[str, str] = field(default_factory=dict)
    """Résidu aza-β³ substitué à un résidu standard, par étiquette `<CODE><position>` du
    résidu REMPLACÉ (`{"GLY2": "AZAL"}`), étape 11B.

    L'étiquette porte le code du résidu remplacé pour que le constructeur vérifie qu'elle
    désigne bien le résidu attendu de la séquence : une position seule laisserait passer un
    décalage. Vide veut dire « aucune substitution déclarée », jamais « aucune possible ».
    """

    aza_torsions: dict[str, list[float]] = field(default_factory=dict)
    """Les trois torsions du squelette aza, par la même étiquette
    (`{"GLY2": [180.0, 180.0, 180.0]}`) : θ₁ autour de N–NX, θ₂ autour de NX–CA, θ₃ autour de
    CA–C, en degrés, dans cet ordre.

    Sans défaut : aucune source lue ne donne une valeur d'équilibre de ces torsions (M11.0,
    M11B.0), et une conformation nommée du squelette α n'en dit rien. Un résidu substitué dont
    les torsions ne sont pas déclarées est refusé par le constructeur, qui le nomme.
    """

    aza_invertomers: dict[str, str] = field(default_factory=dict)
    """Invertomère de l'azote substitué, par la même étiquette (`{"GLY2": "positive"}`).

    L'azote NX est pyramidal : ses trois angles étant donnés et CA posé par θ₁, la chaîne
    latérale n'a que deux positions, images l'une de l'autre par le plan N–NX–CA. La valeur
    déclare le SIGNE du volume orienté det(N−NX, CA−NX, CB−NX) : `positive` ou `negative`.
    Aucune lettre R ou S n'est employée (11A), et rien n'est déduit : c'est le même usage que
    le pucker d'une proline, déclaré par résidu et jamais deviné (M5.2.2).
    """

    LABELS: ClassVar[dict[str, str]] = {
        "conformation": "conformation de départ",
        "rotamers": "politique de rotamères",
    }
    """Décisions sans lesquelles aucune construction ne peut commencer.

    `declared_rotamers`, `proline_puckers`, `aza_substitutions`, `aza_torsions` et
    `aza_invertomers` n'y figurent pas : ce sont des déclarations par résidu, dont l'absence
    est jugée par la politique de rotamères et par le constructeur, qui nomment le résidu en
    cause. Une substitution aza n'est pas une décision manquante : ne pas en déclarer est le
    cas ordinaire d'un peptide standard.
    """

    def missing_decisions(self) -> list[str]:
        return [label for key, label in self.LABELS.items() if getattr(self, key) is None]

    def to_dict(self) -> dict[str, Any]:
        return {
            "conformation": self.conformation,
            "rotamers": self.rotamers,
            "declared_rotamers": dict(self.declared_rotamers),
            "proline_puckers": dict(self.proline_puckers),
            "aza_substitutions": dict(self.aza_substitutions),
            "aza_torsions": {key: list(value) for key, value in self.aza_torsions.items()},
            "aza_invertomers": dict(self.aza_invertomers),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> BuildSpec:
        if not isinstance(data, Mapping):
            raise ConfigurationError("`build` doit être un dictionnaire")
        unknown = sorted(set(data) - set(cls.__dataclass_fields__))
        if unknown:
            raise ConfigurationError(
                f"`build` : clés inconnues {unknown} "
                f"(clés possibles : {', '.join(cls.__dataclass_fields__)})"
            )
        values = dict(data)
        # Revue de code n° 4 de M10.1 : une conformation donnée comme liste arrivait jusqu'au
        # constructeur (`TypeError`) ; le nom lui-même est vérifié par l'étape de construction.
        _check_scalar_types(cls, values, "build.", checked_elsewhere=frozenset())
        for key in ("declared_rotamers", "proline_puckers", "aza_substitutions", "aza_invertomers"):
            raw = values.get(key)
            if raw is None:
                values[key] = {}
            elif isinstance(raw, Mapping):
                values[key] = {str(k): str(v) for k, v in raw.items()}
            else:
                raise ConfigurationError(f"`build.{key}` doit être un dictionnaire")
        if values.get("rotamers") is not None and values["rotamers"] not in ROTAMER_POLICIES:
            raise ConfigurationError(
                f"`build.rotamers` inconnue : {values['rotamers']!r} "
                f"(politiques admises : {', '.join(ROTAMER_POLICIES)})"
            )
        values["aza_torsions"] = _aza_torsions_from_yaml(values.get("aza_torsions"))
        labels = set(values["aza_substitutions"])
        for key in ("aza_torsions", "aza_invertomers"):
            orphan = sorted(set(values[key]) - labels)
            if orphan:
                # Des torsions ou un invertomère déclarés pour un résidu qu'aucune
                # substitution ne nomme ne seraient jamais appliqués : refusé, jamais ignoré.
                raise ConfigurationError(
                    f"`build.{key}` : déclaration pour {', '.join(orphan)}, "
                    "qu'aucune entrée de `build.aza_substitutions` ne nomme"
                )
        if values["declared_rotamers"] and values.get("rotamers") != "declared":
            # Un rotamère déclaré sous une autre politique ne serait jamais appliqué : refusé,
            # jamais ignoré en silence (revue de M10.1 ; même garde que `RotamerPolicy`).
            raise ConfigurationError(
                f"`build.declared_rotamers` donné avec `build.rotamers` = "
                f"{values.get('rotamers')!r} : aucun rotamère ne se déclare hors de la "
                "politique `declared`"
            )
        return cls(**values)


def _aza_torsions_from_yaml(raw: object) -> dict[str, list[float]]:
    """Bloc `build.aza_torsions` lu dans un YAML : trois angles par résidu substitué.

    Les trois valeurs sont exigées ici, et leur nombre nommé : une liste plus courte
    arriverait sinon au constructeur sous la forme d'une `IndexError` (règle 5).
    """
    if raw is None:
        return {}
    if not isinstance(raw, Mapping):
        raise ConfigurationError("`build.aza_torsions` doit être un dictionnaire")
    out: dict[str, list[float]] = {}
    for key, value in raw.items():
        label = str(key)
        if not isinstance(value, (list, tuple)) or len(value) != 3:
            raise ConfigurationError(
                f"`build.aza_torsions.{label}` doit donner les trois torsions du squelette aza "
                "(θ₁, θ₂, θ₃), en degrés, dans cet ordre"
            )
        angles: list[float] = []
        for position, angle in enumerate(value, start=1):
            if isinstance(angle, bool) or not isinstance(angle, (int, float)):
                raise ConfigurationError(
                    f"`build.aza_torsions.{label}` : θ{position} doit être un nombre "
                    f"(valeur lue : {angle!r})"
                )
            angles.append(float(angle))
        out[label] = angles
    return out


@dataclass(frozen=True)
class SourcedValue:
    """Valeur d'un choix d'étude avec sa justification (étape 9, Q-M9-17).

    `source` : page d'une source déposée, ou « choix de Firas, date », ou « règle de construction,
    à sourcer ». Une valeur sans justification est refusée comme une valeur absente. Le type et
    le domaine de `value` sont vérifiés par l'écrivain du protocole
    (`pepforge.engines.namd_protocol.plan_protocol`), jamais complétés.
    """

    value: Any
    source: str

    def __post_init__(self) -> None:
        if not isinstance(self.source, str) or not self.source.strip():
            raise ConfigurationError(f"valeur {self.value!r} sans justification (source vide)")
        if self.value is None:
            raise ConfigurationError(f"valeur absente (source : {self.source})")

    def to_dict(self) -> dict[str, Any]:
        value = list(self.value) if isinstance(self.value, tuple) else self.value
        return {"value": value, "source": self.source}

    @classmethod
    def from_dict(cls, data: object, where: str) -> SourcedValue:
        if not isinstance(data, Mapping) or set(data) != {"value", "source"}:
            raise ConfigurationError(f"`{where}` : dictionnaire {{value, source}} attendu")
        return cls(data["value"], data["source"])


PROTOCOL_PURPOSES: tuple[str, ...] = ("test", "study")
"""Usage déclaré d'un `ProtocolSpec` : `test` (contrôle court, jamais repris pour la production,
ajout 1 de Firas du 21 décembre 2026) ou `study` (préparation de la thèse)."""


@dataclass
class ProtocolSpec:
    """Choix d'étude du protocole NAMD (étape 9), tous à décider, chacun avec sa source.

    Aucune valeur par défaut (P6) : chaque champ vide est listé par `missing_decisions()`.
    Les réglages du champ de force et du moteur, communs à toutes les préparations, sont dans
    `engines/data/namd_protocol.yaml` avec leur source (Q-M9-17).
    """

    purpose: str | None = None
    """`test` ou `study` (`PROTOCOL_PURPOSES`), déclaré, jamais déduit."""

    temperature_kelvin: SourcedValue | None = None
    """Température de l'étude (Q-M9-2) : départ direct, vitesses tirées à cette température au
    début de la NVT (Q-M9-19 (a))."""

    pressure_bar: SourcedValue | None = None
    timestep_fs: SourcedValue | None = None
    langevin_damping_per_ps: SourcedValue | None = None
    piston_period_fs: SourcedValue | None = None
    piston_decay_fs: SourcedValue | None = None
    pme_grid_spacing_angstrom: SourcedValue | None = None
    pme_interp_order: SourcedValue | None = None
    """À déterminer après le dépôt de ewald.doc (Q-M9-25) : sans elle, aucune configuration."""

    pairlistdist_angstrom: SourcedValue | None = None
    minimization_steps: SourcedValue | None = None
    setup_seed: SourcedValue | None = None
    """Graine de la minimisation : sans elle, NAMD tire la graine de l'horloge et deux
    minimisations à +p1 diffèrent dès le pas 0 (relevé M9.1, à présenter à Firas, Q-M9-31)."""

    nvt_ps: SourcedValue | None = None
    npt_ps: SourcedValue | None = None
    production_ps: SourcedValue | None = None
    replicas: SourcedValue | None = None
    seeds: SourcedValue | None = None
    """Une graine par réplique et par phase dynamique (Q-M9-20 (a)) : liste de dictionnaires
    `{nvt, npt, production}`, une entrée par réplique, toutes distinctes."""

    position_restraints: SourcedValue | None = None
    """Contraintes de position (Q-M9-6, en attente du job Solution Builder) : seul `none`."""

    output_energies_steps: SourcedValue | None = None
    output_xst_steps: SourcedValue | None = None
    output_dcd_steps: SourcedValue | None = None
    output_restart_steps: SourcedValue | None = None
    output_pairlists_steps: SourcedValue | None = None
    throughput_reference: SourcedValue | None = None
    """Mesure de débit sur le matériel de la production (Q-M9-14, ARCHITECTURE 16.5)."""

    LABELS: ClassVar[dict[str, str]] = {
        "purpose": "usage du protocole (test ou étude)",
        "temperature_kelvin": "température de l'étude",
        "pressure_bar": "pression",
        "timestep_fs": "pas de temps",
        "langevin_damping_per_ps": "amortissement du thermostat de Langevin",
        "piston_period_fs": "période du piston",
        "piston_decay_fs": "amortissement du piston",
        "pme_grid_spacing_angstrom": "espacement de la grille PME",
        "pme_interp_order": "ordre d'interpolation PME (à déterminer après ewald.doc)",
        "pairlistdist_angstrom": "pairlistdist",
        "minimization_steps": "nombre de pas de minimisation",
        "setup_seed": "graine des phases lancées par PepForge (point unique PME et minimisation)",
        "nvt_ps": "durée NVT",
        "npt_ps": "durée NPT",
        "production_ps": "durée de production",
        "replicas": "nombre de répliques",
        "seeds": "graines (une par réplique et par phase)",
        "position_restraints": "contraintes de position",
        "output_energies_steps": "fréquence des énergies",
        "output_xst_steps": "fréquence du .xst",
        "output_dcd_steps": "fréquence du .dcd",
        "output_restart_steps": "fréquence des fichiers de reprise",
        "output_pairlists_steps": "fréquence des résumés de liste de paires",
        "throughput_reference": "mesure de débit de référence",
    }

    def __post_init__(self) -> None:
        if self.purpose is not None and self.purpose not in PROTOCOL_PURPOSES:
            raise ConfigurationError(
                f"usage du protocole inconnu : {self.purpose!r} "
                f"(usages : {', '.join(PROTOCOL_PURPOSES)})"
            )
        for name in self.LABELS:
            if name == "purpose":
                continue
            value = getattr(self, name)
            if value is not None and not isinstance(value, SourcedValue):
                raise ConfigurationError(f"`protocol.{name}` : {{value, source}} attendu")

    def missing_decisions(self) -> list[str]:
        return [label for key, label in self.LABELS.items() if getattr(self, key) is None]

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {"purpose": self.purpose}
        for name in self.LABELS:
            if name == "purpose":
                continue
            value = getattr(self, name)
            out[name] = None if value is None else value.to_dict()
        return out

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ProtocolSpec:
        unknown = set(data) - set(cls.LABELS)
        if unknown:
            raise ConfigurationError(f"`protocol` : clés inconnues {sorted(unknown)}")
        values: dict[str, Any] = {}
        for key, raw in data.items():
            if key == "purpose" or raw is None:
                values[key] = raw
            else:
                values[key] = SourcedValue.from_dict(raw, f"protocol.{key}")
        return cls(**values)


REVISION_UNDECLARED = "undeclared"
"""Valeur de `StructureSelection.revision` quand le fichier ne déclare aucune révision.

Écrite explicitement : une révision absente n'est jamais un champ vide qu'on laisse passer
(précision de Firas du 1er décembre 2026, cadrage de l'étape B, Q-B2).
"""

_SHA256 = re.compile(r"[0-9a-f]{64}")
_CHAIN = re.compile(r"[^\s:–]+")
_RESIDUE = re.compile(
    r"(?P<chain>[^\s:–]+):(?P<name>[A-Za-z0-9]{1,5}?)(?P<number>-?\d+)(?P<icode>[A-Za-z]?)"
)
_LABEL = re.compile(r"[^\s]")
_SELECTION_KEYS = (
    "sha256",
    "revision",
    "model",
    "chains",
    "decisions",
    "altlocs",
    "mixed_conformations",
    "accept_not_assessable",
)


def _residue_chain(key: str) -> str | None:
    """Chaîne d'un identifiant de résidu `B:PRO9` (ou `A:GLY3A`) ; None si ce n'en est pas un."""
    match = _RESIDUE.fullmatch(key)
    return match.group("chain") if match else None


@dataclass(frozen=True)
class StructureSelection:
    """Ce qu'on prend dans une structure importée : décisions écrites, jamais supposées.

    Étape B (cadrage accepté par Firas le 1er décembre 2026, Q-B1 à Q-B11). Le bloc
    fige le fichier (`sha256`, `revision`), le modèle, les chaînes du peptide, les
    décisions d'extraction par chaîne et le choix des conformations alternatives.
    Aucune valeur par défaut : un champ absent est une décision manquante
    (`missing_decisions`). B1 ne fait que décrire et valider la forme du bloc ;
    la lecture du fichier et l'application des choix relèvent de B2.
    """

    sha256: str | None = None
    """Empreinte SHA-256 du fichier lu (64 chiffres hexadécimaux, minuscules)."""

    revision: str | None = None
    """Dernière révision déclarée par le fichier (mmCIF : `_pdbx_audit_revision_history` ;
    PDB : `REVDAT`), ou `REVISION_UNDECLARED` si le fichier n'en déclare aucune."""

    model: int | None = None
    """Modèle lu, toujours déclaré : `1` pour un fichier à modèle unique (Q-B3)."""

    chains: tuple[str, ...] = ()
    """Chaînes du peptide. Seuls les altlocs de ces chaînes doivent être résolus ; ceux des
    autres chaînes ne sont ni filtrés ni refusés (table B0, section 2 bis)."""

    decisions: Mapping[str, Mapping[str, Any]] = field(default_factory=dict)
    """Décisions d'extraction par chaîne, sous la forme YAML de `ChainDecisions`
    (`{A: {breaks: split}}`). Leur contenu est validé par `io` à l'application (B2) :
    `config` ne dépend que d'`exceptions`."""

    altlocs: Mapping[str, str] = field(default_factory=dict)
    """Conformation choisie : par résidu (`{"B:PRO9": "A"}`) ou par chaîne (`{"B": "A"}`),
    jamais les deux pour une même chaîne. Jamais déduite de l'occupation (Q-B5)."""

    mixed_conformations: tuple[str, ...] = ()
    """Jonctions déclarées comme mêlant deux conformations (`B:PRO9–B:HIS10`). Sans cette
    déclaration, un tel mélange est refusé ; avec elle, il est signalé (précision de Firas)."""

    accept_not_assessable: Mapping[str, str] = field(default_factory=dict)
    """Jonctions `not_assessable` acceptées sans jugement, chacune avec sa justification
    (`{"A:LYS5–A:HYP6": "…"}`), sur le modèle d'`accept_geometry` (module 4, arbitrage
    Q-M4-3 de Firas, 2 décembre 2026). Une jonction non jugée reste « non vérifiée » ;
    la décision ne crée aucune référence et ne change aucun statut : elle évite seulement
    l'échec de l'audit au niveau ≥ 2, et elle est rapportée. Justification obligatoire."""

    def __post_init__(self) -> None:
        if self.sha256 is not None and (
            not isinstance(self.sha256, str) or not _SHA256.fullmatch(self.sha256)
        ):
            raise ConfigurationError(
                f"sélection : SHA-256 invalide {self.sha256!r} "
                "(64 chiffres hexadécimaux minuscules)"
            )
        if self.revision is not None and (
            not isinstance(self.revision, str) or not self.revision.strip()
        ):
            raise ConfigurationError(
                f"sélection : révision invalide {self.revision!r} "
                f"(texte non vide, ou {REVISION_UNDECLARED!r} si le fichier n'en déclare aucune)"
            )
        if self.model is not None and (
            isinstance(self.model, bool) or not isinstance(self.model, int) or self.model < 1
        ):
            raise ConfigurationError(
                f"sélection : modèle invalide {self.model!r} (entier à partir de 1)"
            )
        self._check_chains()
        self._check_decisions()
        self._check_altlocs()
        self._check_mixed()
        self._check_not_assessable()

    def _check_chains(self) -> None:
        for chain in self.chains:
            if not isinstance(chain, str) or not _CHAIN.fullmatch(chain):
                raise ConfigurationError(f"sélection : identifiant de chaîne invalide {chain!r}")
        duplicates = sorted({c for c in self.chains if self.chains.count(c) > 1})
        if duplicates:
            raise ConfigurationError(f"sélection : chaîne(s) en double {duplicates}")

    def _check_decisions(self) -> None:
        for chain, values in self.decisions.items():
            if chain not in self.chains:
                raise ConfigurationError(
                    f"sélection : décisions pour la chaîne {chain!r}, qui n'est pas sélectionnée "
                    f"(chaînes : {list(self.chains)}) ; décision sans objet"
                )
            if not isinstance(values, Mapping):
                raise ConfigurationError(
                    f"sélection : les décisions de la chaîne {chain} doivent être un dictionnaire"
                )

    def _check_altlocs(self) -> None:
        chain_form: set[str] = set()
        residue_form: set[str] = set()
        for key, label in self.altlocs.items():
            if not isinstance(label, str) or not _LABEL.fullmatch(label):
                raise ConfigurationError(
                    f"sélection : étiquette d'altloc invalide {label!r} pour {key!r} "
                    "(un caractère, sans espace)"
                )
            if not isinstance(key, str):
                raise ConfigurationError(f"sélection : clé d'altloc invalide {key!r}")
            chain = key if _CHAIN.fullmatch(key) else _residue_chain(key)
            if chain is None:
                raise ConfigurationError(
                    f"sélection : clé d'altloc invalide {key!r} "
                    "(chaîne `B` ou résidu `B:PRO9`, code d'insertion compris)"
                )
            if chain not in self.chains:
                raise ConfigurationError(
                    f"sélection : choix d'altloc {key!r} dans la chaîne {chain!r}, qui n'est pas "
                    f"sélectionnée (chaînes : {list(self.chains)}) ; décision sans objet. "
                    "Les altlocs des autres chaînes ne sont ni filtrés ni refusés"
                )
            (chain_form if key == chain else residue_form).add(chain)
        both = sorted(chain_form & residue_form)
        if both:
            raise ConfigurationError(
                f"sélection : chaîne(s) {both} choisies à la fois par chaîne et par résidu ; "
                "une seule forme par chaîne"
            )

    def _check_mixed(self) -> None:
        for junction in self.mixed_conformations:
            parts = junction.split("–") if isinstance(junction, str) else []
            if len(parts) != 2 or any(_residue_chain(p) is None for p in parts):
                raise ConfigurationError(
                    f"sélection : jonction de mélange invalide {junction!r} "
                    "(forme `B:PRO9–B:HIS10`, tiret demi-cadratin)"
                )
            labels = [self.altlocs.get(p) for p in parts]
            if None in labels or labels[0] == labels[1]:
                raise ConfigurationError(
                    f"sélection : mélange déclaré sur {junction}, mais ses deux résidus n'ont pas "
                    f"chacun un choix par résidu, d'étiquettes différentes ({labels}) ; "
                    "décision sans objet"
                )
        duplicates = sorted(
            {j for j in self.mixed_conformations if self.mixed_conformations.count(j) > 1}
        )
        if duplicates:
            raise ConfigurationError(f"sélection : jonction(s) de mélange en double {duplicates}")

    def _check_not_assessable(self) -> None:
        for junction, justification in self.accept_not_assessable.items():
            parts = junction.split("–") if isinstance(junction, str) else []
            chains = [_residue_chain(p) for p in parts]
            if len(parts) != 2 or None in chains:
                raise ConfigurationError(
                    f"sélection : jonction non jugée invalide {junction!r} "
                    "(forme `A:LYS5–A:HYP6`, tiret demi-cadratin)"
                )
            outside = sorted({c for c in chains if c not in self.chains}, key=str)
            if outside:
                raise ConfigurationError(
                    f"sélection : jonction non jugée {junction} dans la ou les chaînes "
                    f"{outside}, qui ne sont pas sélectionnées (chaînes : {list(self.chains)}) ; "
                    "décision sans objet"
                )
            if not isinstance(justification, str) or not justification.strip():
                raise ConfigurationError(
                    f"sélection : jonction non jugée {junction} acceptée sans justification ; "
                    "la justification est obligatoire (texte non vide)"
                )

    def missing_decisions(self) -> list[str]:
        """Décisions encore à prendre dans le bloc."""
        missing = []
        if self.sha256 is None:
            missing.append("empreinte SHA-256 de la structure")
        if self.revision is None:
            missing.append("révision de la structure (ou « undeclared »)")
        if self.model is None:
            missing.append("modèle de la structure")
        if not self.chains:
            missing.append("chaîne(s) du peptide")
        return missing

    def to_dict(self) -> dict[str, Any]:
        return {
            "sha256": self.sha256,
            "revision": self.revision,
            "model": self.model,
            "chains": list(self.chains),
            "decisions": {c: dict(v) for c, v in self.decisions.items()},
            "altlocs": dict(self.altlocs),
            "mixed_conformations": list(self.mixed_conformations),
            "accept_not_assessable": dict(self.accept_not_assessable),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> StructureSelection:
        """Bloc lu d'une configuration ; une clé inconnue est refusée, jamais ignorée."""
        if not isinstance(data, Mapping):
            raise ConfigurationError("`structure_selection` doit être un dictionnaire")
        unknown = sorted(set(data) - set(_SELECTION_KEYS))
        if unknown:
            raise ConfigurationError(
                f"Clés inconnues dans `structure_selection` : {unknown} "
                f"(clés possibles : {', '.join(_SELECTION_KEYS)})"
            )
        values = dict(data)
        for key in ("chains", "mixed_conformations"):
            if values.get(key) is None:
                values[key] = ()
            elif isinstance(values[key], str) or not isinstance(values[key], list | tuple):
                raise ConfigurationError(f"`structure_selection.{key}` doit être une liste")
            else:
                values[key] = tuple(values[key])
        for key in ("decisions", "altlocs", "accept_not_assessable"):
            if values.get(key) is None:
                values[key] = {}
            elif not isinstance(values[key], Mapping):
                raise ConfigurationError(f"`structure_selection.{key}` doit être un dictionnaire")
            else:
                values[key] = {str(k): v for k, v in values[key].items()}
        return cls(**values)


@dataclass
class PrepConfig:
    """Paramètres d'une préparation, sérialisables en YAML pour la reproductibilité."""

    sequence: str | None = None
    sequence_notation: str | None = None
    """Mode de lecture de `sequence`, déclaré au départ : `one_letter` ou `three_letter`.

    Sans lui, `ALA` serait soit l'alanine, soit le tripeptide Ala-Leu-Ala : la
    configuration ne suffirait plus à relancer la même préparation.
    """

    input_structure: str | None = None
    structure_selection: StructureSelection | None = None
    """Ce qu'on prend dans `input_structure` (étape B) : obligatoire dès qu'une structure est
    donnée, refusé sans elle. `input_structure` garde la source (Q-B1)."""
    engine: Engine | None = None
    forcefield: str | None = None
    water_model: str | None = None
    goal: SimulationGoal | None = None
    ph: float | None = None
    protonation: dict[str, str] = field(default_factory=dict)
    """États de protonation imposés, qui l'emportent sur le choix au pH.

    Clé : `"N"` ou `"C"` pour une extrémité, ou la position du résidu (à partir
    de 1) ; valeur : clé interne de l'état (`his_epsilon`...). Vide par défaut,
    ce qui ne suppose rien : chaque état non imposé est déduit du pH et de son
    pKa sourcé. Obligatoire pour une histidine neutre, dont le pKa ne départage
    pas les deux tautomères. La raison de chaque choix s'écrit dans `notes`.
    """

    receptor: str | None = None
    build: BuildSpec = field(default_factory=BuildSpec)
    """Décisions de construction 3D (étape 10, Q-M10-2 (a)), listées par `missing_decisions()`
    dès que l'entrée est une séquence ; sans objet pour une structure importée, qui n'est pas
    construite (sa correction est l'étape 5R-b)."""

    solvation: SolvationSpec = field(default_factory=SolvationSpec)
    """Vérifiée par l'étape de solvatation elle-même (`SolvationSpec.missing_decisions`)."""
    protocol: ProtocolSpec = field(default_factory=ProtocolSpec)
    """Vérifié par l'écrivain du protocole lui-même (`ProtocolSpec.missing_decisions`, étape 9)."""

    validation_level: ValidationLevel = ValidationLevel.FILE_CONFORMITY
    """Seul champ avec une valeur par défaut, parce que le niveau 0 ne coûte rien.

    Les paliers supérieurs demandent des simulations ou du calcul quantique :
    ils sont choisis explicitement, et l'outil refuse de les déclarer satisfaits
    tant qu'il ne les a pas réellement exécutés.
    """

    notes: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.structure_selection is not None and self.input_structure is None:
            raise ConfigurationError(
                "`structure_selection` donné sans `input_structure` : sélection sans structure"
            )
        if self.sequence is not None and self.input_structure is not None:
            # Règle provisoire (Q-M42-1, 3 décembre 2026) : une seule voie d'entrée par
            # préparation. Le cas « structure + description des modifications » (substitution
            # aza-β³ dans un peptide tiré d'un complexe) sera conçu le moment venu.
            raise ConfigurationError(_TWO_ROUTES)
        if self.sequence_notation is not None and self.sequence_notation not in SEQUENCE_NOTATIONS:
            raise ConfigurationError(
                f"Mode de lecture inconnu : {self.sequence_notation!r} "
                f"(modes acceptés : {', '.join(SEQUENCE_NOTATIONS)})"
            )

    def input_route(self) -> InputRoute | None:
        """Voie d'entrée lue dans le champ d'entrée présent ; `None` si aucune entrée n'est donnée.

        Jamais devinée : `sequence` donne la voie séquence, `input_structure` la voie
        structure 3D, et les deux ensemble sont refusés, à la construction comme ici (la
        configuration reste modifiable après sa construction).
        """
        if self.sequence is not None and self.input_structure is not None:
            raise ConfigurationError(_TWO_ROUTES)
        if self.sequence is not None:
            return InputRoute.SEQUENCE
        if self.input_structure is not None:
            return InputRoute.STRUCTURE_3D
        return None

    def missing_decisions(self) -> list[str]:
        """Retourne la liste des choix encore à faire avant une préparation."""
        missing: list[str] = []
        if self.sequence is None and self.input_structure is None:
            missing.append("entrée (séquence ou structure 3D)")
        if self.input_structure is not None:
            if self.structure_selection is None:
                missing.append("sélection dans la structure (bloc structure_selection)")
            else:
                missing.extend(self.structure_selection.missing_decisions())
        if self.sequence is not None and self.sequence_notation is None:
            missing.append("mode de lecture de la séquence (code à une lettre ou à trois lettres)")
        if self.engine is None:
            missing.append("moteur de simulation")
        if self.forcefield is None:
            missing.append("champ de force")
        if self.water_model is None:
            missing.append("modèle d'eau")
        if self.goal is None:
            missing.append("objectif (peptide libre ou complexe peptide–récepteur)")
        if self.ph is None:
            missing.append("pH de référence")
        if self.goal is SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX and self.receptor is None:
            missing.append("récepteur (structure ou code PDB)")
        if self.input_route() is not InputRoute.STRUCTURE_3D:
            # Une structure importée n'est pas construite : son bloc `build` est sans objet.
            missing.extend(self.build.missing_decisions())
        missing.extend(
            f"note pour {label} (`notes[{key!r}]`)" for key, label in self.missing_notes()
        )
        return missing

    def missing_notes(self) -> list[tuple[str, str]]:
        """Décisions prises sans source versionnée et dont la note manque (Q-M10-7 (a)).

        Une note de `notes` est obligatoire pour chaque choix de l'utilisateur qu'aucune source
        versionnée ne justifie : le pH de référence, chaque état de protonation imposé (qui
        l'emporte sur un pKa sourcé), les décisions de construction, et les quatre valeurs de
        solvatation sans source (marge, concentration en sel, distances minimales de placement
        des ions, graine). Les autres champs n'en demandent pas : soit leur valeur est la seule
        admise et l'étape la vérifie (forme de la boîte, méthode du nombre d'ions, pavage), soit
        la source est déjà exigée champ par champ (`ProtocolSpec`, où `SourcedValue` refuse une
        valeur sans justification).

        La note est réclamée pour une valeur **prise**, jamais pour une décision encore ouverte :
        une valeur absente est déjà listée comme décision manquante, et il n'y a rien à
        justifier. Une note ne vaut jamais source (arbitrage de Firas du 23 décembre 2026,
        Q-M10.0-6) : les distances minimales des ions restent « règle provisoire, à sourcer »
        dans le rapport, note ou pas.

        Retourne la liste des couples (clé attendue dans `notes`, libellé de la décision), dans
        un ordre fixe.
        """
        expected: list[tuple[str, str]] = []
        if self.ph is not None:
            expected.append(("ph", "le pH de référence"))
        for position in self.protonation:
            expected.append((f"protonation.{position}", f"l'état de protonation imposé {position}"))
        if self.input_route() is not InputRoute.STRUCTURE_3D:
            for key, label in BuildSpec.LABELS.items():
                if getattr(self.build, key) is not None:
                    expected.append((f"build.{key}", f"la {label}"))
            if self.build.proline_puckers:
                expected.append(("build.proline_puckers", "les puckers de proline déclarés"))
            if self.build.declared_rotamers:
                # Choix par résidu, comme les puckers : le rotamère vient de la bibliothèque
                # versionnée, son choix pour ce résidu non (revue de code de M10.1).
                expected.append(("build.declared_rotamers", "les rotamères déclarés"))
            # Étape 11B : la substitution elle-même, ses trois torsions et l'invertomère de son
            # azote sont des choix de l'utilisateur qu'aucune source ne justifie — aucune
            # valeur d'équilibre des torsions d'un squelette aza n'est publiée dans une source
            # lue (M11.0), et l'invertomère est déclaré comme un pucker de proline.
            if self.build.aza_substitutions:
                expected.append(("build.aza_substitutions", "les substitutions aza-β³ déclarées"))
            if self.build.aza_torsions:
                expected.append(("build.aza_torsions", "les torsions du squelette aza déclarées"))
            if self.build.aza_invertomers:
                expected.append(
                    ("build.aza_invertomers", "les invertomères de l'azote substitué déclarés")
                )
        for key, label in SOLVATION_NOTE_LABELS.items():
            if getattr(self.solvation, key) is not None:
                expected.append((f"solvation.{key}", label))
        # Une note absente, nulle, qui n'est pas un texte, ou blanche, manque (revue de code n° 3
        # de M10.1 : `str(None)` donnait le texte « None », compté comme une note).
        return [(key, label) for key, label in expected if not _is_written(self.notes.get(key))]

    def require_complete(self) -> None:
        """Lève `ConfigurationError` si un choix manque."""
        missing = self.missing_decisions()
        if missing:
            raise ConfigurationError("Configuration incomplète : " + ", ".join(missing))

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["engine"] = self.engine.value if self.engine else None
        data["goal"] = self.goal.value if self.goal else None
        data["validation_level"] = int(self.validation_level)
        data["build"] = self.build.to_dict()
        data["protocol"] = self.protocol.to_dict()
        data["structure_selection"] = (
            None if self.structure_selection is None else self.structure_selection.to_dict()
        )
        route = self.input_route()
        # Inscrite pour le rapport, relue et vérifiée par `from_dict`, jamais un choix : sans
        # entrée (modèle de configuration), la clé n'est pas écrite, pour ne pas la proposer.
        if route is not None:
            data[ROUTE_KEY] = route.value
        return data

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PrepConfig:
        known = set(cls.__dataclass_fields__) | {ROUTE_KEY}
        unknown = set(data) - known
        if unknown:
            raise ConfigurationError(f"Clés inconnues dans la configuration : {sorted(unknown)}")
        values = dict(data)
        declared_route = values.pop(ROUTE_KEY, None)
        # `sequence_notation` : son propre contrôle (`__post_init__`, « Mode de lecture inconnu »)
        # refuse déjà toute valeur hors des modes admis, texte ou non.
        _check_scalar_types(cls, values, "", checked_elsewhere=frozenset({"sequence_notation"}))
        try:
            if values.get("engine") is not None:
                values["engine"] = Engine(values["engine"])
            if values.get("goal") is not None:
                values["goal"] = SimulationGoal(values["goal"])
            if values.get("validation_level") is not None:
                values["validation_level"] = ValidationLevel(values["validation_level"])
            if values.get("protonation") is None:
                values["protonation"] = {}
            if not isinstance(values["protonation"], dict):
                raise ConfigurationError("`protonation` doit être un dictionnaire")
            values["protonation"] = {str(k): v for k, v in values["protonation"].items()}
            values["notes"] = _notes_from_yaml(values.get("notes"))
            if values.get("structure_selection") is not None:
                values["structure_selection"] = StructureSelection.from_dict(
                    values["structure_selection"]
                )
            if "solvation" in values:
                solvation = values["solvation"] or {}
                if not isinstance(solvation, dict):
                    raise ConfigurationError("`solvation` doit être un dictionnaire")
                _check_scalar_types(
                    SolvationSpec, solvation, "solvation.", checked_elsewhere=frozenset()
                )
                values["solvation"] = SolvationSpec(**solvation)
            if "build" in values:
                build = values["build"] or {}
                if not isinstance(build, dict):
                    raise ConfigurationError("`build` doit être un dictionnaire")
                values["build"] = BuildSpec.from_dict(build)
            if "protocol" in values:
                protocol = values["protocol"] or {}
                if not isinstance(protocol, dict):
                    raise ConfigurationError("`protocol` doit être un dictionnaire")
                values["protocol"] = ProtocolSpec.from_dict(protocol)
        except (ValueError, TypeError) as exc:
            raise ConfigurationError(str(exc)) from exc
        config = cls(**values)
        _check_declared_route(declared_route, config.input_route())
        return config

    def to_yaml(self, path: Path) -> None:
        path.write_text(
            yaml.safe_dump(self.to_dict(), allow_unicode=True, sort_keys=False), encoding="utf-8"
        )

    @classmethod
    def from_yaml(cls, path: Path) -> PrepConfig:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        if not isinstance(data, dict):
            raise ConfigurationError(f"{path} ne contient pas un dictionnaire YAML")
        return cls.from_dict(data)


_SCALAR_TYPES: dict[object, tuple[tuple[type, ...], str]] = {
    str | None: ((str,), "un texte"),
    float | None: ((int, float), "un nombre"),
    int | None: ((int,), "un entier"),
    bool | None: ((bool,), "un booléen (true ou false)"),
}
"""Champs simples vérifiés à la lecture d'un YAML : types admis et libellé du refus."""


def _check_scalar_types(
    cls: type, values: Mapping[str, Any], prefix: str, *, checked_elsewhere: frozenset[str]
) -> None:
    """Valeur simple lue dans un YAML : du type de l'annotation de son champ, sinon refus nommé.

    Revues de code n° 4 et 6 de M10.1 : une valeur mal typée (`sequence: 1234`,
    `build.conformation: [extended]`, `solvation.margin_angstrom: "12"`) arrivait jusqu'à
    l'étape qui s'en sert et levait une exception Python (`AttributeError`, `TypeError`) au lieu
    d'un refus nommé. Seuls les champs simples (texte, nombre, entier, booléen) sont vérifiés
    ici, et une valeur absente (`None`) reste une décision manquante ; les blocs et les
    énumérations ont leur propre lecture. Un booléen n'est jamais lu comme un nombre, ni un
    nombre comme un booléen. Le domaine des valeurs reste vérifié par l'étape qui s'en sert.
    `checked_elsewhere` nomme les champs dont la valeur est déjà refusée, type compris, par
    leur propre contrôle, qui garde alors son message.
    """
    hints = get_type_hints(cls)
    for key, value in values.items():
        expected = _SCALAR_TYPES.get(hints.get(key))
        if expected is None or value is None or key in checked_elsewhere:
            continue
        accepted, label = expected
        if isinstance(value, bool) and bool not in accepted:
            valid = False
        else:
            valid = isinstance(value, accepted)
        if not valid:
            raise ConfigurationError(f"`{prefix}{key}` doit être {label} (valeur lue : {value!r})")


def _is_written(note: object) -> bool:
    """Une note compte si elle est un texte non blanc ; rien d'autre n'en tient lieu."""
    return isinstance(note, str) and bool(note.strip())


def _notes_from_yaml(notes: object) -> dict[str, Any]:
    """Bloc `notes` lu dans un YAML : un dictionnaire de textes.

    Un bloc vide (`notes:` sans valeur) vaut l'absence de notes, comme pour `protonation` ; un
    bloc qui n'est pas un dictionnaire, ou une note qui n'est ni un texte ni vide, est refusé
    par son nom (revue de code n° 3 de M10.1 : `missing_notes` levait une `AttributeError`).
    Une note vide est gardée telle quelle : `missing_notes` la compte comme manquante et
    `missing_decisions` la nomme.
    """
    if notes is None:
        return {}
    if not isinstance(notes, dict):
        raise ConfigurationError(
            f"`notes` doit être un dictionnaire de textes (valeur lue : {type(notes).__name__})"
        )
    for key, note in notes.items():
        if note is not None and not isinstance(note, str):
            raise ConfigurationError(
                f"`notes[{str(key)!r}]` doit être un texte (valeur lue : {note!r})"
            )
    return {str(key): note for key, note in notes.items()}


def _check_declared_route(declared: object, derived: InputRoute | None) -> None:
    """Vérifie la voie inscrite dans un YAML contre celle lue dans le champ d'entrée.

    La clé est facultative (`None` : rien à vérifier). Présente, elle doit nommer une voie
    connue, disponible, et identique à celle du champ d'entrée : jamais l'une ne remplace
    l'autre.
    """
    if declared is None:
        return
    try:
        route = InputRoute(declared) if isinstance(declared, str) else None
    except ValueError:
        route = None
    if route is None:
        accepted = ", ".join(r.value for r in InputRoute)
        raise ConfigurationError(
            f"`{ROUTE_KEY}` inconnue : {declared!r} (voies connues : {accepted})"
        )
    if route is InputRoute.CHEMICAL_STRUCTURE:
        raise ConfigurationError(
            f"`{ROUTE_KEY}` : la {INPUT_ROUTE_LABELS[route]} n'est pas encore disponible "
            "(étape 11A) ; aucune configuration ne peut la déclarer"
        )
    if route is not derived:
        found = "aucune entrée" if derived is None else INPUT_ROUTE_LABELS[derived]
        raise ConfigurationError(
            f"`{ROUTE_KEY}` incohérente : {INPUT_ROUTE_LABELS[route]} déclarée, mais le champ "
            f"d'entrée donne {found}"
        )
