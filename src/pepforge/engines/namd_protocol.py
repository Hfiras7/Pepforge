"""Protocole NAMD du peptide libre solvaté : configurations, manifeste, scripts (étape 9).

Arbitrages de Firas du 21 décembre 2026 (cadrage de l'étape 9, section 9 ; présentation M9.0,
section 12) :

- `plan_protocol` lit le `ProtocolSpec` (choix d'étude, chacun avec sa source) et le refuse
  s'il manque un champ, une source, ou si une valeur sort de son domaine : durée qui ne tombe
  pas sur un nombre entier de pas, graines répétées, moins de deux répliques, ordre PME absent
  (Q-M9-25), contraintes de position autres que `none` (Q-M9-6 en attente) ;
- `write_protocol` écrit, sans rien lancer : point unique PME (`run 0`), minimisation
  (gradient conjugué, `minimize N`), puis pour chaque réplique NVT, NPT et production
  (production d'étude refusée tant que nbxmod 5 n'est pas recoupé, Q-M9-16) ; chaque
  configuration écrit tous ses mots-clés, chacun précédé de sa source ; un manifeste
  (`protocole.yaml`) porte les mots-clés attendus de chaque phase, relus par `protocol.files` ;
  deux scripts de pilotage (Linux et Windows) lancent chaque phase puis `pepforge check-run`
  et s'arrêtent au premier échec (Q-M9-15 (A)) ;
- `read_namd_config` relit une configuration écrite, pour la comparaison « attendu contre
  produit ».

Les réglages du champ de force et du moteur sont lus dans `engines/data/namd_protocol.yaml`
(et `namd_single_point.yaml` pour ceux de Lee 2016), jamais codés ici.
"""

from __future__ import annotations

import hashlib
import re
import shutil
from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from functools import cache
from pathlib import Path
from typing import Any

import yaml

from pepforge.config import PROTOCOL_PURPOSES, ProtocolSpec, SourcedValue
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd_single_point import PRM_NAME, Setting, load_single_point_table
from pepforge.engines.namd_solvation import read_cell
from pepforge.engines.namd_tools import load_tools_table
from pepforge.exceptions import (
    ConfigurationError,
    ReferenceDataError,
    UnsupportedFeatureError,
)
from pepforge.report.journal import Journal

DATA_FILE = Path(__file__).parent / "data" / "namd_protocol.yaml"
TOPPAR_PRM = Path(__file__).parent.parent / "forcefields" / "data" / "charmm36m" / PRM_NAME

MANIFEST = "protocole.yaml"
OUTPUT_DIR = "sorties"
PSF_NAME = "systeme.psf"
PDB_NAME = "systeme.pdb"
WATER_PRM_NAME = "eau_ions_parametres.prm"
LINUX_SCRIPT = "lancer.sh"
WINDOWS_SCRIPT = "lancer.ps1"

SINGLE_POINT = "point_unique"
MINIMIZATION = "minimisation"
NVT, NPT, PRODUCTION = "nvt", "npt", "production"
DYNAMICS_KINDS = (NVT, NPT, PRODUCTION)

TEST_HEADER = (
    "ProtocolSpec de TEST, déclaré comme tel : jamais repris pour la production "
    "(ajout 1 de Firas, 21 décembre 2026)."
)
PRODUCTION_BLOCKED = (
    "production d'étude non écrite : exclude scaled1-4 / nbxmod 5 non recoupé, bloquant pour la "
    "production jusqu'au dépôt de la documentation de CHARMM (arbitrage Q-M9-16)"
)
RESTRAINTS_NONE = "none"


# ------------------------------------------------------------------ table versionnée


@dataclass(frozen=True)
class MinimizationRule:
    last_steps: int
    max_fraction: Decimal
    source: str


@dataclass(frozen=True)
class EquilibrationRules:
    tiling_tolerance: float
    tiling_max_fraction: float
    tiling_source: str
    stability_blocks: int
    stability_columns: tuple[str, ...]
    stability_max_standard_errors: float
    stability_source: str
    image_report: float
    image_report_source: str
    image_rule_source: str
    patch_guard_source: str
    blocking_source: str
    """Méthode des blocs rapportée sans verdict à côté de la règle (Q-M9.3-8 (a))."""


@dataclass(frozen=True)
class ProtocolTable:
    """Contenu de `namd_protocol.yaml` (et réglages repris de `namd_single_point.yaml`)."""

    base: tuple[Setting, ...]
    common: tuple[Setting, ...]
    dynamics: tuple[Setting, ...]
    pressure: tuple[Setting, ...]
    not_written: dict[str, str]
    required_keywords: tuple[str, ...]
    """Mots-clés fixés par un arbitrage, exigés dans les réglages écrits (B12)."""

    limitations: tuple[str, ...]
    minimization_rule: MinimizationRule
    equilibration: EquilibrationRules
    patterns: dict[str, re.Pattern[str]]
    pairlist_source: str
    pairlist_nonzero_source: str
    """Texte écrit à côté du compte quand il n'est pas nul (Q-M9-32)."""

    margin_violation_limitation: str
    max_rigid_timestep_fs: Decimal
    """Borne de `protocol.timestep_constraints` avec rigidBonds all (Q-M9.3-1 (a))."""

    max_rigid_timestep_source: str
    setup: dict[str, dict[str, Setting]]
    """Phase d'installation → mot-clé → réglage lu dans `setup_phases` (M9.3.3)."""


SETUP_KEYWORDS: dict[str, tuple[str, ...]] = {
    SINGLE_POINT: ("temperature", "run"),
    MINIMIZATION: ("temperature",),
}
"""Mots-clés que `build_phases` lit dans `setup_phases` pour chaque phase d'installation : chacun
est exigé, et aucun autre n'est admis, le code ne sachant où l'écrire (critère 1 de l'étape 9)."""


def _settings(raw: Any, where: str) -> tuple[Setting, ...]:
    if not isinstance(raw, list) or not raw:
        raise ReferenceDataError(f"{DATA_FILE.name} : section {where} vide")
    out = []
    for item in raw:
        if not isinstance(item, dict) or not str(item.get("source", "")).strip():
            raise ReferenceDataError(f"{DATA_FILE.name} : {where} : réglage sans source")
        out.append(Setting(str(item["keyword"]), str(item["value"]), str(item["source"])))
    return tuple(out)


def _setup_phases(raw: Any) -> dict[str, dict[str, Setting]]:
    """Section `setup_phases` : chaque mot-clé de `SETUP_KEYWORDS` exigé, une fois, avec une
    valeur et une source non vides ; tout écart est refusé, fichier, phase et mot-clé nommés."""
    where = f"{DATA_FILE.name} : setup_phases"
    if not isinstance(raw, dict):
        raise ReferenceDataError(f"{where} : section absente ou mal formée")
    unknown = sorted(str(name) for name in raw if name not in SETUP_KEYWORDS)
    if unknown:
        raise ReferenceDataError(f"{where} : phase inconnue {', '.join(unknown)}")
    out: dict[str, dict[str, Setting]] = {}
    for phase, expected in SETUP_KEYWORDS.items():
        items = raw.get(phase)
        if not isinstance(items, list):
            raise ReferenceDataError(f"{where}.{phase} absente ou mal formée")
        found: dict[str, Setting] = {}
        for item in items:
            entry = item if isinstance(item, dict) else {}
            keyword = str(entry.get("keyword") or "").strip()
            value = "" if entry.get("value") is None else str(entry["value"]).strip()
            source = " ".join(str(entry.get("source") or "").split())
            if keyword not in expected:
                raise ReferenceDataError(
                    f"{where}.{phase} : mot-clé {keyword or '(vide)'} que le code n'écrit pas"
                )
            if keyword in found:
                raise ReferenceDataError(f"{where}.{phase}.{keyword} en double")
            if not value or not source:
                raise ReferenceDataError(f"{where}.{phase}.{keyword} sans valeur ou sans source")
            found[keyword] = Setting(keyword, value, source)
        missing = [keyword for keyword in expected if keyword not in found]
        if missing:
            raise ReferenceDataError(f"{where}.{phase} : {', '.join(missing)} absent")
        out[phase] = found
    return out


@cache
def load_protocol_table() -> ProtocolTable:
    raw = yaml.safe_load(DATA_FILE.read_text(encoding="utf-8"))
    try:
        excluded = {str(k).lower() for k in raw["single_point_settings_excluded"]}
        base = tuple(
            s for s in load_single_point_table().settings if s.keyword.lower() not in excluded
        )
        minimization = raw["minimization_rule"]
        eq = raw["equilibration_rules"]
        logs = raw["log_patterns"]
        bounds = raw["check_bounds"]
        table = ProtocolTable(
            base=base,
            common=_settings(raw["common"], "common"),
            dynamics=_settings(raw["dynamics"], "dynamics"),
            pressure=_settings(raw["pressure"], "pressure"),
            not_written={str(x["keyword"]): str(x["reason"]) for x in raw["not_written"]},
            required_keywords=tuple(str(x) for x in raw["required_keywords"]),
            limitations=tuple(" ".join(str(x).split()) for x in raw["limitations"]),
            minimization_rule=MinimizationRule(
                int(minimization["last_steps"]),
                Decimal(str(minimization["max_fraction_of_total_drop"])),
                " ".join(str(minimization["source"]).split()),
            ),
            equilibration=EquilibrationRules(
                float(eq["tiling_tolerance_angstrom"]),
                float(eq["tiling_max_fraction"]),
                " ".join(str(eq["tiling_source"]).split()),
                int(eq["stability_blocks"]),
                tuple(str(c) for c in eq["stability_columns"]),
                float(eq["stability_max_standard_errors"]),
                " ".join(str(eq["stability_source"]).split()),
                float(eq["image_report_angstrom"]),
                " ".join(str(eq["image_report_source"]).split()),
                " ".join(str(eq["image_rule_source"]).split()),
                " ".join(str(eq["patch_guard_source"]).split()),
                " ".join(str(eq["blocking_source"]).split()),
            ),
            patterns={
                key: re.compile(str(value))
                for key, value in logs.items()
                if not key.endswith("_source") and key != "margin_violation_limitation"
            },
            pairlist_source=" ".join(str(logs["pairlist_source"]).split()),
            pairlist_nonzero_source=" ".join(str(logs["pairlist_nonzero_source"]).split()),
            margin_violation_limitation=" ".join(str(logs["margin_violation_limitation"]).split()),
            max_rigid_timestep_fs=Decimal(str(bounds["max_rigid_timestep_fs"])),
            max_rigid_timestep_source=" ".join(str(bounds["max_rigid_timestep_source"]).split()),
            setup=_setup_phases(raw.get("setup_phases")),
        )
    except (KeyError, TypeError, ValueError, re.error, InvalidOperation) as error:
        raise ReferenceDataError(f"{DATA_FILE.name} : entrée mal formée ({error!r})") from None
    if not table.max_rigid_timestep_fs > 0 or not table.max_rigid_timestep_source:
        raise ReferenceDataError(
            f"{DATA_FILE.name} : check_bounds : borne du pas non positive ou sans source"
        )
    keywords = [s.keyword.lower() for s in (*table.base, *table.common, *table.dynamics)]
    keywords += [s.keyword.lower() for s in table.pressure]
    if len(set(keywords)) != len(keywords):
        raise ReferenceDataError(f"{DATA_FILE.name} : mot-clé en double")
    for banned in table.not_written:
        if banned.lower() in keywords:
            raise ReferenceDataError(f"{DATA_FILE.name} : {banned} écrit et déclaré non écrit")
    for required in table.required_keywords:
        if required.lower() not in keywords:
            raise ReferenceDataError(
                f"{DATA_FILE.name} : mot-clé exigé {required} absent des réglages écrits "
                "(renommé ou retiré)"
            )
    written_everywhere = {s.keyword.lower() for s in (*table.base, *table.common)}
    for phase, settings in table.setup.items():
        for keyword in settings:
            if keyword.lower() in written_everywhere:
                raise ReferenceDataError(
                    f"{DATA_FILE.name} : setup_phases.{phase}.{keyword} : mot-clé en double "
                    "(déjà écrit par les réglages communs)"
                )
    return table


# ------------------------------------------------------------------ plan du protocole


@dataclass(frozen=True)
class ReplicaSeeds:
    nvt: int
    npt: int
    production: int


@dataclass(frozen=True)
class ProtocolPlan:
    """`ProtocolSpec` vérifié : valeurs écrites telles que déclarées, durées en pas exacts."""

    purpose: str
    values: dict[str, str]
    """Champ → valeur telle qu'écrite dans les configurations (`str(Decimal)` ou entier)."""

    sources: dict[str, str]
    steps: dict[str, int]
    """`minimization`, `nvt`, `npt`, `production` → nombre de pas."""

    replicas: int
    seeds: tuple[ReplicaSeeds, ...]
    outputs: dict[str, int]
    throughput_reference: str

    @property
    def is_test(self) -> bool:
        return self.purpose == "test"


def _number(value: SourcedValue, name: str) -> Decimal:
    if isinstance(value.value, bool) or not isinstance(value.value, (int, float, str)):
        raise ConfigurationError(f"`protocol.{name}` : nombre attendu, lu {value.value!r}")
    try:
        number = Decimal(str(value.value))
    except InvalidOperation:
        raise ConfigurationError(f"`protocol.{name}` : nombre illisible {value.value!r}") from None
    if not number.is_finite() or number <= 0:
        raise ConfigurationError(f"`protocol.{name}` : valeur strictement positive attendue")
    return number


def _integer(value: SourcedValue, name: str) -> int:
    if isinstance(value.value, bool) or not isinstance(value.value, int):
        raise ConfigurationError(f"`protocol.{name}` : entier attendu, lu {value.value!r}")
    if value.value <= 0:
        raise ConfigurationError(f"`protocol.{name}` : entier strictement positif attendu")
    return value.value


def _steps(duration_ps: Decimal, timestep_fs: Decimal, name: str) -> int:
    steps = duration_ps * 1000 / timestep_fs
    if steps != steps.to_integral_value():
        raise ConfigurationError(
            f"`protocol.{name}` : {duration_ps} ps ne tombe pas sur un nombre entier de pas de "
            f"{timestep_fs} fs ({steps} pas) : refusé, jamais arrondi"
        )
    return int(steps)


def _seeds(value: SourcedValue, replicas: int) -> tuple[ReplicaSeeds, ...]:
    raw = value.value
    if not isinstance(raw, (list, tuple)) or len(raw) != replicas:
        raise ConfigurationError(
            f"`protocol.seeds` : une entrée par réplique attendue ({replicas}), lu {raw!r}"
        )
    out = []
    for k, entry in enumerate(raw, start=1):
        if not isinstance(entry, dict) or set(entry) != set(DYNAMICS_KINDS):
            raise ConfigurationError(
                f"`protocol.seeds` : réplique {k} : graines {{nvt, npt, production}} attendues"
            )
        for kind in DYNAMICS_KINDS:
            seed = entry[kind]
            if isinstance(seed, bool) or not isinstance(seed, int) or seed <= 0:
                raise ConfigurationError(
                    f"`protocol.seeds` : réplique {k}, {kind} : entier positif attendu "
                    "(guide p. 87), jamais l'horloge"
                )
        out.append(ReplicaSeeds(entry[NVT], entry[NPT], entry[PRODUCTION]))
    flat = [s for r in out for s in (r.nvt, r.npt, r.production)]
    if len(set(flat)) != len(flat):
        raise ConfigurationError("`protocol.seeds` : graines répétées (toutes distinctes, Q-M9-20)")
    return tuple(out)


NUMBER_FIELDS = (
    "temperature_kelvin",
    "pressure_bar",
    "timestep_fs",
    "langevin_damping_per_ps",
    "piston_period_fs",
    "piston_decay_fs",
    "pme_grid_spacing_angstrom",
    "pairlistdist_angstrom",
)
INTEGER_FIELDS = (
    "pme_interp_order",
    "minimization_steps",
    "setup_seed",
    "replicas",
    "output_energies_steps",
    "output_xst_steps",
    "output_dcd_steps",
    "output_restart_steps",
    "output_pairlists_steps",
)


def plan_protocol(spec: ProtocolSpec) -> ProtocolPlan:
    """Vérifie le `ProtocolSpec` ; `ConfigurationError` nommée au premier défaut, jamais un
    complément. Contraintes de position autres que `none` : `UnsupportedFeatureError`."""
    missing = spec.missing_decisions()
    if missing:
        raise ConfigurationError("protocole incomplet : " + ", ".join(missing))
    if spec.purpose not in PROTOCOL_PURPOSES:  # garde nommée, déjà vérifiée par ProtocolSpec
        raise ConfigurationError(f"usage du protocole inconnu : {spec.purpose!r}")
    values: dict[str, str] = {}
    sources: dict[str, str] = {}
    numbers: dict[str, Decimal] = {}
    for name in NUMBER_FIELDS:
        field: SourcedValue = getattr(spec, name)
        numbers[name] = _number(field, name)
        values[name] = str(numbers[name])
        sources[name] = field.source
    integers: dict[str, int] = {}
    for name in INTEGER_FIELDS:
        field = getattr(spec, name)
        integers[name] = _integer(field, name)
        values[name] = str(integers[name])
        sources[name] = field.source
    cutoff = Decimal(next(s.value for s in load_protocol_table().base if s.keyword == "cutoff"))
    if numbers["pairlistdist_angstrom"] < cutoff:
        raise ConfigurationError(
            f"`protocol.pairlistdist_angstrom` {numbers['pairlistdist_angstrom']} < cutoff "
            f"{cutoff} (guide p. 197)"
        )
    if integers["replicas"] < 2:
        raise ConfigurationError(
            "`protocol.replicas` : au moins deux répliques (checklist 04 « plusieurs », Q-M9-14)"
        )
    restraints = spec.position_restraints
    assert restraints is not None  # missing_decisions vide
    if restraints.value != RESTRAINTS_NONE:
        raise UnsupportedFeatureError(
            f"contraintes de position {restraints.value!r} : seule « none » est prise en charge "
            "tant que le job Solution Builder n'est pas déposé (Q-M9-6)"
        )
    values["position_restraints"], sources["position_restraints"] = (
        RESTRAINTS_NONE,
        restraints.source,
    )
    timestep = numbers["timestep_fs"]
    steps = {"minimization": integers["minimization_steps"]}
    for kind, name in ((NVT, "nvt_ps"), (NPT, "npt_ps"), (PRODUCTION, "production_ps")):
        field = getattr(spec, name)
        steps[kind] = _steps(_number(field, name), timestep, name)
        values[name], sources[name] = str(_number(field, name)), field.source
    seeds_field = spec.seeds
    assert seeds_field is not None
    seeds = _seeds(seeds_field, integers["replicas"])
    if integers["setup_seed"] in {s for r in seeds for s in (r.nvt, r.npt, r.production)}:
        raise ConfigurationError(
            "`protocol.setup_seed` : graine déjà prise par une phase dynamique (toutes "
            "distinctes, Q-M9-20)"
        )
    sources["seeds"] = seeds_field.source
    throughput = spec.throughput_reference
    assert throughput is not None
    if not isinstance(throughput.value, str) or not throughput.value.strip():
        raise ConfigurationError("`protocol.throughput_reference` : texte attendu")
    sources["throughput_reference"] = throughput.source
    outputs = {
        "outputEnergies": integers["output_energies_steps"],
        "xstFreq": integers["output_xst_steps"],
        "dcdFreq": integers["output_dcd_steps"],
        "restartFreq": integers["output_restart_steps"],
        "outputPairlists": integers["output_pairlists_steps"],
    }
    assert spec.purpose is not None
    return ProtocolPlan(
        spec.purpose,
        values,
        sources,
        steps,
        integers["replicas"],
        seeds,
        outputs,
        throughput.value.strip(),
    )


# ------------------------------------------------------------------ phases et mots-clés


@dataclass(frozen=True)
class Phase:
    name: str
    kind: str
    """`point_unique`, `minimisation`, `nvt`, `npt` ou `production`."""

    replica: int | None
    keywords: tuple[tuple[str, str, str], ...]
    """(mot-clé, valeur, source), dans l'ordre d'écriture."""

    needs: tuple[str, ...]
    """Fichiers produits par une phase précédente que celle-ci lit (chemins relatifs)."""

    def expected(self) -> list[tuple[str, str]]:
        return [(k, v) for k, v, _ in self.keywords]


def _out(name: str) -> str:
    return f"{OUTPUT_DIR}/{name}"


def _cell_keywords(cell_path: Path) -> list[tuple[str, str, str]]:
    cell = read_cell(cell_path)
    source = "cellule de l'étape 8 (cellule.namd relue) ; guide p. 82"
    out = [
        (f"cellBasisVector{k}", " ".join(f"{x:.4f}" for x in vector), source)
        for k, vector in enumerate(cell.vectors, start=1)
    ]
    out.append(("cellOrigin", " ".join(f"{x:.4f}" for x in cell.origin), source))
    return out


def _base_keywords(plan: ProtocolPlan, table: ProtocolTable) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = [
        ("structure", PSF_NAME, "système solvaté de l'étape 8 (.psf X-PLOR relu)"),
        ("coordinates", PDB_NAME, "système solvaté de l'étape 8 (.pdb de psfgen)"),
    ]
    for setting in table.base:
        out.append((setting.keyword, setting.value, " ".join(setting.source.split())))
        if setting.keyword.lower() == "paratypecharmm":
            out.append(("parameters", PRM_NAME, "toppar figé, SHA-256 contrôlé à la copie"))
            out.append(("parameters", WATER_PRM_NAME, "eau et ions dérivés du .str figé (étape 8)"))
    out.append(
        (
            "pairlistdist",
            plan.values["pairlistdist_angstrom"],
            plan.sources["pairlistdist_angstrom"],
        )
    )
    out += [(s.keyword, s.value, " ".join(s.source.split())) for s in table.common]
    out.append(
        (
            "PMEGridSpacing",
            plan.values["pme_grid_spacing_angstrom"],
            plan.sources["pme_grid_spacing_angstrom"],
        )
    )
    out.append(
        ("PMEInterpOrder", plan.values["pme_interp_order"], plan.sources["pme_interp_order"])
    )
    return out


def _outputs(plan: ProtocolPlan, keys: tuple[str, ...]) -> list[tuple[str, str, str]]:
    labels = {
        "outputEnergies": "output_energies_steps",
        "xstFreq": "output_xst_steps",
        "dcdFreq": "output_dcd_steps",
        "restartFreq": "output_restart_steps",
        "outputPairlists": "output_pairlists_steps",
    }
    return [(k, str(plan.outputs[k]), plan.sources[labels[k]]) for k in keys]


def build_phases(plan: ProtocolPlan, cell_path: Path) -> tuple[Phase, ...]:
    """Toutes les phases du protocole, dans l'ordre de lancement."""
    table = load_protocol_table()
    base = _base_keywords(plan, table)
    cell = _cell_keywords(cell_path)
    setup = {
        phase: {k: (s.keyword, s.value, s.source) for k, s in settings.items()}
        for phase, settings in table.setup.items()
    }
    phases: list[Phase] = []
    phases.append(
        Phase(
            SINGLE_POINT,
            SINGLE_POINT,
            None,
            tuple(
                [
                    *base,
                    *cell,
                    setup[SINGLE_POINT]["temperature"],
                    (
                        "seed",
                        plan.values["setup_seed"],
                        plan.sources["setup_seed"]
                        + " ; guide p. 87 (sans graine écrite, NAMD en tire une de l'horloge :"
                        " relevé M9.1 ; aucune valeur tirée de l'horloge, Q-M9-31)",
                    ),
                    ("outputName", _out(SINGLE_POINT), "sorties : contrôle, pas une structure"),
                    setup[SINGLE_POINT]["run"],
                ]
            ),
            (),
        )
    )
    phases.append(
        Phase(
            MINIMIZATION,
            MINIMIZATION,
            None,
            tuple(
                [
                    *base,
                    *cell,
                    setup[MINIMIZATION]["temperature"],
                    (
                        "seed",
                        plan.values["setup_seed"],
                        plan.sources["setup_seed"]
                        + " ; guide p. 87 (sans graine écrite, NAMD en tire une de l'horloge :"
                        " relevé M9.1 ; aucune valeur tirée de l'horloge, Q-M9-31)",
                    ),
                    *_outputs(plan, ("outputEnergies",)),
                    ("outputName", _out(MINIMIZATION), "sorties de la minimisation"),
                    (
                        "minimize",
                        str(plan.steps["minimization"]),
                        plan.sources["minimization_steps"]
                        + " ; gradient conjugué (guide p. 86, arbitrage Q-M9-9)",
                    ),
                ]
            ),
            (),
        )
    )
    temperature = plan.values["temperature_kelvin"]
    t_source = plan.sources["temperature_kelvin"]
    dynamics = [(s.keyword, s.value, " ".join(s.source.split())) for s in table.dynamics]
    pressure_settings = [(s.keyword, s.value, " ".join(s.source.split())) for s in table.pressure]
    timestep = ("timestep", plan.values["timestep_fs"], plan.sources["timestep_fs"])
    damping = (
        "langevinDamping",
        plan.values["langevin_damping_per_ps"],
        plan.sources["langevin_damping_per_ps"],
    )
    for k, seeds in enumerate(plan.seeds, start=1):
        previous = _out(MINIMIZATION)
        for kind, seed in ((NVT, seeds.nvt), (NPT, seeds.npt), (PRODUCTION, seeds.production)):
            name = f"{kind}_r{k}"
            keys: list[tuple[str, str, str]] = list(base)
            if kind == NVT:
                keys += cell
                keys += [
                    (
                        "binCoordinates",
                        f"{previous}.coor",
                        "sortie de la minimisation (guide p. 27)",
                    ),
                    (
                        "temperature",
                        temperature,
                        t_source + " ; vitesses tirées au départ (Q-M9-19 (a), guide p. 87)",
                    ),
                ]
                needs: tuple[str, ...] = (f"{previous}.coor",)
            else:
                keys += [
                    ("binCoordinates", f"{previous}.coor", "phase précédente (guide p. 27)"),
                    ("binVelocities", f"{previous}.vel", "phase précédente (guide p. 27)"),
                    ("extendedSystem", f"{previous}.xsc", "cellule de la phase précédente (p. 82)"),
                ]
                needs = (f"{previous}.coor", f"{previous}.vel", f"{previous}.xsc")
            keys.append(
                ("seed", str(seed), plan.sources["seeds"] + f" ; réplique {k}, phase {kind}")
            )
            keys += [timestep, *dynamics]
            keys += [("langevinTemp", temperature, t_source), damping]
            if kind in (NPT, PRODUCTION):
                keys += pressure_settings
                keys += [
                    (
                        "langevinPistonTarget",
                        plan.values["pressure_bar"],
                        plan.sources["pressure_bar"],
                    ),
                    (
                        "langevinPistonPeriod",
                        plan.values["piston_period_fs"],
                        plan.sources["piston_period_fs"],
                    ),
                    (
                        "langevinPistonDecay",
                        plan.values["piston_decay_fs"],
                        plan.sources["piston_decay_fs"],
                    ),
                    ("langevinPistonTemp", temperature, t_source + " ; guide p. 98"),
                ]
            keys += _outputs(
                plan, ("outputEnergies", "xstFreq", "dcdFreq", "restartFreq", "outputPairlists")
            )
            keys += [
                ("outputName", _out(name), f"sorties de {name}"),
                (
                    "run",
                    str(plan.steps[kind]),
                    plan.sources[f"{kind}_ps"] + " (durée en pas exacts)",
                ),
            ]
            phases.append(Phase(name, kind, k, tuple(keys), needs))
            previous = _out(name)
    return tuple(phases)


# ------------------------------------------------------------------ écriture


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _render(phase: Phase, plan: ProtocolPlan, table: ProtocolTable) -> str:
    lines = [
        f"# PepForge, étape 9 : configuration NAMD 3.0.3, phase {phase.name}.",
        "# Chaque mot-clé est précédé de sa source ; réglages : engines/data/namd_protocol.yaml.",
    ]
    if plan.is_test:
        lines.append(f"# {TEST_HEADER}")
    lines += [f"# limitation : {text}" for text in table.limitations]
    lines += [
        f"# non écrit : {key} ({' '.join(why.split())})" for key, why in table.not_written.items()
    ]
    for keyword, value, source in phase.keywords:
        lines.append(f"# {keyword} : {' '.join(source.split())}")
        lines.append(f"{keyword:<20} {value}")
    return "\n".join(lines) + "\n"


def read_namd_config(path: Path) -> list[tuple[str, str]]:
    """Mots-clés d'une configuration NAMD relue : (mot-clé, valeur), commentaires écartés."""
    out: list[tuple[str, str]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        text = raw.split("#", 1)[0].strip()
        if not text:
            continue
        words = text.split(None, 1)
        out.append((words[0], " ".join(words[1].split()) if len(words) > 1 else ""))
    return out


@dataclass(frozen=True)
class ProtocolFiles:
    """Fichiers écrits par `write_protocol`."""

    outdir: Path
    manifest: Path
    configs: dict[str, Path]
    scripts: tuple[Path, ...]
    notes: tuple[str, ...]


def _launch_lines(phases: Sequence[Phase], launch: str, analyse: str) -> list[str]:
    """Une ligne par phase, dans l'ordre ; après la NPT de chaque réplique, l'analyse de son
    équilibration (arbitrage Q-M9.3-2 (a) de Firas, 22 décembre 2026) : la stabilité, le pavage
    et la marge ne sont jugés que par `analyse-equilibration`, et la production d'une réplique ne
    part jamais d'une équilibration en échec."""
    lines: list[str] = []
    for phase in phases:
        lines.append(f"{launch} {phase.name}")
        if phase.kind == NPT:
            lines.append(f"{analyse} {phase.replica}")
    return lines


def _shell_script(phases: Sequence[Phase], platform: str, sha: str) -> str:
    lines = [
        "#!/usr/bin/env bash",
        "# PepForge, étape 9 : pilotage du protocole NAMD (Q-M9-15 (A)).",
        "# Chaque phase est lancée, puis `pepforge check-run` relit son journal ; après la NPT",
        "# de chaque réplique, `pepforge analyse-equilibration` juge stabilité, pavage et marge",
        "# (Q-M9.3-2). La chaîne s'arrête au premier échec.",
        "# Usage : NAMD3=/chemin/namd3 CORES=4 ./lancer.sh",
        "set -u",
        'NAMD="${NAMD3:?chemin de namd3 dans NAMD3}"',
        'CORES="${CORES:?nombre de cœurs dans CORES}"',
        'PEPFORGE="${PEPFORGE:-pepforge}"',
        'cd "$(dirname "$0")" || exit 1',
        f'ATTENDU="{sha}"',
        'LU="$(sha256sum "$NAMD" | cut -d" " -f1)"',
        'if [ "$LU" != "$ATTENDU" ]; then',
        '  echo "ARRET : SHA-256 de namd3 = $LU, attendu $ATTENDU (binaire figé)"; exit 3',
        "fi",
        f"mkdir -p {OUTPUT_DIR}",
        "lancer() {",
        '  "$NAMD" "+p$CORES" "$1.namd" > "$1.log" 2>&1',
        '  echo $? > "$1.rc"',
        f'  "$PEPFORGE" check-run . --phase "$1" --platform {platform} || exit 1',
        "}",
        "analyser() {",
        f'  "$PEPFORGE" analyse-equilibration . --replica "$1" --platform {platform} || exit 1',
        "}",
    ]
    lines += _launch_lines(phases, "lancer", "analyser")
    return "\n".join(lines) + "\n"


def _powershell_script(phases: Sequence[Phase], platform: str, sha: str) -> str:
    lines = [
        "# PepForge, etape 9 : pilotage du protocole NAMD (Q-M9-15 (A)), Windows.",
        "# Chaque phase est lancee, puis `pepforge check-run` relit son journal ; apres la NPT",
        "# de chaque replique, `pepforge analyse-equilibration` juge stabilite, pavage et marge",
        "# (Q-M9.3-2). La chaine s'arrete au premier echec. Usage :",
        "#   powershell -ExecutionPolicy Bypass -File .\\lancer.ps1 -Coeurs 4 `",
        "#     -Namd C:\\...\\namd3.exe",
        "param(",
        "    [Parameter(Mandatory = $true)][string]$Namd,",
        "    [Parameter(Mandatory = $true)][int]$Coeurs,",
        '    [string]$Pepforge = "pepforge"',
        ")",
        '$ErrorActionPreference = "Stop"',
        "Set-Location -LiteralPath $PSScriptRoot",
        f'$attendu = "{sha}"',
        "$lu = (Get-FileHash -Algorithm SHA256 -Path $Namd).Hash.ToLower()",
        "if ($lu -ne $attendu) {",
        '    Write-Host "ARRET : SHA-256 de namd3.exe = $lu, attendu $attendu (binaire fige)"',
        "    exit 3",
        "}",
        f'New-Item -ItemType Directory -Force -Path "{OUTPUT_DIR}" | Out-Null',
        "function Lancer([string]$phase) {",
        "    # cmd.exe ecrit le journal octet pour octet (aucune conversion d'encodage).",
        '    cmd.exe /c "`"$Namd`" +p$Coeurs $phase.namd > $phase.log 2>&1"',
        '    Set-Content -Encoding ascii -Path "$phase.rc" -Value $LASTEXITCODE',
        f"    & $Pepforge check-run . --phase $phase --platform {platform}",
        "    if ($LASTEXITCODE -ne 0) { exit 1 }",
        "}",
        "function Analyser([int]$replique) {",
        f"    & $Pepforge analyse-equilibration . --replica $replique --platform {platform}",
        "    if ($LASTEXITCODE -ne 0) { exit 1 }",
        "}",
    ]
    lines += _launch_lines(phases, "Lancer", "Analyser")
    return "\r\n".join(lines) + "\r\n"


def expected_scripts(phases: Sequence[Phase]) -> dict[str, bytes]:
    """Contenu attendu, octet pour octet, des deux scripts de pilotage, pour les phases écrites
    dans leur ordre de lancement.

    `write_protocol` écrit exactement ce contenu et `judge_protocol` le recompare au fichier
    produit (inventaire attendu contre fichier produit, section 17) : une modification à la main
    d'un script, même sans changement de l'ordre des phases, est donc vue."""
    tools = load_tools_table().tools["namd3"]["platforms"]
    return {
        LINUX_SCRIPT: _shell_script(
            phases, "Linux-x86_64-multicore", tools["Linux-x86_64-multicore"]["sha256"]
        ).encode("utf-8"),
        WINDOWS_SCRIPT: _powershell_script(
            phases, "Win64-multicore", tools["Win64-multicore"]["sha256"]
        ).encode("ascii"),
    }


@dataclass(frozen=True)
class TilingRecord:
    """Pavage de la boîte d'eau de l'étape 8, recopié dans le manifeste pour l'analyse de
    l'effacement (période déclarée avec sa source, jamais codée ici)."""

    period_angstrom: float
    source: str


def write_protocol(
    files: EngineFiles,
    spec: ProtocolSpec,
    outdir: Path,
    journal: Journal,
    *,
    tiling: TilingRecord | None,
) -> ProtocolFiles:
    """Écrit le protocole dans `outdir` à partir du système solvaté de l'étape 8 ; ne lance rien.

    `files` : sortie de `NamdWriter.solvate` avec `.psf`, `.pdb`, cellule et paramètres de l'eau
    et des ions ; sans eux, `ConfigurationError`. Le `.prm` protéique est copié du toppar figé,
    SHA-256 contrôlé. `tiling` : pavage déclaré de la boîte d'eau à l'étape 8 (`None` : système
    non pavé), recopié dans le manifeste, toujours passé explicitement.
    """
    plan = plan_protocol(spec)
    table = load_protocol_table()
    needed = ("topology", "coordinates", "cell", "water_ions_prm")
    absent = [role for role in needed if files.files.get(role) is None]
    if absent:
        raise ConfigurationError(
            "protocole : système solvaté incomplet (étape 8), rôles absents : " + ", ".join(absent)
        )
    phases = build_phases(plan, files.files["cell"])
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / OUTPUT_DIR).mkdir(exist_ok=True)
    copies = {
        PSF_NAME: files.files["topology"],
        PDB_NAME: files.files["coordinates"],
        WATER_PRM_NAME: files.files["water_ions_prm"],
        PRM_NAME: TOPPAR_PRM,
    }
    digests: dict[str, str] = {}
    for name, source in copies.items():
        target = outdir / name
        if source.resolve() != target.resolve():
            shutil.copyfile(source, target)
        digests[name] = _sha256(target)
        if digests[name] != _sha256(source):
            raise ConfigurationError(f"copie de {source.name} : SHA-256 différent")
    frozen_prm = load_frozen_prm_sha256()
    if digests[PRM_NAME] != frozen_prm:
        raise ReferenceDataError(f"{PRM_NAME} : SHA-256 {digests[PRM_NAME]} ≠ figé {frozen_prm}")
    configs: dict[str, Path] = {}
    notes: list[str] = []
    written: list[Phase] = []
    for phase in phases:
        if phase.kind == PRODUCTION and not plan.is_test:
            continue
        path = outdir / f"{phase.name}.namd"
        path.write_text(_render(phase, plan, table), encoding="utf-8", newline="\n")
        configs[phase.name] = path
        written.append(phase)
    if not plan.is_test:
        notes.append(PRODUCTION_BLOCKED)
    expected = expected_scripts(written)
    scripts = (
        outdir / LINUX_SCRIPT,
        outdir / WINDOWS_SCRIPT,
    )
    scripts[0].write_bytes(expected[LINUX_SCRIPT])
    scripts[0].chmod(0o755)
    scripts[1].write_bytes(expected[WINDOWS_SCRIPT])
    manifest = {
        "version": 1,
        "purpose": plan.purpose,
        "test_header": TEST_HEADER if plan.is_test else None,
        "files": {name: digests[name] for name in sorted(digests)},
        "values": dict(plan.values),
        "sources": dict(plan.sources),
        "steps": dict(plan.steps),
        "throughput_reference": plan.throughput_reference,
        "replicas": plan.replicas,
        "tiling": None
        if tiling is None
        else {"period_angstrom": tiling.period_angstrom, "source": tiling.source},
        "phases": [
            {
                "name": p.name,
                "kind": p.kind,
                "replica": p.replica,
                "config": f"{p.name}.namd",
                "needs": list(p.needs),
                "keywords": [[k, v] for k, v in p.expected()],
            }
            for p in written
        ],
        "scripts": [s.name for s in scripts],
        "notes": notes,
        "limitations": list(table.limitations),
    }
    path = outdir / MANIFEST
    path.write_text(
        yaml.safe_dump(manifest, allow_unicode=True, sort_keys=False),
        encoding="utf-8",
        newline="\n",
    )
    journal.record(
        "protocol_files",
        "configurations NAMD du protocole écrites (étape 9), rien lancé",
        purpose=plan.purpose,
        phases=[p.name for p in written],
        steps=dict(plan.steps),
        replicas=plan.replicas,
        throughput_reference=plan.throughput_reference,
        notes=notes,
    )
    return ProtocolFiles(outdir, path, configs, scripts, tuple(notes))


def load_frozen_prm_sha256() -> str:
    """SHA-256 figé du `.prm` protéique, lu dans le `SHA256SUMS` du toppar versionné."""
    sums = TOPPAR_PRM.parent / "SHA256SUMS"
    for line in sums.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].lstrip("*") == PRM_NAME:
            return parts[0]
    raise ReferenceDataError(f"{sums} : {PRM_NAME} absent")


@dataclass(frozen=True)
class Manifest:
    """Manifeste relu (`protocole.yaml`)."""

    directory: Path
    data: dict[str, Any]

    def phase(self, name: str) -> dict[str, Any]:
        for entry in self.data["phases"]:
            if entry["name"] == name:
                return dict(entry)
        raise ConfigurationError(f"phase inconnue du manifeste : {name}")

    @property
    def phases(self) -> list[dict[str, Any]]:
        return [dict(p) for p in self.data["phases"]]


def read_manifest(directory: Path) -> Manifest:
    path = directory / MANIFEST
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as error:
        raise ConfigurationError(f"{path} : manifeste illisible ({error})") from None
    if not isinstance(data, dict) or not isinstance(data.get("phases"), list):
        raise ConfigurationError(f"{path} : manifeste mal formé")
    return Manifest(directory, data)
