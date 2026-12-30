"""Enchaînement complet d'une préparation en voie séquence (étape 10, M10.1).

C'est l'orchestration qui manquait : jusqu'ici chaque étape existait et se laissait exécuter
par `run_stage`, mais rien ne les enchaînait, et la CLI n'offrait aucune commande pour les
lancer toutes (`pepforge prepare`). L'ordre est celui relevé en M10.0 :

    séquence → protonation → construction 3D → adaptateur CHARMM36m → topologie NAMD
    → solvatation → protocole NAMD

puis l'audit et le verdict de chaque niveau jusqu'au niveau demandé.

Règles tenues ici :

- **Voie séquence seule** (Q-M10-1 (a)) : une structure importée est refusée par une erreur
  nommée, parce que sa correction (étape 5R-b) n'est pas commencée.
- **Aucune décision prise à la place de l'utilisateur** : la configuration incomplète est
  refusée avant la première étape, avec la liste de ce qui manque (`missing_decisions`, notes
  obligatoires comprises).
- **Rapport partiel** (Q-M10-5 (a)) : chaque étape verse sa section et ses notes dès qu'elle a
  produit sa sortie, avant ses contrôles (revue de code n° 13), et le rapport est réécrit sur le
  disque après chacune. À un échec, le rapport nomme l'étape, le type d'erreur et son message,
  et l'audit rend les contrôles demandés « demandé mais non exécuté ».
- **Outils hors du YAML** (Q-M10-3 (a)) : les chemins de psfgen, de NAMD et de la boîte d'eau,
  et la plateforme, arrivent par la CLI (`PreparationTools`), jamais par la configuration, pour
  qu'un même YAML se relance sous Linux comme sous Windows.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import os
import platform
import subprocess
import sys
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Generic

import yaml

from pepforge.build.aza import (
    AZA_LIMITATION,
    INVERTOMER_DEFINITION,
    INVERTOMER_UNDISTINGUISHED,
    TORSION_DEFINITIONS,
    TORSION_NAMES,
)
from pepforge.checks import PEPTIDE_CHECKS, PROTONATION_CHECKS
from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import audit, level_verdict
from pepforge.config import (
    SOLVATION_NOTE_LABELS,
    InputRoute,
    PrepConfig,
    SimulationGoal,
    ValidationLevel,
)
from pepforge.core.peptide import Peptide
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.exceptions import (
    ConfigurationError,
    PepForgeError,
    ReportWriteError,
    UnsupportedFeatureError,
)
from pepforge.forcefields.charmm36m import Charmm36mAdapter
from pepforge.io.sequence import SequenceNotation
from pepforge.pipeline.build_checks import (
    BuildInput,
    BuildOutput,
    BuildStage,
    build_checks_for,
)
from pepforge.pipeline.protocol_checks import ProtocolStage, protocol_stage_checks
from pepforge.pipeline.solvation_checks import SOLVATION_CHECKS, SolvationOutput, SolvationStage
from pepforge.pipeline.stage import In, Out, Stage, StageContext, run_stage
from pepforge.pipeline.stages import ProtonationStage, SequenceInputStage
from pepforge.pipeline.structure_checks import CHIRALITY, TERMINAL_CAPS
from pepforge.pipeline.topology_checks import (
    TopologyInput,
    TopologyOutput,
    TopologyStage,
    stage_checks,
)
from pepforge.report.journal import Journal
from pepforge.report.preparation import PARTIAL_SUFFIX, REPORT_FILES, write_report
from pepforge.residues.aza_geometry import aza_geometry
from pepforge.residues.solvation_rules import SOLVATION, solvation_rules_bytes

STRUCTURE_ROUTE_REFUSED = (
    "voie structure 3D : `pepforge prepare` ne prépare aujourd'hui qu'un peptide bâti depuis "
    "une séquence (étape 10, Q-M10-1 (a)). La correction d'une structure importée et la "
    "substitution dans un peptide tiré d'un complexe sont l'étape 5R-b, non commencée ; "
    "`pepforge inspect` lit et juge déjà une structure importée."
)

ENGINE_REFUSED = (
    "moteur {value!r} : `pepforge prepare` n'écrit aujourd'hui que des entrées {engine} "
    "(`NamdWriter`) ; un autre moteur viendra comme conversion vérifiée, jamais en écrivant des "
    "fichiers {engine} sous un autre nom (règle 4 du projet : ne pas mélanger les formats)"
)

FORCEFIELD_REFUSED = (
    "champ de force {value!r} : `pepforge prepare` ne paramètre aujourd'hui qu'avec {name} "
    "(`Charmm36mAdapter`, étape 6) ; aucun autre adaptateur n'est enchaîné"
)

WATER_MODEL_REFUSED = (
    "modèle d'eau {value!r} : seul(s) {known} inscrit(s) pour {name} ; les fichiers de l'eau "
    "de la solvatation sont dérivés de ce modèle (étape 8), aucun autre n'est écrit"
)

CHEMICAL_ROUTE_REFUSED = (
    "voie structure chimique : non disponible avant l'étape 11A (aucune configuration ne peut "
    "la déclarer)"
)

ION_DISTANCE_LIMITATION = (
    "règle provisoire, à sourcer : les distances minimales de placement des ions n'ont aucune "
    "source publiée ; la note de la configuration les justifie mais ne les source pas "
    "(arbitrage de Firas du 23 décembre 2026, Q-M10.0-6)"
)
"""Une note ne vaut jamais source : écrit dans le rapport à côté de ces deux valeurs."""


SEQUENCE_REQUIRED = (
    "aucune séquence dans la configuration : `pepforge prepare` n'enchaîne que la voie séquence "
    "(étape 10, Q-M10-1 (a)) ; une configuration sans séquence est refusée avant le dossier de "
    "travail"
)
"""Garde derrière `_check_route`, qui refuse déjà toute autre voie par son nom."""

AUDIT_IMPOSSIBLE = (
    "audit impossible : voie d'entrée ou objectif absent de la configuration ; "
    "`run_preparation` les exige avant la première étape"
)
"""Garde de `_audit_section` ; la voie et l'objectif absents sont nommés après ce texte."""

UNNAMED_FAILURE = (
    "préparation arrêtée : exception Python qui n'est pas un refus nommé de PepForge (défaut à "
    "corriger), relancée après l'écriture du rapport partiel"
)
"""Entrée `preparation_failed` du journal pour une exception hors de `PepForgeError`."""

REPORT_STAGE = "rapport après l'étape"
"""Nom de l'« étape » en échec quand le rapport d'une étape réussie ne peut pas s'écrire."""

REPORT_FAILURE = (
    "préparation arrêtée : le rapport d'une étape réussie n'a pas pu s'écrire ; l'étape reste "
    "terminée, le rapport est tenté une seconde fois"
)
"""Entrée `preparation_failed` du journal quand le rapport d'une étape réussie échoue."""

REPORT_NOT_WRITTEN = "rapport partiel non écrit"
"""Note attachée à l'erreur d'une étape quand le rapport partiel ne peut pas s'écrire."""

NO_STAGE_FINISHED = "aucune"
"""Dernière étape terminée quand la première étape échoue."""

NOT_RECORDED = "non relevé"
"""Ce que la bibliothèque standard ou git ne donnent pas : écrit tel quel, jamais deviné."""


@dataclass(frozen=True)
class PreparationTools:
    """Outils et matériel passés par la ligne de commande, jamais par le YAML (Q-M10-3 (a))."""

    psfgen: Path | None = None
    namd3: Path | None = None
    platform: str | None = None
    water_box: Path | None = None

    def toolchain(self) -> NamdToolchain | None:
        """Chaîne d'outils figée, ou `None` si l'option psfgen et NAMD n'est pas demandée.

        Les trois vont ensemble : sans plateforme déclarée, aucun SHA-256 figé ne peut être
        vérifié, donc aucun outil n'est lancé (arbitrage de Firas du 9 décembre 2026).
        """
        if self.psfgen is None and self.namd3 is None:
            return None
        if self.psfgen is None or self.namd3 is None or self.platform is None:
            raise ConfigurationError(
                "option psfgen et NAMD : les trois valeurs vont ensemble "
                "(--psfgen, --namd3, --platform) ; "
                f"donné : psfgen={self.psfgen}, namd3={self.namd3}, plateforme={self.platform}"
            )
        return NamdToolchain(self.platform, psfgen=self.psfgen, namd3=self.namd3)


@dataclass
class PreparationResult:
    """Ce qu'une préparation a produit : ses sections de rapport, son contexte, son échec."""

    config: PrepConfig
    context: StageContext
    sections: dict[str, Any]
    failure: dict[str, str] | None = None
    report_paths: dict[str, Path] = field(default_factory=dict)
    outputs: dict[str, Any] = field(default_factory=dict)

    @property
    def succeeded(self) -> bool:
        return self.failure is None

    def results(self) -> list[CheckResult]:
        return [r for rs in self.context.check_results.values() for r in rs]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


OWN_SOURCE = "src/pepforge/pipeline/preparation.py"
"""Ce fichier, relatif à la racine des sources ; git doit le suivre pour que l'état soit relevé."""


def _repository_root() -> Path | None:
    """Racine des sources de PepForge (`<racine>/src/pepforge/…`), ou `None` (paquet installé).

    Revue de code n° 11 de M10.1 : installé (`site-packages`), `parents[3]` désignait
    `lib/pythonX.Y`, et git y trouvait le dépôt qui contient l'environnement virtuel (celui de la
    thèse, par exemple), dont la tête et l'état étaient écrits dans le rapport à la place de
    « non relevé ».
    """
    here = Path(__file__).resolve()
    if here.parents[2].name != "src":
        return None
    return here.parents[3]


def _git(*args: str) -> str:
    """Sortie d'une commande git dans le dépôt de PepForge (pas le dossier de travail).

    `non relevé` si git est absent, ou si PepForge n'est pas lancé depuis ses sources (paquet
    installé) : rien n'est déduit d'une commande qui n'a pas abouti.
    """
    root = _repository_root()
    if root is None:
        return NOT_RECORDED
    try:
        done = subprocess.run(
            ["git", *args],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return NOT_RECORDED
    return done.stdout.strip() if done.returncode == 0 else NOT_RECORDED


def _versions() -> dict[str, str]:
    versions: dict[str, str] = {}
    for dist in ("pepforge", "gemmi", "PyYAML", "numpy"):
        try:
            versions[dist] = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            versions[dist] = "absent"
    return versions


def _git_status(workdir: Path) -> str:
    """`git status --porcelain` du dépôt de PepForge, sans le dossier de travail.

    Revue de code n° 6 de M10.1 : un dossier de travail placé dans le dépôt (hors d'un dossier
    ignoré) faisait compter les fichiers de la préparation elle-même, rapport compris, comme
    des modifications du dépôt, et l'état changeait d'un rapport partiel au suivant. Le dossier
    de travail est exclu de l'état, et lui seul : tout autre fichier modifié ou non suivi du
    dépôt compte toujours. Revue n° 7 : son chemin est lu tel quel (`literal`), jamais comme un
    motif, pour qu'un nom qui porte `*`, `?` ou `[` n'exclue pas d'autres fichiers. Revue n° 9 :
    il est compté depuis la racine du dépôt git lui-même (`--show-toplevel`, magie `top`), qui
    peut contenir PepForge dans un sous-dossier, et l'état reste celui du dépôt entier (sans
    autre motif, git applique l'exclusion à tout le dépôt).
    """
    top = _git("rev-parse", "--show-toplevel")
    if top == NOT_RECORDED:
        return NOT_RECORDED
    try:
        inside = workdir.resolve().relative_to(Path(top).resolve())
    except ValueError:
        return _git("status", "--porcelain")
    return _git("status", "--porcelain", "--", f":(top,literal,exclude){inside.as_posix()}")


def _git_state(workdir: Path) -> tuple[str, str]:
    """Tête et état du dépôt, seulement si git suit les sources de PepForge elles-mêmes.

    Revue de code n° 11 de M10.1 : des sources copiées (non clonées) dans un dossier ignoré d'un
    autre dépôt faisaient relever la tête et l'état de ce dépôt-là, qui ne contient pas le code
    lancé. Git doit suivre ce fichier même (`OWN_SOURCE`, relatif à la racine des sources), sinon
    la tête et l'état sont « non relevé ».
    """
    if _git("ls-files", "--error-unmatch", "--", OWN_SOURCE) == NOT_RECORDED:
        return NOT_RECORDED, NOT_RECORDED
    return _git("rev-parse", "HEAD"), _git_status(workdir)


def _tool_section(tools: PreparationTools, workdir: Path) -> dict[str, Any]:
    """Section 6 : outils figés (chemin et SHA-256 relus), machine et versions.

    Le matériel vient de la bibliothèque standard (Q-M10-3 (a)) : ce qu'elle ne donne pas est
    écrit « non relevé », jamais deviné ni complété par une dépendance nouvelle.
    """
    head, status = _git_state(workdir)
    section: dict[str, Any] = {
        "python": sys.version.split()[0],
        "plateforme_python": platform.platform(),
        "machine": platform.machine() or NOT_RECORDED,
        "processeur": platform.processor() or NOT_RECORDED,
        "coeurs_logiques": os.cpu_count() or NOT_RECORDED,
        "paquets": _versions(),
        "git_head": head,
        "git_arbre_propre": NOT_RECORDED if NOT_RECORDED in (head, status) else status == "",
        "plateforme_namd_declaree": tools.platform or "aucune (option désactivée)",
    }
    declared = (
        ("psfgen", tools.psfgen),
        ("namd3", tools.namd3),
        ("boite_eau", tools.water_box),
    )
    for name, path in declared:
        if path is None:
            section[name] = "non fourni (option désactivée)"
        else:
            section[name] = {"chemin": str(path), "sha256": _declared_file_sha256(path)}
    return section


def _declared_file_sha256(path: Path) -> str:
    """SHA-256 d'un outil ou de la boîte déclarés, ou la raison écrite de son absence.

    Revues de code n° 3 et 4 de M10.1 : un dossier (la boîte de CHARMM-GUI décompressée au
    lieu de son fichier), un fichier illisible, ou un chemin dont un dossier parent refuse
    l'accès (`Path.exists` relève alors l'erreur `EACCES` au lieu de rendre `False`) levait une
    `OSError` pendant l'écriture du rapport, sans rapport partiel. La raison est écrite dans la
    section 6 ; l'étape qui se sert de l'outil ou de la boîte échoue ensuite par son nom
    (`WaterBoxError`, outil `SKIPPED`).
    """
    try:
        if not path.exists():
            return "fichier absent"
        if not path.is_file():
            return "pas un fichier"
        return _sha256(path)
    except OSError as error:
        return f"fichier illisible ({error.strerror or type(error).__name__})"


NO_CAP_TO_JUDGE = "aucun groupe terminal à juger"
"""Portée d'un `structure.terminal_caps` qui ne juge aucun groupe (deux extrémités libres)."""

NO_CENTRE_TO_JUDGE = "aucun centre chiral à juger"
"""Portée d'un `structure.chirality` qui ne juge aucun centre (peptide de glycines)."""


def verdict_scope(result: CheckResult) -> str | None:
    """Ce qu'un verdict a réellement jugé, écrit à côté de son statut dans le rapport.

    Consigne de Firas du 23 décembre 2026 (M10.1) : un `PASS` de `structure.terminal_caps` qui
    ne juge aucun groupe terminal est écrit tel quel, « aucun groupe terminal à juger », jamais
    comme un simple `PASS` ; `structure.chirality` dit le nombre de centres jugés et que la
    borne de planéité reste à déterminer. Les comptes sont lus dans les détails que le contrôle
    a calculés (`groupes_jugés`, `centres_jugés`), jamais dans le texte de son message. Un
    résultat qui ne les porte pas — un contrôle « demandé mais non exécuté » de l'audit, par
    exemple — n'a pas de portée écrite. Aucun statut n'est changé.
    """
    details = result.details
    if result.check_id == TERMINAL_CAPS and "groupes_jugés" in details:
        caps = int(details["groupes_jugés"])
        return NO_CAP_TO_JUDGE if caps == 0 else f"{caps} groupe(s) terminal(aux) jugé(s)"
    if result.check_id == CHIRALITY and "centres_jugés" in details:
        centres = int(details["centres_jugés"])
        judged = NO_CENTRE_TO_JUDGE if centres == 0 else f"{centres} centre(s) jugé(s)"
        scope = f"{judged} ; borne de planéité : {details['borne_de_planéité']}"
        # Depuis M11B.3, `chirality` peut juger un résidu couvert par un template déclaré, hors
        # du CCD versionné. Ces résidus ne comptent pour aucun centre jugé, donc sans les lignes
        # qui suivent la portée les passerait sous silence, alors que c'est elle, et non le texte
        # du message, que le rapport donne à juger (revue de code de M11B.3). Les deux comptes
        # sont lus dans les détails calculés par le contrôle, jamais dans son message.
        covered = details.get("couverts_par_un_template", "aucun")
        if covered != "aucun":
            scope = f"{scope} ; {covered}"
        without_reference = details.get("sans_signe_de_référence", "aucun")
        if without_reference != "aucun":
            scope = f"{scope} ; {without_reference}"
        pyramidal = details.get("azote_pyramidal", "aucun template déclaré")
        if pyramidal != "aucun template déclaré":
            scope = f"{scope} ; {pyramidal}"
        return scope
    return None


def _result_entry(result: CheckResult) -> dict[str, Any]:
    """Un résultat de contrôle tel que le rapport l'écrit : la portée suit le statut."""
    entry: dict[str, Any] = {"check_id": result.check_id, "status": result.status.value}
    scope = verdict_scope(result)
    if scope is not None:
        entry["portée"] = scope
    entry["message"] = result.message
    entry["details"] = dict(result.details)
    return entry


def _results_section(context: StageContext) -> dict[str, Any]:
    """Section 4 : tous les résultats de contrôle, étape par étape, dans l'ordre d'exécution."""
    return {
        stage: [_result_entry(r) for r in results]
        for stage, results in context.check_results.items()
    }


def _audit_section(config: PrepConfig, results: Sequence[CheckResult]) -> dict[str, Any]:
    """Section 5 : audit du niveau demandé et verdict de chaque niveau jusqu'à lui."""
    route, goal = config.input_route(), config.goal
    if route is None or goal is None:
        # `run_preparation` a déjà refusé une voie absente et un objectif autre que le peptide
        # libre ; garde nommée, pas un `assert` (décision de Firas du 24 décembre 2026, règle 5).
        raise ConfigurationError(
            f"{AUDIT_IMPOSSIBLE} (voie {route.value if route else 'absente'}, objectif "
            f"{goal.value if goal else 'absent'})"
        )
    level = config.validation_level
    verdicts: dict[int, Any] = {}
    for value in range(int(level) + 1):
        verdict = level_verdict(ValidationLevel(value), results, route, goal)
        verdicts[value] = {
            "atteint": verdict.reached,
            "bloqué": verdict.blocked,
            "applicables": verdict.applicable,
            "comptes": {status.value: count for status, count in verdict.counts.items()},
            "message": verdict.message,
            "étapes_attendues": {k: list(v) for k, v in verdict.awaiting_steps.items()},
        }
    return {
        "niveau_demandé": int(level),
        "audit": [_result_entry(r) for r in audit(level, results, route, goal)],
        "verdicts_par_niveau": verdicts,
    }


def _manual_section(
    result_list: Sequence[CheckResult],
    notes: Sequence[str],
    launches: Sequence[dict[str, Any]] = (),
) -> dict[str, Any]:
    """Section 9 : ce qu'il reste à relire à la main, jamais un verdict.

    Trois sources, nommées séparément : les avertissements et les « non vérifié » des contrôles,
    les notes sans verdict des étapes (termes à joker, NBFIX, `CT2` sans CMAP, pavage, densité
    finale), et chaque exception versionnée appliquée à un lancement (Q-M10.0-4 (a)).
    """
    return {
        "avertissements": [
            f"{r.check_id} : {r.message}" for r in result_list if r.status is Status.WARN
        ],
        "non_vérifiés": [
            f"{r.check_id} : {r.message}" for r in result_list if r.status is Status.NOT_VERIFIED
        ],
        "notes_sans_verdict": list(notes),
        "exceptions_appliquées": [
            f"{launch['lancement']} : {launch['exception_appliquée']} "
            f"(verdict brut {launch['verdict_brut_statut']}, retenu {launch['verdict_retenu']} "
            f"par {launch['contrôle']})"
            for launch in launches
            if launch["exception_appliquée"] != NO_EXCEPTION
        ],
    }


NO_EXCEPTION = "aucune"
"""Lancement dont le verdict brut n'a demandé aucune exception versionnée."""


def _launches(journal: Journal, results: Sequence[CheckResult]) -> list[dict[str, Any]]:
    """Chaque lancement d'un outil, avec son verdict brut et le verdict retenu (Q-M10.0-4 (a)).

    Le verdict brut est celui que le journal a relevé, tel que l'outil l'a rendu. Le verdict
    retenu est le statut du contrôle qui juge ce lancement, nommé par la mention du journal
    (`pipeline.stage.raw_verdict_mention`) : jamais déduit du texte du verdict brut. L'exception
    versionnée appliquée, s'il y en a une, est lue dans les détails de ce contrôle ; un
    lancement dont le contrôle n'a rendu aucun résultat est écrit « non jugé », jamais réussi.
    """
    by_id = {r.check_id: r for r in results}
    launches: list[dict[str, Any]] = []
    for entry in journal.entries:
        control = entry.parameters.get("control")
        raw = entry.parameters.get("verdict")
        if control is None or raw is None:
            continue
        judged = by_id.get(str(control))
        details = dict(judged.details) if judged is not None else {}
        launches.append(
            {
                "lancement": entry.reason,
                "verdict_brut": str(raw),
                "verdict_brut_statut": str(entry.parameters.get("verdict_status", NOT_RECORDED)),
                "contrôle": str(control),
                "verdict_retenu": judged.status.value if judged is not None else "non jugé",
                "exception_appliquée": str(details.get("exception_eau", NO_EXCEPTION)),
                "motif_de_l_exception": details.get("exception_eau_motif"),
            }
        )
    return launches


def _files_section(workdir: Path) -> list[dict[str, Any]]:
    """Section 10 : inventaire des fichiers produits, taille et SHA-256.

    Le rapport lui-même en est exclu : il est écrit après chaque étape, donc son empreinte
    changerait à chaque écriture, et il ne peut pas porter la sienne.
    """
    entries: list[dict[str, Any]] = []
    for path in sorted(p for p in workdir.rglob("*") if p.is_file()):
        relative = path.relative_to(workdir)
        if str(relative) in REPORT_FILES or path.name.endswith(PARTIAL_SUFFIX):
            # Revue n° 8 : un fichier `.partiel` laissé par une écriture interrompue du rapport
            # n'est pas un fichier produit.
            continue
        entries.append(
            {"fichier": str(relative), "octets": path.stat().st_size, "sha256": _sha256(path)}
        )
    return entries


def _solvation_rules() -> dict[str, Any]:
    """Les règles de construction de la solvatation, chacune avec sa décision ou sa source.

    Critère transféré de l'étape 8 (décision de Firas du 21 décembre 2026, première partie),
    relevé non rempli par la revue de code n° 3 de M10.1 : le rapport recopie le fichier
    versionné `residues/data/solvation.yaml` tel quel, son contenu lu (chaque règle avec le
    texte de sa décision ou de sa source) et ses lignes de commentaire, qui portent aussi des
    décisions (ordre canonique des eaux, pas de la grille du volume, tirage) ; rien n'est
    résumé ni choisi, et le SHA-256 désigne le fichier relu.
    """
    raw = solvation_rules_bytes()
    text = raw.decode("utf-8")
    return {
        "fichier": f"residues/data/{SOLVATION}",
        "sha256": hashlib.sha256(raw).hexdigest(),
        "règles_et_sources": yaml.safe_load(text),
        "commentaires_du_fichier": [
            line.strip().removeprefix("#").strip()
            for line in text.splitlines()
            if line.strip().startswith("#")
        ],
    }


def _solvation_section(output: SolvationOutput | None, config: PrepConfig) -> dict[str, Any]:
    """Section 7 : la solvatation demandée, ses règles avec leur source, le système placé."""
    section: dict[str, Any] = {
        "demandé": asdict(config.solvation),
        "distances_des_ions": ION_DISTANCE_LIMITATION,
        "règles_de_construction": _solvation_rules(),
    }
    if output is None or output.system is None:
        section["placé"] = "non exécuté"
        return section
    system = output.system
    section["placé"] = {
        "côté_angstrom": f"{system.side:.4f}",
        "étendue_angstrom": f"{system.extent:.4f}",
        "volume_soluté_angstrom3": f"{system.solute_volume:.2f}",
        "paires_de_sel": system.salt_pairs,
        "paires_de_sel_exactes": f"{system.salt_pairs_exact:.4f}",
        "pavé": system.tiled,
        "comptes": dict(system.counts),
        "notes": list(system.notes),
    }
    return section


def _aza_section(output: BuildOutput | None, config: PrepConfig) -> dict[str, Any]:
    """Section 11 : la substitution aza-β³ déclarée, ce qui est accepté et ce qui est décidé.

    La formulation est celle que Firas a arrêtée au cadrage (section C) et redite dans la
    précision 5 du 29 décembre 2026 : chaque nombre est **annoncé comme une valeur de
    construction avant d'être donné**, jamais appelé une référence, et « aucun contrôle de
    PepForge ne juge cette valeur avant l'étape 11C » est écrit **en toutes lettres**. Les
    quatre valeurs de référence de la jonction N–N sont affichées à côté, chacune marquée
    première ou seconde main, pour que le lecteur puisse juger là où l'outil s'abstient.

    Les deux listes `ACCEPTED_FROM_RDKIT` et `DECIDED_BY_PEPFORGE` de la lecture du fragment
    (étape 11A) sont recopiées telles quelles : elles disent ce que PepForge accepte de RDKit
    et ce qu'il décide lui-même. Aucun client ne les consommait avant cette section.
    """
    spec = config.build
    section: dict[str, Any] = {
        "déclaré": {
            "substitutions": dict(spec.aza_substitutions),
            "torsions": {k: list(v) for k, v in spec.aza_torsions.items()},
            "invertomères": dict(spec.aza_invertomers),
            "convention_des_torsions": ", ".join(
                f"{name} = {definition}"
                for name, definition in zip(TORSION_NAMES, TORSION_DEFINITIONS, strict=True)
            ),
            "invertomère": INVERTOMER_DEFINITION,
            "invertomère_non_distingué": INVERTOMER_UNDISTINGUISHED,
        },
        "avertissement": AZA_LIMITATION,
    }
    geometry = aza_geometry()
    section["valeurs_de_construction"] = {
        "annonce": (
            "Les valeurs ci-dessous sont des VALEURS DE CONSTRUCTION, pas des références. "
            "Aucun contrôle de PepForge ne juge ces valeurs avant l'étape 11C."
        ),
        "termes": [value.describe() for value in geometry.terms_judged_later()],
        "sans_source": [value.measure for value in geometry.without_source()],
        "analogie": geometry.analogy_statement,
        "aucune_plage_publiée": geometry.no_published_range,
    }
    section["références_de_la_jonction"] = {
        measure: {
            "unité": reference.unit,
            "note": reference.note,
            "valeurs": [value.describe(reference.unit) for value in reference.values],
        }
        for measure, reference in geometry.reference_values.items()
    }
    if output is None or not output.aza:
        section["construit"] = "non exécuté"
        return section
    section["construit"] = {
        residue.label: {
            "template": residue.template.label,
            "source": residue.source,
            "atomes_greffés": list(residue.heavy_atoms())
            + [n for names in residue.hydrogens_by_parent().values() for n in names],
            "racine_de_chaîne_latérale": residue.side_chain_root or "aucune",
            "accepté_de_rdkit": list(residue.accepted_from_library),
            "décidé_par_pepforge": list(residue.decided_by_pepforge),
            "perceptions_relevées": list(residue.perceptions),
        }
        for _, residue in sorted(output.aza.items())
    }
    section["construction_de_référence"] = (
        "peptide tout standard construit avec les mêmes décisions, uniquement pour mesurer "
        "l'empreinte de la substitution ; aucun fichier n'en est écrit"
        if output.reference is not None
        else f"refusée : {output.reference_refusal} ; les trois parties du critère 2 sont "
        "rapportées « non exécutées », jamais réussies"
    )
    return section


def _notes_section(config: PrepConfig) -> dict[str, Any]:
    """Les notes obligatoires et ce qu'elles justifient (Q-M10-7 (a), Q-M10.0-6).

    Une note ne vaut pas source : les deux distances minimales des ions gardent leur mention
    « règle provisoire, à sourcer » à côté de la note de l'utilisateur.
    """
    notes = {key: value for key, value in config.notes.items()}
    sans_source = {
        f"solvation.{key}": ION_DISTANCE_LIMITATION
        for key in ("ion_solute_min_angstrom", "ion_ion_min_angstrom")
        if getattr(config.solvation, key) is not None
    }
    return {
        "notes_de_la_configuration": notes,
        "décisions_sans_note": [
            {"clé": key, "décision": label} for key, label in config.missing_notes()
        ],
        "une_note_ne_vaut_pas_source": sans_source,
        "champs_de_solvatation_sans_source": list(SOLVATION_NOTE_LABELS),
    }


def _check_route(config: PrepConfig) -> None:
    """Refuse toute voie que l'étape 10 ne couvre pas, par une erreur nommée."""
    route = config.input_route()
    if route is InputRoute.STRUCTURE_3D:
        raise UnsupportedFeatureError(STRUCTURE_ROUTE_REFUSED)
    if route is InputRoute.CHEMICAL_STRUCTURE:
        raise UnsupportedFeatureError(CHEMICAL_ROUTE_REFUSED)
    if route is None:
        raise ConfigurationError(
            "aucune entrée dans la configuration : ni `sequence` ni `input_structure`"
        )


def _check_chain(config: PrepConfig, adapter: Charmm36mAdapter) -> None:
    """Refuse un moteur, un champ de force ou un modèle d'eau que l'enchaînement n'écrit pas.

    Revue de code de M10.1 : l'enchaînement appelle toujours `Charmm36mAdapter`, `NamdWriter`
    et les fichiers de l'eau CHARMM ; une configuration qui en demande d'autres serait sinon
    préparée avec eux, et son rapport dirait le contraire de ce qui a été écrit. Les trois
    valeurs sont lues dans la configuration, comparées à ce que déclarent l'adaptateur et
    l'écrivain eux-mêmes (`name`, `supported_engines`, `compatible_water_models`,
    `NamdWriter.engine`), jamais supposées.
    """
    engine = NamdWriter.engine
    if config.engine != engine or engine not in adapter.supported_engines:
        value = config.engine.value if config.engine is not None else None
        raise UnsupportedFeatureError(ENGINE_REFUSED.format(value=value, engine=engine.value))
    if config.forcefield != adapter.name:
        raise UnsupportedFeatureError(
            FORCEFIELD_REFUSED.format(value=config.forcefield, name=adapter.name)
        )
    if config.water_model not in adapter.compatible_water_models:
        raise UnsupportedFeatureError(
            WATER_MODEL_REFUSED.format(
                value=config.water_model,
                known=", ".join(sorted(adapter.compatible_water_models)),
                name=adapter.name,
            )
        )


def run_preparation(
    config: PrepConfig,
    workdir: Path,
    tools: PreparationTools | None = None,
    *,
    journal: Journal | None = None,
    write: bool = True,
) -> PreparationResult:
    """Enchaîne toutes les étapes d'une préparation et écrit son rapport.

    Ne corrige rien et ne complète rien : la première étape qui échoue arrête l'enchaînement, et
    le rapport partiel nomme l'étape, le type d'erreur et son message. Le `PepForgeError` n'est
    pas relancé : il est rapporté, et `PreparationResult.succeeded` dit si la préparation est
    allée au bout. Toute autre exception (défaut de PepForge) remonte telle quelle.
    """
    tools = tools or PreparationTools()
    _check_route(config)
    sequence = config.sequence
    if sequence is None:
        # `_check_route` refuse déjà toute voie sans séquence ; garde nommée, pas un `assert`
        # (décision de Firas du 24 décembre 2026, règle 5), avant le dossier de travail.
        raise ConfigurationError(SEQUENCE_REQUIRED)
    config.require_complete()
    adapter = Charmm36mAdapter()
    _check_chain(config, adapter)
    if config.goal is not SimulationGoal.FREE_PEPTIDE:
        raise UnsupportedFeatureError(
            f"objectif {config.goal.value if config.goal else 'absent'} : `pepforge prepare` ne "
            "prépare qu'un peptide libre (le complexe peptide–récepteur est l'étape 12)"
        )
    try:
        if workdir.exists() and (not workdir.is_dir() or any(workdir.iterdir())):
            # L'inventaire des fichiers produits (section 10) compte tout ce que le dossier
            # contient : un dossier qui porte déjà des fichiers y mêlerait ceux d'un autre passage.
            raise ConfigurationError(
                f"dossier de travail non vide : {workdir} (une préparation s'écrit dans un "
                "dossier neuf ou vide, pour que le rapport ne compte que les fichiers qu'elle a "
                "produits)"
            )
        workdir.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        # Revue de code n° 8 de M10.1 : un parent qui est un fichier, ou des droits refusés.
        raise ConfigurationError(
            f"dossier de travail impossible à examiner ou à créer : {workdir} "
            f"({error.strerror or type(error).__name__})"
        ) from error
    context = StageContext(config=config, workdir=workdir, journal=journal or Journal())
    toolchain = tools.toolchain()
    sections: dict[str, Any] = {
        "1_configuration": config.to_dict(),
        "2_voie_et_objectif": {
            "voie_d_entrée": route.value if (route := config.input_route()) else None,
            "objectif": config.goal.value if config.goal else None,
            "niveau_demandé": int(config.validation_level),
            "option_psfgen_et_namd": toolchain is not None,
            "boîte_d_eau_fournie": tools.water_box is not None,
        },
        "7_solvatation": _solvation_section(None, config),
        "notes_obligatoires": _notes_section(config),
    }
    result = PreparationResult(config=config, context=context, sections=sections)
    notes: list[str] = []
    done: list[str] = []

    def finish(stage: str) -> None:
        """Verse les sections qui dépendent du contexte, après chaque étape (rapport partiel)."""
        sections["3_journal"] = context.journal.as_list()
        sections["4_contrôles_par_étape"] = _results_section(context)
        sections["5_audit_et_niveaux"] = _audit_section(config, result.results())
        launches = _launches(context.journal, result.results())
        sections["6_outils_et_matériel"] = {**_tool_section(tools, workdir), "lancements": launches}
        sections["8_contrôles_de_dernier_recours"] = _last_resort(result.results())
        sections["9_à_vérifier_à_la_main"] = _manual_section(result.results(), notes, launches)
        sections["10_fichiers_produits"] = _files_section(workdir)
        sections["dernière_étape_terminée"] = stage
        if write:
            result.report_paths = write_report(sections, workdir)

    def fail(name: str, error: Exception, summary: str) -> None:
        """Nomme l'étape qui échoue dans le journal et dans `échec`, puis écrit le rapport.

        Revue de code n° 5 de M10.1 : si le rapport partiel ne peut pas s'écrire, l'erreur de
        l'étape reste celle qui est relevée, jamais l'erreur du rapport, qui lui est attachée
        (note et contexte) : un défaut n'est jamais converti en refus nommé, ni un refus en
        une autre erreur.
        """
        result.failure = {
            "étape": name,
            "type": type(error).__name__,
            "message": str(error),
        }
        context.journal.record(
            "preparation_failed",
            summary,
            stage=name,
            error_type=type(error).__name__,
            error=str(error),
        )
        sections["échec"] = result.failure
        try:
            # L'étape qui échoue n'est jamais « terminée » : elle est nommée dans `échec`.
            finish(done[-1] if done else NO_STAGE_FINISHED)
        except Exception as report_error:
            error.add_note(f"{REPORT_NOT_WRITTEN} ({type(report_error).__name__} : {report_error})")
            raise error  # noqa: B904 : l'erreur de l'étape, jamais celle du rapport

    def step(name: str, action: Callable[[], Any]) -> Any:
        """Lance une étape, puis écrit son rapport.

        Revue de code n° 8 de M10.1 : les notes et la section que produit une étape sont versées
        avant son rapport, dans l'étape elle-même ; aucun rapport ne s'écrit plus après la
        dernière étape hors de la garde qui nomme l'échec d'une écriture. Revue de code n° 13 :
        elles le sont dès que l'étape a produit sa sortie, avant ses contrôles
        (`_RecordedStage`), pour que le rapport partiel les porte aussi quand un contrôle échoue.
        """
        try:
            value = action()
        except PepForgeError as error:
            fail(name, error, "préparation arrêtée : l'étape a échoué")
            raise _StopError from None
        except Exception as error:
            # Revue de code n° 4 de M10.1 : une exception Python qui n'est pas un refus nommé
            # (un défaut de PepForge) laissait sur le disque le rapport de l'étape précédente,
            # sans section `échec`. Le rapport partiel la nomme, puis elle est relancée telle
            # quelle : un défaut reste visible, jamais converti en refus nommé.
            fail(name, error, UNNAMED_FAILURE)
            raise
        result.outputs[name] = value
        done.append(name)
        report(name)
        return value

    def report(name: str) -> None:
        """Rapport d'une étape réussie ; s'il ne s'écrit pas, l'échec est nommé.

        Revues de code n° 7 et 9 de M10.1 : l'étape a réussi, mais son rapport n'a pas pu
        s'écrire. L'échec est nommé comme celui d'une étape et le rapport est tenté une seconde
        fois. Une erreur d'entrée-sortie (disque plein, droits) arrête la préparation comme un
        refus nommé quand la seconde tentative a écrit le rapport partiel, qui la nomme ; si
        elle échoue aussi, rien sur le disque ne le dit, et `ReportWriteError` est levée. Un
        refus nommé arrête la préparation ; toute autre exception, défaut d'une section du
        rapport, est relancée telle quelle.
        """
        stage = f"{REPORT_STAGE} « {name} »"
        try:
            finish(name)
        except OSError as error:
            try:
                fail(stage, error, REPORT_FAILURE)
            except OSError:
                raise ReportWriteError(
                    f"{stage} : non écrit ({error}) ; la seconde tentative a échoué aussi, le "
                    "rapport sur le disque est celui de l'étape précédente"
                ) from error
            raise _StopError from None
        except Exception as error:
            fail(stage, error, REPORT_FAILURE)
            if isinstance(error, PepForgeError):
                raise _StopError from None
            raise

    def record_topology(output: TopologyOutput) -> None:
        notes.extend(output.files.notes)

    def record_solvation(output: SolvationOutput, received: EngineFiles) -> None:
        notes.extend(_added_notes(output.files.notes, received.notes))
        sections["7_solvatation"] = _solvation_section(output, config)

    def record_build(output: BuildOutput) -> None:
        if config.build.aza_substitutions:
            # Versée dès que l'étape a produit, avant ses contrôles : sans cela, le rapport
            # écrit pour une construction réussie portait encore « construit : non exécuté »
            # (revue de code n° 34 de M11B.1), et un rapport partiel après l'échec d'un contrôle
            # aurait perdu ce que l'étape avait pourtant construit.
            sections["11_substitution_aza"] = _aza_section(output, config)

    def record_protocol(output: Any) -> None:
        if output.files is not None:
            notes.extend(output.files.notes)

    try:
        if config.build.aza_substitutions:
            # Section 11 écrite AVANT la construction, et seulement quand une substitution est
            # déclarée (sur une préparation standard, une section vide laisserait croire que la
            # question se pose) : un rapport partiel, après un refus de construction, doit
            # porter ce qui a été demandé et les valeurs de construction, pas une section
            # absente. **Dans le `try`** : elle lit `aza_geometry.yaml`, dont une
            # `ReferenceDataError` s'échappait sinon de `run_preparation` sans rapport partiel
            # ni erreur nommée (revue de code n° 36 de M11B.1).
            sections["11_substitution_aza"] = _aza_section(None, config)
        peptide: Peptide = step(
            "séquence",
            lambda: run_stage(
                SequenceInputStage(SequenceNotation(config.sequence_notation or "")),
                sequence,
                context,
                PEPTIDE_CHECKS,
            ),
        )
        protonated = step(
            "protonation",
            lambda: run_stage(ProtonationStage(), peptide, context, PROTONATION_CHECKS),
        )
        built: BuildOutput = step(
            "construction 3D",
            lambda: run_stage(
                _RecordedStage(BuildStage(), record_build),
                BuildInput(peptide, protonated),
                context,
                build_checks_for(config.build),
            ),
        )
        parameters = step("adaptateur CHARMM36m", lambda: adapter.parametrize(protonated))
        topology: TopologyOutput = step(
            "topologie NAMD",
            lambda: run_stage(
                _RecordedStage(TopologyStage(NamdWriter(toolchain)), record_topology),
                TopologyInput(built.built.structure, protonated, parameters),
                context,
                stage_checks(config.validation_level),
            ),
        )
        solvated: SolvationOutput = step(
            "solvatation NAMD",
            lambda: run_stage(
                _RecordedStage(
                    SolvationStage(NamdWriter(toolchain), tools.water_box),
                    lambda output: record_solvation(output, topology.files),
                ),
                topology.files,
                context,
                SOLVATION_CHECKS,
            ),
        )
        step(
            "protocole NAMD",
            lambda: run_stage(
                _RecordedStage(ProtocolStage(toolchain), record_protocol),
                solvated,
                context,
                protocol_stage_checks(config.validation_level),
            ),
        )
    except _StopError:
        return result
    return result


class _StopError(Exception):
    """Arrêt interne de l'enchaînement : l'échec est déjà rapporté dans le rapport partiel."""


def _added_notes(produced: Sequence[str], received: Sequence[str]) -> list[str]:
    """Les notes qu'une étape ajoute à celles des fichiers qu'elle a reçus.

    Revue de code n° 14 de M10.1 : une solvatation qui ne s'exécute pas (boîte d'eau ou soluté
    absent) rend les fichiers reçus de la topologie, leurs notes comprises, suivis de sa cause
    (`SolvationStage._unexecuted`). Ces notes sont déjà au rapport, versées par la topologie :
    seules les suivantes le sont. Des fichiers que l'étape a produits elle-même ne commencent
    pas par les notes reçues, et toutes leurs notes sont versées.
    """
    count = len(received)
    if count and tuple(produced[:count]) == tuple(received):
        return list(produced[count:])
    return list(produced)


class _RecordedStage(Generic[In, Out]):
    """Étape dont la sortie est versée au rapport dès qu'elle est produite, avant ses contrôles.

    Revue de code n° 13 de M10.1 : `run_stage` lève `QualityCheckError` après `stage.run` quand
    un contrôle échoue, et la sortie de l'étape était alors perdue pour le rapport partiel, alors
    que ses fichiers étaient écrits (section 10) : la section 7 disait « placé : non exécuté »
    d'un système placé, et les notes sans verdict de l'étape manquaient à la section 9, dont
    « psfgen non lancé (option désactivée) : fichiers non vérifiés ». Ce que l'étape a produit
    est donc versé au rapport avant que ses contrôles soient jugés ; une étape dont un contrôle
    échoue reste en échec, jamais « terminée ». Une erreur levée en versant la sortie arrête
    l'étape comme toute autre erreur de l'étape. Le nom est celui de l'étape enveloppée : ses
    résultats de contrôle et son journal restent rangés sous lui.
    """

    def __init__(self, stage: Stage[In, Out], record: Callable[[Out], None]) -> None:
        self.stage = stage
        self.name = stage.name
        self.record = record

    def run(self, data: In, context: StageContext) -> Out:
        output = self.stage.run(data, context)
        self.record(output)
        return output


def _last_resort(results: Sequence[CheckResult]) -> dict[str, Any]:
    """Section 8 : les contrôles de dernier recours, relus sur ce que les outils ont produit.

    Ce sont ceux qui ne croient aucun calcul interne : la charge relue dans le `.psf`, celle
    qu'attend le script, et les énergies rendues par NAMD. Un contrôle absent des résultats est
    écrit « non exécuté », jamais passé sous silence.
    """
    wanted = (
        "inventory.net_charge",
        "script.net_charge",
        "energy.single_point",
        "energy.single_point_pme",
        "energy.minimization",
    )
    found = {r.check_id: r for r in results}
    out: dict[str, Any] = {}
    for control in wanted:
        result = found.get(control)
        out[control] = (
            "non exécuté par cette préparation"
            if result is None
            else {
                "status": result.status.value,
                "message": result.message,
                "details": dict(result.details),
            }
        )
    return out
