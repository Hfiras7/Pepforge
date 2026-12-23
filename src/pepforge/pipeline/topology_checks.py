"""Contrôles `inventory.*` et `script.*` sur le `.psf` relu, et étape de topologie NAMD
(étape 7, M7.2b).

Arbitrage de Firas du 10 décembre 2026 (M7.2b.0, Q-M7.2b.0-1 à 9) :

- **douze contrôles**, deux familles aux faces attendues de sources distinctes :
  `inventory.*` depuis le `Peptide`, la topologie attendue du `.rtf` (M7.1) et le module 2 ;
  `script.*` depuis le CCD et le module 2 (faces fixées en M4.3). Un même défaut peut donc
  faire échouer plusieurs contrôles ; le rapport l'énonce une fois (`SAME_DEFECT_NOTE`) ;
- **sans `.psf`** (option psfgen désactivée, aucun fichier déclaré) : les douze sont `FAIL`
  « non exécuté : option psfgen désactivée, aucun .psf produit ni déclaré », jamais
  `NOT_VERIFIED` ; le niveau 0 n'est alors pas atteint. Des fichiers produits hors de
  PepForge peuvent être déclarés (`DeclaredFiles`) : relus par les contrôles de M7.1, puis
  jugés ;
- `script.net_charge` : total relu et charge par résidu, comparée à la somme des charges du
  module 2 rattachées à ce résidu. `GroupAssignment.site` vaut `N` ou `C` pour une extrémité :
  sa position est **lue** sur la ligne `REMARKS patch` du `.psf` (carte de Firas, Q3 option A)
  et doit être le premier ou le dernier résidu, sinon `TerminusPositionError`, rapportée dans
  un `FAIL` nommé ; ACE, NH2 et NME n'ont pas de groupe ionisable (contribution nulle) ;
- `script.termini` : éléments et liaisons lourdes de chaque groupe terminal, même algorithme
  sur le graphe du CCD et sur celui du `.psf` (`engines.psf_inventory.terminal_group`).
  Limitation écrite (Q-M7.2b.0-4) : NTER et NNEU, CTER et PCTE ne s'y distinguent pas ; ils
  ne le sont que par la charge par résidu ;
- `script.missing_parameters` : `FAIL` dès qu'un terme n'a aucune entrée dans le `.prm` ;
  un terme à joker seulement est « trouvé », sans dire quelle entrée NAMD retient
  (convention CHARMM, source à lire) ; complété en M7.2a par le verdict de NAMD ;
- **relevés sans verdict** (Q-M7.2b.0-6), dans `EngineFiles.notes` : termes à joker
  seulement, types à colonnes 1-4 explicites, `NBFIX` applicables, dernier résidu sans CMAP
  (`CT2`) ;
- **un seul segment** : objectif complexe ou `.psf` à plusieurs segments refusés par
  `UnsupportedFeatureError` (Q-M7.2b.0-7).

Depuis M7.2a, quand le niveau 1 est demandé (`PrepConfig.validation_level`), l'étape lance
aussi NAMD en point unique (option `NamdToolchain` seulement) et juge `energy.single_point`
(`pipeline.single_point_checks`) ; au niveau 0, NAMD n'est pas lancé et le contrôle n'est pas
produit (`stage_checks`).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from decimal import Decimal
from pathlib import Path

from pepforge.checks.base import Check, CheckResult, Status
from pepforge.checks.inventory import CHARGE_TOLERANCE, Inventory, compare, expected_from_peptide
from pepforge.checks.levels import CONTROLS
from pepforge.config import PrepConfig, SimulationGoal, ValidationLevel
from pepforge.core.protonation import C_TERMINUS_SITE, N_TERMINUS_SITE, ProtonationResult
from pepforge.core.structure import Structure
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd import OUTPUT_MISSING, NamdWriter, verify_psfgen_outputs
from pepforge.engines.namd_single_point import SinglePointRun
from pepforge.engines.psf import PSF_FORMAT, PsfFile, read_psf
from pepforge.engines.psf_inventory import (
    SINGLE_SEGMENT,
    PsfReadback,
    TerminalGroup,
    readback,
    terminal_group,
)
from pepforge.exceptions import (
    ConfigurationError,
    ExternalRunFailedError,
    StructureFormatError,
    TerminusPositionError,
    UnsupportedFeatureError,
)
from pepforge.forcefields.base import ParameterSet
from pepforge.forcefields.charmm36m import (
    Charmm36mTable,
    TerminusPatch,
    element_from_mass,
    load_charmm36m,
    residue_codes,
    terminus_patches,
)
from pepforge.forcefields.charmm_prm import WILDCARD_SOURCE, Match, PrmEntries, read_prm
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.pipeline.script_expectations import (
    ATOM_COUNT,
    COMPUTED_DETAIL,
    MISSING_PARAMETERS,
    NET_CHARGE,
    NOT_EXECUTED,
    NOT_EXECUTED_OPTION_DISABLED,
    PRODUCED_DETAIL,
    SCRIPT_CONTROLS,
    TERMINI,
    ScriptChain,
    expected_end,
    script_expectations,
)
from pepforge.pipeline.single_point_checks import (
    DECLARED_FILES_CAUSE,
    ENERGY_SINGLE_POINT,
    OPTION_DISABLED_CAUSE,
    judge_single_point,
    not_executed_reason,
    single_point_not_executed,
    with_namd_parameters,
)
from pepforge.pipeline.stage import StageContext, raw_verdict_mention
from pepforge.residues.ccd import CcdTable, load_ccd_components
from pepforge.residues.structure_components import (
    StructureComponents,
    load_structure_components,
)

INVENTORY_CONTROLS = tuple(c.control_id for c in CONTROLS if c.control_id.startswith("inventory."))
TOPOLOGY_CONTROLS = (*INVENTORY_CONTROLS, *SCRIPT_CONTROLS)
"""Les douze contrôles jugés sur le `.psf` relu, dans l'ordre du catalogue."""

CHAIN_LABEL = "peptide"
NOTE_DETAIL = "note"
RELU_DETAIL = "relu"
ERROR_DETAIL = "erreur"

SAME_DEFECT_NOTE = "un même défaut peut faire échouer plusieurs contrôles"
"""Texte de Firas (Q-M7.2b.0-1), énoncé une fois dans les notes du rapport."""

TERMINI_LIMITATION = (
    "limitation : par les seuls atomes lourds, NTER et NNEU, CTER et PCTE ne se distinguent "
    "pas ; ils ne le sont que par la charge par résidu (script.net_charge)"
)
WILDCARD_NOTE = (
    f"joker seulement = entrée trouvée ({WILDCARD_SOURCE}) ; quelle "
    "entrée NAMD retient : à déterminer (M7.2a)"
)
CT2_NO_CMAP_NOTE = "dernier résidu sans CMAP (CT2, toppar figé)"
UNREAD = "relevé sans verdict"
NAMD_NOT_REQUESTED = (
    "NAMD non lancé : niveau 0 demandé, energy.single_point est de niveau 1 (M7.2a)"
)
PSF_READ = ".psf relu"
"""Face produite d'un `script.*` dont la face attendue n'est pas calculable alors qu'un
`.psf` a bien été relu : jamais « non exécuté » (revue du 10 décembre 2026)."""


@dataclass(frozen=True)
class TopologyJudgement:
    """Les douze résultats, dans l'ordre du catalogue, et les notes du rapport."""

    results: tuple[CheckResult, ...]
    notes: tuple[str, ...]


def _order(results: Sequence[CheckResult]) -> tuple[CheckResult, ...]:
    rank = {cid: i for i, cid in enumerate(TOPOLOGY_CONTROLS)}
    return tuple(sorted(results, key=lambda r: rank[r.check_id]))


def _with(result: CheckResult, **details: str) -> CheckResult:
    return replace(result, details={**result.details, **details})


def _verdict(
    original: CheckResult, ok: bool, message: str, produced: str, **details: str
) -> CheckResult:
    """Verdict d'un `script.*` dont la face attendue est calculée (`COMPUTED_DETAIL`)."""
    control = next(c for c in CONTROLS if c.control_id == original.check_id)
    return CheckResult(
        original.check_id,
        Status.PASS if ok else Status.FAIL,
        f"niveau {int(control.level)} — {control.label} : {message}",
        checklist_item=original.checklist_item,
        details={**original.details, PRODUCED_DETAIL: produced, **details},
    )


# ------------------------------------------------------------------- inventaire (inventory.*)


def _terminus_key(
    back: PsfReadback, patches: dict[str, TerminusPatch], side: str, position: int
) -> tuple[str, str]:
    """Clé PepForge de l'extrémité relue sur les lignes `REMARKS patch`, et le patch."""
    found = [(p, patches[p]) for p, n in back.patches if n == position and p in patches]
    found = [(p, t) for p, t in found if t.side == side]
    if len(found) == 1:
        return found[0][1].terminus, found[0][0]
    if not found:
        return f"aucun patch d'extrémité {side} relu sur le résidu {position}", "aucun"
    names = ", ".join(p for p, _ in found)
    return f"plusieurs patches d'extrémité {side} relus ({names})", names


def _inventory(
    protonation: ProtonationResult,
    expected: ExpectedTopology,
    back: PsfReadback,
    table: Charmm36mTable,
) -> list[CheckResult]:
    peptide = protonation.peptide
    codes = [r.code for r in peptide.residues]
    per = expected.atoms_per_residue()
    want = replace(
        expected_from_peptide(peptide),
        atom_counts={f"{p}:{codes[p - 1]}": len(names) for p, names in sorted(per.items())},
        net_charge=float(protonation.net_charge),
        cmap_terms=len(expected.cmaps),
        source="représentation interne, topologie attendue du .rtf (M7.1), module 2",
    )
    resi = residue_codes(table)
    patches = terminus_patches(table)
    read = [resi.get(name, f"?{name}") for _, name in back.residues]
    last = len(back.residues)
    n_key, n_patch = _terminus_key(back, patches, N_TERMINUS_SITE, 1)
    c_key, c_patch = _terminus_key(back, patches, C_TERMINUS_SITE, last)
    got = Inventory(
        residue_sequence=tuple(read),
        n_terminus=n_key,
        c_terminus=c_key,
        atom_counts={f"{n}:{read[n - 1]}": count for n, count in sorted(back.atom_counts.items())},
        backbone_bonds=back.backbone_bonds,
        disulfides=back.disulfides,
        net_charge=float(back.net_charge),
        cmap_terms=back.cmap_terms,
        source=".psf relu",
    )
    notes = {
        "inventory.n_terminus": f"patch {n_patch} (ligne REMARKS patch du .psf)",
        "inventory.c_terminus": f"patch {c_patch} (ligne REMARKS patch du .psf)",
        "inventory.net_charge": f"tolérance {CHARGE_TOLERANCE:g} (CHARGE_TOLERANCE)",
        "inventory.residue_sequence": "RESI relus traduits par la table CHARMM36m",
    }
    return [
        _with(r, **{NOTE_DETAIL: notes[r.check_id]}) if r.check_id in notes else r
        for r in compare(want, got)
    ]


# --------------------------------------------------------------------- fin de script (script.*)


def terminus_positions(
    protonation: ProtonationResult, back: PsfReadback, patches: dict[str, TerminusPatch]
) -> dict[str, int]:
    """Position de chaque extrémité ionisable (`site` `N` ou `C`), lue sur la ligne
    `REMARKS patch` dont le patch pose cet état (Q-M7.2b.0-3, option A de Firas).

    Exactement une ligne, sur le premier résidu (`N`) ou le dernier (`C`) ; sinon
    `TerminusPositionError`. Jamais d'attribution par défaut.
    """
    last = len(back.residues)
    positions: dict[str, int] = {}
    for assignment in protonation.assignments:
        site = assignment.site
        if site not in (N_TERMINUS_SITE, C_TERMINUS_SITE):
            continue
        names = {p for p, t in patches.items() if t.side == site and t.state == assignment.state}
        lines = [(p, n) for p, n in back.patches if p in names]
        where = 1 if site == N_TERMINUS_SITE else last
        if len(lines) != 1 or lines[0][1] != where:
            read = ", ".join(f"{p} sur {n}" for p, n in lines) or "aucune"
            raise TerminusPositionError(
                f"extrémité {site} ({assignment.state}) : une ligne REMARKS patch "
                f"{'/'.join(sorted(names)) or '(aucun patch déclaré)'} attendue sur le résidu "
                f"{where}, relu : {read}"
            )
        positions[site] = lines[0][1]
    return positions


def _signed(value: Decimal | int) -> str:
    """Charge relue à 4 décimales (M7.2b.1-bis, Firas, 14 décembre 2026)."""
    return f"{Decimal(value):+.4f}"


GAP_DECIMALS = 6
"""Décimales de l'écart de charge : celles des charges écrites par psfgen dans le `.psf`
X-PLOR (colonne de charge à 6 décimales, relevés de M7.0)."""


def charge_gap(
    label: str, produced: Decimal, expected: Decimal | int, tolerance: Decimal, source: str = ""
) -> str:
    """Écart de charge d'un `FAIL` de `script.net_charge` (M7.2b.1-bis, Firas, 14 décembre
    2026) : charge relue à 4 décimales, charge attendue, écart signé et tolérance, pour qu'un
    écart sous 0,005 ne s'écrive jamais « +0.00 relu, +0 attendu ». L'écart est écrit à
    `GAP_DECIMALS` décimales (celles des charges du `.psf`) : arrondi à 4, un écart de
    0,001003 s'écrirait « +0.0010 », égal à la tolérance, sous un `FAIL` (revue high). Le
    verdict n'en dépend pas."""
    want = Decimal(expected)
    return (
        f"{label} : {_signed(produced)} relu, {_signed(want)} attendu{source}, "
        f"écart {produced - want:+.{GAP_DECIMALS}f}, tolérance {tolerance}"
    )


def _net_charge(
    original: CheckResult,
    protonation: ProtonationResult,
    back: PsfReadback,
    patches: dict[str, TerminusPatch],
) -> CheckResult:
    produced_total = back.net_charge
    produced = [back.residue_charges.get(p, Decimal(0)) for p in range(1, len(back.residues) + 1)]
    relu = f"{_signed(produced_total)} ; par résidu {', '.join(_signed(q) for q in produced)}"
    try:
        positions = terminus_positions(protonation, back, patches)
    except TerminusPositionError as error:
        return _verdict(
            original,
            False,
            f"position d'extrémité non lue : {error}",
            relu,
            **{ERROR_DETAIL: type(error).__name__},
        )
    count = len(protonation.peptide.residues)
    expected = dict.fromkeys(range(1, count + 1), 0)
    for assignment in protonation.assignments:
        site = assignment.site
        position = positions[site] if site in positions else int(site)
        expected[position] += assignment.charge
    tolerance = Decimal(str(CHARGE_TOLERANCE))
    problems = []
    if abs(produced_total - protonation.net_charge) > tolerance:
        problems.append(
            charge_gap("total", produced_total, protonation.net_charge, tolerance, " (module 2)")
        )
    if len(produced) != count:
        problems.append(f"{len(produced)} résidus relus, {count} attendus")
    problems += [
        charge_gap(f"résidu {p}", q, expected[p], tolerance)
        for p, q in enumerate(produced, start=1)
        if p in expected and abs(q - expected[p]) > tolerance
    ]
    attendu = f"{protonation.net_charge:+d} ; par résidu " + ", ".join(
        f"{expected[p]:+d}" for p in sorted(expected)
    )
    message = "; ".join(problems) if problems else f"{relu} conforme au module 2"
    return _verdict(
        original,
        not problems,
        message,
        relu,
        **{
            "attendu_par_résidu": attendu,
            "positions_des_extrémités": ", ".join(f"{s}={p}" for s, p in positions.items())
            or "aucune extrémité ionisable",
            NOTE_DETAIL: f"tolérance {CHARGE_TOLERANCE:g} par résidu et au total",
        },
    )


def _atom_count(
    original: CheckResult, expected: ExpectedTopology, back: PsfReadback
) -> CheckResult:
    heavy = int(original.details["atomes_lourds_total"])
    total = len(expected.atoms)
    ok = back.atom_count == total and back.heavy_atom_count == heavy
    relu = f"{back.atom_count}, dont {back.heavy_atom_count} lourds"
    return _verdict(
        original,
        ok,
        f"{relu} relus, {total} attendus (.rtf) dont {heavy} lourds (CCD)",
        relu,
        attendu_total=f"{total} (topologie attendue du .rtf)",
    )


def _expected_group(
    protonation: ProtonationResult, side: str, ccd: CcdTable, components: StructureComponents
) -> TerminalGroup:
    """Groupe terminal attendu sur le graphe du CCD : résidu terminal (atomes lourds non
    partants) et atomes de l'extrémité déclarée (`expected_end`), liés à l'ancre."""
    peptide = protonation.peptide
    residue = peptide.residues[0 if side == N_TERMINUS_SITE else -1]
    component = ccd.get(residue.code)
    end = expected_end(peptide, side, ccd, components)
    if component is None:  # garde : `expected_end` et `_blocking` l'ont déjà refusé
        raise ConfigurationError(f"{residue.code} absent du CCD versionné")
    own, cap = "résidu", "extrémité"
    elements = {(own, n): e for n, e in component.heavy_atoms.items()}
    elements.update({(cap, n): e for n, e in end.heavy_atoms})
    bonds = {frozenset({(own, a), (own, b)}) for a, b in component.heavy_bonds}
    bonds |= {frozenset({(cap, a), (cap, b)}) for a, b in end.bonds}
    if end.heavy_atoms:
        for link in end.link.split(", "):
            added, anchor = link.split("–")
            bonds.add(frozenset({(cap, added), (own, anchor)}))
    anchor_name = "N" if side == N_TERMINUS_SITE else "C"
    return terminal_group(elements, bonds, (own, anchor_name), (own, "CA"))


def _termini(
    original: CheckResult,
    protonation: ProtonationResult,
    back: PsfReadback,
    ccd: CcdTable,
    components: StructureComponents,
) -> CheckResult:
    problems: list[str] = []
    seen: list[str] = []
    for side, got in ((N_TERMINUS_SITE, back.n_end), (C_TERMINUS_SITE, back.c_end)):
        want = _expected_group(protonation, side, ccd, components)
        if got is None:
            problems.append(f"côté {side} : ancre du squelette absente du .psf")
            continue
        seen.append(f"{side} : {got.describe()}")
        if got != want:
            problems.append(f"côté {side} : attendu {want.describe()}, relu {got.describe()}")
    relu = " | ".join(seen) or "aucune extrémité relue"
    return _verdict(
        original,
        not problems,
        "; ".join(problems) if problems else f"extrémités conformes au CCD ({relu})",
        relu,
        **{NOTE_DETAIL: f"éléments et liaisons lourdes, jamais les noms ; {TERMINI_LIMITATION}"},
    )


def _missing_parameters(original: CheckResult, back: PsfReadback) -> CheckResult:
    coverage = back.coverage
    relu = (
        f"absents {len(coverage.absent)} ; exact / joker seulement / absent : {coverage.describe()}"
    )
    message = (
        f"{len(coverage.absent)} terme(s) sans entrée du .prm : {'; '.join(coverage.absent)}"
        if coverage.absent
        else f"aucun terme sans entrée du .prm ({coverage.describe()})"
    )
    return _verdict(
        original,
        not coverage.absent,
        message,
        relu,
        **{NOTE_DETAIL: WILDCARD_NOTE},
    )


def _notes(expected: ExpectedTopology, back: PsfReadback) -> tuple[str, ...]:
    coverage = back.coverage
    notes = [
        SAME_DEFECT_NOTE,
        f"{UNREAD} : types à paramètres 1-4 explicites : "
        f"{', '.join(coverage.types_with_14) or 'aucun'}",
        f"{UNREAD} : NBFIX applicables : {', '.join(coverage.nbfix) or 'aucune'}",
        f"{UNREAD} : {sum(c[Match.WILDCARD_ONLY] for c in coverage.counts.values())} terme(s) à "
        f"joker seulement, {len(coverage.wildcard_only)} type(s) distinct(s)"
        + (f" ({'; '.join(coverage.wildcard_only)})" if coverage.wildcard_only else "")
        + f" ; {WILDCARD_NOTE}",
    ]
    if expected.blocks_per_position and "CT2" in expected.blocks_per_position[-1]:
        notes.append(CT2_NO_CMAP_NOTE)
    return tuple(notes)


def _chains(protonation: ProtonationResult) -> list[ScriptChain]:
    return [ScriptChain(CHAIN_LABEL, protonation.peptide, protonation)]


def judge_topology(
    protonation: ProtonationResult,
    expected: ExpectedTopology,
    psf: PsfFile,
    config: PrepConfig,
    prm: PrmEntries,
    table: Charmm36mTable | None = None,
    ccd: CcdTable | None = None,
    components: StructureComponents | None = None,
) -> TopologyJudgement:
    """Les douze contrôles sur un `.psf` relu ; ne s'arrête pas au premier écart."""
    table = table or load_charmm36m()
    ccd = ccd or load_ccd_components()
    components = components or load_structure_components()
    back = readback(psf, prm, element_from_mass)
    results = _inventory(protonation, expected, back, table)
    patches = terminus_patches(table)
    judges: dict[str, Callable[[CheckResult], CheckResult]] = {
        NET_CHARGE: lambda r: _net_charge(r, protonation, back, patches),
        ATOM_COUNT: lambda r: _atom_count(r, expected, back),
        MISSING_PARAMETERS: lambda r: _missing_parameters(r, back),
        TERMINI: lambda r: _termini(r, protonation, back, ccd, components),
    }
    for result in script_expectations(_chains(protonation), config, ccd, components, PSF_READ):
        # Face attendue non calculable ou incohérente : le `FAIL` est rendu tel quel.
        computed = COMPUTED_DETAIL in result.details
        results.append(judges[result.check_id](result) if computed else result)
    return TopologyJudgement(_order(results), _notes(expected, back))


def not_executed(
    protonation: ProtonationResult, config: PrepConfig, reason: str = NOT_EXECUTED
) -> tuple[CheckResult, ...]:
    """Les douze `FAIL` « non exécuté » (aucun `.psf` relu), faces attendues comprises."""
    inventory = [
        CheckResult(
            control.control_id,
            Status.FAIL,
            f"niveau {int(control.level)} — {control.label} : {reason}",
            checklist_item=control.checklist_item,
            details={"face_attendue": control.expected_face, PRODUCED_DETAIL: reason},
        )
        for control in CONTROLS
        if control.control_id in INVENTORY_CONTROLS
    ]
    scripts = script_expectations(_chains(protonation), config, reason=reason)
    return _order([*inventory, *scripts])


# ------------------------------------------------------------------------- étape du pipeline


@dataclass(frozen=True)
class TopologyInput:
    """Entrée de l'étape : structure construite, protonation du module 2, paramètres."""

    structure: Structure
    protonation: ProtonationResult
    parameters: ParameterSet


@dataclass(frozen=True)
class DeclaredFiles:
    """`.psf` X-PLOR et `.pdb` produits hors de PepForge, déclarés pour être jugés
    (Q-M7.2b.0-2, option C) : relus par les contrôles de M7.1 avant les douze contrôles."""

    psf: Path
    pdb: Path


@dataclass(frozen=True)
class TopologyOutput:
    files: EngineFiles
    results: tuple[CheckResult, ...]

    @property
    def stage_results(self) -> tuple[CheckResult, ...]:
        """Résultats que `run_stage` doit tous voir jugés (`JudgedOutput`, garde de M7.2a.1)."""
        return self.results


def _prm_path(parameters: ParameterSet) -> Path:
    found = [s.path for s in parameters.parameter_files if s.path and s.path.suffix == ".prm"]
    if len(found) != 1:
        raise ConfigurationError(
            f"ParameterSet : un seul fichier .prm attendu, {len(found)} déclarés "
            "(`parameter_files`)"
        )
    return found[0]


class TopologyStage:
    """Écriture NAMD (`NamdWriter`) puis jugement des douze contrôles (Q-M7.2b.0-9)."""

    name = "topologie NAMD"

    def __init__(self, writer: NamdWriter, declared: DeclaredFiles | None = None) -> None:
        if declared is not None and writer.toolchain is not None:
            raise ConfigurationError(
                "fichiers déclarés et option psfgen ensemble : un seul .psf peut être jugé"
            )
        self.writer = writer
        self.declared = declared

    def run(self, data: TopologyInput, context: StageContext) -> TopologyOutput:
        config = context.config
        if config.goal is None:
            raise ConfigurationError("objectif absent de la configuration (`goal`)")
        if config.goal is not SimulationGoal.FREE_PEPTIDE:
            raise UnsupportedFeatureError(f"{SINGLE_SEGMENT} : objectif {config.goal.value}")
        files = self.writer.write_topology(
            data.structure, data.parameters, context.workdir / "namd"
        )
        expected = expected_topology(data.parameters, read_rtf(files.files["topology_rtf"]))
        psf_path: Path | None = files.files.get("topology")
        if self.declared is not None:
            files = self._declared(files, expected)
            psf_path = self.declared.psf
        if psf_path is None:
            reason = (
                NOT_EXECUTED_OPTION_DISABLED
                if self.writer.toolchain is None
                else f"non exécuté : {files.notes[0]}, aucun .psf produit ni déclaré"
            )
            results = not_executed(data.protonation, config, reason)
            notes: tuple[str, ...] = ()
        else:
            judgement = judge_topology(
                data.protonation,
                expected,
                read_psf(psf_path),
                config,
                read_prm(_prm_path(data.parameters)),
            )
            results, notes = judgement.results, judgement.notes
        if config.validation_level >= ValidationLevel.NUMERIC_COHERENCE:
            energy, run = self._single_point(files, expected, psf_path, context)
            results = (
                *(
                    with_namd_parameters(r, run) if r.check_id == MISSING_PARAMETERS else r
                    for r in results
                ),
                energy,
            )
        elif self.writer.toolchain is not None and self.writer.toolchain.namd3 is not None:
            notes = (*notes, NAMD_NOT_REQUESTED)
        context.journal.record(
            "topology_checks",
            f"{len(results)} contrôles sur le .psf relu (inventory.* et script.*, M7.2b ; "
            "energy.single_point au niveau 1, M7.2a)",
            psf=str(psf_path) if psf_path else "aucun",
            failed=[r.check_id for r in results if r.status is not Status.PASS],
            notes=list(notes),
        )
        return TopologyOutput(replace(files, notes=(*files.notes, *notes)), results)

    def _single_point(
        self,
        files: EngineFiles,
        expected: ExpectedTopology,
        psf_path: Path | None,
        context: StageContext,
    ) -> tuple[CheckResult, SinglePointRun | None]:
        """NAMD en point unique sur le `.psf` de psfgen relu conforme ; sinon « non exécuté »."""
        if self.declared is not None:
            return single_point_not_executed(not_executed_reason(DECLARED_FILES_CAUSE)), None
        if self.writer.toolchain is None:
            return single_point_not_executed(not_executed_reason(OPTION_DISABLED_CAUSE)), None
        if psf_path is None:
            return single_point_not_executed(not_executed_reason(files.notes[0])), None
        run = self.writer.single_point(context.workdir / "namd")
        result = judge_single_point(run, expected, read_psf(psf_path).net_charge)
        context.journal.record(
            "namd_single_point",
            "énergie en point unique par NAMD (M7.2a), aucun jugement d'une énergie",
            verdict=run.verdict.describe(),
            **raw_verdict_mention(ENERGY_SINGLE_POINT, run.verdict.status.value),
            energy=run.log.energy_line if run.log else "aucune",
            outputs=dict(run.outputs or {}),
        )
        return result, run

    def _declared(self, files: EngineFiles, expected: ExpectedTopology) -> EngineFiles:
        assert self.declared is not None
        paths = {
            **files.files,
            "topology": self.declared.psf,
            "coordinates": self.declared.pdb,
        }

        def fail(failed: list[str], category: str) -> ExternalRunFailedError:
            return ExternalRunFailedError(
                f"{self.name} (fichiers déclarés)",
                [*failed, "fichiers déclarés non vérifiés"],
                category=category,
                returncode=None,
                line=None,
                log=None,
                files=dict(paths),
            )

        # Mêmes catégories que la relecture de `NamdWriter` (M7.1) : aucune exception Python
        # non nommée pour un fichier déclaré absent ou illisible.
        try:
            findings = verify_psfgen_outputs(expected, self.declared.psf, self.declared.pdb)
            psf = read_psf(self.declared.psf)
        except (StructureFormatError, UnicodeDecodeError) as error:
            raise fail([f"relecture impossible : {error}"], PSF_FORMAT) from error
        except OSError as error:
            raise fail([f"fichier déclaré absent : {error}"], OUTPUT_MISSING) from error
        failed = [f"{f.check} : {f.message}" for f in findings if not f.passed]
        if failed:
            raise fail(failed, "reread")
        return replace(
            files,
            files=paths,
            net_charge=float(psf.net_charge),
            atom_count=len(psf.atoms),
            notes=(
                *files.notes,
                f"fichiers déclarés : relecture, {len(findings)} contrôles conformes",
            ),
        )


def _picker(control_id: str) -> Callable[[TopologyOutput], CheckResult]:
    def pick(output: TopologyOutput) -> CheckResult:
        found = [r for r in output.results if r.check_id == control_id]
        if len(found) == 1:
            return found[0]
        return CheckResult(
            control_id, Status.FAIL, f"{len(found)} résultats produits (un seul attendu)"
        )

    return pick


TOPOLOGY_CHECKS: tuple[Check[TopologyOutput], ...] = tuple(
    Check(cid, f"{cid} sur le .psf relu", _picker(cid)) for cid in TOPOLOGY_CONTROLS
)
"""Contrôles de `run_stage` pour `TopologyStage` au niveau 0 : les douze du catalogue. À
partir du niveau 1, passer `stage_checks(level)`, qui juge aussi `energy.single_point`."""

SINGLE_POINT_CHECK: Check[TopologyOutput] = Check(
    ENERGY_SINGLE_POINT, f"{ENERGY_SINGLE_POINT} par NAMD", _picker(ENERGY_SINGLE_POINT)
)


def stage_checks(level: ValidationLevel) -> tuple[Check[TopologyOutput], ...]:
    """Contrôles de `run_stage` pour le niveau demandé : `energy.single_point` à partir du
    niveau 1 (M7.2a), jamais au niveau 0."""
    if level >= ValidationLevel.NUMERIC_COHERENCE:
        return (*TOPOLOGY_CHECKS, SINGLE_POINT_CHECK)
    return TOPOLOGY_CHECKS
