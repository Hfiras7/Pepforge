"""Étape de solvatation du peptide libre et ses sept contrôles `solvation.*` (étape 8, M8.1).

Arbitrages de Firas du 16 décembre 2026 (cadrage Q-M8-1 à 12, M8.0 Q-M8.0-1 à 15) :

- la configuration (`SolvationSpec`) est **lue**, jamais complétée : une décision absente lève
  `ConfigurationError` en les nommant toutes ; une forme autre que `cube` est refusée
  (`UnsupportedFeatureError`, Q-M8-3) ; un système non neutralisé est refusé jusqu'à l'étape 9
  (`SolvationRefusedError` `not_neutralized`, Q-M8-10) ; peptide libre seul (complexe : étape 12) ;
- le soluté est lu sur le `.psf` et le `.pdb` de psfgen relus conformes (étape X1), classé pour la
  règle de M5.3 par sa connectivité et ses masses ;
- la boîte d'eau n'est **jamais versionnée** (licence, décision du 16 décembre 2026, 14 h 40
  UTC) : elle est désignée par son chemin et contrôlée par son SHA-256 ; sans elle, ou sans
  l'option psfgen, les sept contrôles sont des `FAIL` « non exécuté », jamais `NOT_VERIFIED` ;
- les contrôles sont jugés sur les fichiers **relus** (`.psf`, `.pdb`, `cellule.namd`), jamais
  sur le seul objet placé : inventaire, charge nette, nombre d'ions, marge, chevauchements
  (règle de M5.3, lecture V2, Q-M8.0-7 et 11 ; ions par distances de placement, Q-M8.0-6 (c)),
  coordonnées (géométrie de l'eau à la tolérance déduite de l'écriture à 3 décimales,
  Q-M8.0-14) et `NBFIX` actifs (Q-M8.0-5 (b)).
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from decimal import Decimal
from itertools import product
from pathlib import Path

from pepforge.build.solvation import (
    WATER_CLASSES,
    IonRequest,
    OverlapAtom,
    bounding_center,
    max_extent,
    nearest_integer,
    pair_overlap_fails,
    periodic_distance,
    solvate_solute,
    water_water_fails,
)
from pepforge.checks.base import Check, CheckResult, Status
from pepforge.checks.inventory import CHARGE_TOLERANCE
from pepforge.checks.levels import CONTROLS
from pepforge.config import SimulationGoal, SolvationSpec
from pepforge.core.solvent import SoluteAtom, SolventSystem, Vector
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_single_point import load_single_point_table
from pepforge.engines.namd_solvation import (
    WATER_RESIDUE,
    load_segment_limits,
    psf_is_extended,
    read_cell,
    water_segment_names,
)
from pepforge.engines.psf import PdbAtom, PsfAtom, PsfFile, read_psf, read_psfgen_pdb
from pepforge.exceptions import (
    ConfigurationError,
    SolvationRefusedError,
    UnsupportedFeatureError,
)
from pepforge.forcefields.charmm36m import element_from_mass
from pepforge.forcefields.charmm_water_ions import (
    active_nbfix,
    ion_resi,
    ion_residues,
    nbfix_entries,
    water_geometry,
    water_residue,
)
from pepforge.io.water_box import read_water_box
from pepforge.pipeline.stage import StageContext
from pepforge.residues.hydrogens import CcdGeometry, load_ccd_geometry
from pepforge.residues.solvation_rules import (
    SolvationRules,
    WaterBoxReference,
    load_solvation_rules,
    water_box_reference,
)
from pepforge.residues.steric import StericOverlapRules, load_steric_overlap

SOLVATION_CONTROLS = tuple(c.control_id for c in CONTROLS if c.control_id.startswith("solvation."))
INVENTORY = "solvation.inventory"
NET_CHARGE = "solvation.net_charge"
ION_COUNT = "solvation.ion_count"
BOX_MARGIN = "solvation.box_margin"
CLASHES = "solvation.clashes"
COORDINATES = "solvation.coordinates"
NBFIX = "solvation.nbfix"

NOT_EXECUTED = "non exécuté"
OPTION_DISABLED_CAUSE = "option psfgen désactivée, aucun .psf solvaté produit"
NO_SOLUTE_CAUSE = "aucun .psf du soluté relu (étape de topologie non exécutée)"
NO_BOX_CAUSE = "boîte d'eau non désignée (chemin et SHA-256 exigés), aucun système placé"
COUNT_METHOD = "cell_minus_solute_volume"
HIS_NAMES = {"HSD": "HIS", "HSE": "HIS", "HSP": "HIS"}
"""Noms CHARMM de l'histidine (`HSD`, `HSE`, `HSP`) → composant du CCD (`HIS`), pour lire ses
atomes aromatiques ; sans effet sur la protonation, lue sur les hydrogènes du `.psf`."""

PDB_DECIMALS = 3
"""Décimales des coordonnées écrites par psfgen dans le `.pdb` (format PDB, `%8.3f`)."""

LISTED = 6


def _show(items: Sequence[str]) -> str:
    head = ", ".join(items[:LISTED])
    return head + (f" … ({len(items)} en tout)" if len(items) > LISTED else "")


# ------------------------------------------------------------------ configuration lue


@dataclass(frozen=True)
class SolvationSettings:
    """`SolvationSpec` lue et vérifiée, ions traduits en `RESI` de la topologie dérivée."""

    margin: float
    salt_molar: float
    box: WaterBoxReference
    tiling: bool
    request: IonRequest


def read_settings(spec: SolvationSpec, rules: SolvationRules) -> SolvationSettings:
    """Lit la configuration ; rien n'est complété (Q-M8-11)."""
    missing = spec.missing_decisions()
    if missing:
        raise ConfigurationError("solvatation : décisions absentes : " + ", ".join(missing))
    assert spec.box_shape is not None and spec.margin_angstrom is not None
    assert spec.salt_concentration_molar is not None and spec.cation is not None
    assert spec.anion is not None and spec.water_box is not None and spec.seed is not None
    assert spec.ion_solute_min_angstrom is not None and spec.ion_ion_min_angstrom is not None
    assert spec.water_box_tiling is not None and spec.ion_count_method is not None
    if spec.box_shape not in rules.shapes:
        raise UnsupportedFeatureError(
            f"solvatation : forme {spec.box_shape!r} non prise en charge ({rules.shape_source})"
        )
    if spec.neutralize is not True:
        raise SolvationRefusedError(
            "solvatation : système non neutralisé refusé jusqu'à l'étape 9 (Q-M8-10)",
            "not_neutralized",
        )
    if spec.ion_count_method != rules.count_method:
        raise ConfigurationError(
            f"solvatation : méthode {spec.ion_count_method!r} inconnue ; seule "
            f"{rules.count_method!r} est prise en charge (Q-M8-6 (a))"
        )
    for name, value in (
        ("margin_angstrom", spec.margin_angstrom),
        ("salt_concentration_molar", spec.salt_concentration_molar),
        ("ion_solute_min_angstrom", spec.ion_solute_min_angstrom),
        ("ion_ion_min_angstrom", spec.ion_ion_min_angstrom),
    ):
        if (
            not math.isfinite(value)
            or value < 0
            or (name != "salt_concentration_molar" and value == 0)
        ):
            raise ConfigurationError(f"solvatation : {name} = {value} hors du domaine")
    cation, anion = ion_resi(spec.cation), ion_resi(spec.anion)
    return SolvationSettings(
        margin=spec.margin_angstrom,
        salt_molar=spec.salt_concentration_molar,
        box=water_box_reference(spec.water_box),
        tiling=spec.water_box_tiling,
        request=IonRequest(
            salt_molar=spec.salt_concentration_molar,
            cation=cation.name,
            anion=anion.name,
            cation_charge=int(cation.charge),
            anion_charge=int(anion.charge),
            ion_solute_min=spec.ion_solute_min_angstrom,
            ion_ion_min=spec.ion_ion_min_angstrom,
            seed=spec.seed,
        ),
    )


def pairlistdist() -> float:
    """`pairlistdist` des réglages NAMD (`namd_single_point.yaml`, M7.2a)."""
    found = [
        s.value for s in load_single_point_table().settings if s.keyword.lower() == "pairlistdist"
    ]
    if len(found) != 1:
        raise ConfigurationError("namd_single_point.yaml : pairlistdist absent ou répété")
    return float(found[0])


# ------------------------------------------------------------------ soluté classé


def _neighbours(psf: PsfFile, limit: int) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {i: [] for i in range(1, limit + 1)}
    for a, b in psf.terms["NBOND"]:
        if a <= limit and b <= limit:
            out[a].append(b)
            out[b].append(a)
    return out


def solute_atoms(
    psf: PsfFile,
    pdb: Sequence[PdbAtom],
    count: int,
    steric: StericOverlapRules,
    ccd: CcdGeometry,
) -> tuple[SoluteAtom, ...]:
    """Les `count` premiers atomes, classés pour la règle de M5.3 : élément par la masse
    (`element_from_mass`), H polaire si son voisin est N, O ou S (`polar_hydrogen_parents`), C et
    H aromatiques par les atomes aromatiques du CCD (`ccd_hydrogens.yaml`), accepteurs O et S, N
    du cycle de His sans H (`his_ring_nitrogens`)."""
    neighbours = _neighbours(psf, count)
    elements = {a.index: element_from_mass(a.mass) for a in psf.atoms[:count]}
    out: list[SoluteAtom] = []
    for atom, position in zip(psf.atoms[:count], pdb[:count], strict=True):
        residue = HIS_NAMES.get(atom.residue_name, atom.residue_name)
        component = ccd.get(residue)
        aromatic = {n for n, a in component.atoms.items() if a.aromatic} if component else set()
        element = elements[atom.index]
        donor = False
        if element == "H":
            bonded = neighbours[atom.index]
            if len(bonded) != 1:
                raise ConfigurationError(
                    f"soluté : H {atom.residue_number}:{atom.name} porte {len(bonded)} liaisons"
                )
            parent = bonded[0]
            if elements[parent] in steric.polar_hydrogen_parents:
                radius, donor = "H_polar", True
            elif psf.atoms[parent - 1].name in aromatic:
                radius = "H_aromatic"
            else:
                radius = "H"
        elif element == "C" and atom.name in aromatic:
            radius = "C_aromatic"
        else:
            radius = element
        acceptor = element in steric.acceptor_elements or (
            residue == "HIS"
            and atom.name in steric.his_ring_nitrogens
            and not any(elements[k] == "H" for k in neighbours[atom.index])
        )
        out.append(
            SoluteAtom(
                index=atom.index,
                label=f"{atom.residue_number}:{atom.name}",
                radius_class=radius,
                donor_hydrogen=donor,
                acceptor=acceptor,
                position=(position.x, position.y, position.z),
            )
        )
    return tuple(out)


def solute_charge(psf: PsfFile) -> int:
    """Charge du soluté relue, entière à `CHARGE_TOLERANCE` près, sinon `ConfigurationError`."""
    total = psf.net_charge
    rounded = int(total.to_integral_value())
    if abs(total - rounded) > Decimal(str(CHARGE_TOLERANCE)):
        raise ConfigurationError(
            f"soluté : charge {total} non entière (tolérance {CHARGE_TOLERANCE})"
        )
    return rounded


# ------------------------------------------------------------------ lecture du système produit


@dataclass(frozen=True)
class Readback:
    """Système solvaté relu : `.psf`, `.pdb`, cellule, et le soluté de référence."""

    solute_psf: PsfFile
    psf: PsfFile
    pdb: tuple[PdbAtom, ...]
    side: float
    origin: Vector
    cube: bool
    extended: bool


def _water_groups(psf: PsfFile, start: int) -> dict[tuple[str, int], list[PsfAtom]]:
    groups: dict[tuple[str, int], list[PsfAtom]] = {}
    for atom in psf.atoms[start:]:
        groups.setdefault((atom.segment, atom.residue_number), []).append(atom)
    return groups


def _result(control_id: str, passed: bool, message: str, **details: str) -> CheckResult:
    control = next(c for c in CONTROLS if c.control_id == control_id)
    return CheckResult(
        control_id,
        Status.PASS if passed else Status.FAIL,
        f"niveau {int(control.level)} — {control.label} : {message}",
        checklist_item=control.checklist_item,
        details={"face_attendue": control.expected_face, **details},
    )


def _inventory(back: Readback, system: SolventSystem) -> CheckResult:
    problems: list[str] = []
    solute, psf, n = back.solute_psf, back.psf, len(back.solute_psf.atoms)
    if back.extended:
        problems.append("première ligne du .psf au format EXT (Q-M8.0-9)")
    if psf.atoms[:n] != solute.atoms:
        problems.append("section du soluté différente du .psf du soluté")
    for section, terms in psf.terms.items():
        mine = tuple(t for t in terms if max(t) <= n)
        if mine != solute.terms.get(section, ()):
            problems.append(f"{section} : termes du soluté différents")
    water_def = water_residue()
    groups = _water_groups(psf, n)
    waters = [k for k, atoms in groups.items() if atoms[0].residue_name == WATER_RESIDUE]
    limits = load_segment_limits()
    expected_segments = water_segment_names(len(system.waters), limits)
    if len(waters) != len(system.waters):
        problems.append(f"{len(waters)} eaux relues, {len(system.waters)} placées")
    segments = sorted({seg for seg, _ in waters})
    if tuple(segments) != expected_segments:
        problems.append(f"segments d'eau {segments} ≠ {list(expected_segments)}")
    for segment in segments:
        numbers = sorted(num for seg, num in waters if seg == segment)
        if numbers != list(range(1, len(numbers) + 1)) or len(numbers) > limits.max_waters:
            problems.append(f"segment {segment} : numérotation non redémarrée à 1 ou trop longue")
    bad_waters = [
        f"{seg}:{num}"
        for seg, num in waters
        if [(a.name, a.atom_type, a.charge) for a in groups[(seg, num)]]
        != [(name, kind, charge) for name, kind, charge in water_def]
    ]
    if bad_waters:
        problems.append(f"eaux non conformes au RESI TIP3 dérivé : {_show(bad_waters)}")
    expected_ions: dict[str, int] = {}
    for ion in system.ions:
        expected_ions[ion.residue] = expected_ions.get(ion.residue, 0) + 1
    found_ions: dict[str, int] = {}
    for key, atoms in groups.items():
        if atoms[0].residue_name == WATER_RESIDUE:
            continue
        residue = atoms[0].residue_name
        definition = ion_definition(residue) if residue in expected_ions else None
        if (
            definition is None
            or len(atoms) != 1
            or key[0] != residue
            or (atoms[0].name, atoms[0].atom_type, atoms[0].charge) != definition
        ):
            problems.append(f"résidu {key[0]}:{key[1]} {residue} inattendu")
            continue
        found_ions[residue] = found_ions.get(residue, 0) + 1
    if found_ions != expected_ions:
        problems.append(f"ions relus {found_ions} ≠ placés {expected_ions}")
    waters_count = len(waters)
    extra = {s: len(t) - len(solute.terms.get(s, ())) for s, t in psf.terms.items()}
    expected_extra = {s: 0 for s in psf.terms}
    expected_extra["NBOND"] = 3 * waters_count
    expected_extra["NTHETA"] = waters_count
    if extra != expected_extra:
        problems.append(f"termes ajoutés {extra} ≠ {expected_extra} (TIP3 : 3 liaisons, 1 angle)")
    pdb_keys = [(a.segment, a.residue_number, a.residue_name, a.name) for a in back.pdb]
    psf_keys = [(a.segment, a.residue_number, a.residue_name, a.name) for a in psf.atoms]
    if pdb_keys != psf_keys:
        problems.append("atomes du .pdb différents de ceux du .psf (ordre ou noms)")
    return _result(
        INVENTORY,
        not problems,
        "; ".join(problems)
        if problems
        else (
            f"soluté identique ({n} atomes), {waters_count} eaux TIP3 en "
            f"{len(segments)} segment(s), ions {found_ions}"
        ),
        relu=f"{len(psf.atoms)} atomes",
    )


def ion_definition(residue: str) -> tuple[str, str, Decimal] | None:
    """(nom, type, charge) de l'atome unique d'un ion de la topologie dérivée, par son `RESI`."""
    found = ion_residues().get(residue)
    if found is None:
        return None
    return (found.name, found.atom_type, found.charge)


def _net_charge(back: Readback) -> CheckResult:
    total = back.psf.net_charge
    passed = abs(total) <= Decimal(str(CHARGE_TOLERANCE))
    return _result(
        NET_CHARGE,
        passed,
        f"charge relue {total} (attendue 0, tolérance {CHARGE_TOLERANCE})",
        relu=str(total),
    )


def _ion_count(
    back: Readback, system: SolventSystem, settings: SolvationSettings, rules: SolvationRules
) -> CheckResult:
    """Recalcul sur les fichiers relus : côté de `cellule.namd`, charge du soluté du `.psf`."""
    exact = (
        settings.salt_molar
        * rules.avogadro
        * (back.side**3 - system.solute_volume)
        * rules.litres_per_cubic_angstrom
    )
    pairs = nearest_integer(exact)
    charge = solute_charge(back.solute_psf)
    expected = {
        settings.request.cation: pairs + max(0, -charge),
        settings.request.anion: pairs + max(0, charge),
    }
    n = len(back.solute_psf.atoms)
    found = {name: 0 for name in expected}
    for atom in back.psf.atoms[n:]:
        if atom.residue_name in found:
            found[atom.residue_name] += 1
    passed = found == expected
    return _result(
        ION_COUNT,
        passed,
        f"n exact {exact:.4f} → {pairs} paires (V_cellule {back.side**3:.2f} Å³ du côté relu, "
        f"V_soluté {system.solute_volume:.2f} Å³), charge du soluté {charge:+d} : attendus "
        f"{expected}, relus {found}",
        relu=str(found),
    )


def _image_gap(positions: Sequence[Vector], side: float) -> float:
    best = math.inf
    shifts = [s for s in product((-1, 0, 1), repeat=3) if s != (0, 0, 0)]
    for a in positions:
        for b in positions:
            d = (a[0] - b[0], a[1] - b[1], a[2] - b[2])
            for s in shifts:
                e = (d[0] + s[0] * side, d[1] + s[1] * side, d[2] + s[2] * side)
                best = min(best, math.sqrt(e[0] ** 2 + e[1] ** 2 + e[2] ** 2))
    return best


def _box_margin(back: Readback, settings: SolvationSettings, rules: SolvationRules) -> CheckResult:
    n = len(back.solute_psf.atoms)
    positions = [(a.x, a.y, a.z) for a in back.pdb[:n]]
    extent = max_extent(positions)
    expected_side = extent + 2 * settings.margin
    guard = rules.pairlist_guard_factor * pairlistdist()
    center = bounding_center(positions)
    gap = _image_gap(positions, back.side)
    # Côté et centre écrits à 4 décimales dans cellule.namd : écart d'écriture ≤ 0,5 × 10⁻⁴,
    # déduit, non choisi.
    written = 0.5e-4
    problems: list[str] = []
    if not back.cube:
        problems.append("cellule non cubique")
    if abs(back.side - expected_side) > written:
        problems.append(f"côté relu {back.side:.4f} ≠ étendue + 2 × marge = {expected_side:.4f}")
    if any(abs(back.origin[k] - center[k]) > written for k in range(3)):
        problems.append("cellOrigin différent du centre de la boîte englobante du soluté")
    if not back.side > guard:
        problems.append(f"côté {back.side:.4f} ≤ {guard:g} (garde {rules.pairlist_guard_source})")
    if gap < 2 * settings.margin - written:
        problems.append(f"écart soluté–image {gap:.4f} Å < 2 × marge")
    return _result(
        BOX_MARGIN,
        not problems,
        "; ".join(problems)
        if problems
        else (
            f"côté {back.side:.4f} Å = étendue {extent:.4f} + 2 × {settings.margin:g} ; écart "
            f"soluté–image {gap:.4f} Å ≥ {2 * settings.margin:g} ; côté > {guard:g} Å"
        ),
        relu=f"{back.side:.4f}",
    )


def _clashes(
    back: Readback,
    solute: Sequence[SoluteAtom],
    settings: SolvationSettings,
    steric: StericOverlapRules,
    rules: SolvationRules,
) -> CheckResult:
    """Toutes les paires du système relu (pas un parcours glouton) : soluté–eau par M5.3, eau–eau
    O–O et H–H par M5.3 (H…O selon `solvation.yaml`, lecture V2), ions par leurs distances de
    placement (ion–soluté, ion–ion ; Q-M8.0-6 (c)), images comprises."""
    side = back.side
    n = len(solute)
    atoms: list[OverlapAtom] = []
    labels: dict[int, str] = {}
    for s in solute:
        atom = OverlapAtom(
            position=s.position,
            radius=steric.radius(s.radius_class),
            donor_hydrogen=s.donor_hydrogen,
            acceptor=s.acceptor,
            owner=-1,
            is_hydrogen=s.radius_class.startswith("H"),
        )
        labels[id(atom)] = s.label
        atoms.append(atom)
    ions: list[tuple[str, Vector]] = []
    groups = _water_groups(back.psf, n)
    for index, ((segment, number), members) in enumerate(groups.items()):
        if members[0].residue_name != WATER_RESIDUE:
            pdb = back.pdb[members[0].index - 1]
            ions.append((f"{segment}:{number}", (pdb.x, pdb.y, pdb.z)))
            continue
        for k, member in enumerate(members):
            pdb = back.pdb[member.index - 1]
            atom = OverlapAtom(
                position=(pdb.x, pdb.y, pdb.z),
                radius=steric.radius(WATER_CLASSES[k]),
                donor_hydrogen=k > 0,
                acceptor=k == 0,
                owner=index,
                is_hydrogen=k > 0,
            )
            labels[id(atom)] = f"{segment}:{number}:{member.name}"
            atoms.append(atom)
    reach = 2 * max(steric.radii.values())
    cells: dict[tuple[int, int, int], list[OverlapAtom]] = {}
    count = max(1, int(side // reach))
    size = side / count

    def cell(p: Vector) -> tuple[int, int, int]:
        return (
            int((p[0] % side) // size) % count,
            int((p[1] % side) // size) % count,
            int((p[2] % side) // size) % count,
        )

    for atom in atoms:
        cells.setdefault(cell(atom.position), []).append(atom)
    span = (-1, 0, 1) if count >= 3 else tuple(range(count))
    failures: list[str] = []
    seen: set[tuple[str, str]] = set()
    for atom in atoms:
        cx, cy, cz = cell(atom.position)
        keys = {
            ((cx + dx) % count, (cy + dy) % count, (cz + dz) % count)
            if count >= 3
            else (dx, dy, dz)
            for dx, dy, dz in product(span, span, span)
        }
        for key in keys:
            for other in cells.get(key, ()):
                if other is atom or other.owner == atom.owner:
                    continue
                first, second = labels[id(atom)], labels[id(other)]
                pair = (min(first, second), max(first, second))
                if pair in seen:
                    continue
                distance = periodic_distance(atom.position, other.position, side)
                if distance >= reach:
                    continue
                water_water = atom.owner >= 0 and other.owner >= 0
                failed = (
                    water_water_fails(atom, other, distance, steric, rules)
                    if water_water
                    else pair_overlap_fails(atom, other, distance, steric)
                )
                if failed:
                    seen.add(pair)
                    failures.append(f"{pair[0]}–{pair[1]} {distance:.3f} Å")
    solute_positions = [s.position for s in solute]
    for label, position in ions:
        nearest = min(periodic_distance(position, p, side) for p in solute_positions)
        if nearest < settings.request.ion_solute_min:
            failures.append(f"ion {label} à {nearest:.3f} Å du soluté")
    for (a, pa), (b, pb) in ((x, y) for i, x in enumerate(ions) for y in ions[i + 1 :]):
        distance = periodic_distance(pa, pb, side)
        if distance < settings.request.ion_ion_min:
            failures.append(f"ions {a}–{b} à {distance:.3f} Å")
    return _result(
        CLASHES,
        not failures,
        f"{len(failures)} paire(s) en échec : {_show(failures)}"
        if failures
        else (
            f"aucun chevauchement sérieux (règle de M5.3, lecture V2) ; ions à "
            f"{settings.request.ion_solute_min:g} Å du soluté et "
            f"{settings.request.ion_ion_min:g} Å "
            "entre eux au moins (distances de placement seules)"
        ),
        relu=f"{len(failures)} échec(s)",
    )


def water_tolerances(decimals: int) -> tuple[float, float]:
    """Tolérances déduites de l'écriture à `decimals` décimales (Q-M8.0-14) : chaque coordonnée
    à ±0,5 × 10⁻ᵈ, chaque atome à ε = √3 × 0,5 × 10⁻ᵈ ; une distance à ±2ε ; l'angle H–O–H à
    ±2 × asin(2ε / (r − 2ε)) (chaque bras tourne au plus de asin(2ε / (r − 2ε))), r = O–H
    nominal. Déduites, non choisies."""
    epsilon = math.sqrt(3) * 0.5 * 10.0**-decimals
    oh = float(water_geometry().oh)
    return 2 * epsilon, math.degrees(2 * math.asin(2 * epsilon / (oh - 2 * epsilon)))


def _angle(a: Vector, o: Vector, b: Vector) -> float:
    u = (a[0] - o[0], a[1] - o[1], a[2] - o[2])
    v = (b[0] - o[0], b[1] - o[1], b[2] - o[2])
    dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    return math.degrees(math.acos(max(-1.0, min(1.0, dot / (nu * nv)))))


def _coordinates(back: Readback, solute_pdb: Sequence[PdbAtom]) -> CheckResult:
    problems: list[str] = []
    n = len(back.solute_psf.atoms)
    occupancy = [
        f"{a.segment}:{a.residue_number}:{a.name}" for a in back.pdb if a.occupancy != "1.00"
    ]
    if occupancy:
        problems.append(f"occupation différente de 1.00 : {_show(occupancy)}")
    seen: dict[tuple[float, float, float], str] = {}
    duplicates: list[str] = []
    for a in back.pdb:
        key = (a.x, a.y, a.z)
        label = f"{a.segment}:{a.residue_number}:{a.name}"
        if key in seen:
            duplicates.append(f"{seen[key]}={label}")
        seen[key] = label
    if duplicates:
        problems.append(f"coordonnées identiques : {_show(duplicates)}")
    moved = [
        f"{a.residue_number}:{a.name}"
        for a, b in zip(back.pdb[:n], solute_pdb, strict=True)
        if (a.x, a.y, a.z) != (b.x, b.y, b.z)
    ]
    if moved:
        problems.append(f"soluté déplacé : {_show(moved)}")
    geometry = water_geometry()
    distance_tol, angle_tol = water_tolerances(PDB_DECIMALS)
    worst_d = worst_a = 0.0
    bad: list[str] = []
    for (segment, number), members in _water_groups(back.psf, n).items():
        if members[0].residue_name != WATER_RESIDUE:
            continue
        o, h1, h2 = (back.pdb[m.index - 1] for m in members)
        po, p1, p2 = ((a.x, a.y, a.z) for a in (o, h1, h2))
        deviations = [abs(math.dist(po, p) - float(geometry.oh)) for p in (p1, p2)]
        angle = abs(_angle(p1, po, p2) - float(geometry.hoh_degrees))
        worst_d = max(worst_d, *deviations)
        worst_a = max(worst_a, angle)
        if max(deviations) > distance_tol or angle > angle_tol:
            bad.append(f"{segment}:{number}")
    if bad:
        problems.append(f"géométrie d'eau hors tolérance déduite : {_show(bad)}")
    return _result(
        COORDINATES,
        not problems,
        "; ".join(problems)
        if problems
        else (
            f"occupation 1.00 partout, aucune coordonnée répétée, soluté inchangé ; eau : écart "
            f"O–H max. {worst_d:.4f} Å (tolérance déduite {distance_tol:.4f}, O–H {geometry.oh} "
            f"l. {geometry.oh_line}), H–O–H max. {worst_a:.3f}° (tolérance déduite "
            f"{angle_tol:.3f}°, {geometry.hoh_degrees}° l. {geometry.hoh_line})"
        ),
        relu=f"O–H {worst_d:.4f} ; H–O–H {worst_a:.3f}",
    )


def _nbfix(back: Readback, parameter_files: Sequence[Path]) -> CheckResult:
    loaded = [
        entry
        for path in parameter_files
        for entry in nbfix_entries(path.read_text(encoding="utf-8"))
    ]
    types = {a.atom_type for a in back.psf.atoms}
    active, inactive = active_nbfix(types, loaded)
    return _result(
        NBFIX,
        not inactive,
        (
            f"NBFIX du bloc 2 inactifs : {_show([e.describe() for e in inactive])}"
            if inactive
            else f"{len(active)} NBFIX du bloc 2 applicables, tous actifs : "
            + (_show([e.describe() for e in active]) or "aucun")
        ),
        relu=", ".join(e.describe() for e in active) or "aucun",
    )


def not_executed(cause: str) -> tuple[CheckResult, ...]:
    """Les sept `FAIL` « non exécuté », faces attendues comprises (jamais `NOT_VERIFIED`)."""
    reason = f"{NOT_EXECUTED} : {cause}"
    return tuple(
        CheckResult(
            control.control_id,
            Status.FAIL,
            f"niveau {int(control.level)} — {control.label} : {reason}",
            checklist_item=control.checklist_item,
            details={"face_attendue": control.expected_face, "produit": reason},
        )
        for control in CONTROLS
        if control.control_id in SOLVATION_CONTROLS
    )


def judge_solvation(
    files: EngineFiles,
    solute_files: EngineFiles,
    system: SolventSystem,
    settings: SolvationSettings,
    steric: StericOverlapRules,
    rules: SolvationRules,
    ccd: CcdGeometry,
) -> tuple[CheckResult, ...]:
    """Les sept contrôles sur les fichiers relus."""
    solute_psf = read_psf(solute_files.files["topology"])
    solute_pdb = read_psfgen_pdb(solute_files.files["coordinates"])
    psf_path = files.files["topology"]
    cell = read_cell(files.files["cell"])
    vectors = cell.vectors
    side = vectors[0][0]
    cube = all(vectors[i][j] == (side if i == j else 0.0) for i in range(3) for j in range(3))
    back = Readback(
        solute_psf=solute_psf,
        psf=read_psf(psf_path),
        pdb=read_psfgen_pdb(files.files["coordinates"]),
        side=side,
        origin=cell.origin,
        cube=cube,
        extended=psf_is_extended(psf_path),
    )
    n = len(solute_psf.atoms)
    solute = solute_atoms(back.psf, back.pdb, n, steric, ccd)
    prm = [solute_files.files["parameters_prm"], files.files["water_ions_prm"]]
    return (
        _inventory(back, system),
        _net_charge(back),
        _ion_count(back, system, settings, rules),
        _box_margin(back, settings, rules),
        _clashes(back, solute, settings, steric, rules),
        _coordinates(back, solute_pdb),
        _nbfix(back, prm),
    )


def final_density(psf: PsfFile, side: float, rules: SolvationRules) -> float:
    """Densité finale (g/cm³) : masses du `.psf` relu / (N_A × côté³ × 10⁻²⁴ cm³/Å³). Rapportée
    par cas, jamais jugée (Q-M8.0-13 ; vérifiée après l'équilibration NPT à l'étape 9)."""
    mass = float(sum((a.mass for a in psf.atoms), Decimal(0)))
    return mass / rules.avogadro / (side**3 * rules.litres_per_cubic_angstrom * 1e3)


# ------------------------------------------------------------------ étape du pipeline


@dataclass(frozen=True)
class SolvationOutput:
    files: EngineFiles
    system: SolventSystem | None
    results: tuple[CheckResult, ...]

    @property
    def stage_results(self) -> tuple[CheckResult, ...]:
        """Résultats que `run_stage` doit tous voir jugés (`JudgedOutput`)."""
        return self.results


class SolvationStage:
    """Placement (`build.solvation`), écriture (`NamdWriter.solvate`), sept contrôles.

    `water_box` : chemin du fichier de la boîte déclarée dans la configuration, hors Git ; son
    SHA-256 est contrôlé à la lecture (`WaterBoxError` s'il diffère). `None` : aucun système
    placé, les sept contrôles « non exécuté »."""

    name = "solvatation NAMD"

    def __init__(self, writer: NamdWriter, water_box: Path | None) -> None:
        self.writer = writer
        self.water_box = water_box

    def run(self, data: EngineFiles, context: StageContext) -> SolvationOutput:
        config = context.config
        if config.goal is None:
            raise ConfigurationError("objectif absent de la configuration (`goal`)")
        if config.goal is not SimulationGoal.FREE_PEPTIDE:
            raise UnsupportedFeatureError(
                f"solvatation : objectif {config.goal.value} (complexe : étape 12)"
            )
        rules = load_solvation_rules()
        settings = read_settings(config.solvation, rules)
        if data.files.get("topology") is None or data.files.get("coordinates") is None:
            return self._unexecuted(data, NO_SOLUTE_CAUSE, context)
        if self.water_box is None:
            return self._unexecuted(data, NO_BOX_CAUSE, context)
        if settings.tiling and settings.box.tiling is None:
            raise ConfigurationError(
                f"boîte {settings.box.key} : pavage demandé, aucun pavage déclaré dans "
                "water_boxes.yaml"
            )
        steric, ccd = load_steric_overlap(), load_ccd_geometry()
        box = read_water_box(self.water_box, settings.box)
        solute_psf = read_psf(data.files["topology"])
        solute_pdb = read_psfgen_pdb(data.files["coordinates"])
        solute = solute_atoms(solute_psf, solute_pdb, len(solute_psf.atoms), steric, ccd)
        system = solvate_solute(
            solute,
            solute_charge(solute_psf),
            box,
            settings.margin,
            pairlistdist(),
            settings.box.tiling if settings.tiling else None,
            settings.request,
            steric,
            rules,
        )
        context.journal.record(
            "solvation",
            "cube, eaux de la boîte déclarée, ions (étape 8)",
            water_box=settings.box.key,
            water_box_sha256=box.sha256,
            tiled=system.tiled,
            side=f"{system.side:.4f}",
            extent=f"{system.extent:.4f}",
            margin=settings.margin,
            solute_volume=f"{system.solute_volume:.2f}",
            salt_pairs_exact=f"{system.salt_pairs_exact:.4f}",
            salt_pairs=system.salt_pairs,
            seed=settings.request.seed,
            counts=dict(system.counts),
            notes=list(system.notes),
        )
        files = self.writer.solvate(
            data, config.solvation, system, context.workdir / "solvatation", context.journal
        )
        if files.files.get("topology") is None:
            cause = (
                OPTION_DISABLED_CAUSE
                if self.writer.toolchain is None
                else f"{files.notes[0]}, aucun .psf solvaté produit"
            )
            return SolvationOutput(files, system, not_executed(cause))
        results = judge_solvation(files, data, system, settings, steric, rules, ccd)
        density = final_density(read_psf(files.files["topology"]), system.side, rules)
        context.journal.record(
            "solvation_checks",
            f"{len(results)} contrôles solvation.* sur le système relu",
            failed=[r.check_id for r in results if r.status is not Status.PASS],
            final_density_g_cm3=f"{density:.4f}",
            density_note=(
                "densité finale rapportée, non jugée (Q-M8.0-13) : vérifiée après "
                "l'équilibration NPT à l'étape 9"
            ),
        )
        files = replace(files, notes=(*files.notes, f"densité finale {density:.4f} g/cm³"))
        return SolvationOutput(files, system, results)

    def _unexecuted(self, data: EngineFiles, cause: str, context: StageContext) -> SolvationOutput:
        context.journal.record("solvation_checks", f"contrôles solvation.* non exécutés : {cause}")
        return SolvationOutput(replace(data, notes=(*data.notes, cause)), None, not_executed(cause))


def _picker(control_id: str) -> Callable[[SolvationOutput], CheckResult]:
    def pick(output: SolvationOutput) -> CheckResult:
        found = [r for r in output.results if r.check_id == control_id]
        if len(found) == 1:
            return found[0]
        return CheckResult(
            control_id, Status.FAIL, f"{len(found)} résultats produits (un seul attendu)"
        )

    return pick


SOLVATION_CHECKS: tuple[Check[SolvationOutput], ...] = tuple(
    Check(cid, f"{cid} sur le système solvaté relu", _picker(cid)) for cid in SOLVATION_CONTROLS
)
"""Contrôles de `run_stage` pour `SolvationStage` (niveau 0, Q-M8-9)."""
