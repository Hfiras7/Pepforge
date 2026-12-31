"""Validation de l'étape 11B : V1, V2, V3 et V5 sur les trois cas construits (M11B.2).

Ce script ne porte **aucune** assertion : chaque verdict est une comparaison explicite dont
l'écart est nommé, et le code de sortie vaut 1 dès qu'un écart est relevé. Il est donc hors du
périmètre de la garde `require_assertions` (décision de Firas du 24 décembre 2026, 18 h 07 UTC :
« si un script écrit un verdict sans dépendre d'aucune assertion, dis-le au lieu de l'inclure »).

Les quatre comparaisons du cadrage (section 8.2), telles qu'elles sont réellement faisables
-------------------------------------------------------------------------------------------
- **V1 — ce que la substitution touche, et rien d'autre.** Le cadrage écrivait « coordonnées de
  tous les atomes hors du résidu substitué, égalité exacte ». Cette formulation ne tient pas, et
  la raison est la correction de fond du 28 décembre 2026 : un résidu aza a **quatre** atomes de
  squelette là où un résidu α en a trois, donc tout l'aval est **déplacé**, et il doit l'être.
  V1 est donc la version mesurée du critère 2 reformulé, en trois parties, comparée à la
  construction de **référence** (le même peptide tout standard, même conformation, mêmes
  rotamères) : (a) égalité **exacte** des coordonnées en amont, `O(i−1)` **exclu nommément**
  parce qu'il est posé avec la classe du résidu suivant (`carbonyl: following`) ; (b) le résidu
  substitué porte exactement la chimie déclarée ; (c) l'aval est un **déplacement rigide propre**
  du même aval, jugé par `det(H)/det(C) = det(R)`, lu sans correction de signe.
  *Limitation, avec sa condition exacte (décision 2 du 30 décembre 2026) : V1 est hors d'atteinte
  pour une substitution qui retire un résidu dont la forme de rotamères employée exige que la
  conformation soit déclarée, c'est-à-dire un rotamère déclaré ou une proline quelle que soit la
  forme, parce que la construction de référence ne pourrait pas être bâtie. Elle est étroite :
  les trois cas emploient `ccd_ideal` et aucun ne porte de proline. Aucun champ n'est ajouté à
  `BuildSpec` pour y remédier : la référence est un artefact de validation, pas une préoccupation
  de la configuration de l'utilisateur. Le point se rouvre en 5R-b ou en 11E.*
- **V2 — la chimie du résidu posé**, atome par atome, contre le `ResidueTemplate` déclaré : les
  atomes, leurs éléments, les comptes, et les atomes partants des deux ancrages, qui ne doivent
  **pas** être dans la chaîne. *Ce que V2 ne compare pas, et pourquoi : une `Structure` construite
  ne porte **aucune liste de liaisons** ni aucune charge formelle, donc les liaisons, leurs
  ordres de Kekulé et les charges formelles ne peuvent pas être comparés à ce qui a été posé. Les
  deux vérifications qui les touchent portent sur la **déclaration** du template, et elles sont
  nommées ainsi dans les écarts. La topologie des liaisons du template est, elle, ce que lisent
  la pose des hydrogènes et le calcul des chevauchements, donc elle est éprouvée là.*
- **V3 — la relecture ne déforme pas ce qui a été posé.** La liaison N–NX, les deux liaisons de
  jonction et les trois torsions, relues sur le `.pdb` **écrit par ce script**, comparées aux
  valeurs de construction, dans la tolérance **déduite du format** (section 4 de M11B.0 :
  `√3·10⁻³ Å ≈ 1,73·10⁻³ Å` pour une distance, `≈ 0,15°` pour un angle).
  *Pourquoi ce script écrit le `.pdb` : à l'étape 11B, `engines` **ne peut pas** en produire un.
  Le seul chemin d'écriture passe par `write_psfgen_inputs`, qui demande un `ParameterSet`, et
  l'adaptateur CHARMM36m lève `MissingParameterError` sur un résidu absent du toppar (11C). Le
  `.pdb` de la validation et du paquet d'inspection est donc écrit ici, au même format à trois
  décimales, et c'est **exactement** ce que la tolérance de M11B.0 mesure.*
- **V5 — le seul terme comparable à une référence publiée** : les deux liaisons de jonction
  (C(i−1)–N et CA–C) contre Engh et Huber, valeur **et** σ, l'analogie étant déclarée dans
  `aza_geometry.yaml`. La liaison N–NX n'en est pas : son jugement est transféré à 11C
  (arbitrage du 26 décembre 2026), et V3 ne compare que PepForge à lui-même.

V4, la campagne de défauts injectés, est menée comme celle de 11A : une **copie isolée** du
dépôt, un défaut à la fois, le dépôt réel jamais écrit, et le relevé déposé hors dépôt. Chaque
défaut doit être tué par un **résultat nommé** de ce script ou par un refus nommé, jamais par une
trace Python.

Ce que cette validation ne démontre pas
---------------------------------------
Rien de chimique, rien d'énergétique, aucun `.psf` donc aucun cas prêt pour une dynamique
moléculaire, **aucun niveau atteint, niveau 0 compris**. 11B établit que la substitution fait
exactement ce qui est déclaré, et rien d'autre.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import pathlib
import sys
import tempfile
from dataclasses import dataclass
from typing import Any

import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from etape_11b_sweep import CASES, Case, _install_cache

EXPECTED = pathlib.Path("validation/data/etape_11b_expected.yaml")
"""Table attendue, déclarée avant de comparer (section 5 de M11B.0, corrigée le 30 décembre)."""

DISTANCE_TOLERANCE = math.sqrt(3.0) * 1e-3
"""Tolérance de relecture d'une distance, déduite de l'arrondi du `.pdb` (M11B.0, section 4).

Le `.pdb` écrit les coordonnées au millième d'ångström, donc chaque axe porte au plus
ε = 5·10⁻⁴ Å d'erreur d'arrondi ; deux points en portent chacun, d'où `2√3·ε = √3·10⁻³ Å`.
"""

ANGLE_TOLERANCE = 0.15
"""Tolérance de relecture d'un angle ou d'un dièdre, en degrés (M11B.0, section 4).

`2√3·ε·(1/L_A + 1/L_C)` avec les longueurs de liaison du squelette ; pire cas mesuré en M11B.0
de 0,089 à 0,102°, donc la borne de 0,15° n'est pas atteinte.
"""


@dataclass
class Gap:
    """Un écart relevé : le contrôle, le cas, et ce qui diffère."""

    comparison: str
    case: str
    detail: str

    def __str__(self) -> str:
        return f"{self.comparison} / {self.case} : {self.detail}"


def _sub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, ...]:
    return tuple(x - y for x, y in zip(a, b, strict=True))


def _dot(a: tuple[float, ...], b: tuple[float, ...]) -> float:
    return sum(x * y for x, y in zip(a, b, strict=True))


def _cross(a: tuple[float, ...], b: tuple[float, ...]) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a: tuple[float, ...]) -> float:
    return math.sqrt(_dot(a, a))


def _distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return _norm(_sub(a, b))


def _angle(
    a: tuple[float, float, float], b: tuple[float, float, float], c: tuple[float, float, float]
) -> float:
    u, v = _sub(a, b), _sub(c, b)
    cosine = _dot(u, v) / (_norm(u) * _norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _dihedral(
    a: tuple[float, float, float],
    b: tuple[float, float, float],
    c: tuple[float, float, float],
    d: tuple[float, float, float],
) -> float:
    """Dièdre signé a–b–c–d, dans la convention IUPAC du dépôt (celle du constructeur).

    V3 compare PepForge à lui-même : la convention de signe doit donc être exactement celle du
    constructeur qui pose les atomes, et non une convention de plus. Elle est figée côté `src/`
    par `test_u_the_dihedral_sign_agrees_with_the_three_other_implementations`.
    """
    b1, b2, b3 = _sub(b, a), _sub(c, b), _sub(d, c)
    length = _norm(b2)
    if length == 0.0:
        raise ValueError("dièdre indéfini : les deux atomes centraux sont confondus")
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    unit = tuple(x / length for x in b2)
    m = _cross(n1, unit)
    return -math.degrees(math.atan2(_dot(m, n2), _dot(n1, n2)))


def _points(structure: Any, number: int) -> dict[str, tuple[float, float, float]]:
    return {
        atom.name: (atom.x, atom.y, atom.z)
        for atom in structure.atoms
        if atom.residue_id.number == number
    }


def _write_pdb(structure: Any, path: pathlib.Path) -> None:
    """Écrit un `.pdb` au format à trois décimales, pour la relecture de V3 et l'inspection.

    Ce n'est pas un écrivain de moteur et il n'en tient pas lieu : `engines` ne peut pas écrire
    de `.pdb` à l'étape 11B (voir le module). Les noms de résidus ne sont pas tronqués : les deux
    codes de 11B tiennent en quatre caractères, et `engines.residue_names` le vérifie côté
    moteur.
    """
    lines = []
    for serial, atom in enumerate(structure.atoms, start=1):
        name = atom.name if len(atom.name) == 4 else f" {atom.name}"
        # Colonnes du format : ATOM (1-6), numéro (7-11), nom (13-16), altLoc (17), résidu
        # (18-21, quatre caractères pour AZAL), chaîne (22), numéro de résidu (23-26), code
        # d'insertion (27), coordonnées (31-38, 39-46, 47-54), occupation et facteur (55-66),
        # élément (77-78). L'écriture précédente omettait la colonne de chaîne, ce qui décalait
        # le numéro de résidu et les coordonnées d'un caractère par rapport aux colonnes que
        # `_read_pdb` relit : la relecture ne retombait juste que tant que les numéros de résidu
        # tenaient en trois chiffres et les coordonnées sous 100 Å (revue n° 38, constat 6).
        lines.append(
            f"ATOM  {serial:5d} {name:<4s} {atom.residue_id.name:<4s}"
            f"{atom.residue_id.chain_id:1s}{atom.residue_id.number:4d}    "
            f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}  1.00  0.00          "
            f"{atom.element:>2s}"
        )
    path.write_text("\n".join(lines) + "\nEND\n", encoding="ascii")


def _read_pdb(path: pathlib.Path) -> dict[tuple[int, str], tuple[float, float, float]]:
    """Relit le `.pdb` écrit ci-dessus : (numéro de résidu, nom d'atome) → coordonnées."""
    out: dict[tuple[int, str], tuple[float, float, float]] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        if not line.startswith("ATOM  "):
            continue
        name = line[12:16].strip()
        number = int(line[22:26])
        out[(number, name)] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return out


@dataclass
class Built:
    """Une construction et ce qu'elle rend, ou le refus qui l'a arrêtée."""

    output: Any = None
    results: list[Any] | None = None
    refusal: str = ""
    message: str = ""


def _build(
    case: Case, torsions: tuple[float, float, float], invertomer: str, *, aza: bool
) -> Built:
    """Construit le cas, substitué (`aza=True`) ou tout standard (la référence de V1)."""
    from pepforge.checks.base import run_checks
    from pepforge.config import BuildSpec, PrepConfig
    from pepforge.exceptions import BuildRefusedError
    from pepforge.io.sequence import SequenceNotation
    from pepforge.pipeline.build_checks import BuildInput, BuildStage, build_checks_for
    from pepforge.pipeline.stage import StageContext
    from pepforge.pipeline.stages import ProtonationStage, SequenceInputStage

    substitution = (
        {
            "aza_substitutions": {case.label: case.code},
            "aza_torsions": {case.label: list(torsions)},
            "aza_invertomers": {case.label: invertomer},
        }
        if aza
        else {}
    )
    spec = BuildSpec(conformation=case.conformation, rotamers=case.rotamers, **substitution)
    config = PrepConfig(
        engine="namd",
        forcefield="charmm36m",
        water_model="charmm_modified_tip3p",
        goal="free_peptide",
        ph=7.4,
        sequence=case.sequence,
        sequence_notation="one_letter",
        build=spec,
    )
    context = StageContext(config=config, workdir=pathlib.Path(tempfile.mkdtemp()))
    peptide = SequenceInputStage(SequenceNotation("one_letter")).run(case.sequence, context)
    protonated = ProtonationStage().run(peptide, context)
    try:
        output = BuildStage().run(BuildInput(peptide, protonated), context)
    except BuildRefusedError as error:
        return Built(refusal=error.refusal, message=str(error))
    return Built(output=output, results=run_checks(build_checks_for(config.build), output))


def _verdicts(built: Built) -> dict[str, str]:
    return {result.check_id: result.status.value for result in (built.results or ())}


def _v1(case: Case, position: int, built: Built, reference: Built) -> list[Gap]:
    """V1 : amont inchangé à l'exact, résidu i déclaré, aval déplacé rigidement.

    Recalculé ici, sans lire les contrôles de `pipeline/aza_checks.py` : c'est la comparaison
    indépendante, sur le modèle de l'oracle de géométrie de l'étape 9.
    """
    gaps: list[Gap] = []
    if reference.output is None:
        return [
            Gap(
                "V1",
                case.name,
                "construction de référence refusée, aucune comparaison possible : "
                f"{reference.refusal or 'refus sans motif nommé'} — le refus est rendu tel quel "
                "et jamais levé",
            )
        ]
    built_atoms = {
        (a.residue_id.number, a.name): (a.x, a.y, a.z) for a in built.output.built.structure.atoms
    }
    ref_atoms = {
        (a.residue_id.number, a.name): (a.x, a.y, a.z)
        for a in reference.output.built.structure.atoms
    }
    # (a) amont : égalité EXACTE, O(i−1) exclu nommément parce qu'il est posé avec la classe du
    # résidu suivant (`carbonyl: following` de backbone_geometry.yaml).
    upstream = [
        key
        for key in ref_atoms
        if key[0] < position and not (key[0] == position - 1 and key[1] == "O")
    ]
    differing = [key for key in upstream if built_atoms.get(key) != ref_atoms[key]]
    if differing:
        gaps.append(
            Gap(
                "V1 (a) amont", case.name, f"{len(differing)} atome(s) déplacé(s) : {differing[:5]}"
            )
        )
    if not upstream:
        gaps.append(Gap("V1 (a) amont", case.name, "aucun atome en amont : comparaison vide"))
    # (c) aval : déplacement rigide propre, par det(H)/det(C) = det(R), sans correction de signe.
    downstream = sorted(key for key in ref_atoms if key[0] > position)
    missing = [key for key in downstream if key not in built_atoms]
    if missing:
        gaps.append(Gap("V1 (c) aval", case.name, f"atome(s) absent(s) de l'aval : {missing[:5]}"))
        return gaps
    ratio, floor = _rigid_ratio(
        [ref_atoms[key] for key in downstream], [built_atoms[key] for key in downstream]
    )
    if ratio is None:
        gaps.append(
            Gap(
                "V1 (c) aval",
                case.name,
                "aval coplanaire : les deux déterminants s'annulent et aucun signe ne distingue "
                "une réflexion d'un déplacement propre — non vérifié, jamais réussi",
            )
        )
    elif abs(ratio - 1.0) > floor:
        gaps.append(
            Gap(
                "V1 (c) aval",
                case.name,
                f"det(H)/det(C) = {ratio:.12g}, attendu +1 à {floor:.3g} près : l'aval n'est pas "
                "un déplacement rigide propre",
            )
        )
    return gaps


def _rigid_ratio(
    before: list[tuple[float, float, float]], after: list[tuple[float, float, float]]
) -> tuple[float | None, float]:
    """`det(H)/det(C)` des covariances croisées, et le plancher de bruit `n·L⁶·ε` × marge.

    Pour un déplacement rigide `H = C·Rᵀ`, donc le rapport vaut exactement `det(R)` : +1 pour un
    déplacement propre, −1 pour une réflexion, sans échelle. Un nuage coplanaire annule les deux
    déterminants, et rend `None` : toute réflexion d'un nuage plan **est** un déplacement propre
    de ce nuage, donc aucun signe ne les distingue.
    """
    count = len(before)
    if count < 4:
        return None, 0.0
    centre_b = tuple(sum(p[i] for p in before) / count for i in range(3))
    centre_a = tuple(sum(p[i] for p in after) / count for i in range(3))
    shifted_b = [_sub(p, centre_b) for p in before]
    shifted_a = [_sub(p, centre_a) for p in after]
    covariance = [[sum(b[i] * b[j] for b in shifted_b) for j in range(3)] for i in range(3)]
    crossed = [
        [sum(b[i] * a[j] for b, a in zip(shifted_b, shifted_a, strict=True)) for j in range(3)]
        for i in range(3)
    ]
    extent = max(max(abs(x) for x in p) for p in shifted_b) or 1.0
    floor = count * extent**6 * sys.float_info.epsilon * 1e3
    determinant_c = _det3(covariance)
    if abs(determinant_c) <= floor:
        return None, floor
    return _det3(crossed) / determinant_c, max(floor / abs(determinant_c), 1e-9)


def _det3(m: list[list[float]]) -> float:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def _v2(case: Case, position: int, built: Built) -> list[Gap]:
    """V2 : le résidu posé porte exactement la chimie déclarée du template, et rien de plus.

    **Ce que V2 compare réellement, et ce qu'elle ne compare pas.** Du côté de la structure
    construite, elle compare les **atomes**, leurs **éléments**, l'**absence des atomes
    partants** et les comptes. Elle ne compare ni les liaisons ni les charges formelles à la
    structure, et pour une raison de modèle : une `Structure` construite ne porte **aucune liste
    de liaisons** ni aucune charge formelle (`pipeline/aza_checks.py` le dit déjà en toutes
    lettres), donc il n'y a rien à comparer de ce côté. Les deux dernières vérifications portent
    donc sur la **déclaration** du template, et elles sont nommées ainsi : une déclaration vidée
    de ses liaisons ou portant une charge formelle que la structure ne saurait représenter est un
    écart, mais ce n'est pas une comparaison avec ce qui a été posé. La prose de ce module et le
    bilan disaient le contraire : corrigé à la revue de code n° 38 (constat 4).
    """
    from pepforge.io.aza_templates import aza_template

    gaps: list[Gap] = []
    template = aza_template(case.code).template
    leaving = {atom for anchor in template.anchors for atom in anchor.leaving}
    expected = {atom.name: atom.element for atom in template.atoms if atom.name not in leaving}
    observed = {
        atom.name: atom.element
        for atom in built.output.built.structure.atoms
        if atom.residue_id.number == position
    }
    for name in sorted(set(expected) | set(observed)):
        if name not in observed:
            gaps.append(Gap("V2 atomes", case.name, f"{name} déclaré, absent de la chaîne"))
        elif name not in expected:
            gaps.append(Gap("V2 atomes", case.name, f"{name} posé, non déclaré hors atome partant"))
        elif expected[name] != observed[name]:
            gaps.append(
                Gap(
                    "V2 éléments",
                    case.name,
                    f"{name} : {observed[name]} posé, {expected[name]} déclaré",
                )
            )
    present = [atom for atom in leaving if atom in observed]
    if present:
        gaps.append(
            Gap("V2 atomes partants", case.name, f"atome(s) partant(s) posé(s) : {sorted(present)}")
        )
    # Les atomes partants sont exclus, comme ils le sont d'`expected` : ils ne sont jamais posés
    # dans la chaîne, donc une charge formelle portée par un groupe partant (l'OXT d'un acide
    # déprotoné, par exemple) ferait paraître un écart pour une charge que la structure n'a
    # jamais eu à représenter (revue de code de M11B.3).
    charges = {atom.name: atom.formal_charge for atom in template.atoms if atom.name not in leaving}
    non_zero = {name: value for name, value in charges.items() if value}
    if non_zero:
        gaps.append(
            Gap(
                "V2 charges formelles du template",
                case.name,
                "charge formelle non nulle déclarée, qu'une Structure construite ne saurait "
                f"représenter : {non_zero}",
            )
        )
    kekule = {
        (bond.first, bond.second): str(bond.order)
        for bond in template.bonds
        if bond.first not in leaving and bond.second not in leaving
    }
    if not kekule:
        gaps.append(
            Gap(
                "V2 liaisons du template",
                case.name,
                "aucune liaison déclarée hors atomes partants",
            )
        )
    return gaps


def _terms(
    case: Case, position: int, points: dict[tuple[int, str], tuple[float, float, float]]
) -> dict[str, float]:
    """Les six grandeurs de V3 et V5, mesurées sur un jeu de coordonnées."""

    def point(number: int, name: str) -> tuple[float, float, float]:
        return points[(number, name)]

    previous, current, following = position - 1, position, position + 1
    return {
        "c_n": _distance(point(previous, "C"), point(current, "N")),
        "n_nx": _distance(point(current, "N"), point(current, "NX")),
        "ca_c": _distance(point(current, "CA"), point(current, "C")),
        "θ₁": _dihedral(
            point(previous, "C"), point(current, "N"), point(current, "NX"), point(current, "CA")
        ),
        "θ₂": _dihedral(
            point(current, "N"), point(current, "NX"), point(current, "CA"), point(current, "C")
        ),
        "θ₃": _dihedral(
            point(current, "NX"),
            point(current, "CA"),
            point(current, "C"),
            point(following, "N"),
        ),
    }


def _v3(
    case: Case,
    position: int,
    built: Built,
    torsions: tuple[float, float, float],
    directory: pathlib.Path,
) -> tuple[list[Gap], dict[str, Any]]:
    """V3 : les six grandeurs relues sur le `.pdb` écrit, dans la tolérance du format."""
    from pepforge.residues.aza_geometry import aza_geometry

    geometry = aza_geometry()
    declared = {
        "c_n": geometry.junction["c_n"].value,
        "n_nx": geometry.internal["n_nx"].value,
        "ca_c": _ca_c_value(),
        "θ₁": torsions[0],
        "θ₂": torsions[1],
        "θ₃": torsions[2],
    }
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{case.name}-{case.code}-retenu.pdb"
    _write_pdb(built.output.built.structure, path)
    reread = _terms(case, position, _read_pdb(path))
    built_points = {
        (a.residue_id.number, a.name): (a.x, a.y, a.z) for a in built.output.built.structure.atoms
    }
    posed = _terms(case, position, built_points)
    gaps: list[Gap] = []
    measured: dict[str, Any] = {}
    for name, value in declared.items():
        tolerance = ANGLE_TOLERANCE if name.startswith("θ") else DISTANCE_TOLERANCE
        gap_posed = _signed_gap(name, posed[name], value)
        gap_reread = _signed_gap(name, reread[name], posed[name])
        measured[name] = {
            "déclaré": value,
            "posé": round(posed[name], 6),
            "relu": round(reread[name], 6),
            "écart_posé_déclaré": round(gap_posed, 9),
            "écart_relu_posé": round(gap_reread, 9),
            "tolérance": tolerance,
        }
        if abs(gap_reread) > tolerance:
            gaps.append(
                Gap(
                    "V3 relecture",
                    case.name,
                    f"{name} : relu {reread[name]:.6f} contre posé {posed[name]:.6f}, écart "
                    f"{gap_reread:.6f} au-delà de la tolérance {tolerance:.6f} déduite du format",
                )
            )
        if abs(gap_posed) > tolerance:
            gaps.append(
                Gap(
                    "V3 pose",
                    case.name,
                    f"{name} : posé {posed[name]:.6f} contre déclaré {value:.6f}, écart "
                    f"{gap_posed:.6f} au-delà de {tolerance:.6f}",
                )
            )
    return gaps, measured


def _signed_gap(name: str, measured: float, reference: float) -> float:
    """Écart signé ; pour un dièdre, ramené dans (−180, 180] pour que ±180° ne soit pas un écart."""
    gap = measured - reference
    if name.startswith("θ"):
        gap = (gap + 180.0) % 360.0 - 180.0
    return gap


def _ca_c_value() -> float:
    """CA–C du résidu aza : colonne « Peptide » d'Engh et Huber, par la règle Q-M5.2.0-7.

    Lue dans `backbone_geometry.yaml`, jamais recopiée : c'est la même valeur que le constructeur
    emploie pour tout résidu, aza compris.
    """
    from pepforge.residues.backbone import load_backbone_geometry

    geometry = load_backbone_geometry()
    return geometry.internal_value("ca_c", geometry.rules["ca_c"]).value


def _v5(case: Case, measured: dict[str, Any]) -> tuple[list[Gap], dict[str, Any]]:
    """V5 : les deux liaisons de jonction contre Engh et Huber, valeur **et** σ.

    C'est le seul terme comparable à une référence publiée. La liaison N–NX n'en est pas : son
    jugement est transféré à 11C (arbitrage du 26 décembre 2026), et aucune borne n'est posée ici.
    """
    from pepforge.residues.backbone import load_backbone_geometry

    # Les deux valeurs publiées sont lues **hors de `aza_geometry.yaml`**, dans les fichiers de
    # données que l'étape 11B ne possède pas : sinon V5 comparerait la valeur posée à la copie
    # que la construction a elle-même employée, et une valeur abîmée dans le fichier de 11B
    # déplacerait les deux côtés de la comparaison sans qu'aucun écart paraisse.
    #
    # Les deux termes n'ont pas la même force, et il faut le dire (revue de code de M11B.3) :
    #   — `c_n` est le SEUL contrôle croisé réel de l'étape. Il est posé d'après
    #     `aza_geometry.yaml` et comparé à `backbone_geometry.yaml`, donc une valeur abîmée dans
    #     l'un des deux fichiers fait paraître un écart.
    #   — `ca_c` est **auto-référentiel** : la valeur lue ici est exactement celle que
    #     `PeptideBuilder` lit pour poser CA–C (`build/peptide_builder.py`), donc une entrée
    #     abîmée de `backbone_geometry.yaml` déplacerait les deux côtés sans écart. Il n'établit
    #     pas la valeur ; il établit seulement que la **règle** Q-M5.2.0-7 a bien été appliquée au
    #     résidu aza, c'est-à-dire que la colonne employée est celle qui est déclarée.
    backbone = load_backbone_geometry()
    c_n = backbone.junction_value("c_n", backbone.rules["terminal_cap_junction_class"])
    ca_c = backbone.internal_value("ca_c", backbone.rules["ca_c"])
    published = {
        "c_n": (c_n.value, c_n.sigma, c_n.source),
        "ca_c": (
            ca_c.value,
            ca_c.sigma,
            f"{ca_c.source} (règle Q-M5.2.0-7 : la même colonne pour tous les résidus, aza compris ; classe « {backbone.rules['ca_c']} » de backbone_geometry.yaml)",
        ),
    }
    gaps: list[Gap] = []
    report: dict[str, Any] = {}
    for name, (value, sigma, source) in published.items():
        posed = measured[name]["posé"]
        deviation = posed - value
        in_sigma = None if not sigma else abs(deviation) / sigma
        report[name] = {
            "publié": value,
            "σ": sigma,
            "posé": posed,
            "écart": round(deviation, 9),
            "écart_en_σ": None if in_sigma is None else round(in_sigma, 6),
            "source": source,
        }
        if abs(deviation) > DISTANCE_TOLERANCE:
            gaps.append(
                Gap(
                    "V5 jonction",
                    case.name,
                    f"{name} : posé {posed:.6f} Å contre {value:.6f} Å publié "
                    f"(σ {sigma}), écart {deviation:.6f} Å",
                )
            )
    return gaps, report


def _compare_verdicts(case: Case, built: Built, declared: dict[str, str], where: str) -> list[Gap]:
    """Les verdicts mesurés contre ceux de la table attendue, contrôle par contrôle."""
    gaps: list[Gap] = []
    observed = _verdicts(built)
    for check_id in sorted(set(declared) | set(observed)):
        want = declared.get(check_id)
        got = observed.get(check_id)
        if want is None:
            gaps.append(
                Gap(f"verdicts ({where})", case.name, f"{check_id} : {got} mesuré, non déclaré")
            )
        elif got is None:
            gaps.append(
                Gap(f"verdicts ({where})", case.name, f"{check_id} : {want} déclaré, non exécuté")
            )
        elif want != got:
            gaps.append(
                Gap(f"verdicts ({where})", case.name, f"{check_id} : {got} mesuré, {want} déclaré")
            )
    return gaps


def _case_of(name: str) -> Case:
    return next(case for case in CASES if case.name == name)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expected", type=pathlib.Path, default=EXPECTED)
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path("validation/results/etape_11b_substitution.yaml"),
    )
    parser.add_argument(
        "--pdb",
        type=pathlib.Path,
        default=None,
        help="dossier où écrire les .pdb du paquet d'inspection (hors dépôt)",
    )
    parser.add_argument(
        "--inspection",
        type=pathlib.Path,
        default=None,
        help="fichier où écrire les valeurs que l'inspection dans VMD doit retrouver",
    )
    arguments = parser.parse_args()

    _install_cache()
    declaration = yaml.safe_load(arguments.expected.read_text(encoding="utf-8"))
    directory = arguments.pdb or pathlib.Path(tempfile.mkdtemp())
    gaps: list[Gap] = []
    report: list[dict[str, Any]] = []
    inspection: list[str] = []
    controls = 0

    for entry in declaration["cas"]:
        case = _case_of(entry["cas"])
        position = int(entry["position"])
        torsions = tuple(float(x) for x in entry["triplet_retenu"])
        invertomer = str(entry["invertomère"])
        built = _build(case, torsions, invertomer, aza=True)
        if built.output is None:
            gaps.append(
                Gap("construction", case.name, f"refus {built.refusal} : {built.message[:200]}")
            )
            report.append({"cas": case.name, "refus": built.refusal})
            continue
        reference = _build(case, torsions, invertomer, aza=False)
        anti = _build(case, (180.0, 180.0, 180.0), invertomer, aza=True)

        case_gaps = _compare_verdicts(case, built, entry["verdicts_au_triplet_retenu"], "retenu")
        controls += len(entry["verdicts_au_triplet_retenu"])
        if anti.output is not None:
            case_gaps += _compare_verdicts(case, anti, entry["verdicts_tout_anti"], "tout anti")
            controls += len(entry["verdicts_tout_anti"])
        else:
            case_gaps.append(Gap("tout anti", case.name, f"construction refusée : {anti.refusal}"))
        case_gaps += _v1(case, position, built, reference)
        case_gaps += _v2(case, position, built)
        v3_gaps, measured = _v3(case, position, built, torsions, directory)
        case_gaps += v3_gaps
        v5_gaps, published = _v5(case, measured)
        case_gaps += v5_gaps
        controls += 3 + len(measured) + len(published)
        gaps.extend(case_gaps)

        # La construction tout anti peut être refusée : son absence est déjà rapportée comme un
        # écart ci-dessus, et il ne faut pas qu'elle se termine en trace Python ici (revue n° 38,
        # constat 1). Le relevé d'inspection dit alors le refus, au lieu de taire le triplet.
        if anti.output is not None:
            _write_pdb(
                anti.output.built.structure, directory / f"{case.name}-{case.code}-tout-anti.pdb"
            )
            inspection.extend(
                _inspection_lines(case, position, invertomer, built, anti, reference, torsions)
            )
        else:
            inspection.append(
                f"== {case.name} : triplet tout anti refusé à la construction "
                f"({anti.refusal or 'motif non nommé'}) : aucun .pdb tout anti, "
                "et rien à comparer au triplet retenu pour ce cas."
            )
        inspection.append("")
        if reference.output is not None:
            _write_pdb(
                reference.output.built.structure, directory / f"{case.name}-reference-standard.pdb"
            )
        report.append(
            {
                "cas": case.name,
                "séquence": case.sequence,
                "substitution": f"{case.label} → {case.code}",
                "conformation": case.conformation,
                "rotamères": case.rotamers,
                "invertomère": invertomer,
                "triplet_retenu": list(torsions),
                "verdicts_au_triplet_retenu": _verdicts(built),
                "verdicts_tout_anti": _verdicts(anti) if anti.output is not None else anti.refusal,
                "V3_grandeurs": measured,
                "V5_jonctions": published,
                "écarts": [str(gap) for gap in case_gaps] or "aucun",
            }
        )

    document = {
        "table_attendue": str(arguments.expected),
        "empreinte_de_la_table": hashlib.sha256(arguments.expected.read_bytes()).hexdigest(),
        "contrôles": controls,
        "écarts": len(gaps),
        "cas": report,
    }
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text(
        yaml.safe_dump(document, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    for gap in gaps:
        print(f"ÉCART : {gap}")
    # Un écart n'est pas un contrôle : V2 en émet un par atome qui diffère et V3 deux par terme,
    # donc « contrôles − écarts » n'a aucun sens et pouvait devenir négatif (revue n° 38,
    # constat 9). Les deux comptes sont désormais donnés tels quels.
    print(f"{controls} contrôle(s), {len(gaps)} écart(s)")
    print(f"résultat : {arguments.out}")
    print(f".pdb écrits dans : {directory}")
    if arguments.inspection:
        arguments.inspection.parent.mkdir(parents=True, exist_ok=True)
        arguments.inspection.write_text(
            "Valeurs que l'inspection dans VMD doit retrouver (étape 11B, M11B.2).\n"
            "Mesurées par PepForge, par le même chemin que la validation. L'aide Tcl n'a pas pu\n"
            "être exécutée ici : ce conteneur n'a ni VMD ni tclsh.\n\n" + "\n".join(inspection),
            encoding="utf-8",
        )
        print(f"valeurs attendues de l'inspection : {arguments.inspection}")
    return 1 if gaps else 0


def _inspection_lines(
    case: Case,
    position: int,
    invertomer: str,
    built: Built,
    anti: Built,
    reference: Built,
    torsions: tuple[float, float, float],
) -> list[str]:
    """Les valeurs que l'inspection dans VMD doit retrouver, cas par cas.

    Elles sont écrites pour le paquet d'inspection : l'aide Tcl n'a pas pu être **exécutée** ici
    (ce conteneur n'a ni VMD ni `tclsh`), donc ce qui est vérifiable de ce côté, c'est que chaque
    nombre qu'elle demande à VMD est aussi mesuré ici, par le même chemin que la validation. Un
    écart entre l'écran et cette liste est un écart à présenter, pas à expliquer.
    """
    from pepforge.build.aza import oriented_volume

    points = {
        (a.residue_id.number, a.name): (a.x, a.y, a.z) for a in built.output.built.structure.atoms
    }
    anti_points = {
        (a.residue_id.number, a.name): (a.x, a.y, a.z) for a in anti.output.built.structure.atoms
    }
    terms = _terms(case, position, points)
    lines = [
        f"== {case.name} : {case.sequence}, {case.label} → {case.code}, "
        f"conformation {case.conformation}, rotamères {case.rotamers}, "
        f"invertomère déclaré {invertomer}",
        f"   triplet retenu θ₁ {torsions[0]:.1f}°, θ₂ {torsions[1]:.1f}°, θ₃ {torsions[2]:.1f}°",
        f"   1. jonction amont  C({position - 1})–N({position})   {terms['c_n']:.3f} Å",
        f"      jonction aval   C({position})–N({position + 1})   "
        f"{_distance(points[(position, 'C')], points[(position + 1, 'N')]):.3f} Å",
        f"      liaison N–NX du résidu aza                        {terms['n_nx']:.3f} Å",
        f"   2. volume orienté det(N−NX, CA−NX, CB−NX)            "
        f"{oriented_volume(points[(position, 'N')], points[(position, 'CA')], points[(position, 'NX')], points[(position, 'CB')]):+.4f} Å³"
        f"  (signe = invertomère {invertomer})",
        f"      angles en NX : N–NX–CA "
        f"{_angle(points[(position, 'N')], points[(position, 'NX')], points[(position, 'CA')]):.2f}°, "
        f"N–NX–CB "
        f"{_angle(points[(position, 'N')], points[(position, 'NX')], points[(position, 'CB')]):.2f}°, "
        f"CA–NX–CB "
        f"{_angle(points[(position, 'CA')], points[(position, 'NX')], points[(position, 'CB')]):.2f}°",
    ]
    oxygens = [(position - 1, "O"), (position, "O")]
    hydrogens = [(position, name) for name in ("HB1", "HB2", "HB3")]
    for label, coordinates in (("retenu", points), ("tout anti", anti_points)):
        distances = [
            f"{h[1]}···O({o[0]}) {_distance(coordinates[h], coordinates[o]):.3f}"
            for h in hydrogens
            for o in oxygens
            if h in coordinates and o in coordinates
        ]
        lines.append(f"   3. méthyle contre les deux carbonyles, {label} : " + ", ".join(distances))
    if reference.output is not None:
        ref_atoms = {
            (a.residue_id.number, a.name): (a.x, a.y, a.z)
            for a in reference.output.built.structure.atoms
        }
        downstream = sorted(key for key in ref_atoms if key[0] > position and key in points)
        if not downstream:
            # Aucun atome en aval : il n'y a rien à comparer. Dit nommément, jamais par une
            # ValueError de `max` sur une suite vide (le script ne rend que des écarts nommés).
            lines.append(
                "   4. aval contre la construction de référence : aucun atome en aval du résidu "
                "substitué, aucune comparaison possible — non vérifié, jamais réussi"
            )
            return lines
        shifts = [_distance(points[key], ref_atoms[key]) for key in downstream]
        worst = max(zip(shifts, downstream, strict=True))
        rmsd = math.sqrt(sum(s * s for s in shifts) / len(shifts))
        ratio, floor = _rigid_ratio(
            [ref_atoms[k] for k in downstream], [points[k] for k in downstream]
        )
        lines.append(
            f"   4. aval contre la construction de référence : {len(downstream)} atome(s), "
            f"déplacement maximal {worst[0]:.3f} Å sur {worst[1][0]}:{worst[1][1]}, "
            f"RMSD {rmsd:.3f} Å, sans superposition"
        )
        if ratio is None:
            # Même condition que `_v1` (aval coplanaire ou moins de quatre atomes), et même
            # libellé : `_rigid_ratio` rend `None`, qu'aucun format `%f` ne saurait écrire.
            lines.append(
                "      det(H)/det(C) : aval coplanaire ou de moins de quatre atomes — les deux "
                "déterminants s'annulent et aucun signe ne distingue une réflexion d'un "
                "déplacement propre ; non vérifié, jamais réussi"
            )
        else:
            lines.append(
                f"      det(H)/det(C) = {ratio:+.9f} (attendu +1 à {floor:.2e} près) : déplacement "
                "rigide PROPRE, aucune réflexion"
            )
    else:
        lines.append(
            f"   4. aval : construction de référence REFUSÉE ({reference.refusal}), aucune "
            "comparaison ; le refus est rendu tel quel et jamais levé"
        )
    return lines


if __name__ == "__main__":
    raise SystemExit(main())
