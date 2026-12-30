"""Les quatre contrôles de la substitution aza-β³ (étape 11B, M11B.1).

Le critère 2 du plan — « tout le reste inchangé » — est impossible tel qu'il était écrit : le
constructeur pose l'oxygène d'un résidu avec la classe du résidu **suivant** (`carbonyl:
following`), et poser un résidu aza déplace donc un atome du résidu *i−1*, et tout ce qui suit
le résidu *i*. Firas l'a reformulé en **trois parties** le 28 décembre 2026 (correction de fond
du cadrage de 11B), puis arbitré ses deux derniers points le 29 décembre :

1. `structure.upstream_unchanged` — **égalité exacte** des coordonnées en amont du résidu
   substitué, `O(i−1)` **nommément exclu** (décision 3, option (a) : cet oxygène entre dans
   l'empreinte de la substitution) ;
2. `structure.substituted_residue_as_declared` — le résidu *i* porte exactement la chimie
   déclarée, et `O(i−1)` est **mesuré ici**, contre les termes `o_c_n` et `c_o` de
   `aza_geometry.yaml` ;
3. `structure.downstream_rigid_body` — l'aval a subi un **déplacement rigide**, translation,
   rotation et RMSD rapportés.

Le quatrième, `geometry.aza_junction`, mesure la jonction N–NX et rend toujours
`NOT_VERIFIED` : aucune plage publiée n'a été trouvée dans une source joignable (M11.0,
résultat 3), le jugement est transféré à 11C, et la mesure est rapportée à côté des quatre
valeurs de référence, chacune marquée première ou seconde main.

**Les quatre sont hors du catalogue du module 4 jusqu'à 11C** (Q-M11-13, comme les trois
contrôles `fragment.*` de 11A) : ils ne décident d'aucun niveau, et `audit` ne les voit pas. Ils
sont joints aux contrôles de `BuildStage` **seulement** quand une substitution est déclarée
(`build_checks_for`), puisqu'un contrôle d'étape ne peut pas rendre « non applicable ».

**Ce que ces contrôles ne font pas** : aucun ne juge la chimie du résidu aza-β³. Ils jugent la
*conformité à ce qui a été déclaré*, et les valeurs déclarées sont des valeurs de construction,
dont dix attendent 11C pour être jugées. Un `PASS` des trois dit « le constructeur a fait
exactement ce qui était déclaré, et rien d'autre » — rien de plus.

La **construction de référence** est le peptide tout standard, construit avec les mêmes
décisions : sans elle, les trois parties du critère 2 n'ont pas de point de comparaison. Elle
n'est pas une seconde structure livrée (`BuildOutput` ne porte pas deux structures au sens de la
correction du 28 décembre, qui visait un avant/après greffage du *même* peptide) : c'est un
autre peptide, construit pour mesurer l'empreinte de la substitution, et jamais écrit.
"""

from __future__ import annotations

import math
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Protocol

from pepforge.build.aza import AzaResidue, oriented_volume
from pepforge.build.peptide_builder import BuiltPeptide
from pepforge.checks.base import Check, CheckResult, Status
from pepforge.core.peptide import Peptide
from pepforge.core.structure import Atom
from pepforge.exceptions import ConfigurationError, StructureError
from pepforge.residues.aza_geometry import AzaGeometry, aza_geometry
from pepforge.residues.backbone import load_backbone_geometry

UPSTREAM_UNCHANGED = "structure.upstream_unchanged"
"""Partie 1 du critère 2 : amont inchangé, à l'exclusion nommée de `O(i−1)`."""

SUBSTITUTED_RESIDUE = "structure.substituted_residue_as_declared"
"""Partie 2 du critère 2 : le résidu substitué porte la chimie déclarée, `O(i−1)` compris."""

DOWNSTREAM_RIGID_BODY = "structure.downstream_rigid_body"
"""Partie 3 du critère 2 : l'aval a subi un déplacement rigide, mesuré et rapporté."""

AZA_JUNCTION = "geometry.aza_junction"
"""Jonction N–NX mesurée, jamais jugée avant 11C (M11.0, résultat 3)."""

OUT_OF_CATALOGUE = (
    "hors du catalogue du module 4 jusqu'à l'étape 11C (Q-M11-13) : ce contrôle ne décide "
    "d'aucun niveau de vérification"
)
"""Portée commune aux quatre contrôles, écrite dans chaque résultat."""

UPSTREAM_EXCLUDED_ATOM = "O"
"""Le seul atome amont exclu de l'égalité exacte : l'oxygène de carbonyle du résidu *i−1*.

Il est exclu **nommément**, et non par une tolérance qui l'absorberait avec tout le reste :
le constructeur le pose avec la classe du résidu suivant (`carbonyl: following`), donc la
substitution le déplace par construction. Il est mesuré par la partie 2 du critère,
`structure.substituted_residue_as_declared`.
"""

NO_REFERENCE = (
    "non exécuté : la construction de référence (peptide tout standard, mêmes décisions) a été "
    "refusée, il n'y a donc aucun point de comparaison"
)
"""Message des trois parties du critère 2 quand la référence n'a pas pu être construite.

« Non exécuté » est un `FAIL`, jamais un `NOT_VERIFIED` (règle Q-M4-1) : rien n'a été jugé.
"""

NO_STEREOGENIC_CARBON = (
    "aucun carbone stéréogène déclaré dans le template (l'azote substitué NX est pyramidal, "
    "donc formellement stéréogène ; sa stabilité configurationnelle est la barrière "
    "d'inversion, mesurée en 11D)"
)
"""Affirmation du critère 5, lue dans le template et non sur les coordonnées."""

Vec = tuple[float, float, float]


# Les quelques fonctions de vecteurs sont locales, comme celles de `geometry_checks.py` : le
# pipeline n'importe pas les fonctions privées de `build`, et une tolérance ou une convention
# de signe partagée à travers les modules se perdrait de vue. Aucune ne porte de nombre.
def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a: Vec) -> float:
    return math.sqrt(_dot(a, a))


def _distance(a: Vec, b: Vec) -> float:
    return _norm(_sub(a, b))


def _angle(a: Vec, b: Vec, c: Vec) -> float:
    u, v = _sub(a, b), _sub(c, b)
    lengths = _norm(u) * _norm(v)
    if lengths == 0.0:
        raise StructureError("angle indéfini : atomes confondus dans la structure construite")
    return math.degrees(math.acos(max(-1.0, min(1.0, _dot(u, v) / lengths))))


def _dihedral(a: Vec, b: Vec, c: Vec, d: Vec) -> float:
    """Dièdre signé a–b–c–d, en degrés, dans la convention IUPAC du dépôt.

    Le **signe** importe : il distingue un θ de +60° d'un θ de −60°, et sa convention doit être
    celle du constructeur, qui pose les atomes. Elle est figée par
    `test_u_the_dihedral_sign_agrees_with_the_three_other_implementations`, qui compare, sur des
    dièdres qui ne valent ni 0° ni 180°, cette fonction aux trois autres du dépôt
    (`build.peptide_builder`, `build.rotamers`, `engines.amide_bonds`) : une inversion de signe
    reste invisible à 0° et à 180°, les seules valeurs des termes versionnés de l'étape 11B, et
    ferait échouer tout θ déclaré ailleurs tout en acceptant son opposé.
    """
    b1, b2, b3 = _sub(b, a), _sub(c, b), _sub(d, c)
    if _norm(b2) == 0.0:
        # Comme `_angle` : un défaut n'est jamais arrêté par une exception Python non nommée
        # (règle 5 ; revue n° 36 de M11B.1, qui a relevé la division nue).
        raise StructureError(
            "dièdre indéfini : les deux atomes centraux sont confondus, aucune direction ne "
            "porte le plan"
        )
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    m = _cross(n1, _mul(b2, 1.0 / _norm(b2)))
    return -math.degrees(math.atan2(_dot(m, n2), _dot(n1, n2)))


def _mul(a: Vec, factor: float) -> Vec:
    return (a[0] * factor, a[1] * factor, a[2] * factor)


def _centroid(points: Sequence[Vec]) -> Vec:
    n = float(len(points))
    return (
        sum(p[0] for p in points) / n,
        sum(p[1] for p in points) / n,
        sum(p[2] for p in points) / n,
    )


def cross_covariance_determinant(reference: Sequence[Vec], built: Sequence[Vec]) -> float:
    """`det(H)` de la covariance croisée des deux nuages centrés, **sans aucune correction**.

    C'est la quantité que Firas a demandé de lire (précision 4 du 29 décembre 2026) : une
    routine de superposition toute faite applique `R = V·diag(1, 1, s)·Uᵀ` avec
    `s = signe(det(V Uᵀ))`, ce qui **force** `det(R) = +1` et rend un RMSD faible même pour une
    réflexion — le contrôle ne verrait alors jamais ce qu'il est censé voir.

    Le signe demandé est celui de `det(V Uᵀ)` tiré de la SVD `H = U S Vᵀ`, et il **est** celui
    de `det(H)` : `det(H) = det(U)·det(S)·det(V)` avec `det(S) = σ₁σ₂σ₃ ≥ 0`, donc
    `signe(det(H)) = det(U)·det(V) = det(V Uᵀ)` dès que `H` n'est pas singulière. Le
    déterminant d'une matrice 3 × 3 se calcule exactement, sans SVD et sans dépendance
    numérique nouvelle : c'est la même grandeur, lue avant toute correction de signe.

    `det(H)` est en Å⁶ et **ne se compare à rien** : le contrôle ne lit donc pas son signe
    directement, mais celui du rapport `det(H) / det(C)`, où `C` est la covariance de l'aval de
    référence avec lui-même (`cross_covariance_determinant(reference, reference)`). Pour un
    déplacement rigide `H = C·Rᵀ`, donc ce rapport vaut exactement `det(R)` : +1 pour un
    déplacement propre, −1 pour une réflexion. Un aval **coplanaire** annule `det(C)` et
    `det(H)` ensemble, le rapport devient 0/0 et son signe n'est que du bruit d'arrondi — ce qui
    est juste, puisque réfléchir un nuage plan par son propre plan le laisse en place, donc
    toute réflexion d'un nuage plan **est** un déplacement propre de ce nuage, et aucun signe ne
    peut les distinguer (revue de code n° 35 de M11B.1 : comparer `det(H)` à zéro exact ne
    distinguait rien, l'aval de `Ac-GGG-NH2` étant presque plan).
    """
    ca, cb = _centroid(reference), _centroid(built)
    h = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    for ref_point, built_point in zip(reference, built, strict=True):
        a, b = _sub(ref_point, ca), _sub(built_point, cb)
        for i in range(3):
            for j in range(3):
                h[i][j] += a[i] * b[j]
    return (
        h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[2][1])
        - h[0][1] * (h[1][0] * h[2][2] - h[1][2] * h[2][0])
        + h[0][2] * (h[1][0] * h[2][1] - h[1][1] * h[2][0])
    )


def determinant_noise_floor(points: Sequence[Vec]) -> float:
    """Plancher de bruit d'arrondi du déterminant d'une covariance, en Å⁶.

    Le déterminant est une somme de produits de trois sommes de n termes en Å² : ses chiffres
    perdus sont de l'ordre de `n·L⁶·ε`, où `L` est le rayon du nuage autour de son barycentre et
    `ε` le pas relatif du flottant double. Comparer `det(C)` à **zéro exact** ne distingue rien
    (revue de code n° 35 de M11B.1) : un aval exactement coplanaire rend un déterminant de
    l'ordre de 10⁻¹⁹ Å⁶, non nul, dont le signe est du bruit.

    La marge appliquée à ce plancher est déclarée dans `aza_geometry.yaml`
    (`tolerances.rigid_body_determinant_safety`), avec son raisonnement.
    """
    centre = _centroid(points)
    radius = max((_norm(_sub(point, centre)) for point in points), default=0.0)
    return len(points) * radius**6 * sys.float_info.epsilon


def pairwise_deviation(reference: Sequence[Vec], built: Sequence[Vec]) -> tuple[float, int, int]:
    """Plus grand écart entre deux distances internes homologues, et la paire en cause.

    Un déplacement est rigide si et seulement si **toutes** les distances internes sont
    conservées : c'est la définition, elle se vérifie exactement et sans superposition. Elle est
    en revanche aveugle à une réflexion, qui conserve toutes les distances — d'où le signe lu à
    part par `cross_covariance_determinant`, et c'est précisément pourquoi Firas a exigé qu'il
    le soit.
    """
    worst = 0.0
    pair = (0, 0)
    for i in range(len(reference)):
        for j in range(i + 1, len(reference)):
            gap = abs(_distance(built[i], built[j]) - _distance(reference[i], reference[j]))
            if gap > worst:
                worst, pair = gap, (i, j)
    return worst, pair[0], pair[1]


def rigid_motion(reference: Sequence[Vec], built: Sequence[Vec]) -> tuple[float, float]:
    """Translation (Å) et rotation (degrés) du déplacement, une fois la rigidité établie.

    À n'appeler **qu'après** `pairwise_deviation` et `cross_covariance_determinant` : la rotation
    est construite depuis un repère orthonormé bâti sur trois atomes des deux côtés, ce qui n'a
    de sens que si le nuage s'est déplacé rigidement. Les trois atomes sont ceux qui maximisent
    l'aire du triangle, pour que le repère ne soit pas dégénéré.

    **Cette rotation ne peut pas servir de test de signe, et c'est mesuré** : sur un bloc aval
    réfléchi (axe z inversé après une rotation de 37°), le déterminant du repère vaut
    `+1,000000` des **deux** côtés, parce que Gram-Schmidt reconstruit un trièdre direct aussi
    bien sur l'image miroir ; il ne peut donc pas échouer, et il n'est pas rendu — une valeur qui
    ne peut pas échouer ne serait pas un contrôle. L'angle, lui, n'est pas conservé sous
    réflexion mais n'en dit rien d'utilisable : il devient une valeur arbitraire (37,0000° →
    106,467° sur cinq atomes, 136,56° sur douze, mesuré), sans signe ni borne qui la distingue
    d'un déplacement propre d'un autre angle. C'est exactement le piège décrit par Firas
    (précision 4 du 29 décembre 2026), atteint par un autre chemin que la correction de signe de
    Kabsch. Le seul juge du signe est `cross_covariance_determinant`, lu avant toute correction.
    """
    i, j, k = _spread_triple(reference)
    frame_reference = _frame(reference[i], reference[j], reference[k])
    frame_built = _frame(built[i], built[j], built[k])
    # R = F_built · F_référenceᵀ, les deux repères étant orthonormés et écrits en lignes.
    rotation = [
        [sum(frame_built[r][c] * frame_reference[s][c] for c in range(3)) for s in range(3)]
        for r in range(3)
    ]
    trace = rotation[0][0] + rotation[1][1] + rotation[2][2]
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (trace - 1.0) / 2.0))))
    translation = _distance(_centroid(reference), _centroid(built))
    return translation, angle


def _spread_triple(points: Sequence[Vec]) -> tuple[int, int, int]:
    """Trois indices qui forment un repère non dégénéré, choisis en un seul balayage.

    Le premier point, puis le plus éloigné de lui, puis celui qui s'écarte le plus de leur
    droite : trois passages linéaires, et non l'énumération de tous les triplets, qui mettait ce
    contrôle en minutes sur un peptide long (relevé de la revue de code n° 34 : 0,73 s à
    224 atomes, en O(n³)). N'importe quel triplet non aligné convient, puisque la rigidité du
    déplacement est établie avant d'appeler cette fonction : le repère ne sert qu'à lire la
    rotation, pas à l'ajuster.
    """
    if len(points) < 3:
        raise StructureError(
            f"repère impossible : {len(points)} atome(s), trois au moins sont nécessaires"
        )
    first = 0
    second = max(range(len(points)), key=lambda i: _distance(points[first], points[i]))
    if _distance(points[first], points[second]) == 0.0:
        raise StructureError("repère impossible : tous les atomes du bloc sont confondus")
    axis = _sub(points[second], points[first])
    third = max(
        range(len(points)), key=lambda i: _norm(_cross(axis, _sub(points[i], points[first])))
    )
    if _norm(_cross(axis, _sub(points[third], points[first]))) == 0.0:
        raise StructureError("repère impossible : tous les atomes du bloc sont alignés")
    return first, second, third


def _frame(a: Vec, b: Vec, c: Vec) -> list[Vec]:
    """Repère orthonormé (lignes) construit sur trois points, par Gram-Schmidt."""
    e1 = _mul(_sub(b, a), 1.0 / _norm(_sub(b, a)))
    v = _sub(c, a)
    w = _sub(v, _mul(e1, _dot(v, e1)))
    e2 = _mul(w, 1.0 / _norm(w))
    return [e1, e2, _cross(e1, e2)]


class AzaSubject(Protocol):
    """Ce que les quatre contrôles lisent dans la sortie de l'étape de construction.

    Un protocole, et non `BuildOutput` importé : `pepforge.pipeline.build_checks` importe
    `AZA_CHECKS` d'ici, et l'import inverse fermerait le cycle. Il dit aussi exactement ce que
    les contrôles touchent, et rien de plus.
    """

    @property
    def built(self) -> BuiltPeptide: ...

    @property
    def peptide(self) -> Peptide: ...

    @property
    def reference(self) -> BuiltPeptide | None: ...

    @property
    def reference_refusal(self) -> str | None: ...

    @property
    def aza(self) -> Mapping[int, AzaResidue]: ...


@dataclass(frozen=True)
class Partition:
    """Les trois zones du peptide construit, autour de la position substituée."""

    position: int
    upstream: dict[str, Vec]
    """Atomes en amont, `O(i−1)` retiré, repérés par « label:nom »."""

    excluded: dict[str, Vec]
    """`O(i−1)` seul : exclu de l'égalité exacte, mesuré par la partie 2."""

    residue: dict[str, Vec]
    """Atomes du résidu substitué, par nom d'atome."""

    downstream: list[tuple[str, Vec]]
    """Atomes en aval, dans l'ordre du constructeur (comparés deux à deux)."""


def partition(structure_atoms: Sequence[Atom], position: int) -> Partition:
    """Partage les atomes construits en amont, résidu substitué et aval.

    Le partage se fait sur le **numéro de résidu**, que le constructeur attribue dans l'ordre
    (les groupes terminaux portent 0 et n+1), jamais sur un nom de résidu.
    """
    upstream: dict[str, Vec] = {}
    excluded: dict[str, Vec] = {}
    residue: dict[str, Vec] = {}
    downstream: list[tuple[str, Vec]] = []
    for atom in structure_atoms:
        point: Vec = (atom.x, atom.y, atom.z)
        number = atom.residue_id.number
        key = f"{atom.residue_id.label()}:{atom.name}"
        if number == position:
            residue[atom.name] = point
        elif number < position:
            if number == position - 1 and atom.name == UPSTREAM_EXCLUDED_ATOM:
                excluded[key] = point
            else:
                upstream[key] = point
        else:
            downstream.append((key, point))
    return Partition(position, upstream, excluded, residue, downstream)


def _only_position(subject: AzaSubject) -> int:
    """La position substituée ; le constructeur en refuse déjà plus d'une."""
    positions = sorted(subject.aza)
    if len(positions) != 1:
        raise ConfigurationError(
            f"une substitution aza-β³ attendue, {len(positions)} déclarée(s) : "
            f"{positions} ; le constructeur en refuse déjà plus d'une "
            "(`multiple_substitutions_not_built`)"
        )
    return positions[0]


def _scope(extra: str = "") -> dict[str, str]:
    return {"portée": f"{OUT_OF_CATALOGUE}{'. ' + extra if extra else ''}"}


def upstream_unchanged(subject: AzaSubject) -> CheckResult:
    """`structure.upstream_unchanged` : égalité **exacte** en amont, `O(i−1)` exclu nommément.

    L'égalité est exacte, sans tolérance : les deux constructions suivent le même code sur les
    mêmes données jusqu'au résidu substitué, donc un écart, si petit soit-il, est un effet de la
    substitution sur ce qui la précède — et c'est ce que la partie 1 du critère 2 interdit.
    """
    if subject.reference is None:
        return CheckResult(
            UPSTREAM_UNCHANGED,
            Status.FAIL,
            f"{NO_REFERENCE} ; motif : {subject.reference_refusal}",
            details=_scope(),
        )
    position = _only_position(subject)
    built = partition(subject.built.structure.atoms, position)
    reference = partition(subject.reference.structure.atoms, position)
    missing = sorted(set(reference.upstream) - set(built.upstream))
    added = sorted(set(built.upstream) - set(reference.upstream))
    if missing or added:
        return CheckResult(
            UPSTREAM_UNCHANGED,
            Status.FAIL,
            f"inventaire amont différent de la construction de référence : "
            f"{len(missing)} atome(s) absent(s), {len(added)} en trop",
            details=_scope() | {"absents": ", ".join(missing), "en_trop": ", ".join(added)},
        )
    moved = {
        key: _distance(point, reference.upstream[key])
        for key, point in built.upstream.items()
        if point != reference.upstream[key]
    }
    excluded = ", ".join(sorted(built.excluded)) or "aucun"
    scope = _scope(
        f"égalité exacte sur {len(built.upstream)} atome(s) en amont de la position "
        f"{position} ; {UPSTREAM_EXCLUDED_ATOM}(i−1) exclu nommément de cette égalité "
        f"({excluded}) et mesuré par « {SUBSTITUTED_RESIDUE} »"
    )
    if moved:
        worst = max(moved, key=lambda key: moved[key])
        return CheckResult(
            UPSTREAM_UNCHANGED,
            Status.FAIL,
            f"{len(moved)} atome(s) déplacé(s) en amont de la substitution, le plus loin "
            f"{worst} à {moved[worst]:.6f} Å ; l'égalité est exacte, sans tolérance",
            details=scope | {"déplacés": ", ".join(f"{k} {v:.6f} Å" for k, v in moved.items())},
        )
    return CheckResult(
        UPSTREAM_UNCHANGED,
        Status.PASS,
        f"amont inchangé : {len(built.upstream)} atome(s) aux coordonnées exactes de la "
        f"construction de référence ; {UPSTREAM_EXCLUDED_ATOM}(i−1) exclu ({excluded})",
        details=scope,
    )


def _by_number(structure_atoms: Sequence[Atom]) -> dict[int, dict[str, Vec]]:
    """Numéro de résidu → nom d'atome → coordonnée."""
    grouped: dict[int, dict[str, Vec]] = {}
    for atom in structure_atoms:
        grouped.setdefault(atom.residue_id.number, {})[atom.name] = (atom.x, atom.y, atom.z)
    return grouped


def _wrap(gap: float) -> float:
    """Écart angulaire ramené dans (−180, 180] : 179,9° et −179,9° sont voisins de 0,2°."""
    return abs((gap + 180.0) % 360.0 - 180.0)


@dataclass(frozen=True)
class _Term:
    """Un terme mesuré de la substitution, et d'où vient la valeur à laquelle il est comparé."""

    name: str
    atoms: tuple[tuple[int, str], ...]
    """Atomes, en (décalage de résidu par rapport à *i*, nom)."""

    expected: float
    origin: str
    kind: str
    """`distance`, `angle` ou `dihedral` : décide de la mesure et de la tolérance appliquée."""


def _terms(
    geometry: AzaGeometry,
    aza: AzaResidue,
    following_class: str | None,
    omega: tuple[float, str],
) -> list[_Term]:
    """Les termes que la partie 2 mesure, chacun avec l'origine écrite de sa valeur attendue.

    Chaque valeur attendue est **relue** dans `aza_geometry.yaml` ou dans la déclaration de
    `BuildSpec` : aucune n'est recopiée ici, et une valeur manquante lève la `ReferenceDataError`
    nommée du chargeur. Les termes de `O(i−1)` (`c_o`, `o_c_n`, et `ca_c_o` qui ferme la
    planéité du carbonyle) sont dans cette liste : c'est la décision 3 du 29 décembre 2026,
    option (a), qui fait entrer cet oxygène dans l'empreinte de la substitution.
    """

    def junction(name: str) -> tuple[float, str]:
        value = geometry.junction_value(name)
        return value.value, f"aza_geometry.yaml junction.{name} ({value.klass})"

    def internal(name: str) -> tuple[float, str]:
        value = geometry.internal_value(name)
        return value.value, f"aza_geometry.yaml internal.{name} ({value.klass})"

    backbone = load_backbone_geometry()

    def following(name: str) -> tuple[float, str]:
        """Carbonyle propre du résidu aza : colonne du résidu i+1, par la règle du projet.

        `carbonyl: following` et la règle Q-M5.2.0-7 pour `CA–C` : les valeurs sont lues dans
        `backbone_geometry.yaml`, la même source que le constructeur, jamais recopiées ici.
        """
        if following_class is None:
            raise ConfigurationError(
                f"terme « {name} » du carbonyle propre du résidu aza : la classe du résidu "
                "suivant est inconnue, elle décide de la colonne lue (règle `carbonyl: "
                "following`)"
            )
        if name == "ca_c":
            column = backbone.rules["ca_c"]
            value = backbone.internal_value("ca_c", column)
            return value.value, f"backbone_geometry.yaml internal.ca_c, colonne {column}"
        value = backbone.carbonyl(following_class)[name]
        return value.value, f"backbone_geometry.yaml carbonyle, colonne {following_class}"

    terms: list[_Term] = []
    for name, atoms, kind, read in (
        ("c_o(i−1)", (((-1), "C"), ((-1), "O")), "distance", junction),
        ("ca_c_o(i−1)", (((-1), "CA"), ((-1), "C"), ((-1), "O")), "angle", junction),
        ("o_c_n(i−1)", (((-1), "O"), ((-1), "C"), (0, "N")), "angle", junction),
        ("ca_c_n(i−1)", (((-1), "CA"), ((-1), "C"), (0, "N")), "angle", junction),
        ("c_n(i−1→i)", (((-1), "C"), (0, "N")), "distance", junction),
        ("c_n_nx", (((-1), "C"), (0, "N"), (0, "NX")), "angle", internal),
        ("n_nx", ((0, "N"), (0, "NX")), "distance", internal),
        ("nx_ca", ((0, "NX"), (0, "CA")), "distance", internal),
        ("n_nx_ca", ((0, "N"), (0, "NX"), (0, "CA")), "angle", internal),
        ("nx_ca_c", ((0, "NX"), (0, "CA"), (0, "C")), "angle", internal),
        # Carbonyle PROPRE du résidu aza et sa jonction vers i+1 : ils ne sont pas dans
        # `aza_geometry.yaml` (la règle `carbonyl: following` les prend dans la classe du résidu
        # i+1, un résidu α qui a une vraie colonne d'Engh et Huber), et rien ne les mesurait —
        # `missing_heavy_atoms` et `chirality` rendent « non vérifié » pour un résidu hors CCD
        # (revue de code n° 34 de M11B.1). Ils sont mesurés ici contre la colonne du résidu
        # suivant, lue dans `backbone_geometry.yaml`, jamais recopiée.
        ("ca_c(i)", ((0, "CA"), (0, "C")), "distance", following),
        ("c_o(i)", ((0, "C"), (0, "O")), "distance", following),
        ("ca_c_o(i)", ((0, "CA"), (0, "C"), (0, "O")), "angle", following),
        ("ca_c_n(i→i+1)", ((0, "CA"), (0, "C"), (1, "N")), "angle", following),
        ("o_c_n(i)", ((0, "O"), (0, "C"), (1, "N")), "angle", following),
    ):
        # Le nom porte le résidu auquel le terme appartient (« c_o(i−1) » et « c_o(i) » sont
        # deux termes distincts, de deux sources distinctes) ; la clé lue dans le fichier est ce
        # nom sans son suffixe.
        expected, origin = read(name.split("(")[0])
        terms.append(_Term(name, atoms, expected, origin, kind))
    # ω de la jonction C(i−1)–N : lu dans la CONFORMATION, la même source que le constructeur
    # et que toutes les autres jonctions du projet. `aza_geometry.yaml` n'en porte aucune
    # valeur, faute de quoi la mesure serait comparée à une constante dupliquée et une
    # conformation dont ω différerait laisserait cette seule jonction en trans sans qu'aucun
    # contrôle puisse le voir (revue de code n° 37 de M11B.1).
    terms.append(
        _Term(
            "omega",
            (((-1), "CA"), ((-1), "C"), (0, "N"), (0, "NX")),
            omega[0],
            omega[1],
            "dihedral",
        )
    )
    root = aza.side_chain_root
    if root is not None:
        for name, atoms, kind in (
            ("nx_cb", ((0, "NX"), (0, root)), "distance"),
            ("n_nx_cb", ((0, "N"), (0, "NX"), (0, root)), "angle"),
            ("ca_nx_cb", ((0, "CA"), (0, "NX"), (0, root)), "angle"),
        ):
            expected, origin = internal(name)
            terms.append(_Term(name, atoms, expected, origin, kind))
    theta1, theta2, theta3 = aza.torsions
    terms += [
        _Term(
            "θ₁",
            (((-1), "C"), (0, "N"), (0, "NX"), (0, "CA")),
            theta1,
            "build.aza_torsions (déclarée, sans défaut)",
            "dihedral",
        ),
        _Term(
            "θ₂",
            ((0, "N"), (0, "NX"), (0, "CA"), (0, "C")),
            theta2,
            "build.aza_torsions (déclarée, sans défaut)",
            "dihedral",
        ),
        _Term(
            "θ₃",
            ((0, "NX"), (0, "CA"), (0, "C"), (1, "N")),
            theta3,
            "build.aza_torsions (déclarée, sans défaut)",
            "dihedral",
        ),
    ]
    return terms


def _following_class(subject: AzaSubject, position: int) -> str | None:
    """Classe d'Engh et Huber du résidu *i+1*, qui décide de la colonne du carbonyle de *i*.

    `None` quand il n'y a pas de résidu suivant dans le peptide (la substitution est refusée en
    dernière position, donc ce cas ne se présente pas aujourd'hui) ou quand ce résidu n'a pas de
    classe : les cinq termes du carbonyle sont alors refusés par une erreur nommée, jamais
    mesurés contre une colonne devinée.
    """
    residues = subject.peptide.residues
    if position >= len(residues):
        return None
    return load_backbone_geometry().residue_class(residues[position].code)


def substituted_residue_as_declared(subject: AzaSubject) -> CheckResult:
    """`structure.substituted_residue_as_declared` : le résidu *i* porte la chimie déclarée.

    Trois choses jugées, et rien d'autre :

    1. l'**inventaire** du résidu substitué est exactement celui des atomes greffés du template
       versionné (atomes partants retirés), nom par nom ;
    2. chaque terme de géométrie mesuré sur les coordonnées **est** la valeur déclarée, à la
       tolérance de relecture près, elle-même déduite du pas du format `.pdb` et lue dans
       `aza_geometry.yaml` ; `O(i−1)` est mesuré ici, puisqu'il est exclu de l'égalité exacte ;
    3. l'**invertomère** construit est celui qui a été déclaré, au signe du volume orienté.

    La valeur attendue de dix de ces termes est une valeur de construction que **rien dans
    PepForge ne juge avant 11C** : un `PASS` dit que la construction est conforme à sa
    déclaration, jamais que la géométrie est juste. Les liaisons du template ne sont pas
    revérifiées ici — une structure construite ne porte pas de liste de liaisons —, elles le
    sont par la topologie de `structure.clashes_intrachain`, qui lit le même template.
    """
    position = _only_position(subject)
    aza = subject.aza[position]
    geometry = aza_geometry()
    atoms = _by_number(subject.built.structure.atoms)
    present = atoms.get(position, {})
    following_class = _following_class(subject, position)
    expected_atoms = set(aza.heavy_atoms()) | {
        name for names in aza.hydrogens_by_parent().values() for name in names
    }
    missing = sorted(expected_atoms - set(present))
    added = sorted(set(present) - expected_atoms)
    scope_text = (
        f"conformité à la déclaration, jamais jugement de chimie ; {len(expected_atoms)} atome(s) "
        f"greffé(s) attendus du template {aza.code}. "
        f"{NO_STEREOGENIC_CARBON}. "
        f"Dix termes de construction attendent l'étape 11C : {aza.limitation_terms(geometry)}"
    )
    if missing or added:
        return CheckResult(
            SUBSTITUTED_RESIDUE,
            Status.FAIL,
            f"inventaire du résidu {aza.label} différent du template versionné : "
            f"{len(missing)} absent(s), {len(added)} en trop",
            details=_scope(scope_text)
            | {"absents": ", ".join(missing), "en_trop": ", ".join(added)},
        )
    bounds = {
        "distance": geometry.tolerance("distance"),
        "angle": geometry.tolerance("angle"),
        "dihedral": geometry.tolerance("angle"),
    }
    measured: dict[str, str] = {}
    off: list[str] = []
    conformation = subject.built.conformation
    omega = (
        conformation.omega,
        f"backbone_geometry.yaml conformations.{conformation.key}.omega",
    )
    for term in _terms(geometry, aza, following_class, omega):
        points: list[Vec] = []
        for offset, name in term.atoms:
            point = atoms.get(position + offset, {}).get(name)
            if point is None:
                off.append(f"{term.name} : atome {name} du résidu {position + offset} absent")
                break
            points.append(point)
        else:
            if term.kind == "distance":
                value = _distance(points[0], points[1])
            elif term.kind == "angle":
                value = _angle(points[0], points[1], points[2])
            else:
                value = _dihedral(points[0], points[1], points[2], points[3])
            gap = (
                abs(value - term.expected)
                if term.kind == "distance"
                else _wrap(value - term.expected)
            )
            bound = bounds[term.kind]
            measured[term.name] = (
                f"{value:.4f} contre {term.expected:.4f} déclaré, écart {gap:.6f} ({term.origin})"
            )
            if gap > bound.value:
                off.append(
                    f"{term.name} : {value:.4f} contre {term.expected:.4f} déclaré, écart "
                    f"{gap:.6f} au-delà de {bound.value:g} ({term.origin})"
                )
    invertomer = _invertomer(atoms.get(position, {}), aza)
    if invertomer is not None:
        measured["invertomère"] = invertomer[1]
        if not invertomer[0]:
            off.append(invertomer[1])
    if off:
        return CheckResult(
            SUBSTITUTED_RESIDUE,
            Status.FAIL,
            f"{len(off)} terme(s) du résidu {aza.label} hors de ce qui est déclaré : "
            + " ; ".join(off),
            details=_scope(scope_text) | measured,
        )
    return CheckResult(
        SUBSTITUTED_RESIDUE,
        Status.PASS,
        f"résidu {aza.label} conforme à sa déclaration : {len(expected_atoms)} atome(s) du "
        f"template, {len(measured)} terme(s) mesuré(s) dans les tolérances de relecture",
        details=_scope(scope_text) | measured,
    )


def _invertomer(points: Mapping[str, Vec], aza: AzaResidue) -> tuple[bool, str] | None:
    """Invertomère construit, au signe du volume orienté ; `None` sans chaîne latérale."""
    root = aza.side_chain_root
    if root is None:
        return None
    needed = ("N", "CA", "NX", root)
    if any(name not in points for name in needed):
        return False, f"invertomère non mesurable : atome(s) manquant(s) parmi {needed}"
    volume = oriented_volume(points["N"], points["CA"], points["NX"], points[root])
    found = aza.invertomer_of(volume)
    agrees = found == aza.invertomer
    text = (
        f"{found} construit, {aza.invertomer} déclaré (volume orienté {volume:+.4f} Å³ ; "
        f"{aza.invertomer_definition()})"
    )
    return agrees, text


def downstream_rigid_body(subject: AzaSubject) -> CheckResult:
    """`structure.downstream_rigid_body` : l'aval a subi un déplacement rigide, mesuré.

    Trois mesures, dans cet ordre, et l'ordre fait le contrôle :

    1. **rigidité** — le plus grand écart entre deux distances internes homologues. C'est la
       définition d'un déplacement rigide, elle se vérifie exactement et sans superposition ;
    2. **signe**, lu par `cross_covariance_determinant` **avant toute correction** : une
       réflexion conserve toutes les distances internes, donc la mesure 1 ne la voit pas, et une
       superposition toute faite la cacherait en forçant `det(R) = +1` (précision 4 de Firas du
       29 décembre 2026). Le déterminant du repère de `rigid_motion` ne la voit pas non plus,
       **c'est mesuré** : voir sa docstring ;
    3. **translation et rotation**, rapportées une fois la rigidité établie, puisqu'elles n'ont
       de sens que pour un déplacement rigide.

    Aucune borne n'est posée sur l'amplitude du déplacement : qu'un aval tourne de 40° ou de 4°
    n'est ni bon ni mauvais, c'est une conséquence de la géométrie du résidu substitué, et le
    critère 2 demande de la **rapporter**, pas de la juger.
    """
    if subject.reference is None:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.FAIL,
            f"{NO_REFERENCE} ; motif : {subject.reference_refusal}",
            details=_scope(),
        )
    position = _only_position(subject)
    built = partition(subject.built.structure.atoms, position)
    reference = partition(subject.reference.structure.atoms, position)
    names_built = [key for key, _ in built.downstream]
    names_reference = [key for key, _ in reference.downstream]
    scope = _scope(
        f"déplacement rigide mesuré sur {len(names_built)} atome(s) en aval de la position "
        f"{position} ; aucune borne sur son amplitude, qui est rapportée et non jugée ; le "
        "signe est lu sur la covariance croisée avant toute correction, jamais sur une "
        "rotation ajustée"
    )
    if names_built != names_reference:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.FAIL,
            f"inventaire aval différent de la construction de référence "
            f"({len(names_built)} atome(s) contre {len(names_reference)})",
            details=scope,
        )
    if len(names_built) < 3:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.NOT_VERIFIED,
            f"déplacement non mesurable : {len(names_built)} atome(s) en aval, trois au moins "
            "sont nécessaires pour un repère",
            details=scope,
        )
    points_built = [point for _, point in built.downstream]
    points_reference = [point for _, point in reference.downstream]
    gap, first, second = pairwise_deviation(points_reference, points_built)
    geometry = aza_geometry()
    bound = geometry.tolerance("distance")
    safety = geometry.tolerance("rigid_body_determinant_safety")
    determinant = cross_covariance_determinant(points_reference, points_built)
    # det(C) : la covariance de l'aval de référence avec lui-même, qui donne au déterminant
    # croisé son échelle. Pour un déplacement rigide, det(H) = det(C)·det(R).
    reference_determinant = cross_covariance_determinant(points_reference, points_reference)
    floor = determinant_noise_floor(points_reference) * safety.value
    ratio = determinant / reference_determinant if reference_determinant > floor else 0.0
    measures = {
        "rigidité": (
            f"écart maximal entre distances internes homologues {gap:.3e} Å "
            # La paire n'est nommée que lorsqu'il y a un écart à nommer : sur un aval
            # rigoureusement rigide, `pairwise_deviation` n'en désigne aucune, et écrire
            # « paire X – X » nommerait le même atome deux fois (revue n° 36 de M11B.1).
            + (
                f"(paire {names_built[first]} – {names_built[second]}, "
                if gap > 0.0
                else "(aucun écart, "
            )
            + f"borne {bound.value:g} Å)"
        ),
        "signe": (
            f"det(H) / det(C) = {ratio:+.6f}, lu avant toute correction (attendu : ±1 ; "
            f"det(H) {determinant:+.6e} Å⁶, det(C) {reference_determinant:+.6e} Å⁶ ; "
            f"identité : pour un déplacement rigide H = C·Rᵀ, donc ce rapport vaut det(R))"
        ),
    }
    if gap > bound.value:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.FAIL,
            f"aval non rigide : {gap:.6f} Å d'écart entre deux distances internes homologues "
            f"({names_built[first]} – {names_built[second]}), au-delà de {bound.value:g} Å",
            details=scope | measures,
        )
    if reference_determinant <= floor:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.NOT_VERIFIED,
            f"signe du déplacement indéterminé : det(C) de l'aval de référence vaut "
            f"{reference_determinant:+.6e} Å⁶, au plancher de bruit d'arrondi "
            f"({floor:.6e} Å⁶) ; l'aval est coplanaire ou aligné, et une réflexion d'un nuage "
            "plan est aussi un déplacement propre de ce nuage, donc aucun signe ne les "
            "distingue — une SVD le laisserait indéterminé de la même façon",
            details=scope | measures,
        )
    if ratio < 0.0:
        return CheckResult(
            DOWNSTREAM_RIGID_BODY,
            Status.FAIL,
            "aval réfléchi et non déplacé : det(H) / det(C) de la covariance croisée est négatif "
            f"({ratio:+.6f}) ; les distances internes sont pourtant conservées "
            f"({gap:.3e} Å), ce qu'une réflexion fait toujours",
            details=scope | measures,
        )
    translation, rotation = rigid_motion(points_reference, points_built)
    measures["déplacement"] = (
        f"translation du barycentre {translation:.4f} Å, rotation {rotation:.4f}° "
        "(rapportées, sans verdict)"
    )
    return CheckResult(
        DOWNSTREAM_RIGID_BODY,
        Status.PASS,
        f"aval déplacé rigidement : translation {translation:.4f} Å, rotation {rotation:.4f}°, "
        f"distances internes conservées à {gap:.3e} Å près, det(H) / det(C) {ratio:+.6f}",
        details=scope | measures,
    )


def aza_junction(subject: AzaSubject) -> CheckResult:
    """`geometry.aza_junction` : la jonction N–NX **mesurée**, jamais jugée avant 11C.

    Le résultat est toujours `NOT_VERIFIED` quand la mesure réussit : « exécuté, sans référence
    pour juger ». Aucune plage d'équilibre d'une liaison N–N d'hydrazide n'a été trouvée dans une
    source primaire joignable (M11.0, résultat 3) ; deux mesures de première main seulement ont
    été lues, et deux valeurs de seconde main tombent hors de toute borne qu'on en tirerait.
    Firas a **refusé la borne bloquante** le 26 décembre 2026 et transféré le jugement du critère
    à 11C, où la géométrie MP2/6-31G(d) du fragment coiffé fournira la référence.

    Le résultat affiche donc la mesure **à côté des quatre valeurs de référence, chacune marquée
    première ou seconde main** : là où l'outil s'abstient, un lecteur humain doit pouvoir juger.
    Une mesure impossible (atome absent) est un `FAIL` « non calculable », jamais un « non
    vérifié » : les deux disent des choses différentes.
    """
    position = _only_position(subject)
    aza = subject.aza[position]
    geometry = aza_geometry()
    atoms = _by_number(subject.built.structure.atoms)
    scope = _scope(
        "mesure rapportée sans verdict : aucune plage publiée dans une source joignable "
        "(M11.0, résultat 3) ; borne bloquante refusée par Firas le 26 décembre 2026 et "
        "jugement du critère transféré à l'étape 11C, où la géométrie MP2/6-31G(d) du fragment "
        "coiffé fournit la référence"
    )
    previous = atoms.get(position - 1, {})
    current = atoms.get(position, {})
    wanted = ((position - 1, "C", previous), (position, "N", current), (position, "NX", current))
    absent = [f"{name} du résidu {number}" for number, name, group in wanted if name not in group]
    if absent:
        return CheckResult(
            AZA_JUNCTION,
            Status.FAIL,
            f"non calculable : atome(s) absent(s) de la construction — {', '.join(absent)}",
            details=scope,
        )
    length = _distance(current["N"], current["NX"])
    angle = _angle(previous["C"], current["N"], current["NX"])
    declared_length = geometry.internal_value("n_nx")
    declared_angle = geometry.internal_value("c_n_nx")
    measures = {
        "N–NX mesurée": f"{length:.4f} Å",
        "N–NX valeur de construction": declared_length.describe(),
        "N–NX références": geometry.reference_values["n_n"].describe(),
        "C(i−1)–N–NX mesuré": f"{angle:.3f}°",
        "C(i−1)–N–NX valeur de construction": declared_angle.describe(),
        "C(i−1)–N–NX références": geometry.reference_values["c_n_n"].describe(),
    }
    return CheckResult(
        AZA_JUNCTION,
        Status.NOT_VERIFIED,
        f"jonction du résidu {aza.label} mesurée, sans référence pour la juger : N–NX "
        f"{length:.4f} Å et C(i−1)–N–NX {angle:.3f}° ; les quatre valeurs de référence sont "
        "affichées avec leur main, aucune borne n'en est tirée, le jugement est en 11C",
        details=scope | measures,
    )


AZA_CHECKS: tuple[Check[AzaSubject], ...] = (
    Check(
        UPSTREAM_UNCHANGED,
        "amont de la substitution identique à la construction de référence, O(i−1) exclu",
        upstream_unchanged,
    ),
    Check(
        SUBSTITUTED_RESIDUE,
        "résidu substitué conforme au template et aux valeurs déclarées, O(i−1) compris",
        substituted_residue_as_declared,
    ),
    Check(
        DOWNSTREAM_RIGID_BODY,
        "aval déplacé rigidement, signe lu avant toute correction",
        downstream_rigid_body,
    ),
    Check(
        AZA_JUNCTION,
        "jonction N–NX mesurée et rapportée, jamais jugée avant 11C",
        aza_junction,
    ),
)
"""Les quatre contrôles de la substitution, **hors catalogue du module 4 jusqu'à 11C**.

Ils n'ont pas de `checklist_item` : `docs/04-checklist-qualite.md` ne porte aucun item sur un
résidu aza-β³ avant 11C, et en inventer un ferait croire qu'un item de la liste est couvert.

Ils ne sont joints aux contrôles de `BuildStage` que lorsqu'une substitution est déclarée
(`pepforge.pipeline.build_checks.build_checks_for`) : un contrôle d'étape ne peut pas rendre
« non applicable », état réservé à l'audit des niveaux, et `run_stage` refuse un résultat qui le
rendrait.
"""
