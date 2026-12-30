"""Résidu aza-β³ déclaré pour une construction (étape 11B, M11B.1).

Le squelette d'un résidu aza-β³ a **quatre** atomes — N, NX, CA, C — là où un acide aminé α en
a trois, et donc **trois** torsions au lieu de deux. C'est le fait central de l'étape 11B : la
supposition de trois atomes est dans la structure de données du constructeur autant que dans
ses règles (correction de fond de Firas, 28 décembre 2026).

Ce module ne lit aucun fichier de fragment : `build` ne peut pas importer `io`, où RDKit est
confiné (matrice de dépendances). Il reçoit le `ResidueTemplate` — un objet de `core` — de son
appelant, qui est le pipeline (`io.aza_templates.read_aza_template`).

Rien ici ne produit de paramètre de champ de force. Les valeurs géométriques viennent toutes
d'`aza_geometry.yaml`, chacune avec sa classe, et dix d'entre elles sont des valeurs de
construction qu'aucune référence lue ne permet de juger avant l'étape 11C.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from pepforge.core.residue_template import AnchorSite, ResidueTemplate
from pepforge.exceptions import BuildRefusedError, ConfigurationError
from pepforge.residues.aza_geometry import AzaGeometry
from pepforge.residues.hydrogens import ExpectedHydrogen, Placement

Vec = tuple[float, float, float]

BACKBONE_N = "N"
BACKBONE_NX = "NX"
BACKBONE_CA = "CA"
BACKBONE_C = "C"
CARBONYL_O = "O"

AZA_BACKBONE_NAMES: tuple[str, ...] = (BACKBONE_N, BACKBONE_NX, BACKBONE_CA, BACKBONE_C)
"""Les quatre atomes de squelette, dans l'ordre N vers C."""

INVERTOMER_POSITIVE = "positive"
INVERTOMER_NEGATIVE = "negative"
INVERTOMERS: tuple[str, ...] = (INVERTOMER_POSITIVE, INVERTOMER_NEGATIVE)
"""Signe déclaré du volume orienté det(N−NX, CA−NX, CB−NX).

L'azote NX est pyramidal : ses trois angles étant donnés et CA posé par θ₁, la chaîne latérale
n'a que **deux** positions, images l'une de l'autre par le plan N–NX–CA. Ce sont les deux
invertomères de l'azote. Le choix est déclaré par résidu, jamais déduit, exactement comme le
pucker d'une proline (M5.2.2) ; aucune lettre R ou S n'est employée (étape 11A).
"""

INVERTOMER_DEFINITION = (
    "signe du volume orienté det(N−NX, CA−NX, CB−NX) ; déclaré par résidu, jamais déduit, "
    "comme le pucker d'une proline. Aucune lettre R ou S n'est employée."
)

TORSION_NAMES: tuple[str, ...] = ("θ₁", "θ₂", "θ₃")
"""Les trois torsions du squelette aza-β³ ; leurs atomes sont dans `TORSION_DEFINITIONS`."""

TORSION_DEFINITIONS: tuple[str, ...] = (
    "C(i−1)–N–NX–CA (autour de N–NX)",
    "N–NX–CA–C (autour de NX–CA)",
    "NX–CA–C–N(i+1) (autour de CA–C)",
)
"""Atomes de chaque torsion, dans l'ordre de `TORSION_NAMES`.

Trois torsions, là où un résidu α en a deux : c'est ce qui rend l'équivalent **exact** d'un
CMAP impossible (grille 3D), et ce qui a conduit à l'option A le 26 décembre 2026. Le rapport
les nomme par ces atomes, jamais par « φ » et « ψ », qui désignent autre chose."""

NO_INVERTOMER_REFUSAL = "aza_invertomer_impossible"
"""Les trois angles déclarés en NX ne décrivent aucune pyramide : aucune position de chaîne
latérale ne les satisfait. Refus nommé, jamais une position approchée."""

AZA_DIRECTION_REFUSAL = "aza_direction_undefined"
"""Une direction du résidu aza est dégénérée alors qu'elle ne dit rien de l'invertomère : deux
voisins confondus ou alignés autour d'un carbone sp³, bissectrice d'un angle plat. Motif
distinct de `aza_invertomer_impossible` (revue n° 36 de M11B.1), pour qu'un lecteur du catalogue
ne classe pas une géométrie de CH₂ en refus d'invertomère."""

AZA_SIDE_CHAIN_REFUSAL = "aza_side_chain_not_built"
"""Chaîne latérale de plus d'un atome lourd : sa conformation demanderait un χ, qu'aucune
source ne donne et que l'étape 11B ne déclare pas. Aucun template versionné n'est dans ce cas
aujourd'hui (AZAL porte un méthyle) : la garde protège l'ajout d'un template futur."""

AZA_LIMITATION = (
    "Résidu aza-β³ : dix des termes géométriques employés sont des valeurs de construction "
    "posées, non des références — deux reposent sur une mesure cristallographique unique de "
    "première main (N–NX, C(i−1)–N–NX), huit sur aucune valeur lue : cinq termes lourds "
    "(NX–CA, les trois angles en NX, NX–CB), deux ANGLES à des carbones sp³ (H–CA–H, "
    "NX–CB–H), dérivables des coordonnées idéales du CCD de GLY et d'ALA par une table "
    "dérivée, travail nommé et non fait, et un DIÈDRE de groupe tournant "
    "(side_chain_root_h_dihedral), qui n'en est PAS dérivable — le dièdre idéal du méthyle "
    "d'ALA est référencé à N–CA–CB–H, un méthyle porté par un carbone et non par un azote "
    "d'amine — et qui reste une valeur déclarée rattachée à la limitation du module 5 sur "
    "les groupes tournants, laissés au dièdre idéal sans optimisation. "
    "Aucun contrôle de PepForge ne juge ces valeurs avant l'étape 11C."
)

INVERTOMER_UNDISTINGUISHED = (
    "AUCUN contrôle de PepForge ne distingue les deux invertomères : ils sont images exacts "
    "l'un de l'autre par le plan N–NX–CA, donc toute grandeur interne au résidu, "
    "chevauchements compris, leur est identique. La stabilité configurationnelle de l'azote "
    "substitué est la barrière d'inversion, mesurée à l'étape 11D et nulle part avant. "
    "L'étape 11C dérive toute la bibliothèque sur le MÊME invertomère, dont la valeur est "
    "recopiée dans chaque profil produit, comme le niveau de théorie."
)


@dataclass(frozen=True)
class AzaResidue:
    """Un résidu aza-β³ substitué à une position, avec tout ce que sa construction demande."""

    position: int
    template: ResidueTemplate
    side_chain_root: str | None
    """Premier atome de la chaîne latérale, porté par NX ; `None` s'il n'y en a pas."""

    torsions: tuple[float, float, float]
    """θ₁, θ₂, θ₃ en degrés, déclarées : aucune valeur d'équilibre n'est publiée (M11.0)."""

    invertomer: str
    source: str = ""
    """Provenance déclarée du template, recopiée dans le journal et le rapport."""

    accepted_from_library: tuple[str, ...] = ()
    """Ce que la lecture du fragment accepte de la bibliothèque (étape 11A), recopié tel quel.

    Rempli par l'appelant depuis `FragmentReading` : `build` ne peut pas importer `io`, donc la
    liste voyage avec le résidu plutôt que d'être reconstruite ici.
    """

    decided_by_pepforge: tuple[str, ...] = ()
    """Ce que PepForge décide et n'accepte d'aucune bibliothèque (étape 11A), recopié tel quel."""

    perceptions: tuple[str, ...] = ()
    """Perceptions relevées à la lecture du fragment (hydrogènes ajoutés, aromaticité, stéréo)."""

    def __post_init__(self) -> None:
        if len(self.torsions) != 3:
            raise ConfigurationError(
                f"{self.label} : {len(self.torsions)} torsion(s) déclarée(s), trois attendues "
                f"({', '.join(TORSION_NAMES)})"
            )
        if self.invertomer not in INVERTOMERS:
            raise ConfigurationError(
                f"{self.label} : invertomère {self.invertomer!r} inconnu "
                f"(valeurs admises : {', '.join(INVERTOMERS)})"
            )
        missing = [name for name in (*AZA_BACKBONE_NAMES, CARBONYL_O) if not self._has(name)]
        if missing:
            raise ConfigurationError(
                f"{self.label} : le template ne porte pas {', '.join(missing)} ; le squelette "
                f"d'un résidu aza-β³ s'appelle {', '.join(AZA_BACKBONE_NAMES)}"
            )

    def _has(self, name: str) -> bool:
        return any(atom.name == name for atom in self.template.atoms)

    @property
    def code(self) -> str:
        return self.template.code

    @property
    def label(self) -> str:
        """Étiquette du résidu construit (`AZAL2`), telle qu'elle paraît dans les messages."""
        return f"{self.code}{self.position}"

    def heavy_atoms(self) -> tuple[str, ...]:
        """Atomes lourds du résidu en chaîne, dans l'ordre du template (atomes partants exclus)."""
        return tuple(atom.name for atom in self.template.grafted_atoms() if atom.element != "H")

    def hydrogens_by_parent(self) -> Mapping[str, tuple[str, ...]]:
        """Hydrogènes du résidu en chaîne, par atome porteur, dans l'ordre du template."""
        leaving = self.template.leaving_atoms
        out: dict[str, list[str]] = {}
        for atom in self.template.atoms:
            if atom.element != "H" or atom.name in leaving:
                continue
            parents = [
                name
                for name in self.template.neighbors_of(atom.name)
                if self.template.atom(name).element != "H"
            ]
            if len(parents) != 1:
                raise ConfigurationError(
                    f"{self.label} : l'hydrogène {atom.name} n'a pas exactement un porteur lourd "
                    f"({parents}) ; topologie du template incohérente"
                )
            out.setdefault(parents[0], []).append(atom.name)
        return {parent: tuple(names) for parent, names in out.items()}

    def elements(self) -> dict[str, tuple[str, bool]]:
        """Nom d'atome → (élément, aromatique) du template, atomes partants retirés.

        `aromatique` est toujours faux : un `ResidueTemplate` écrit les liaisons en Kekulé et
        `BondOrder` n'a aucune valeur aromatique (étape 11A) — une aromaticité est une
        perception, jamais une donnée du template. La seule source d'éléments d'un résidu aza
        est ce template : le CCD ne décrira jamais un hydrazide de squelette (M11.0).
        """
        leaving = self.template.leaving_atoms
        return {
            atom.name: (atom.element, False)
            for atom in self.template.atoms
            if atom.name not in leaving
        }

    def invertomer_of(self, volume: float) -> str:
        """Invertomère que décrit un volume orienté mesuré, au signe seul.

        Un volume **nul** veut dire que les quatre atomes sont coplanaires : l'invertomère n'est
        alors pas défini, et c'est dit plutôt que tranché par un signe arbitraire.
        """
        if volume == 0.0:
            return "indéterminé (volume orienté nul : quatre atomes coplanaires)"
        return INVERTOMER_POSITIVE if volume > 0.0 else INVERTOMER_NEGATIVE

    def invertomer_definition(self) -> str:
        """Définition écrite de l'invertomère, reprise telle quelle au journal et au rapport."""
        return INVERTOMER_DEFINITION

    def limitation_terms(self, geometry: AzaGeometry) -> str:
        """Les termes de construction que rien ne juge avant 11C, nommés avec leur classe."""
        return ", ".join(
            f"{value.measure} ({value.klass})" for value in geometry.terms_judged_later()
        )

    def bonds(self) -> tuple[tuple[str, str], ...]:
        """Liaisons du résidu en chaîne, atomes partants exclus, dans l'ordre du template.

        C'est la topologie que lisent la garde de contact et le calcul des chevauchements :
        elle vient du template, jamais du CCD, qui ne décrira jamais un résidu aza.
        """
        leaving = self.template.leaving_atoms
        return tuple(
            (bond.first, bond.second)
            for bond in self.template.bonds
            if bond.first not in leaving and bond.second not in leaving
        )

    def anchor_atoms(self) -> tuple[str, str]:
        """Atomes d'ancrage côté N puis côté C, lus dans le template."""
        return (
            self.template.anchor(AnchorSite.N).atom,
            self.template.anchor(AnchorSite.C).atom,
        )


def side_chain_hydrogen_count(aza: AzaResidue) -> int:
    """Nombre d'hydrogènes portés par la racine de la chaîne latérale."""
    if aza.side_chain_root is None:
        return 0
    return len(aza.hydrogens_by_parent().get(aza.side_chain_root, ()))


def three_torsions(label: str, values: Sequence[float]) -> tuple[float, float, float]:
    """Les trois torsions déclarées, comptées **avant** d'être indexées.

    Revue de code n° 35 de M11B.1 : l'appelant écrivait `(values[0], values[1], values[2])`, ce
    qui lève un `IndexError` **nu** sur une déclaration qui n'en porte pas trois et rend du même
    coup la garde de `AzaResidue.__post_init__` inatteignable par ce chemin. Le compte est donc
    vérifié ici, par la même erreur nommée et le même message, et le type reste exact.
    """
    if len(values) != 3:
        raise ConfigurationError(
            f"{label} : {len(values)} torsion(s) déclarée(s), trois attendues "
            f"({', '.join(TORSION_NAMES)})"
        )
    return (values[0], values[1], values[2])


def check_side_chain(aza: AzaResidue) -> None:
    """Refuse une chaîne latérale dont la conformation demanderait un χ non déclaré."""
    if aza.side_chain_root is None:
        return
    heavy = [name for name in aza.heavy_atoms() if name not in (*AZA_BACKBONE_NAMES, CARBONYL_O)]
    if len(heavy) > 1:
        raise BuildRefusedError(
            f"{aza.label} : chaîne latérale de {len(heavy)} atomes lourds "
            f"({', '.join(heavy)}) : sa conformation demande un ou plusieurs χ, qu'aucune "
            "source ne donne et que l'étape 11B ne déclare pas",
            AZA_SIDE_CHAIN_REFUSAL,
        )


def expected_aza_hydrogens(aza: AzaResidue) -> tuple[ExpectedHydrogen, ...]:
    """Hydrogènes attendus du résidu aza en chaîne, avec leur porteur et leur placement.

    Trois familles, et rien d'autre : l'hydrogène d'amide porté par N (règle de bissectrice de
    M5.1, appliquée à C(i−1)–N–NX), les deux hydrogènes du CH2 porté par CA, et ceux du premier
    atome de la chaîne latérale. Tout porteur inattendu est refusé par son nom.
    """
    by_parent = aza.hydrogens_by_parent()
    out: list[ExpectedHydrogen] = []
    for parent, names in by_parent.items():
        if parent == BACKBONE_N:
            if len(names) != 1:
                raise ConfigurationError(
                    f"{aza.label} : {len(names)} hydrogène(s) sur l'azote d'amide N "
                    f"({', '.join(names)}) ; un seul est attendu en chaîne"
                )
            out.append(ExpectedHydrogen(names[0], parent, Placement.BISECTOR))
        elif parent == BACKBONE_CA:
            if len(names) != 2:
                raise ConfigurationError(
                    f"{aza.label} : {len(names)} hydrogène(s) sur CA ({', '.join(names)}) ; "
                    "le CA d'un résidu aza-β³ est un CH₂"
                )
            out.extend(ExpectedHydrogen(name, parent, Placement.AZA_SP3_PAIR) for name in names)
        elif parent == aza.side_chain_root:
            out.extend(ExpectedHydrogen(name, parent, Placement.AZA_ROTOR) for name in names)
        else:
            # NX portant un hydrogène (AZGL) tombe ici : aucune longueur N–H d'amine secondaire
            # pyramidale n'est sourcée, et le refus est nommé par le constructeur avant d'en
            # arriver là. Tout autre porteur est un template qu'on ne sait pas hydrogéner.
            raise ConfigurationError(
                f"{aza.label} : hydrogène(s) {', '.join(names)} porté(s) par {parent}, dont le "
                "placement n'est pas défini pour un résidu aza-β³"
            )
    return tuple(out)


def place_side_chain_root(
    n: Vec, ca: Vec, nx: Vec, geometry: AzaGeometry, invertomer: str, label: str
) -> Vec:
    """Place le premier atome de la chaîne latérale sur NX, à l'invertomère déclaré.

    Les trois angles en NX (N–NX–CA, N–NX–CB, CA–NX–CB) et la longueur NX–CB étant donnés, la
    position de CB est déterminée au signe près : c'est le signe du volume orienté
    det(N−NX, CA−NX, CB−NX), déclaré. On résout CB dans la base (u, v, u×v) avec u = N−NX et
    v = CA−NX, sans aucune autre valeur et sans itération.
    """
    length = geometry.internal_value("nx_cb").value
    alpha = math.radians(geometry.internal_value("n_nx_cb").value)
    beta = math.radians(geometry.internal_value("ca_nx_cb").value)
    u = _unit(_sub(n, nx), f"{label} : NX–N", NO_INVERTOMER_REFUSAL)
    v = _unit(_sub(ca, nx), f"{label} : NX–CA", NO_INVERTOMER_REFUSAL)
    p = _dot(u, v)
    denominator = 1.0 - p * p
    if denominator <= 0.0:
        raise BuildRefusedError(
            f"{label} : N, NX et CA alignés ; l'invertomère de l'azote n'est pas défini",
            NO_INVERTOMER_REFUSAL,
        )
    a = (math.cos(alpha) - p * math.cos(beta)) / denominator
    b = (math.cos(beta) - p * math.cos(alpha)) / denominator
    square = 1.0 - (a * a + b * b + 2.0 * a * b * p)
    if square <= 0.0:
        raise BuildRefusedError(
            f"{label} : les trois angles déclarés en NX (N–NX–CA "
            f"{geometry.internal_value('n_nx_ca').value}°, N–NX–CB "
            f"{geometry.internal_value('n_nx_cb').value}°, CA–NX–CB "
            f"{geometry.internal_value('ca_nx_cb').value}°) ne décrivent aucune pyramide ; "
            "aucune position de chaîne latérale ne les satisfait",
            NO_INVERTOMER_REFUSAL,
        )
    normal = _unit(_cross(u, v), f"{label} : normale au plan N–NX–CA", NO_INVERTOMER_REFUSAL)
    sign = 1.0 if invertomer == INVERTOMER_POSITIVE else -1.0
    direction = _add(_add(_scale(u, a), _scale(v, b)), _scale(normal, sign * math.sqrt(square)))
    return _add(
        nx, _scale(_unit(direction, f"{label} : direction NX–CB", NO_INVERTOMER_REFUSAL), length)
    )


def oriented_volume(n: Vec, ca: Vec, nx: Vec, cb: Vec) -> float:
    """Volume orienté det(N−NX, CA−NX, CB−NX), dont le signe est l'invertomère."""
    return _dot(_cross(_sub(n, nx), _sub(ca, nx)), _sub(cb, nx))


def sp3_pair_directions(
    first: Vec, centre: Vec, second: Vec, angle: float, label: str
) -> tuple[Vec, Vec]:
    """Directions des deux H d'un CH₂, de part et d'autre du plan des deux voisins lourds."""
    u1 = _unit(_sub(first, centre), f"{label} : voisin amont", AZA_DIRECTION_REFUSAL)
    u2 = _unit(_sub(second, centre), f"{label} : voisin aval", AZA_DIRECTION_REFUSAL)
    bisector = _unit(
        _scale(_add(u1, u2), -1.0), f"{label} : bissectrice (angle plat)", AZA_DIRECTION_REFUSAL
    )
    normal = _unit(_cross(u1, u2), f"{label} : normale (atomes alignés)", AZA_DIRECTION_REFUSAL)
    half = math.radians(angle) / 2.0
    along, across = math.cos(half), math.sin(half)
    return (
        _add(_scale(bisector, along), _scale(normal, across)),
        _add(_scale(bisector, along), _scale(normal, -across)),
    )


def rotor_dihedrals(count: int, first: float) -> tuple[float, ...]:
    """Dièdres d'un groupe tournant : le premier déclaré, les autres par sa symétrie.

    Le décalage n'est pas un paramètre : c'est la symétrie du groupe (120° pour trois
    hydrogènes, 180° pour deux).
    """
    if count < 1:
        raise ConfigurationError("groupe tournant sans hydrogène")
    step = 360.0 / count
    return tuple(first + step * index for index in range(count))


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _scale(a: Vec, k: float) -> Vec:
    return (a[0] * k, a[1] * k, a[2] * k)


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _unit(a: Vec, what: str, refusal: str) -> Vec:
    """Direction unitaire, ou refus **nommé par ce que l'appelant calculait**.

    Revue n° 36 de M11B.1 : le motif `aza_invertomer_impossible` était posé sur **toutes** les
    directions dégénérées, y compris celles des hydrogènes du CH₂ et de la bissectrice de
    l'amide, qui ne disent rien de l'invertomère de l'azote. Un lecteur du catalogue des refus
    aurait classé une géométrie de CH₂ en refus d'invertomère.
    """
    norm = math.sqrt(_dot(a, a))
    if norm <= 0.0:
        raise BuildRefusedError(f"{what} : vecteur nul, direction non définie", refusal)
    return (a[0] / norm, a[1] / norm, a[2] / norm)


def aza_by_position(residues: Sequence[AzaResidue]) -> dict[int, AzaResidue]:
    """Index par position ; deux déclarations à la même position sont refusées."""
    out: dict[int, AzaResidue] = {}
    for residue in residues:
        if residue.position in out:
            raise ConfigurationError(
                f"position {residue.position} : deux résidus aza-β³ déclarés "
                f"({out[residue.position].code} et {residue.code})"
            )
        out[residue.position] = residue
    return out
