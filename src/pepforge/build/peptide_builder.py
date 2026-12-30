"""Constructeur 3D d'un peptide à partir de sa séquence protonée (module 5, M5.2.1 et M5.2.2).

Décisions de Firas (3 et 4 décembre 2026) :

- squelette : valeurs internes du tableau 18.3.2.3 (Engh et Huber, éd. 2012, p. 482) dans
  `backbone_geometry.yaml`, valeurs de jonction dans `structure_geometry.yaml` ; CA–C de la
  colonne Peptide partout (Q-M5.2.0-7) ; carbonyle (C–O et ses trois angles) dans la classe
  du résidu i+1, somme des angles vérifiée à 360,0° ;
- conformations : forme étendue (φ = ψ = ω = 180°, IUPAC 1970) ou hélice α (−62°, −41°,
  Barlow et Thornton 1988), nommée par l'appelant, jamais choisie par défaut ;
- chaînes latérales du CCD idéal, sans rotamère (Q-M5.2-2) ; ACE, NH2, NME et le
  carboxylate libre du CCD idéal (règles de construction, Q-M5.2.0-4 et Q-M5.2.0-8) ;
- hydrogènes placés par `HydrogenPlacer` (M5.1) selon la protonation du module 2.

Pro (M5.2.2, décisions Q1 à Q6 de Firas du 4 décembre 2026) : cycle fermé par la méthode de
Ho et al. 2005 au φ demandé, pucker UP ou DOWN déclaré par résidu (`proline_puckers`), jamais
déduit ; aucune solution : refus nommé « Pro : φ hors de la plage de fermeture du cycle ».

Refus nommés (`BuildRefusedError`), jamais une construction approchée : Pro sans fermeture
ou au pucker introuvable, Pro N-terminal libre (φ non défini), pont disulfure déclaré
(Q-M5.2.0-5), résidu sans
géométrie de squelette sourcée (HYP, MSE, N-méthylés, aza-β³), cyclisation, modification,
extrémité non chimique ou inconnue.

Méthode : chaque atome du squelette est placé par coordonnées internes (longueur, angle,
dièdre) à partir des trois atomes précédents ; aucune optimisation, aucun ajustement.
"""

from __future__ import annotations

import heapq
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from itertools import pairwise
from typing import NoReturn

from pepforge.build.aza import (
    AZA_LIMITATION,
    INVERTOMER_DEFINITION,
    TORSION_NAMES,
    AzaResidue,
    check_side_chain,
    place_side_chain_root,
)
from pepforge.build.hydrogens import HydrogenPlacement, HydrogenPlacer, ResidueSite
from pepforge.build.hydrogens import place_by_internal as _place
from pepforge.build.overlaps import OverlapJudge, steric_overlaps
from pepforge.build.rotamers import (
    CCD_IDEAL,
    DECLARED,
    NO_ROTAMER_REFUSAL,
    ROTAMER_LIMITATION,
    ROTATABLE_GROUPS_LIMITATION,
    RotamerChoice,
    RotamerPolicy,
    SideChainRotor,
    declared_choices,
)
from pepforge.core.peptide import LinkKind, Peptide
from pepforge.core.protonation import ProtonationResult
from pepforge.core.structure import Atom, Structure
from pepforge.exceptions import (
    BuildRefusedError,
    ConfigurationError,
    PepForgeError,
    ReferenceDataError,
    StructureError,
)
from pepforge.report.journal import Journal
from pepforge.residues.aza_geometry import AzaGeometry, aza_geometry
from pepforge.residues.backbone import (
    BACKBONE_GEOMETRY,
    PUCKERS,
    BackboneGeometry,
    BuildValue,
    Conformation,
    ProlineRing,
    load_backbone_geometry,
)
from pepforge.residues.hydrogens import (
    ACETYL,
    AMIDE,
    CAP_COMPONENTS,
    FREE_ACID,
    FREE_AMINE,
    N_METHYLAMIDE,
    CcdGeometry,
    IdealComponent,
    load_ccd_geometry,
    residue_roles,
)
from pepforge.residues.rotamers import RotamerLibrary, load_rotamer_library
from pepforge.residues.structure_components import CovalentCriteria, load_covalent_criteria

Vec = tuple[float, float, float]

BACKBONE_ATOMS = frozenset({"N", "NX", "CA", "C", "O", "OXT"})
"""Atomes placés par les règles du squelette ; les autres atomes lourds viennent du CCD.

NX, l'azote substitué d'un résidu aza-β³, y figure depuis l'étape 11B : le squelette d'un tel
résidu a quatre atomes, et son NX est placé par les règles, comme N, CA et C.
"""

AZA_BONDED_PAIR = ("C", "NX")
"""C(k)–NX(k+1) quand k+1 est un résidu aza : deux liaisons à travers N (C–N–NX), distance
imposée par la construction elle-même ; non évaluée par la garde, comme C(k)–Cδ(k+1) avant une
proline."""

NAMED_REFUSALS: tuple[str, ...] = (
    "cyclic_not_built",
    "disulfide_not_built",
    "link_not_built",
    "modification_not_built",
    "terminus_not_built",
    "no_backbone_reference",
    "covalent_contact_possible",
    "no_rotamer_without_overlap",
    "proline_ring_no_closure",
    "proline_pucker_mismatch",
    "proline_n_terminal_no_phi",
    "multiple_substitutions_not_built",
    "substitution_at_terminal_position",
    "aza_side_chain_not_built",
    "aza_invertomer_impossible",
    "aza_direction_undefined",
)
"""Tous les motifs de refus que `BuildRefusedError` peut porter, déclarés en un seul endroit.

Les onze premiers existaient avant l'étape 11B ; les cinq derniers sont les siens. Un test
relit le code source et refuse un `BuildRefusedError` dont le motif n'est pas dans cette liste :
un refus ajouté sans être déclaré ici ne passerait pas, et c'est ce qui garantit que « aucun
défaut n'est arrêté par une exception Python non nommée » reste vrai.

Les refus nommés de 11B qui ne sont **pas** des `BuildRefusedError` n'y sont pas, parce qu'ils
portent un autre type : deux `ReferenceDataError` (longueur N–H d'amine non sourcée, composant
absent du CCD alors que ses hydrogènes ont été établis) et les `ConfigurationError` de la
déclaration (torsions absentes ou mal formées, invertomère absent ou déclaré sans chaîne
latérale, étiquette invalide, substitution orpheline).
"""

TERMINAL_SUBSTITUTION_REFUSAL = "substitution_at_terminal_position"
"""Substitution en première ou dernière position : l'extrémité du peptide y est portée par le
résidu lui-même, et aucun patch terminal aza n'est dérivé avant l'étape 11C."""

MULTIPLE_SUBSTITUTION_REFUSAL = "multiple_substitutions_not_built"
"""Plus d'une substitution dans un même peptide : l'étape 11B en construit une seule."""

PROLINE = "PRO"
CHI5_ATOMS = "CD-N-CA-CB"
"""Ordre des atomes de χ5 (Ho et al. 2005, fig. 1A) : χ5 = φ + 60° pour un azote plan."""
PROLINE_REFUSAL = "Pro : φ hors de la plage de fermeture du cycle"
"""Libellé du refus de Pro sans fermeture (Q4 de M5.2.2, Firas, 4 décembre 2026, 9 h 28 UTC) :
fondé sur l'absence de solution seule, jamais sur une borne lue sur une figure ; φ n'est
jamais remplacé."""
DEDUCED_CA_C_O_OPEN_POINT = "point ouvert : valeur déduite de la planéité, aucune borne sourcée"
"""Revue de Firas de M5.2.2 (4 décembre 2026, 13 h 15 UTC) : aucune borne n'est posée sur
CA–C–O déduit ; l'écart à la colonne est rapporté en degrés et en σ."""

PROLINE_HELIX_LIMITATION = (
    "résidu qui précède Pro en hélice : région α évitée dans les protéines (MacArthur et "
    "Thornton 1991, J. Mol. Biol. 218, 397-412, p. 401, fig. 5), construite quand même ; la "
    "garde de contact s'applique et structure.clashes_intrachain juge le conflit Cδ de Pro – "
    "N amide du résidu qui précède (M5.3)"
)
RING_HYDROGENS_LIMITATION = (
    "H du cycle de Pro placés par la direction du CCD idéal transportée (M5.1) : angles "
    "H–C–X non réajustés au pucker construit"
)

CONTACT_REFUSAL = (
    "contact covalent possible entre résidus (règle provisoire : rayons lus (Cordero 2008, "
    "tableau 2, p. 2835), tolérance d'Open Babel (O'Boyle 2011))"
)
"""Libellé arrêté par Firas (Q-M5R.0-6, 8 décembre 2026) ; avant 5R : « règle de construction
provisoire, borne à sourcer » (`CONTACT_REFUSAL_BEFORE_5R`)."""
CONTACT_REFUSAL_BEFORE_5R = (
    "contact covalent possible entre résidus (règle de construction provisoire, borne à sourcer)"
)
"""Libellé de la garde de contact (Firas, 4 décembre 2026, 8 h 18 UTC) : garde provisoire,
appliquée à toutes les conformations ; jamais un jugement de chevauchement, qui appartient à
`structure.clashes_intrachain` (M5.3). Gardée comme pré-filtre de construction (décision de
Firas Q-M5.3-6) : chaque refus rapporte les chevauchements que ce contrôle aurait trouvés
sur le peptide construit sans la garde."""


GUARD_RULE_WORDING = (
    "règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), tolérance d'Open Babel "
    "(O'Boyle 2011)"
)
"""Formule de Firas (Q-M5R.0-6) ; avant 5R : « règle de construction provisoire, borne à
sourcer » (`GUARD_RULE_WORDING_BEFORE_5R`)."""
GUARD_RULE_WORDING_BEFORE_5R = "règle de construction provisoire, borne à sourcer"


def contact_guard_bound(criteria: CovalentCriteria) -> str:
    """Borne de la garde de contact et sa provenance, lues dans `covalent_geometry.yaml`."""
    return (
        f"d ≤ r1 + r2 + {criteria.tolerance} Å (covalent_geometry.yaml) ; rayons : "
        f"{' '.join(criteria.radii_source.split()[:12])}… ; tolérance : "
        f"{' '.join(criteria.tolerance_source.split()[:12])}… ; {GUARD_RULE_WORDING}, jamais un "
        "jugement de chevauchement"
    )


CONFORMATION_METADATA = "builder_conformation"
"""Clé de `Structure.metadata` : conformation demandée au constructeur."""

N_TERMINI = frozenset({FREE_AMINE, ACETYL})
C_TERMINI = frozenset({FREE_ACID, AMIDE, N_METHYLAMIDE})

SIDE_CHAIN_LIMITATION = (
    "chaînes latérales du CCD idéal, sans bibliothèque de rotamères (Q-M5.2-2) : cause des "
    "contacts courts (refus covalent_contact_possible en forme étendue) ; les chevauchements "
    "sont jugés par structure.clashes_intrachain (M5.3), jamais ajustés ; renvoyés à l'étape 5R"
)
HYDROGEN_GUARD_LIMITATION = (
    "garde de contact étendue aux H après leur pose, entre résidus seulement (Q-M5R-5) ; "
    "règle provisoire : rayons lus (Cordero 2008, tableau 2, p. 2835), tolérance d'Open Babel "
    "(O'Boyle 2011) (Q-M5R.0-6)"
)
CHAIN_BACKBONE_NAMES = frozenset(
    {
        "N",
        "CA",
        "C",
        "O",
        "OXT",
        "H",
        "H1",
        "H2",
        "H3",
        "HA",
        "HA1",
        "HA2",
        "HA3",
        "HXT",
        # `NX` et `HA1` : squelette d'un résidu aza-β³ (étape 11B, exigence du plan § 11B).
        # Sans eux, l'omission ne se voit pas aujourd'hui — un résidu aza n'ayant aucune entrée
        # de bibliothèque de rotamères, `_rule` le range entier dans le contexte fixe — mais
        # elle deviendrait vivante dès qu'un template aza en aurait une (revue n° 35 de M11B.1).
        "NX",
    }
)
"""Atomes de squelette et d'extrémité d'un acide aminé : ceux des résidus suivants sont jugés
pendant le choix d'un rotamère (Q-M5R.0-3) ; s'y ajoutent, dans `_rule`, tous les atomes des
résidus suivants sans rotamère (Q-M5R.1-1) et le CB des résidus suivants à rotamère
(arbitrage du 8 décembre 2026)."""

FREE_ACID_LIMITATION = (
    "C-terminal libre : géométrie lourde du CCD idéal (C, O, OXT), celle de l'acide neutre, "
    "y compris pour COO− (Q-M5.2.0-8) ; C–OXT n'est pas jugé"
)


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a: Vec, where: str = "structure construite") -> Vec:
    length = math.sqrt(_dot(a, a))
    if length < 1e-9:
        raise StructureError(f"{where} : géométrie dégénérée (vecteur nul)")
    return (a[0] / length, a[1] / length, a[2] / length)


def _frame(origin: Vec, a: Vec, b: Vec, where: str) -> tuple[Vec, Vec, Vec]:
    """Repère orthonormé : e1 vers a, e2 dans le plan (origin, a, b), e3 = e1 × e2.

    `where` nomme le repère (CCD idéal ou structure construite) dans une erreur.
    """
    e1 = _unit(_sub(a, origin), where)
    v = _sub(b, origin)
    e2 = _unit(_sub(v, tuple(_dot(v, e1) * x for x in e1)), where)  # type: ignore[arg-type]
    return e1, e2, _cross(e1, e2)


def _distance(a: Vec, b: Vec) -> float:
    d = _sub(a, b)
    return math.sqrt(_dot(d, d))


def _angle(a: Vec, b: Vec, c: Vec) -> float:
    u, v = _unit(_sub(a, b)), _unit(_sub(c, b))
    return math.degrees(math.acos(max(-1.0, min(1.0, _dot(u, v)))))


def _dihedral(a: Vec, b: Vec, c: Vec, d: Vec) -> float:
    b0, b1, b2 = _sub(a, b), _unit(_sub(c, b)), _sub(d, c)
    v = _sub(b0, tuple(_dot(b0, b1) * x for x in b1))  # type: ignore[arg-type]
    w = _sub(b2, tuple(_dot(b2, b1) * x for x in b1))  # type: ignore[arg-type]
    return math.degrees(math.atan2(_dot(_cross(b1, v), w), _dot(v, w)))


@dataclass(frozen=True)
class BuiltPeptide:
    """Résultat d'une construction : structure hydrogénée, sites, compte rendu."""

    structure: Structure
    sites: tuple[ResidueSite, ...]
    placement: HydrogenPlacement
    conformation: Conformation
    deviations: tuple[str, ...]
    """Écarts rapportés entre une valeur de construction et une autre colonne (CA–C de Gly)."""

    limitations: tuple[str, ...]
    protonation: ProtonationResult
    """Protonation d'où viennent les hydrogènes. `structure.peptide` est le peptide reçu, dont
    les états peuvent être `None` (non fixés) : les états effectivement construits sont ceux
    de `protonation.peptide`."""


@dataclass(frozen=True)
class RingReport:
    """Cycle de Pro construit : pucker déclaré, dièdres χ1 à χ5 et angles mesurés (degrés),
    `n_ca` mesuré (Å) ; l'ordre des atomes de χ5 est `CHI5_ATOMS`."""

    label: str
    number: int
    pucker: str
    measures: Mapping[str, float]

    def as_dict(self) -> dict[str, object]:
        return {
            "residue": self.label,
            "pucker": self.pucker,
            "chi5_atoms": CHI5_ATOMS,
            **self.measures,
        }


@dataclass(frozen=True)
class _Unit:
    """Résidu ou groupe terminal à construire : étiquette, composant, numéro, classe."""

    comp_id: str
    number: int
    cap: bool
    class_name: str | None
    aza: AzaResidue | None = None
    """Résidu aza-β³ déclaré à cette position ; `None` pour un acide aminé α ordinaire.

    Un résidu aza n'a pas de classe d'Engh et Huber (`class_name` reste `None`) : sa géométrie
    vient d'`aza_geometry.yaml`, et le constructeur branche explicitement sur ce champ plutôt
    que de router une fausse classe.
    """


def _labels(peptide: Peptide) -> list[str]:
    """Étiquettes des unités à construire (groupes terminaux compris), pour les messages."""
    labels = [f"{residue.code}{n}" for n, residue in enumerate(peptide.residues, start=1)]
    if peptide.n_terminus.key in CAP_COMPONENTS:
        labels.insert(0, f"{CAP_COMPONENTS[peptide.n_terminus.key]}0")
    if peptide.c_terminus.key in CAP_COMPONENTS:
        labels.append(f"{CAP_COMPONENTS[peptide.c_terminus.key]}{len(peptide) + 1}")
    return labels


def _require_aza_geometry(geometry: AzaGeometry | None, residue: AzaResidue) -> AzaGeometry:
    """La géométrie aza est chargée dès qu'une substitution est déclarée ; sinon, erreur nommée.

    Un peptide tout standard ne lit pas `aza_geometry.yaml` : le paramètre vaut alors `None`, et
    aucun des chemins qui l'emploient n'est atteint.
    """
    if geometry is None:  # pragma: no cover - chargée dès qu'un résidu aza est déclaré
        raise ConfigurationError(
            f"{residue.label} : géométrie aza non chargée alors qu'une substitution est "
            "déclarée ; aucune coordonnée n'est devinée"
        )
    return geometry


def check_buildable(
    peptide: Peptide,
    geometry: BackboneGeometry,
    ccd: CcdGeometry,
    aza_residues: Mapping[int, AzaResidue] | None = None,
) -> None:
    """Refus nommés, avant tout calcul : rien n'est construit de façon approchée.

    `aza_residues` donne les résidus aza-β³ déclarés par position (étape 11B) ; vide ou absent,
    le peptide est tout standard. Les deux contrôles qui lisent une référence — classe de
    squelette et présence au CCD — ne s'appliquent pas à une position substituée, dont la
    chimie vient du template et la géométrie d'`aza_geometry.yaml` ; ils sont remplacés, pour
    elle, par des contrôles qui lui sont propres.
    """
    if peptide.is_cyclic:
        raise BuildRefusedError(
            "cyclisation tête-queue : construction non prise en charge", "cyclic_not_built"
        )
    for link in peptide.links:
        if link.kind is LinkKind.DISULFIDE:
            raise BuildRefusedError(
                f"pont disulfure déclaré ({link.first}–{link.second}) : aucun pont n'est "
                "construit (Q-M5.2.0-5) ; le peptide sans pont peut l'être",
                "disulfide_not_built",
            )
        raise BuildRefusedError(
            f"liaison {link.kind.value} déclarée ({link.first}–{link.second}) : construction "
            "non prise en charge",
            "link_not_built",
        )
    if peptide.modifications:
        keys = ", ".join(f"{m.key}@{m.position}" for m in peptide.modifications)
        raise BuildRefusedError(
            f"modification(s) déclarée(s) ({keys}) : construction non prise en charge",
            "modification_not_built",
        )
    for side, terminus, allowed in (
        ("N", peptide.n_terminus, N_TERMINI),
        ("C", peptide.c_terminus, C_TERMINI),
    ):
        if not terminus.chemical or terminus.key not in allowed:
            raise BuildRefusedError(
                f"extrémité {side} {terminus.key!r} : aucune géométrie de construction "
                "(extrémité non chimique ou inconnue)",
                "terminus_not_built",
            )
    declared = dict(aza_residues or {})
    if len(declared) > 1:
        labels = ", ".join(f"{a.code}{p}" for p, a in sorted(declared.items()))
        raise BuildRefusedError(
            f"{len(declared)} substitutions aza-β³ déclarées ({labels}) : l'étape 11B en "
            "construit une seule par peptide",
            MULTIPLE_SUBSTITUTION_REFUSAL,
        )
    for position, aza in sorted(declared.items()):
        if position in (1, len(peptide.residues)):
            raise BuildRefusedError(
                f"substitution aza-β³ déclarée en position {position} "
                f"({aza.code}) : l'étape 11B ne substitue ni la première ni la dernière "
                "position, dont le résidu porte l'extrémité du peptide ; aucun patch terminal "
                "aza n'est dérivé avant l'étape 11C",
                TERMINAL_SUBSTITUTION_REFUSAL,
            )
        if not 1 <= position <= len(peptide.residues):
            # Garde nommée : `substitute_aza_residues` la tient en voie séquence, mais le
            # constructeur est l'API documentée et un index Python nu donnerait soit un
            # `IndexError` sans nom, soit — pour une position négative — un résidu lu depuis la
            # fin et un message faux (revue de code n° 34 de M11B.1).
            raise ConfigurationError(
                f"substitution aza-β³ déclarée en position {position}, hors du peptide "
                f"({len(peptide.residues)} résidu(s)) ; la position est celle du résidu remplacé"
            )
        found = peptide.residues[position - 1].code
        if found != aza.code:
            raise ConfigurationError(
                f"substitution aza-β³ : le résidu en position {position} est {found}, et le "
                f"template déclaré est {aza.code} ; le peptide doit porter le résidu substitué"
            )
        check_side_chain(aza)
        _check_aza_hydrogen_sources(aza)
    for position, residue in enumerate(peptide.residues, start=1):
        if position in declared:
            continue
        if residue.code == PROLINE and position == 1 and peptide.n_terminus.key == FREE_AMINE:
            raise BuildRefusedError(
                f"Pro N-terminal libre : {residue.code}{position} non construit, φ n'est pas "
                "défini sans C(i−1) et la fermeture de Ho et al. 2005 en dépend",
                "proline_n_terminal_no_phi",
            )
        if geometry.residue_class(residue.code) is None:
            raise BuildRefusedError(
                f"{residue.code}{position} : géométrie de squelette sans source (composant non "
                "standard : aucune référence publiée lue)",
                "no_backbone_reference",
            )
        if ccd.get(residue.code) is None:
            raise ReferenceDataError(
                f"{residue.code}{position} : composant absent du CCD versionné"
            )


def _check_aza_hydrogen_sources(aza: AzaResidue) -> None:
    """Refuse un template aza dont un hydrogène n'a pas de longueur X–H sourcée.

    `hydrogens.yaml` ne porte que deux classes d'azote : `nitrogen` (1,02 Å, NH **plan**, dont
    l'exemple est l'hydrogène d'amide du squelette) et `nitrogen_ammonium` (1,04 Å, NH3
    **tétraédrique**). L'azote substitué NX d'un résidu aza est une amine secondaire
    **pyramidale** : ni l'une ni l'autre ne le décrit. Un hydrogène porté par un azote autre que
    l'azote d'amide du squelette est donc refusé par une erreur nommée, jamais replacé sur
    1,02 Å par défaut (décision de Firas du 29 décembre 2026).
    """
    template = aza.template
    for parent, names in sorted(aza.hydrogens_by_parent().items()):
        if template.atom(parent).element != "N" or parent == "N":
            continue
        raise ReferenceDataError(
            f"{aza.label} : {', '.join(names)} porté(s) par l'azote {parent}, dont la longueur "
            "X–H n'est pas sourcée — hydrogens.yaml ne décrit qu'un NH plan (1,02 Å, hydrogène "
            "d'amide) et un NH3 tétraédrique (1,04 Å), et NX est une amine secondaire "
            "pyramidale. Aucun repli sur 1,02 Å : le résidu n'est pas construit tant qu'une "
            "longueur N–H d'amine n'est pas lue ou mesurée (étape 11D)"
        )


JUNCTION_BONDED_PAIRS = frozenset({("C", "N"), ("O", "N"), ("CA", "N"), ("CH3", "N"), ("C", "CA")})
"""Paires (résidu k, résidu k+1) liées par une ou deux liaisons à travers la jonction : C–N,
puis O–N, CA–N, CH3–N (ACE) et C–CA. Leur distance est imposée par les valeurs de
construction elles-mêmes ; elles ne sont pas évaluées par la garde. C(k)–C(k+1) n'en fait
partie que si k+1 est NME (son atome C est le méthyle, lié à N) : entre deux résidus, c'est
une paire 1-4, évaluée."""

NME_BONDED_PAIR = ("C", "C")

PROLINE_BONDED_PAIR = ("C", "CD")
"""C(k)–Cδ(k+1) quand k+1 est Pro (M5.2.2) : deux liaisons à travers N (C–N–Cδ), distance
imposée par la construction du cycle ; non évaluée par la garde, comme les paires ci-dessus."""

ORIENTATION_POINTS: tuple[Vec, Vec] = ((-1.0, 1.0, 0.0), (0.0, 1.0, 0.0))
ORIENTATION_DIHEDRAL = 180.0
"""Points et dièdre fictifs du premier placement : ils n'orientent que la molécule entière
(aucune valeur interne n'en dépend) et ne sont pas des paramètres de construction."""


@dataclass(frozen=True)
class ContactPair:
    """Paire d'atomes lourds de résidus différents évaluée par la garde de contact."""

    label: str
    distance: float
    bound: float

    def describe(self) -> str:
        return f"{self.label} à {self.distance:.2f} Å (borne {self.bound:.2f} Å)"


def contact_pairs(
    atoms: Sequence[Atom],
    junctions: frozenset[tuple[int, int]],
    criteria: CovalentCriteria,
    closest: int | None = None,
    aza_numbers: frozenset[int] = frozenset(),
) -> list[ContactPair]:
    """Toutes les paires évaluées par la garde, de la plus proche de sa borne à la plus loin.

    Paires d'atomes lourds de résidus différents, celles de `JUNCTION_BONDED_PAIRS` entre
    les numéros de `junctions` exceptées ; borne `r1 + r2 + tolerance` de
    `covalent_geometry.yaml` (même distance que l'étape C). Règle de construction
    provisoire (Q-M5R.0-6) : jamais un jugement de chevauchement. Un métal ne peut pas
    figurer dans un peptide construit (vingt standards, ACE, NH2, NME) : `ReferenceDataError`.

    Avec `closest`, seules les paires à la borne ou en deçà et les `closest` plus proches de
    leur borne sont rendues (étiquettes construites pour elles seules) ; sans, toutes.

    `aza_numbers` porte les **positions** des résidus aza-β³ déclarés, et c'est à elles seules
    que la paire C(i−1)–NX est exemptée comme paire 1-3 de jonction. Elles sont passées plutôt
    que lues sur le nom du résidu : un résidu futur qui réutiliserait le nom d'atome `NX` serait
    sinon exempté de la garde sans que rien ne le signale (revue de code n° 34 de M11B.1), et
    `build` ne peut pas lire la liste des templates, qui est dans `io`.
    """
    heavy = [a for a in atoms if a.element != "H"]
    found: list[tuple[float, float, float, Atom, Atom]] = []
    for i, first in enumerate(heavy):
        for second in heavy[i + 1 :]:
            if first.residue_number == second.residue_number:
                continue
            low, high = sorted((first, second), key=lambda a: a.residue_number)
            if (low.residue_number, high.residue_number) in junctions and (
                (low.name, high.name) in JUNCTION_BONDED_PAIRS
                or ((low.name, high.name) == NME_BONDED_PAIR and high.residue_name == "NME")
                or ((low.name, high.name) == PROLINE_BONDED_PAIR and high.residue_name == PROLINE)
                or ((low.name, high.name) == AZA_BONDED_PAIR and high.residue_number in aza_numbers)
            ):
                continue
            if criteria.is_metal(first.element) or criteria.is_metal(second.element):
                raise ReferenceDataError(
                    f"{low.residue_name}{low.residue_number} ou {high.residue_name}"
                    f"{high.residue_number} : métal dans un peptide construit"
                )
            distance = _distance((first.x, first.y, first.z), (second.x, second.y, second.z))
            bound = criteria.max_distance(first.element, second.element)
            found.append((distance - bound, distance, bound, low, high))
    within = [item for item in found if item[0] <= 0.0]
    chosen = (
        within
        if closest is None
        else [*within, *heapq.nsmallest(closest, found, key=lambda item: item[0])]
    )
    pairs = {
        f"{lo.chain_id}:{lo.residue_name}{lo.residue_number}:{lo.name}–"
        f"{hi.chain_id}:{hi.residue_name}{hi.residue_number}:{hi.name}": (distance, bound)
        for _, distance, bound, lo, hi in (found if closest is None else chosen)
    }
    return sorted(
        (ContactPair(label, d, b) for label, (d, b) in pairs.items()),
        key=lambda pair: (pair.distance - pair.bound, pair.label),
    )


def covalent_contacts(
    atoms: Sequence[Atom], junctions: frozenset[tuple[int, int]], criteria: CovalentCriteria
) -> list[str]:
    """Paires à la borne ou en deçà (`d ≤ borne`) : chacune fait refuser la construction."""
    return [
        f"{pair.label} à {pair.distance:.2f} Å ≤ {pair.bound:.2f} Å"
        for pair in contact_pairs(atoms, junctions, criteria)
        if pair.distance <= pair.bound
    ]


def hydrogen_contact_pairs(
    atoms: Sequence[Atom],
    positions: Sequence[Vec],
    pairs: Sequence[tuple[int, int]],
    judge: OverlapJudge,
    criteria: CovalentCriteria,
    excluded_bonds: int,
) -> list[ContactPair]:
    """Paires de `pairs` sous la borne de la garde, entre résidus, à plus de `excluded_bonds`
    liaisons (`rules.hydrogen_guard_excluded_bonds` de `backbone_geometry.yaml`, règle de
    construction sans source, Q-M5R.1-2).

    Même borne que la garde des atomes lourds (r1 + r2 + tolérance, `covalent_geometry.yaml`) ;
    la séparation vient de la topologie des noms (`OverlapJudge`), jamais des distances : une
    paire à une ou deux liaisons à travers la jonction (H(i+1)–C(i), C(i)–N(i+1)...) a sa
    distance imposée par la construction et n'est pas évaluée. Règle provisoire (Q-M5R.0-6).
    """
    found: list[ContactPair] = []
    near: dict[int, dict[int, int]] = {}
    for i, j in pairs:
        first, second = atoms[i], atoms[j]
        if first.residue_number == second.residue_number:
            continue
        if criteria.is_metal(first.element) or criteria.is_metal(second.element):
            raise ReferenceDataError(
                f"{first.residue_name}{first.residue_number} ou {second.residue_name}"
                f"{second.residue_number} : métal dans un peptide construit"
            )
        distance = math.dist(positions[i], positions[j])
        bound = criteria.max_distance(first.element, second.element)
        if distance > bound:
            continue
        if i not in near:
            near[i] = judge.separation(i, excluded_bonds)
        if j in near[i]:
            continue
        low, high = sorted((first, second), key=lambda a: a.residue_number)
        found.append(
            ContactPair(
                f"{low.chain_id}:{low.residue_name}{low.residue_number}:{low.name}–"
                f"{high.chain_id}:{high.residue_name}{high.residue_number}:{high.name}",
                distance,
                bound,
            )
        )
    found.sort(key=lambda pair: (pair.distance - pair.bound, pair.label))
    return found


def _states(peptide: Peptide) -> list[str | None]:
    """États de protonation des résidus puis des deux extrémités (`None` : non fixé)."""
    return [
        *(r.protonation for r in peptide.residues),
        peptide.n_terminus.protonation,
        peptide.c_terminus.protonation,
    ]


def _ideal(comp: IdealComponent, name: str) -> Vec:
    atom = comp.atoms.get(name)
    if atom is None:
        raise ReferenceDataError(f"{comp.comp_id} : atome {name} absent du CCD versionné")
    return atom.ideal


@dataclass
class PeptideBuilder:
    """`StructureBuilder` : peptide protoné → structure 3D hydrogénée, sans optimisation.

    `conformation` est une clé de `backbone_geometry.yaml` (`extended`, `alpha_helix`),
    obligatoire : aucune conformation n'est choisie par défaut. `protonation` est celle du
    module 2 pour ce peptide ; le peptide reçu par `build` doit être le même.
    `proline_puckers` déclare le pucker de chaque Pro (`{"PRO2": "UP"}`).
    `rotamers` est la politique des chaînes latérales (étape 5R), argument nommé obligatoire,
    sans défaut : `RotamerPolicy.declared_rotamers(...)`, `.rule()` ou `.ccd_ideal()`.
    """

    conformation: str
    protonation: ProtonationResult
    proline_puckers: Mapping[str, str] | None = None
    """Pucker de chaque Pro, par étiquette `PRO<position>` (`UP` ou `DOWN`) : obligatoire pour
    chaque Pro, jamais choisi par défaut (M5.2.2)."""

    geometry: BackboneGeometry | None = None
    ccd: CcdGeometry | None = None
    covalent: CovalentCriteria | None = None
    chain_id: str = "A"
    name: str = "build.peptide"
    rotamers: RotamerPolicy = field(kw_only=True)
    """Politique de rotamères (Q-M5R-4, Q-M5R.0-2) : obligatoire, aucune par défaut."""

    rotamer_library: RotamerLibrary | None = field(default=None, kw_only=True)
    """Bibliothèque injectée (tests) ; par défaut, Top8000 versionnée, SHA-256 vérifiés."""

    aza_residues: Mapping[int, AzaResidue] = field(default_factory=dict, kw_only=True)
    """Résidus aza-β³ substitués, par position (étape 11B). Vide : peptide tout standard.

    Le template vient de l'appelant (`io.aza_templates`), `build` ne pouvant pas importer `io`
    où RDKit est confiné. Les torsions et l'invertomère sont déclarés par l'utilisateur dans
    `BuildSpec`, sans défaut.
    """

    aza_geometry_data: AzaGeometry | None = field(default=None, kw_only=True)
    """Géométrie aza injectée (tests) ; par défaut, `aza_geometry.yaml` versionné."""

    def build(self, peptide: Peptide, journal: Journal) -> Structure:
        return self.construct(peptide, journal).structure

    def construct(self, peptide: Peptide, journal: Journal) -> BuiltPeptide:
        try:
            return self._construct(peptide, journal)
        except PepForgeError as error:
            journal.record(
                "build_refused",
                "peptide non construit",
                error=str(error),
                error_type=type(error).__name__,
                refusal=getattr(error, "refusal", ""),
                overlaps_without_guard=list(getattr(error, "overlaps", ())),
                overlaps_computed=getattr(error, "overlaps_computed", False),
                overlaps_error=getattr(error, "overlaps_error", None),
            )
            raise

    def _construct(self, peptide: Peptide, journal: Journal) -> BuiltPeptide:
        geometry = self.geometry or load_backbone_geometry()
        ccd = self.ccd or load_ccd_geometry()
        origin = BACKBONE_GEOMETRY if self.geometry is None else "géométrie fournie au constructeur"
        if not geometry.conformations:
            raise ReferenceDataError(f"{origin} : aucune conformation définie")
        conformation = geometry.conformations.get(self.conformation)
        if conformation is None:
            # Garde explicite (D26, Firas, 4 décembre 2026, 8 h 40 UTC) : jamais de KeyError.
            # La conformation vaut pour toute la chaîne : aucun résidu n'est construit.
            raise ConfigurationError(
                f"conformation {self.conformation!r} inconnue : clé "
                f"conformations.{self.conformation} absente de {origin} ; résidus concernés, "
                f"aucun construit : {', '.join(_labels(peptide))} ; à nommer parmi "
                + ", ".join(sorted(geometry.conformations))
            )
        protonated = self.protonation.peptide
        same = (
            [r.code for r in protonated.residues] == [r.code for r in peptide.residues]
            and protonated.n_terminus.key == peptide.n_terminus.key
            and protonated.c_terminus.key == peptide.c_terminus.key
            and protonated.links == peptide.links
            and protonated.modifications == peptide.modifications
            and all(
                received in (None, state)
                for received, state in zip(_states(peptide), _states(protonated), strict=True)
            )
        )
        if not same:
            raise ConfigurationError(
                "construction : la protonation ne porte pas sur le peptide reçu (résidus, "
                "extrémités, liaisons, modifications ou états de protonation déjà fixés "
                "différents)"
            )
        # Géométrie aza chargée dès qu'une substitution est déclarée, jamais sinon : un peptide
        # tout standard ne lit pas ce fichier.
        aza = self.aza_geometry_data or (aza_geometry() if self.aza_residues else None)
        check_buildable(peptide, geometry, ccd, self.aza_residues)
        puckers = self._puckers(peptide)
        units = self._units(peptide, geometry)
        reported: list[dict[str, object]] = []
        positions, deviations = self._backbone(
            units, peptide, geometry, ccd, conformation, reported, aza
        )
        rings = self._rings(units, positions, puckers, geometry, conformation, deviations, reported)
        atoms = self._atoms(units, positions, ccd, aza)
        criteria = self.covalent or load_covalent_criteria()
        policy = self._policy()
        excluded = geometry.hydrogen_guard_excluded_bonds
        choices, atoms = self._apply_rotamers(policy, peptide, units, atoms, criteria, excluded)
        pairs = contact_pairs(
            atoms,
            frozenset(pairwise(u.number for u in units)),
            criteria,
            closest=3,
            aza_numbers=frozenset(self.aza_residues),
        )
        contacts = [p for p in pairs if p.distance <= p.bound]
        structure = Structure(
            atoms=atoms,
            peptide=peptide,
            source=f"{self.name}:{conformation.key}",
            metadata={CONFORMATION_METADATA: conformation.key},
        )
        if contacts:
            self._refuse_contacts(contacts, criteria, conformation, structure, units, journal)
        limitations = (
            [SIDE_CHAIN_LIMITATION]
            if policy.kind == CCD_IDEAL
            else [ROTAMER_LIMITATION, ROTATABLE_GROUPS_LIMITATION]
        )
        if peptide.c_terminus.key == FREE_ACID:
            limitations.append(FREE_ACID_LIMITATION)
        if self.aza_residues:
            limitations.append(AZA_LIMITATION)
        if rings:
            limitations.append(geometry.proline_ring.figure_2a_limitation)
            if any(r.pucker == "DOWN" for r in rings):
                data = geometry.proline_ring
                limitations.append(
                    "Pro DOWN construit avec les angles fixés UP de Ho et al. 2005 (Q2) : "
                    + " ; ".join(
                        f"{name} {data.fixed_angles[name].value} au lieu de "
                        f"{data.down_angles[name].value} (DOWN), écart "
                        f"{data.fixed_angles[name].value - data.down_angles[name].value:+.1f}°"
                        for name in data.fixed_angles
                    )
                )
            # MacArthur et Thornton 1991 portent sur le résidu qui précède Pro : sans objet
            # quand seul le groupe ACE la précède.
            if conformation.phi < 0 and any(
                u.comp_id == PROLINE and not u.cap and not prev.cap for prev, u in pairwise(units)
            ):
                limitations.append(PROLINE_HELIX_LIMITATION)
        sites = self._sites(units)
        # Les hydrogènes sont journalisés à part, puis recopiés après `build_peptide` : un
        # échec du placement ne laisse jamais une entrée « construit » sans « refusé ».
        hydrogen_journal = Journal()
        placement = HydrogenPlacer(sites, aza_geometry_data=aza).place(structure, hydrogen_journal)
        self._hydrogen_guard(
            placement.structure,
            sites,
            criteria,
            conformation,
            journal,
            excluded,
            geometry.hydrogen_guard_excluded_bonds_source,
        )
        for built_ring in rings:
            limitations.append(self._ring_hydrogens(placement.structure, built_ring.number, ccd))
        journal.record(
            "build_peptide",
            "squelette par coordonnées internes, sans optimisation (M5.2.1 ; Pro : M5.2.2)",
            conformation=conformation.key,
            phi=conformation.phi,
            psi=conformation.psi,
            omega=conformation.omega,
            conformation_source=conformation.source,
            table_source=geometry.table_source,
            edition_concordance=geometry.edition_concordance,
            rules={k: v for k, v in geometry.rules.items()},
            heavy_atoms=len(atoms),
            deviations=list(deviations),
            reported_deviations=reported,
            limitations=list(limitations),
            contact_guard=contact_guard_bound(criteria),
            contact_guard_rule=geometry.rules["contact_guard_source"],
            closest_contacts=[p.describe() for p in pairs[:3]],
            proline_rings=[r.as_dict() for r in rings],
            proline_ring_source=geometry.proline_ring.source if rings else "",
            rotamer_policy=policy.describe(),
            rotamers=[choice.as_dict() for choice in choices],
            hydrogen_guard=HYDROGEN_GUARD_LIMITATION,
            hydrogen_guard_excluded_bonds=excluded,
            hydrogen_guard_excluded_bonds_source=geometry.hydrogen_guard_excluded_bonds_source,
        )
        if self.aza_residues:
            self._record_aza(journal, aza)
        journal.entries.extend(hydrogen_journal.entries)
        return BuiltPeptide(
            placement.structure,
            sites,
            placement,
            conformation,
            tuple(deviations),
            tuple(limitations),
            self.protonation,
        )

    def _policy(self) -> RotamerPolicy:
        if not isinstance(self.rotamers, RotamerPolicy):
            raise ConfigurationError(
                "construction : politique de rotamères absente ou invalide "
                f"({type(self.rotamers).__name__}) ; à nommer : RotamerPolicy.declared_rotamers, "
                "RotamerPolicy.rule ou RotamerPolicy.ccd_ideal (aucune par défaut, Q-M5R-4)"
            )
        return self.rotamers

    def _apply_rotamers(
        self,
        policy: RotamerPolicy,
        peptide: Peptide,
        units: Sequence[_Unit],
        atoms: tuple[Atom, ...],
        criteria: CovalentCriteria,
        excluded: int,
    ) -> tuple[list[RotamerChoice], tuple[Atom, ...]]:
        """χ des chaînes latérales selon la politique ; rend les choix et les atomes lourds.

        `ccd_ideal` : rien ne change. Sinon, les H sont posés sur une copie (pour la topologie
        et la forme `rule`), les χ appliqués par rotation rigide, puis seules les positions des
        atomes lourds sont gardées : les H définitifs sont reposés par `HydrogenPlacer`.
        """
        if policy.kind == CCD_IDEAL:
            return [], atoms
        library = self.rotamer_library or load_rotamer_library()
        amino = [(u.number, u.comp_id) for u in units if not u.cap]
        sites = self._sites(units)
        draft = HydrogenPlacer(sites).place(
            Structure(atoms=atoms, peptide=peptide, source=f"{self.name}:rotamères"), Journal()
        )
        placed = draft.structure.atoms
        judge = OverlapJudge(placed, sites, self.protonation)
        if judge.problems:
            raise StructureError(
                "rotamères : topologie incomplète, aucun rotamère posé : "
                + " ; ".join(judge.problems)
            )
        index = {(a.residue_number, a.name): i for i, a in enumerate(placed)}
        rotor = SideChainRotor(index, judge.graph)
        positions = [(a.x, a.y, a.z) for a in placed]
        if policy.kind == DECLARED:
            chosen = declared_choices(policy, amino, library)
            choices = []
            for number, code in amino:
                entry = library.get(code)
                if entry is None or number not in chosen:
                    continue
                choice = chosen[number]
                rotor.apply(positions, number, entry.chi_atoms, choice.rotamer.chi, choice.label)
                choices.append(choice)
        else:
            choices = self._rule(
                amino, library, placed, positions, rotor, judge, criteria, excluded
            )
        moved = {
            (placed[i].residue_number, placed[i].name): positions[i] for i in range(len(placed))
        }
        return choices, tuple(
            replace(
                a,
                x=moved[(a.residue_number, a.name)][0],
                y=moved[(a.residue_number, a.name)][1],
                z=moved[(a.residue_number, a.name)][2],
            )
            for a in atoms
        )

    def _rule(
        self,
        amino: Sequence[tuple[int, str]],
        library: RotamerLibrary,
        placed: Sequence[Atom],
        positions: list[Vec],
        rotor: SideChainRotor,
        judge: OverlapJudge,
        criteria: CovalentCriteria,
        excluded: int,
    ) -> list[RotamerChoice]:
        """Forme `rule` (Q-M5R-4) : résidus de N vers C, rotamères par effectif décroissant ;
        le premier qui passe la garde inter-résidus avec H puis aucun chevauchement sérieux
        est retenu ; aucun : refus nommé `no_rotamer_without_overlap`. Contexte jugé : le
        résidu lui-même, les résidus déjà posés, et parmi les suivants le squelette, les
        groupes terminaux, tous les atomes des résidus sans rotamère (Q-M5R.1-1) et le 3e atome
        de χ1 des résidus à rotamère (CB, position indépendante des χ ; arbitrage du
        8 décembre 2026)."""
        choices: list[RotamerChoice] = []
        fixed = {number for number, code in amino if library.get(code) is None}
        # Arbitrage de Firas (8 décembre 2026) : le 3e atome de χ1 (CB des 20 standards) est
        # sur l'axe de χ1, sa position ne dépend d'aucun χ ; ses H (HB) suivent χ1 et restent
        # hors du contexte.
        axis_end: dict[int, str] = {}
        for number, code in amino:
            later = library.get(code)
            if later is None:
                continue
            if not later.chi_atoms:
                # Refusé au chargement ; une bibliothèque fournie au constructeur peut l'avoir.
                raise ReferenceDataError(
                    f"bibliothèque de rotamères : {later.comp_id} sans chi_atoms (forme rule)"
                )
            axis_end[number] = later.chi_atoms[0][2]
        for number, code in amino:
            entry = library.get(code)
            if entry is None:
                continue
            label = f"{code}{number}"
            own = [i for i, a in enumerate(placed) if a.residue_number == number]
            # Q-M5R.0-3 et Q-M5R.1-1 : résidus déjà posés, puis, parmi les suivants, le squelette,
            # les groupes terminaux, tous les atomes des résidus sans rotamère (Gly, Ala, Pro) et
            # le CB des résidus à rotamère, dont la position est définitive.
            context = [
                i
                for i, a in enumerate(placed)
                if a.residue_number < number
                or (
                    a.residue_number > number
                    and (
                        a.hetero
                        or a.residue_number in fixed
                        or a.name in CHAIN_BACKBONE_NAMES
                        or a.name == axis_end.get(a.residue_number)
                    )
                )
            ]
            rejected: list[str] = []
            for rotamer in entry.rotamers:
                trial = list(positions)
                moved = rotor.apply(trial, number, entry.chi_atoms, rotamer.chi, label)
                pairs = sorted(
                    {(min(i, j), max(i, j)) for i in moved for j in (*own, *context) if i != j}
                )
                contacts = hydrogen_contact_pairs(placed, trial, pairs, judge, criteria, excluded)
                if contacts:
                    rejected.append(f"{rotamer.name} : garde {contacts[0].describe()}")
                    continue
                serious = judge.serious_among(pairs, trial)
                if serious:
                    rejected.append(f"{rotamer.name} : chevauchement {serious[0].describe()}")
                    continue
                positions[:] = trial
                choices.append(RotamerChoice(label, rotamer, tuple(rejected)))
                break
            else:
                raise BuildRefusedError(
                    f"{NO_ROTAMER_REFUSAL} : aucun rotamère Top8000 de {label} ne passe la garde "
                    "de contact avec H puis les chevauchements (forme rule, Q-M5R-4 ; valeurs "
                    "publiées, sans ajustement ni repli sur le CCD) ; essayés : "
                    + " ; ".join(rejected),
                    NO_ROTAMER_REFUSAL,
                )
        return choices

    def _hydrogen_guard(
        self,
        structure: Structure,
        sites: Sequence[ResidueSite],
        criteria: CovalentCriteria,
        conformation: Conformation,
        journal: Journal,
        excluded: int,
        excluded_source: str,
    ) -> None:
        """Garde de contact étendue aux H (Q-M5R-5) : paires inter-résidus dont un atome au
        moins est un H, séparées par plus de `rules.hydrogen_guard_excluded_bonds` liaisons
        (`backbone_geometry.yaml`, Q-M5R.1-2) ; refus nommé
        `covalent_contact_possible`, avec les chevauchements du peptide hydrogéné."""
        atoms = structure.atoms
        judge = OverlapJudge(atoms, sites, self.protonation)
        if judge.problems:
            raise StructureError(
                "garde de contact avec H : topologie incomplète : " + " ; ".join(judge.problems)
            )
        positions = [(a.x, a.y, a.z) for a in atoms]
        pairs = [
            (i, j)
            for i in range(len(atoms))
            for j in range(i + 1, len(atoms))
            if atoms[i].residue_number != atoms[j].residue_number
            and "H" in (atoms[i].element.upper(), atoms[j].element.upper())
        ]
        contacts = hydrogen_contact_pairs(atoms, positions, pairs, judge, criteria, excluded)
        if not contacts:
            return
        # Diagnostic seulement (comme `_refuse_contacts`, M5.3b) : quel que soit son échec,
        # le refus nommé est levé, et `overlaps_computed`/`overlaps_error` le disent.
        overlaps: tuple[str, ...] = ()
        failure: str | None = None
        try:
            report = judge.report()
        except Exception as error:
            failure = type(error).__name__
            explanation = f"chevauchements non calculés ({failure} : {error})"
        else:
            overlaps = tuple(pair.describe() for pair in report.serious)
            explanation = (
                f"{len(overlaps)} chevauchement(s) que structure.clashes_intrachain trouve sur "
                "le peptide hydrogéné : " + (" ; ".join(overlaps) or "aucun")
            )
        journal.record(
            "hydrogen_contact_guard",
            "garde de contact étendue aux H : peptide hydrogéné refusé (Q-M5R-5)",
            contacts=[c.describe() for c in contacts],
            excluded_bonds=excluded,
            excluded_bonds_source=excluded_source,
            overlaps=list(overlaps),
            overlaps_computed=failure is None,
            overlaps_error=failure,
        )
        raise BuildRefusedError(
            f"{CONTACT_REFUSAL} : "
            + " ; ".join(f"{c.label} à {c.distance:.2f} Å ≤ {c.bound:.2f} Å" for c in contacts)
            + f" (garde étendue aux H, Q-M5R-5, paires à plus de {excluded} liaisons ; "
            f"{contact_guard_bound(criteria)}) ; "
            f"conformation {conformation.key} ; {explanation}",
            "covalent_contact_possible",
            overlaps=overlaps,
            overlaps_computed=failure is None,
            overlaps_error=failure,
        )

    def _sites(self, units: Sequence[_Unit]) -> tuple[ResidueSite, ...]:
        """Sites à hydrogéner, un par unité, avec leur rôle de protonation."""
        labels = [f"{self.chain_id}:{u.comp_id}{u.number}" for u in units]
        roles = residue_roles(self.protonation)
        if len(roles) != len(units):
            raise ConfigurationError(
                f"construction : {len(roles)} rôles de protonation pour {len(units)} résidus"
            )
        return tuple(
            ResidueSite(label, role, labels[i - 1] if i > 0 else None, aza=units[i].aza)
            for i, (label, role) in enumerate(zip(labels, roles, strict=True))
        )

    def _refuse_contacts(
        self,
        contacts: Sequence[ContactPair],
        criteria: CovalentCriteria,
        conformation: Conformation,
        structure: Structure,
        units: Sequence[_Unit],
        journal: Journal,
    ) -> NoReturn:
        """Refus de la garde provisoire, avec les chevauchements que
        `structure.clashes_intrachain` aurait trouvés sur le peptide construit sans garde
        (décision de Firas Q-M5.3-6) : le refus reste explicable. Ce calcul n'est qu'un
        diagnostic : quel que soit son échec, même une exception Python non nommée, il est
        écrit dans le message et le refus nommé est levé. `overlaps_computed` et
        `overlaps_error` disent s'il a été calculé (M5.3b, R2) : une topologie incomplète
        compte comme un échec du diagnostic, jamais comme « aucun chevauchement »."""
        overlaps: tuple[str, ...] = ()
        computed = False
        failure: str | None = None
        placed_hydrogens: int | None = None
        sites: Sequence[ResidueSite] = ()
        try:
            sites = self._sites(units)
            placed = HydrogenPlacer(sites).place(structure, Journal())
            placed_hydrogens = sum(1 for a in placed.structure.atoms if a.element.upper() == "H")
            report = steric_overlaps(placed.structure.atoms, sites, self.protonation)
            if report.problems:
                raise StructureError("topologie incomplète : " + " ; ".join(report.problems))
        except Exception as error:
            failure = type(error).__name__
            explanation = f"chevauchements non calculés ({failure} : {error})"
        else:
            computed = True
            overlaps = tuple(pair.describe() for pair in report.serious)
            explanation = (
                f"{len(overlaps)} chevauchement(s) que structure.clashes_intrachain aurait "
                "trouvé(s) sans la garde : " + (" ; ".join(overlaps) or "aucun")
            )
        # R7 : l'hydrogénation de diagnostic est inscrite au journal de la construction ;
        # ses propres entrées (placement d'une structure jetée) ne le sont pas.
        journal.record(
            "diagnostic_hydrogenation",
            "hydrogènes placés sur la structure refusée par la garde de contact, pour le seul "
            "calcul des chevauchements sans garde (Q-M5.3-6) ; structure hydrogénée jetée",
            sites=[site.label for site in sites],
            hydrogens_placed=placed_hydrogens,
            overlaps_computed=computed,
            overlaps_error=failure,
        )
        raise BuildRefusedError(
            f"{CONTACT_REFUSAL} : "
            + " ; ".join(f"{p.label} à {p.distance:.2f} Å ≤ {p.bound:.2f} Å" for p in contacts)
            + f" ({contact_guard_bound(criteria)}) ; cause : chaînes latérales du CCD "
            f"idéal, sans rotamère (Q-M5.2-2) ; conformation {conformation.key} ; " + explanation,
            "covalent_contact_possible",
            overlaps=overlaps,
            overlaps_computed=computed,
            overlaps_error=failure,
        )

    def _units(self, peptide: Peptide, geometry: BackboneGeometry) -> list[_Unit]:
        units: list[_Unit] = []
        if peptide.n_terminus.key in CAP_COMPONENTS:
            units.append(_Unit(CAP_COMPONENTS[peptide.n_terminus.key], 0, True, None))
        for position, residue in enumerate(peptide.residues, start=1):
            aza = self.aza_residues.get(position)
            units.append(
                _Unit(residue.code, position, False, geometry.residue_class(residue.code), aza)
            )
        if peptide.c_terminus.key in CAP_COMPONENTS:
            units.append(
                _Unit(CAP_COMPONENTS[peptide.c_terminus.key], len(peptide) + 1, True, None)
            )
        return units

    def _place_aza(
        self,
        residue: AzaResidue,
        reference: tuple[Vec, Vec, Vec],
        previous: dict[str, Vec],
        ca_c: BuildValue,
        geometry: AzaGeometry | None,
        exit_dihedral: float,
        oxygen: float,
        omega: float,
    ) -> dict[str, Vec]:
        """Place les quatre atomes de squelette d'un résidu aza et l'oxygène qui le précède.

        `reference` donne les trois atomes de squelette du résidu précédent, dans l'ordre N (ou
        NX) – CA – C ; `exit_dihedral` est son ψ, ou son θ₃ s'il est lui-même aza. `omega` est
        celui de la **conformation**, passé par l'appelant comme pour toute autre jonction du
        projet : `aza_geometry.yaml` n'en porte aucune valeur (revue de code n° 37).
        """
        geometry = _require_aza_geometry(geometry, residue)
        before, ca_before, c_before = reference
        theta1, theta2, _ = residue.torsions
        n_next = _place(
            before,
            ca_before,
            c_before,
            geometry.junction_value("c_n").value,
            geometry.junction_value("ca_c_n").value,
            exit_dihedral,
        )
        nx_next = _place(
            ca_before,
            c_before,
            n_next,
            geometry.internal_value("n_nx").value,
            geometry.internal_value("c_n_nx").value,
            # ω vient de la CONFORMATION, comme pour toute autre jonction du projet, et jamais
            # de `aza_geometry.yaml` : une même grandeur n'a qu'une source (revue n° 37).
            omega,
        )
        ca_next = _place(
            c_before,
            n_next,
            nx_next,
            geometry.internal_value("nx_ca").value,
            geometry.internal_value("n_nx_ca").value,
            theta1,
        )
        c_next = _place(
            n_next,
            nx_next,
            ca_next,
            ca_c.value,
            geometry.internal_value("nx_ca_c").value,
            theta2,
        )
        previous["O"] = _place(
            n_next,
            ca_before,
            c_before,
            geometry.junction_value("c_o").value,
            geometry.junction_value("ca_c_o").value,
            oxygen,
        )
        return {"N": n_next, "NX": nx_next, "CA": ca_next, "C": c_next}

    def _backbone(
        self,
        units: Sequence[_Unit],
        peptide: Peptide,
        geometry: BackboneGeometry,
        ccd: CcdGeometry,
        conformation: Conformation,
        reported: list[dict[str, object]],
        aza: AzaGeometry | None,
    ) -> tuple[list[dict[str, Vec]], list[str]]:
        """Positions du squelette (et des atomes de groupes terminaux), unité par unité."""
        phi, psi, omega = conformation.phi, conformation.psi, conformation.omega
        residues = [u for u in units if not u.cap]
        index0 = 1 if units[0].cap else 0
        positions: list[dict[str, Vec]] = [{} for _ in units]
        deviations: list[str] = []
        cap_class = geometry.rules["terminal_cap_junction_class"]
        ca_c_class = geometry.rules["ca_c"]
        ca_c = geometry.internal_value("ca_c", ca_c_class)

        def own(measure: str, unit: _Unit) -> BuildValue:
            assert unit.class_name is not None
            return geometry.internal_value(measure, unit.class_name)

        def junction(measure: str, class_name: str) -> float:
            return geometry.junction_value(measure, class_name).value

        def tail(unit: _Unit, placed: Mapping[str, Vec]) -> tuple[Vec, Vec, Vec]:
            """Les trois atomes de squelette depuis lesquels le résidu suivant est placé.

            Pour un résidu aza, ce sont NX, CA et C : son squelette a quatre atomes, et c'est
            NX, et non N, qui précède CA.
            """
            head = placed["NX"] if unit.aza is not None else placed["N"]
            return head, placed["CA"], placed["C"]

        def exit_dihedral(unit: _Unit) -> float:
            """ψ d'un résidu α, θ₃ d'un résidu aza (NX–CA–C–N(i+1))."""
            return psi if unit.aza is None else unit.aza.torsions[2]

        for unit in residues:
            if unit.aza is not None:
                # Aucune colonne d'Engh et Huber ne décrit un résidu aza : il n'y a pas d'écart
                # à rapporter. Son CA–C suit la même règle que tous les autres (Q-M5.2.0-7,
                # colonne Peptide), et `aza_geometry.yaml` ne le redonne pas.
                continue
            if unit.class_name != ca_c_class:
                column = geometry.internal_value("ca_c", unit.class_name or "")
                if column.value != ca_c.value:
                    reported.append(
                        _reported(
                            f"{self.chain_id}:{unit.comp_id}{unit.number}",
                            "ca_c",
                            ca_c.value,
                            column,
                            "Å",
                        )
                    )
                    deviations.append(
                        f"{self.chain_id}:{unit.comp_id}{unit.number} : CA–C {ca_c.value:.3f} Å "
                        f"(colonne {ca_c_class}, Q-M5.2.0-7) au lieu de {column.value:.3f} Å "
                        f"(colonne {unit.class_name}), écart {ca_c.value - column.value:+.3f} Å"
                    )

        first = residues[0]
        first_class = first.class_name
        assert first_class is not None
        # Repère de départ : points fictifs qui n'orientent que la molécule entière ; aucune
        # longueur, aucun angle ni dièdre interne n'en dépend (ORIENTATION_*).
        ref_a, ref_b = ORIENTATION_POINTS
        oxygen = geometry.oxygen_dihedral
        if index0 == 1:
            ace = ccd.get(units[0].comp_id)
            assert ace is not None
            ch3_c = _distance(_ideal(ace, "CH3"), _ideal(ace, "C"))
            ch3: Vec = (0.0, 0.0, 0.0)
            c_ace: Vec = (ch3_c, 0.0, 0.0)
            carbonyl = geometry.carbonyl(first_class)
            n1 = _place(
                ref_b,
                ch3,
                c_ace,
                junction("c_n", first_class),
                carbonyl["ca_c_n"].value,
                ORIENTATION_DIHEDRAL,
            )
            o_ace = _place(n1, ch3, c_ace, carbonyl["c_o"].value, carbonyl["ca_c_o"].value, oxygen)
            ca1 = _place(
                ch3,
                c_ace,
                n1,
                own("n_ca", first).value,
                junction("c_n_ca", first_class),
                omega,
            )
            c1 = _place(c_ace, n1, ca1, ca_c.value, own("n_ca_c", first).value, phi)
            positions[0] = {"CH3": ch3, "C": c_ace, "O": o_ace}
        else:
            n1 = (0.0, 0.0, 0.0)
            ca1 = (own("n_ca", first).value, 0.0, 0.0)
            c1 = _place(
                ref_a, n1, ca1, ca_c.value, own("n_ca_c", first).value, ORIENTATION_DIHEDRAL
            )
        positions[index0] = {"N": n1, "CA": ca1, "C": c1}

        for k, unit in enumerate(residues):
            index = index0 + k
            here = positions[index]
            n_i, ca_i, c_i = tail(unit, here)
            if k + 1 < len(residues):
                nxt = residues[k + 1]
                if nxt.aza is not None:
                    # Résidu i+1 aza : le carbonyle de i et la jonction C(i)–N viennent
                    # d'`aza_geometry.yaml` (la classe du résidu i+1 n'existe pas chez Engh et
                    # Huber), et quatre atomes de squelette sont placés au lieu de trois. C'est
                    # le branchement de la précision 2 de Firas (29 décembre 2026) : aucun terme
                    # n'est pris deux fois, et aucune fausse classe n'est routée.
                    positions[index + 1] = self._place_aza(
                        nxt.aza,
                        (n_i, ca_i, c_i),
                        here,
                        ca_c,
                        aza,
                        exit_dihedral(unit),
                        oxygen,
                        conformation.omega,
                    )
                    continue
                nclass = nxt.class_name
                assert nclass is not None
                carbonyl = geometry.carbonyl(nclass)
                n_next = _place(
                    n_i,
                    ca_i,
                    c_i,
                    junction("c_n", nclass),
                    carbonyl["ca_c_n"].value,
                    exit_dihedral(unit),
                )
                ca_next = _place(
                    ca_i, c_i, n_next, own("n_ca", nxt).value, junction("c_n_ca", nclass), omega
                )
                c_next = _place(c_i, n_next, ca_next, ca_c.value, own("n_ca_c", nxt).value, phi)
                here["O"] = _place(
                    n_next, ca_i, c_i, carbonyl["c_o"].value, carbonyl["ca_c_o"].value, oxygen
                )
                positions[index + 1] = {"N": n_next, "CA": ca_next, "C": c_next}
                continue
            # Dernier résidu.
            if peptide.c_terminus.key == FREE_ACID:
                comp = ccd.get(unit.comp_id)
                assert comp is not None
                ideal = {name: _ideal(comp, name) for name in ("N", "CA", "C", "O", "OXT")}
                offset = _dihedral(ideal["N"], ideal["CA"], ideal["C"], ideal["O"]) - _dihedral(
                    ideal["N"], ideal["CA"], ideal["C"], ideal["OXT"]
                )
                here["OXT"] = _place(
                    n_i,
                    ca_i,
                    c_i,
                    _distance(ideal["C"], ideal["OXT"]),
                    _angle(ideal["CA"], ideal["C"], ideal["OXT"]),
                    exit_dihedral(unit),
                )
                here["O"] = _place(
                    n_i,
                    ca_i,
                    c_i,
                    _distance(ideal["C"], ideal["O"]),
                    _angle(ideal["CA"], ideal["C"], ideal["O"]),
                    exit_dihedral(unit) + offset,
                )
                continue
            cap = units[index + 1]
            carbonyl = geometry.carbonyl(cap_class)
            n_cap = _place(
                n_i,
                ca_i,
                c_i,
                junction("c_n", cap_class),
                carbonyl["ca_c_n"].value,
                exit_dihedral(unit),
            )
            here["O"] = _place(
                n_cap, ca_i, c_i, carbonyl["c_o"].value, carbonyl["ca_c_o"].value, oxygen
            )
            cap_positions: dict[str, Vec] = {"N": n_cap}
            if peptide.c_terminus.key == N_METHYLAMIDE:
                nme = ccd.get(cap.comp_id)
                assert nme is not None
                n_c = _distance(_ideal(nme, "N"), _ideal(nme, "C"))
                cap_positions["C"] = _place(
                    ca_i, c_i, n_cap, n_c, junction("c_n_ca", cap_class), omega
                )
            positions[index + 1] = cap_positions

        # Carbonyle dont CA–C–O est déduit de la planéité (rules.carbonyl_ca_c_o_from_planarity,
        # Q3 de M5.2.2) : l'écart à la colonne est rapporté pour chaque carbonyle concerné,
        # quelle que soit la classe listée, groupe ACE compris ; l'angle est mesuré sur les
        # atomes placés.
        for index, (unit, following) in enumerate(pairwise(units)):
            if following.cap:
                if peptide.c_terminus.key == FREE_ACID:
                    continue
                following_class = cap_class
            elif following.aza is not None:
                # Le carbonyle qui précède un résidu aza prend les trois angles de
                # `aza_geometry.yaml`, dont la somme vaut 360,0° par la colonne elle-même :
                # aucune valeur n'y est déduite de la planéité, donc aucun écart à rapporter.
                continue
            else:
                assert following.class_name is not None
                following_class = following.class_name
            if following_class not in geometry.ca_c_o_from_planarity:
                continue
            column = geometry.internal_value("ca_c_o", following_class)
            placed = positions[index]
            measured = _angle(placed["CH3" if unit.cap else "CA"], placed["C"], placed["O"])
            where = f"{self.chain_id}:{unit.comp_id}{unit.number}"
            entry = _reported(where, "ca_c_o", measured, column, "°")
            citation = column.source.partition(" ». ")[0] + " »"
            deviations.append(
                f"{where} : CA–C–O {measured:.1f}° déduit de la planéité (Q3) au lieu de "
                f"{column.value:.1f}° (colonne {following_class}), écart "
                f"{entry['difference']:+.1f}° ({entry['difference_in_sigma']:+.2f} σ, "
                f"σ = {column.sigma}°, {citation}) ; {DEDUCED_CA_C_O_OPEN_POINT}"
            )
            reported.append(entry)
        return positions, deviations

    def _atoms(
        self,
        units: Sequence[_Unit],
        positions: Sequence[Mapping[str, Vec]],
        ccd: CcdGeometry,
        aza: AzaGeometry | None,
    ) -> tuple[Atom, ...]:
        atoms: list[Atom] = []
        for unit, placed in zip(units, positions, strict=True):
            if unit.aza is not None:
                atoms.extend(self._aza_atoms(unit.aza, placed, aza, len(atoms)))
                continue
            comp = ccd.get(unit.comp_id)
            if comp is None:
                raise ReferenceDataError(f"{unit.comp_id} : composant absent du CCD versionné")
            coords = dict(placed)
            if not unit.cap and unit.comp_id != PROLINE:
                coords.update(self._side_chain(comp, placed))
            for name, ideal_atom in comp.atoms.items():
                if ideal_atom.element == "H" or name not in coords:
                    continue
                x, y, z = coords[name]
                atoms.append(
                    Atom(
                        serial=len(atoms) + 1,
                        name=name,
                        element=ideal_atom.element,
                        residue_name=unit.comp_id,
                        residue_number=unit.number,
                        chain_id=self.chain_id,
                        x=x,
                        y=y,
                        z=z,
                        hetero=unit.cap,
                    )
                )
            expected = {
                n
                for n, a in comp.atoms.items()
                if a.element != "H" and (not a.leaving or n in placed)
            }
            built = {a.name for a in atoms if a.residue_number == unit.number}
            if expected != built:
                raise ReferenceDataError(
                    f"{unit.comp_id}{unit.number} : atomes lourds construits {sorted(built)}, "
                    f"attendus {sorted(expected)}"
                )
        return tuple(atoms)

    def _record_aza(self, journal: Journal, geometry: AzaGeometry | None) -> None:
        """Journalise chaque substitution aza : ce qui vient du template, ce que PepForge décide.

        Les deux listes `ACCEPTED_FROM_RDKIT` et `DECIDED_BY_PEPFORGE` sont celles de la lecture
        du fragment (étape 11A) ; elles sont recopiées ici telles quelles pour que le rapport
        dise, sans les reconstruire, ce qui est accepté de la bibliothèque et ce que PepForge
        décide. La géométrie est journalisée terme par terme, avec la classe de chacun : c'est
        ce qui permet au rapport d'annoncer une valeur de construction avant de la donner.
        """
        for position, residue in sorted(self.aza_residues.items()):
            journal.record(
                "substitute_aza_residue",
                "résidu aza-β³ construit à partir de son template versionné, squelette de "
                "quatre atomes (N–NX–CA–C) et trois torsions déclarées",
                position=position,
                code=residue.code,
                label=residue.label,
                template_label=residue.template.label,
                template_source=residue.source,
                template_provenance=dict(residue.template.provenance),
                heavy_atoms=list(residue.heavy_atoms()),
                bonds=[f"{first}–{second}" for first, second in residue.bonds()],
                side_chain_root=residue.side_chain_root or "",
                torsions={
                    name: value for name, value in zip(TORSION_NAMES, residue.torsions, strict=True)
                },
                invertomer=residue.invertomer,
                invertomer_definition=INVERTOMER_DEFINITION,
                geometry_terms=(
                    [value.describe() for value in geometry.terms_judged_later()]
                    if geometry is not None
                    else []
                ),
                geometry_without_source=(
                    [value.measure for value in geometry.without_source()]
                    if geometry is not None
                    else []
                ),
                analogy_statement=geometry.analogy_statement if geometry is not None else "",
                no_published_range=geometry.no_published_range if geometry is not None else "",
                accepted_from_library=list(residue.accepted_from_library),
                decided_by_pepforge=list(residue.decided_by_pepforge),
                perceptions=list(residue.perceptions),
                limitation=AZA_LIMITATION,
            )

    def _aza_atoms(
        self,
        residue: AzaResidue,
        placed: Mapping[str, Vec],
        geometry: AzaGeometry | None,
        offset: int,
    ) -> list[Atom]:
        """Atomes lourds d'un résidu aza : éléments et inventaire lus dans le TEMPLATE.

        Le CCD n'est pas consulté : il ne décrira jamais un résidu aza-β³. L'inventaire attendu
        est celui du template en chaîne (atomes partants exclus), comparé terme à terme à ce qui
        est construit, comme pour un résidu standard.
        """
        geometry = _require_aza_geometry(geometry, residue)
        coords = dict(placed)
        root = residue.side_chain_root
        if root is not None:
            coords[root] = place_side_chain_root(
                coords["N"], coords["CA"], coords["NX"], geometry, residue.invertomer, residue.label
            )
        atoms: list[Atom] = []
        for name in residue.heavy_atoms():
            if name not in coords:
                raise ReferenceDataError(
                    f"{residue.label} : atome lourd {name} du template non placé ; "
                    "le constructeur ne devine aucune coordonnée"
                )
            x, y, z = coords[name]
            atoms.append(
                Atom(
                    serial=offset + len(atoms) + 1,
                    name=name,
                    element=residue.template.atom(name).element,
                    residue_name=residue.code,
                    residue_number=residue.position,
                    chain_id=self.chain_id,
                    x=x,
                    y=y,
                    z=z,
                )
            )
        expected = set(residue.heavy_atoms())
        built = {atom.name for atom in atoms}
        if expected != built:  # pragma: no cover - garde d'inventaire, comme pour un standard
            raise ReferenceDataError(
                f"{residue.label} : atomes lourds construits {sorted(built)}, "
                f"attendus {sorted(expected)}"
            )
        return atoms

    def _puckers(self, peptide: Peptide) -> dict[int, str]:
        """Pucker déclaré de chaque Pro ; absent, inconnu ou sans Pro : `ConfigurationError`."""
        declared = dict(self.proline_puckers or {})
        prolines = {
            f"{PROLINE}{n}": n for n, r in enumerate(peptide.residues, start=1) if r.code == PROLINE
        }
        missing = sorted(set(prolines) - set(declared))
        if missing:
            raise ConfigurationError(
                f"pucker du cycle non déclaré pour {', '.join(missing)} : UP ou DOWN à nommer "
                "dans proline_puckers, jamais choisi par défaut (M5.2.2)"
            )
        extra = sorted(set(declared) - set(prolines))
        if extra:
            raise ConfigurationError(
                f"proline_puckers nomme {', '.join(extra)}, qui n'est pas une Pro du peptide"
            )
        wrong = sorted(f"{k}={v!r}" for k, v in declared.items() if v not in PUCKERS)
        if wrong:
            raise ConfigurationError(
                f"pucker inconnu ({', '.join(wrong)}) : attendu {' ou '.join(PUCKERS)}"
            )
        return {n: declared[label] for label, n in prolines.items()}

    def _rings(
        self,
        units: Sequence[_Unit],
        positions: list[dict[str, Vec]],
        puckers: Mapping[int, str],
        geometry: BackboneGeometry,
        conformation: Conformation,
        deviations: list[str],
        reported: list[dict[str, object]],
    ) -> list[RingReport]:
        """Cycle de chaque Pro (Ho et al. 2005), ajouté à `positions` ; compte rendu par résidu."""
        reports: list[RingReport] = []
        ring = geometry.proline_ring
        for index, unit in enumerate(units):
            if unit.cap or unit.comp_id != PROLINE:
                continue
            label = f"{self.chain_id}:{unit.comp_id}{unit.number}"
            pucker = puckers[unit.number]
            here = positions[index]
            c_prev = positions[index - 1]["C"]
            atoms, measures = _close_ring(
                c_prev, here["N"], here["CA"], here["C"], conformation.phi, pucker, ring, label
            )
            here.update(atoms)
            reports.append(RingReport(label, unit.number, pucker, measures))
            # Écart = construit − référence ; référence et source recopiées dans le journal.
            n_ca = _reported(label, "n_ca", measures["n_ca"], ring.n_ca_ho, "Å")
            deviations.append(
                f"{label} : N–Cα {measures['n_ca']:.3f} Å (Engh et Huber, Q1) au lieu de "
                f"{ring.n_ca_ho.value:.3f} Å (Ho et al. 2005), écart {n_ca['difference']:+.3f} Å"
            )
            published = ring.chi1_published[pucker]
            chi1 = _reported(label, "chi1", measures["chi1"], published, "°")
            deviations.append(
                f"{label} : χ1 {measures['chi1']:.1f}° ({pucker}) contre {published.value}° (Ho "
                f"et al. 2005, tableau 2), écart {chi1['difference']:+.1f}°, non jugé"
            )
            reported.extend((n_ca, chi1))
            for name, value in ring.free_angles_published[pucker].items():
                free = _reported(label, name, measures[name], value, "°")
                deviations.append(
                    f"{label} : {name} {measures[name]:.1f}° (libre) contre {value.value}° "
                    f"({pucker}, tableau 2), écart {free['difference']:+.1f}°"
                )
                reported.append(free)
            if abs(measures["chi2"]) < ring.planar_chi2:
                deviations.append(
                    f"{label} : χ2 {measures['chi2']:.1f}° : « PLANAR » selon Ho et al. 2005 "
                    f"(|χ2| < {ring.planar_chi2}°, p. 1012), pucker {pucker} retenu par le "
                    "signe"
                )
        return reports

    def _ring_hydrogens(self, structure: Structure, number: int, ccd: CcdGeometry) -> str:
        """Limitation chiffrée : écart maximal des angles H–C–X (X lourd lié) au CCD idéal."""
        comp = ccd.get(PROLINE)
        assert comp is not None
        atoms = {
            a.name: (a.x, a.y, a.z)
            for a in structure.atoms
            if a.residue_number == number and a.chain_id == self.chain_id
        }
        worst, where = 0.0, ""
        for name, atom in comp.atoms.items():
            if atom.element != "H" or atom.leaving or name not in atoms:
                continue
            (parent,) = (n for n in comp.neighbours(name))
            if parent not in ("CB", "CG", "CD"):
                continue
            for other in comp.neighbours(parent):
                if other == name or comp.atoms[other].element == "H" or other not in atoms:
                    continue
                built = _angle(atoms[name], atoms[parent], atoms[other])
                ideal = _angle(atom.ideal, comp.atoms[parent].ideal, comp.atoms[other].ideal)
                if abs(built - ideal) > abs(worst):
                    worst, where = built - ideal, f"{name}–{parent}–{other}"
        return (
            f"{RING_HYDROGENS_LIMITATION} : {self.chain_id}:{PROLINE}{number}, écart maximal "
            f"{worst:+.1f}° ({where}) au CCD idéal"
        )

    @staticmethod
    def _side_chain(comp: IdealComponent, placed: Mapping[str, Vec]) -> dict[str, Vec]:
        """Atomes lourds hors squelette, transportés du repère idéal (CA, N, C) au repère bâti."""
        ideal_frame = _frame(
            _ideal(comp, "CA"), _ideal(comp, "N"), _ideal(comp, "C"), f"{comp.comp_id} du CCD idéal"
        )
        built_frame = _frame(
            placed["CA"], placed["N"], placed["C"], f"{comp.comp_id} construit (CA, N, C)"
        )
        origin = _ideal(comp, "CA")
        out: dict[str, Vec] = {}
        for name, atom in comp.atoms.items():
            if atom.element == "H" or atom.leaving or name in BACKBONE_ATOMS:
                continue
            rel = _sub(atom.ideal, origin)
            local = [_dot(rel, e) for e in ideal_frame]
            out[name] = tuple(  # type: ignore[assignment]
                placed["CA"][i] + sum(local[j] * built_frame[j][i] for j in range(3))
                for i in range(3)
            )
        return out


def _close_ring(
    c_prev: Vec,
    n: Vec,
    ca: Vec,
    c: Vec,
    phi: float,
    pucker: str,
    ring: ProlineRing,
    label: str,
) -> tuple[dict[str, Vec], dict[str, float]]:
    """Cycle de Pro par la méthode de Ho et al. 2005 (p. 1014-1016), sans ajustement.

    Cδ dans le plan C(i−1)–N–Cα, opposé à C(i−1) (azote plan) ; Cβ au dièdre
    χ5 = Cδ–N–Cα–Cβ = φ + `phi_to_chi5` ; Cγ sur le cercle d'axe Cα–Cβ, fermé à |Cγ–Cδ| :
    A cos χ1 + B sin χ1 = D, deux solutions ou aucune. La solution retenue est celle dont χ2
    porte le signe du pucker déclaré.
    """
    if pucker not in PUCKERS:
        # Garde nommée de la fonction elle-même (la déclaration est déjà vérifiée par
        # `_puckers`) : jamais une KeyError plus loin.
        raise ConfigurationError(
            f"fermeture du cycle de {label} : pucker {pucker!r} hors de {list(PUCKERS)}"
        )
    lengths, fixed = ring.lengths, ring.fixed_angles
    cd = _place(c, ca, n, lengths["cd_n"].value, fixed["cd_n_ca"].value, phi + 180.0)
    cb = _place(cd, n, ca, lengths["ca_cb"].value, fixed["n_ca_cb"].value, phi + ring.phi_to_chi5)

    def gamma(chi1: float) -> Vec:
        return _place(n, ca, cb, lengths["cb_cg"].value, fixed["ca_cb_cg"].value, chi1)

    g0, g90, g180 = gamma(0.0), gamma(90.0), gamma(180.0)
    centre = tuple((g0[i] + g180[i]) / 2.0 for i in range(3))
    a = _sub(g0, centre)  # type: ignore[arg-type]
    b = _sub(g90, centre)  # type: ignore[arg-type]
    p = _sub(centre, cd)  # type: ignore[arg-type]
    big_a, big_b = 2.0 * _dot(p, a), 2.0 * _dot(p, b)
    big_d = lengths["cg_cd"].value ** 2 - _dot(p, p) - _dot(a, a)
    radius = math.hypot(big_a, big_b)
    if radius < 1e-12 or abs(big_d) > radius:
        raise BuildRefusedError(
            f"{PROLINE_REFUSAL} : {label}, φ = {phi}° : aucune solution de fermeture (Ho et "
            "al. 2005, p. 1015-1016) ; φ n'est jamais remplacé (Q4)",
            "proline_ring_no_closure",
        )
    base, half = math.atan2(big_b, big_a), math.acos(big_d / radius)
    found: list[tuple[float, Vec]] = []
    for chi in (base + half, base - half):
        cg = _add3(centre, _add3(_scale3(a, math.cos(chi)), _scale3(b, math.sin(chi))))  # type: ignore[arg-type]
        found.append((_dihedral(ca, cb, cg, cd), cg))
    wanted = [(chi2, cg) for chi2, cg in found if (chi2 > 0.0) == (pucker == "UP") and chi2 != 0.0]
    if not wanted:
        raise BuildRefusedError(
            f"Pro : aucune fermeture au pucker déclaré : {label}, {pucker}, χ2 des solutions "
            + ", ".join(f"{chi2:.1f}°" for chi2, _ in found),
            "proline_pucker_mismatch",
        )
    chi2, cg = wanted[0]
    report = {
        "phi": phi,
        "chi1": round(_dihedral(n, ca, cb, cg), 4),
        "chi2": round(chi2, 4),
        "chi3": round(_dihedral(cb, cg, cd, n), 4),
        "chi4": round(_dihedral(cg, cd, n, ca), 4),
        "chi5": round(_dihedral(cd, n, ca, cb), 4),
        "n_ca": round(_distance(n, ca), 6),
        "cb_cg_cd": round(_angle(cb, cg, cd), 4),
        "cg_cd_n": round(_angle(cg, cd, n), 4),
        "c_n_cd": round(_angle(c_prev, n, cd), 4),
        "c_ca_cb": round(_angle(c, ca, cb), 4),
    }
    return {"CB": cb, "CG": cg, "CD": cd}, report


def _reported(
    where: str, measure: str, built: float, reference: BuildValue, unit: str
) -> dict[str, object]:
    """Écart rapporté (jamais jugé) : construit − référence, en unité et en σ de la référence,
    avec la référence et sa source telles qu'elles sont lues dans les données."""
    difference = round(built - reference.value, 6)
    return {
        "residue": where,
        "measure": measure,
        "built": round(built, 6),
        "reference": reference.value,
        "reference_sigma": reference.sigma,
        "difference": difference,
        "difference_in_sigma": round(difference / reference.sigma, 4),
        "unit": unit,
        "source": reference.source,
    }


def _add3(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _scale3(a: Vec, k: float) -> Vec:
    return (a[0] * k, a[1] * k, a[2] * k)
