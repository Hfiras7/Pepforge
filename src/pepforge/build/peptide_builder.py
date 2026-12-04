"""Constructeur 3D d'un peptide à partir de sa séquence protonée (module 5, M5.2.1).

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

Refus nommés (`BuildRefusedError`), jamais une construction approchée : Pro (« Pro :
géométrie de cycle sans source »), pont disulfure déclaré (Q-M5.2.0-5), résidu sans
géométrie de squelette sourcée (HYP, MSE, N-méthylés, aza-β³), cyclisation, modification,
extrémité non chimique ou inconnue.

Méthode : chaque atome du squelette est placé par coordonnées internes (longueur, angle,
dièdre) à partir des trois atomes précédents ; aucune optimisation, aucun ajustement.
"""

from __future__ import annotations

import heapq
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise

from pepforge.build.hydrogens import HydrogenPlacement, HydrogenPlacer, ResidueSite
from pepforge.build.hydrogens import place_by_internal as _place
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
from pepforge.residues.backbone import (
    BACKBONE_GEOMETRY,
    BackboneGeometry,
    BuildValue,
    Conformation,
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
from pepforge.residues.structure_components import CovalentCriteria, load_covalent_criteria

Vec = tuple[float, float, float]

BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})
"""Atomes placés par les règles du squelette ; les autres atomes lourds viennent du CCD."""

PROLINE = "PRO"
PROLINE_REFUSAL = "Pro : géométrie de cycle sans source"
"""Libellé du refus de Pro (Firas, 4 décembre 2026, 0 h 00 et 0 h 41 UTC)."""

CONTACT_REFUSAL = (
    "contact covalent possible entre résidus (règle de construction provisoire, borne à sourcer)"
)
"""Libellé de la garde de contact (Firas, 4 décembre 2026, 8 h 18 UTC) : garde provisoire,
appliquée à toutes les conformations ; jamais un jugement de chevauchement, qui reste à
`structure.clashes_intrachain` (`NOT_VERIFIED` tant que Williams 2018 n'est pas lu)."""


def contact_guard_bound(criteria: CovalentCriteria) -> str:
    """Borne de la garde de contact et sa provenance, lues dans `covalent_geometry.yaml`."""
    return (
        f"d ≤ r1 + r2 + {criteria.tolerance} Å (covalent_geometry.yaml) ; rayons : "
        f"{' '.join(criteria.radii_source.split()[:12])}… ; tolérance : "
        f"{' '.join(criteria.tolerance_source.split()[:12])}… ; règle de construction "
        "provisoire, borne à sourcer, jamais un jugement de chevauchement"
    )


CONFORMATION_METADATA = "builder_conformation"
"""Clé de `Structure.metadata` : conformation demandée au constructeur."""

N_TERMINI = frozenset({FREE_AMINE, ACETYL})
C_TERMINI = frozenset({FREE_ACID, AMIDE, N_METHYLAMIDE})

SIDE_CHAIN_LIMITATION = (
    "chaînes latérales du CCD idéal, sans bibliothèque de rotamères (Q-M5.2-2) : cause des "
    "contacts courts (refus covalent_contact_possible en forme étendue) ; les chevauchements "
    "sont jugés par structure.clashes_intrachain (NOT_VERIFIED), jamais ajustés"
)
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
class _Unit:
    """Résidu ou groupe terminal à construire : étiquette, composant, numéro, classe."""

    comp_id: str
    number: int
    cap: bool
    class_name: str | None


def _labels(peptide: Peptide) -> list[str]:
    """Étiquettes des unités à construire (groupes terminaux compris), pour les messages."""
    labels = [f"{residue.code}{n}" for n, residue in enumerate(peptide.residues, start=1)]
    if peptide.n_terminus.key in CAP_COMPONENTS:
        labels.insert(0, f"{CAP_COMPONENTS[peptide.n_terminus.key]}0")
    if peptide.c_terminus.key in CAP_COMPONENTS:
        labels.append(f"{CAP_COMPONENTS[peptide.c_terminus.key]}{len(peptide) + 1}")
    return labels


def check_buildable(peptide: Peptide, geometry: BackboneGeometry, ccd: CcdGeometry) -> None:
    """Refus nommés, avant tout calcul : rien n'est construit de façon approchée."""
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
    for position, residue in enumerate(peptide.residues, start=1):
        if residue.code == PROLINE:
            raise BuildRefusedError(
                f"{PROLINE_REFUSAL} : {residue.code}{position} non construit (cycle du CCD idéal "
                "issu du composant libre, φ = −21,9° ; méthode de Ho et al. 2005 en attente "
                "d'accord)",
                "proline_ring_unsourced",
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


JUNCTION_BONDED_PAIRS = frozenset({("C", "N"), ("O", "N"), ("CA", "N"), ("CH3", "N"), ("C", "CA")})
"""Paires (résidu k, résidu k+1) liées par une ou deux liaisons à travers la jonction : C–N,
puis O–N, CA–N, CH3–N (ACE) et C–CA. Leur distance est imposée par les valeurs de
construction elles-mêmes ; elles ne sont pas évaluées par la garde. C(k)–C(k+1) n'en fait
partie que si k+1 est NME (son atome C est le méthyle, lié à N) : entre deux résidus, c'est
une paire 1-4, évaluée."""

NME_BONDED_PAIR = ("C", "C")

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
) -> list[ContactPair]:
    """Toutes les paires évaluées par la garde, de la plus proche de sa borne à la plus loin.

    Paires d'atomes lourds de résidus différents, celles de `JUNCTION_BONDED_PAIRS` entre
    les numéros de `junctions` exceptées ; borne `r1 + r2 + tolerance` de
    `covalent_geometry.yaml` (même distance que l'étape C). Règle de construction
    provisoire, borne à sourcer : jamais un jugement de chevauchement. Un métal ne peut pas
    figurer dans un peptide construit (vingt standards, ACE, NH2, NME) : `ReferenceDataError`.

    Avec `closest`, seules les paires à la borne ou en deçà et les `closest` plus proches de
    leur borne sont rendues (étiquettes construites pour elles seules) ; sans, toutes.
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
    """

    conformation: str
    protonation: ProtonationResult
    geometry: BackboneGeometry | None = None
    ccd: CcdGeometry | None = None
    covalent: CovalentCriteria | None = None
    chain_id: str = "A"
    name: str = "build.peptide"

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
        check_buildable(peptide, geometry, ccd)
        units = self._units(peptide, geometry)
        positions, deviations = self._backbone(units, peptide, geometry, ccd, conformation)
        atoms = self._atoms(units, positions, ccd)
        criteria = self.covalent or load_covalent_criteria()
        pairs = contact_pairs(
            atoms, frozenset(pairwise(u.number for u in units)), criteria, closest=3
        )
        contacts = [p for p in pairs if p.distance <= p.bound]
        if contacts:
            raise BuildRefusedError(
                f"{CONTACT_REFUSAL} : "
                + " ; ".join(f"{p.label} à {p.distance:.2f} Å ≤ {p.bound:.2f} Å" for p in contacts)
                + f" ({contact_guard_bound(criteria)}) ; cause : chaînes latérales du CCD "
                f"idéal, sans rotamère (Q-M5.2-2) ; conformation {conformation.key}",
                "covalent_contact_possible",
            )
        structure = Structure(
            atoms=atoms,
            peptide=peptide,
            source=f"{self.name}:{conformation.key}",
            metadata={CONFORMATION_METADATA: conformation.key},
        )
        limitations = [SIDE_CHAIN_LIMITATION]
        if peptide.c_terminus.key == FREE_ACID:
            limitations.append(FREE_ACID_LIMITATION)
        labels = [f"{self.chain_id}:{u.comp_id}{u.number}" for u in units]
        roles = residue_roles(self.protonation)
        if len(roles) != len(units):
            raise ConfigurationError(
                f"construction : {len(roles)} rôles de protonation pour {len(units)} résidus"
            )
        sites = tuple(
            ResidueSite(label, role, labels[i - 1] if i > 0 else None)
            for i, (label, role) in enumerate(zip(labels, roles, strict=True))
        )
        # Les hydrogènes sont journalisés à part, puis recopiés après `build_peptide` : un
        # échec du placement ne laisse jamais une entrée « construit » sans « refusé ».
        hydrogen_journal = Journal()
        placement = HydrogenPlacer(sites).place(structure, hydrogen_journal)
        journal.record(
            "build_peptide",
            "squelette par coordonnées internes, sans optimisation (M5.2.1)",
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
            limitations=list(limitations),
            contact_guard=contact_guard_bound(criteria),
            contact_guard_rule=geometry.rules["contact_guard_source"],
            closest_contacts=[p.describe() for p in pairs[:3]],
        )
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

    @staticmethod
    def _units(peptide: Peptide, geometry: BackboneGeometry) -> list[_Unit]:
        units: list[_Unit] = []
        if peptide.n_terminus.key in CAP_COMPONENTS:
            units.append(_Unit(CAP_COMPONENTS[peptide.n_terminus.key], 0, True, None))
        for position, residue in enumerate(peptide.residues, start=1):
            units.append(_Unit(residue.code, position, False, geometry.residue_class(residue.code)))
        if peptide.c_terminus.key in CAP_COMPONENTS:
            units.append(
                _Unit(CAP_COMPONENTS[peptide.c_terminus.key], len(peptide) + 1, True, None)
            )
        return units

    def _backbone(
        self,
        units: Sequence[_Unit],
        peptide: Peptide,
        geometry: BackboneGeometry,
        ccd: CcdGeometry,
        conformation: Conformation,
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

        for unit in residues:
            if unit.class_name != ca_c_class:
                column = geometry.internal_value("ca_c", unit.class_name or "")
                if column.value != ca_c.value:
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
            n_i, ca_i, c_i = here["N"], here["CA"], here["C"]
            if k + 1 < len(residues):
                nxt = residues[k + 1]
                nclass = nxt.class_name
                assert nclass is not None
                carbonyl = geometry.carbonyl(nclass)
                n_next = _place(
                    n_i, ca_i, c_i, junction("c_n", nclass), carbonyl["ca_c_n"].value, psi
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
                    psi,
                )
                here["O"] = _place(
                    n_i,
                    ca_i,
                    c_i,
                    _distance(ideal["C"], ideal["O"]),
                    _angle(ideal["CA"], ideal["C"], ideal["O"]),
                    psi + offset,
                )
                continue
            cap = units[index + 1]
            carbonyl = geometry.carbonyl(cap_class)
            n_cap = _place(
                n_i, ca_i, c_i, junction("c_n", cap_class), carbonyl["ca_c_n"].value, psi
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
        return positions, deviations

    def _atoms(
        self, units: Sequence[_Unit], positions: Sequence[Mapping[str, Vec]], ccd: CcdGeometry
    ) -> tuple[Atom, ...]:
        atoms: list[Atom] = []
        for unit, placed in zip(units, positions, strict=True):
            comp = ccd.get(unit.comp_id)
            if comp is None:
                raise ReferenceDataError(f"{unit.comp_id} : composant absent du CCD versionné")
            coords = dict(placed)
            if not unit.cap:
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
