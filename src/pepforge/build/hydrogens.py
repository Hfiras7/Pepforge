"""Placement des hydrogènes sur une structure à atomes lourds (module 5, M5.1).

Décisions de Firas (3 décembre 2026) : Q-M5-1 (a) directions du CCD idéal par superposition
locale ; Q-M5.0-1 (a) convention « noyau » ; Q-M5.0-2 (b) longueur du jeu « noyau » ;
Q-M5-5 (b) les hydrogènes du fichier sont retirés puis replacés, et l'écart est rapporté
par résidu. Quels hydrogènes, et sur quel atome : `pepforge.residues.hydrogens` ; ici, où.

Méthodes (toutes sans optimisation) :

- **CCD** : un repère local est construit sur l'atome porteur X et deux atomes lourds
  voisins (voisins de X, ou voisin de X puis voisin de ce voisin), dans le fragment idéal
  et dans la structure ; la direction X–H idéale est transportée d'un repère à l'autre. Le
  dièdre d'un groupe qui tourne (CH3, OH, SH, NH3+ de Lys) est donc celui du CCD idéal :
  limitation écrite dans les détails du contrôle ;
- **bissectrice** : H amide, dans le plan C(i-1)–N–X, à l'opposé des deux liaisons ;
- **NH3+ N-terminal** : angle H–N–Cα et dièdres H–N–Cα–C du plan « nt-amide » de reduce ;
- **NH2+ d'une proline N-terminale** : H du CCD et son image par le plan CD–N–CA ;
- **NH2 de l'extrémité amidée** : angle H–N–C(i-1) et dièdres H–N–C(i-1)–O(i-1) de 180°
  (anti) et 0° (syn), plan « NH2 » de reduce.

La longueur de chaque liaison X–H vient de `hydrogens.yaml`, jamais des coordonnées idéales
du CCD ; un écart entre les deux (à la précision du jeu, deux décimales) est rapporté.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from pepforge.build.aza import (
    BACKBONE_NX,
    AzaResidue,
    expected_aza_hydrogens,
    rotor_dihedrals,
    sp3_pair_directions,
)
from pepforge.core.structure import Atom, Connection, Structure
from pepforge.exceptions import ReferenceDataError, StructureError
from pepforge.report.journal import Journal
from pepforge.residues.aza_geometry import AzaGeometry, aza_geometry
from pepforge.residues.hydrogens import (
    CAP_COMPONENTS,
    N_METHYLAMIDE,
    CcdGeometry,
    ExpectedHydrogen,
    HydrogenRules,
    IdealComponent,
    Placement,
    ResidueRole,
    expected_hydrogens,
    load_ccd_geometry,
    load_hydrogen_rules,
)

Vec = tuple[float, float, float]

HYDROGEN_ELEMENTS = frozenset({"H", "D"})


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _scale(a: Vec, k: float) -> Vec:
    return (a[0] * k, a[1] * k, a[2] * k)


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _norm(a: Vec, what: str) -> Vec:
    length = math.sqrt(_dot(a, a))
    if length < 1e-6:
        raise StructureError(f"géométrie dégénérée ({what}) : vecteur nul")
    return _scale(a, 1.0 / length)


def _frame(x: Vec, a: Vec, b: Vec, what: str) -> tuple[Vec, Vec, Vec]:
    """Repère orthonormé : e1 vers a, e2 dans le plan (x, a, b), e3 = e1 × e2."""
    e1 = _norm(_sub(a, x), what)
    v = _sub(b, x)
    e2 = _norm(_sub(v, _scale(e1, _dot(v, e1))), what + " (atomes alignés)")
    return e1, e2, _cross(e1, e2)


def _xyz(atom: Atom) -> Vec:
    return (atom.x, atom.y, atom.z)


def place_by_internal(a: Vec, b: Vec, c: Vec, length: float, angle: float, dihedral: float) -> Vec:
    """Point D lié à C : |CD| = length, angle B–C–D = angle, dièdre A–B–C–D = dihedral (°)."""
    theta, phi = math.radians(angle), math.radians(dihedral)
    bc = _norm(_sub(c, b), "B–C")
    n = _norm(_cross(_sub(b, a), bc), "A, B, C alignés")
    m = _cross(n, bc)
    d2 = (
        -length * math.cos(theta),
        length * math.sin(theta) * math.cos(phi),
        length * math.sin(theta) * math.sin(phi),
    )
    offset = _add(_add(_scale(bc, d2[0]), _scale(m, d2[1])), _scale(n, d2[2]))
    return _add(c, offset)


@dataclass(frozen=True)
class ResidueSite:
    """Un résidu à hydrogéner : étiquette (`A:ALA1`), rôle, et voisins pour les règles."""

    label: str
    role: ResidueRole
    previous: str | None = None
    """Étiquette du résidu précédent lié par la liaison peptidique (C(i-1)), s'il y en a."""

    aza: AzaResidue | None = None
    """Résidu aza-β³ substitué à cette position (étape 11B) ; `None` pour un acide aminé α.

    Un résidu aza n'est pas au CCD : ses hydrogènes attendus et leurs directions viennent du
    template et d'`aza_geometry.yaml`, jamais de coordonnées idéales.
    """


@dataclass(frozen=True)
class ResidueHydrogens:
    """Compte rendu d'un résidu : hydrogènes du fichier, hydrogènes placés, écarts."""

    label: str
    placed: tuple[str, ...]
    from_file: tuple[str, ...]
    ccd_length_differences: Mapping[str, str] = field(default_factory=dict)
    """Hydrogène → « CCD x,xxx Å ; jeu noyau y,yy Å », quand ils diffèrent à 0,01 Å près."""

    @property
    def only_in_file(self) -> tuple[str, ...]:
        return tuple(n for n in self.from_file if n not in self.placed)

    @property
    def only_placed(self) -> tuple[str, ...]:
        return tuple(n for n in self.placed if n not in self.from_file)


@dataclass(frozen=True)
class HydrogenPlacement:
    structure: Structure
    residues: tuple[ResidueHydrogens, ...]
    convention: str
    lengths_source: str


def _residue_atoms(structure: Structure) -> dict[str, list[Atom]]:
    grouped: dict[str, list[Atom]] = {}
    for atom in structure.atoms:
        grouped.setdefault(atom.residue_id.label(), []).append(atom)
    return grouped


class _Residue:
    def __init__(self, site: ResidueSite, atoms: Sequence[Atom], previous: Sequence[Atom]) -> None:
        self.site = site
        self.heavy = {a.name: a for a in atoms if a.element.upper() not in HYDROGEN_ELEMENTS}
        self.previous = {a.name: a for a in previous if a.element.upper() not in HYDROGEN_ELEMENTS}
        for atom in atoms:
            if atom.alt_loc:
                raise StructureError(
                    f"{site.label} : conformation alternative {atom.name}/{atom.alt_loc} non "
                    "résolue, hydrogènes non placés"
                )

    def get(self, name: str) -> Vec:
        atom = self.heavy.get(name)
        if atom is None:
            raise StructureError(
                f"{self.site.label} : atome lourd {name} absent, hydrogènes non placés"
            )
        return _xyz(atom)

    def prev(self, name: str) -> Vec:
        atom = self.previous.get(name)
        if atom is None:
            raise StructureError(
                f"{self.site.label} : atome {name} du résidu précédent absent, H amide non placé"
            )
        return _xyz(atom)


@dataclass
class HydrogenPlacer:
    """`StructureModifier` : retire les hydrogènes des résidus du peptide, puis les replace."""

    sites: tuple[ResidueSite, ...]
    rules: HydrogenRules | None = None
    ccd: CcdGeometry | None = None
    name: str = "build.hydrogens"
    aza_geometry_data: AzaGeometry | None = None
    """Géométrie aza injectée (tests) ; lue dans `aza_geometry.yaml` dès qu'un site est aza."""

    def _has_aza(self) -> bool:
        return any(site.aza is not None for site in self.sites)

    def apply(self, structure: Structure, journal: Journal) -> Structure:
        return self.place(structure, journal).structure

    def place(self, structure: Structure, journal: Journal) -> HydrogenPlacement:
        rules = self.rules or load_hydrogen_rules()
        ccd = self.ccd or load_ccd_geometry()
        aza_data = self.aza_geometry_data or (aza_geometry() if self._has_aza() else None)
        grouped = _residue_atoms(structure)
        labels = {site.label for site in self.sites}
        missing = [s.label for s in self.sites if s.label not in grouped]
        if missing:
            raise StructureError("résidus absents de la structure : " + ", ".join(missing))
        new_h: dict[str, list[Atom]] = {}
        reports: list[ResidueHydrogens] = []
        for site in self.sites:
            atoms = grouped[site.label]
            previous = grouped.get(site.previous, []) if site.previous else []
            residue = _Residue(site, atoms, previous)
            if site.aza is not None:
                expected = expected_aza_hydrogens(site.aza)
                comp = None
            else:
                expected = expected_hydrogens(site.role, rules, ccd)
                comp = ccd.get(site.role.comp_id)
                if comp is None:  # pragma: no cover - expected_hydrogens l'a déjà refusé
                    # Erreur nommée et non `assert` : un `assert` disparaît sous `python -O`
                    # (règle 5, M11B.0).
                    raise ReferenceDataError(
                        f"{site.role.comp_id} : composant absent du CCD versionné, "
                        "hydrogènes non plaçables"
                    )
            placed: list[Atom] = []
            differences: dict[str, str] = {}
            template = atoms[0]
            for hydrogen in expected:
                position, ccd_length = _position(
                    hydrogen, residue, comp, expected, rules, site.aza, aza_data
                )
                length = _length(hydrogen, comp, rules, site.aza)
                if ccd_length is not None and round(ccd_length, 2) != round(length, 2):
                    differences[hydrogen.name] = (
                        f"CCD {ccd_length:.3f} Å ; jeu noyau {length:.2f} Å"
                    )
                placed.append(
                    Atom(
                        serial=0,
                        name=hydrogen.name,
                        element="H",
                        residue_name=template.residue_name,
                        residue_number=template.residue_number,
                        chain_id=template.chain_id,
                        x=position[0],
                        y=position[1],
                        z=position[2],
                        hetero=template.hetero,
                        insertion_code=template.insertion_code,
                    )
                )
            from_file = tuple(a.name for a in atoms if a.element.upper() in HYDROGEN_ELEMENTS)
            report = ResidueHydrogens(
                site.label, tuple(a.name for a in placed), from_file, differences
            )
            reports.append(report)
            new_h[site.label] = placed
            journal.record(
                "place_hydrogens",
                "hydrogènes du fichier retirés puis replacés (Q-M5-5), convention « noyau »",
                residue=site.label,
                placed=list(report.placed),
                from_file=list(report.from_file),
                only_in_file=list(report.only_in_file),
                only_placed=list(report.only_placed),
                ccd_length_differences=dict(differences),
            )
            if site.role.side_chain_state:
                rule = rules.states[site.role.side_chain_state]
                if rule.reason:
                    journal.record(
                        "hydrogen_naming_convention",
                        rule.reason,
                        residue=site.label,
                        state=site.role.side_chain_state,
                        removed=list(rule.remove),
                    )
        atoms_out: list[Atom] = []
        for atom in structure.atoms:
            label = atom.residue_id.label()
            if label in labels and atom.element.upper() in HYDROGEN_ELEMENTS:
                continue
            atoms_out.append(atom)
        # Hydrogènes insérés après le dernier atome conservé de leur résidu, même si le
        # fichier range un atome du résidu plus loin (OXT après un TER, par exemple).
        last_index = {a.residue_id.label(): i for i, a in enumerate(atoms_out)}
        final: list[Atom] = []
        for index, atom in enumerate(atoms_out):
            final.append(atom)
            label = atom.residue_id.label()
            if label in new_h and last_index[label] == index:
                final.extend(new_h[label])
        renumbered = tuple(
            Atom(
                serial=i,
                name=a.name,
                element=a.element,
                residue_name=a.residue_name,
                residue_number=a.residue_number,
                chain_id=a.chain_id,
                x=a.x,
                y=a.y,
                z=a.z,
                alt_loc=a.alt_loc,
                hetero=a.hetero,
                insertion_code=a.insertion_code,
                occupancy=a.occupancy,
                b_factor=a.b_factor,
            )
            for i, a in enumerate(final, start=1)
        )
        journal.record(
            "renumber_atoms",
            "numéros d'atomes réattribués dans l'ordre après l'ajout des hydrogènes",
            atoms=len(renumbered),
            hydrogens_placed=sum(len(v) for v in new_h.values()),
        )
        kept_names = {(a.residue_id.label(), a.name) for a in renumbered}
        removed_h = {
            (a.residue_id.label(), a.name)
            for a in structure.atoms
            if a.residue_id.label() in labels and a.element.upper() in HYDROGEN_ELEMENTS
        }
        connections: list[Connection] = []
        for connection in structure.connections:
            ends = (
                (connection.first.label(), connection.first_atom),
                (connection.second.label(), connection.second_atom),
            )
            gone = [f"{r}:{n}" for r, n in ends if (r, n) in removed_h - kept_names]
            if gone:
                journal.record(
                    "drop_connection",
                    "liaison déclarée vers un hydrogène du fichier qui n'est pas replacé",
                    kind=connection.kind,
                    atoms=gone,
                    records=list(connection.records),
                )
                continue
            connections.append(connection)
        out = Structure(
            atoms=renumbered,
            peptide=structure.peptide,
            source=f"{structure.source} + {self.name}" if structure.source else self.name,
            metadata=dict(structure.metadata),
            model=structure.model,
            connections=tuple(connections),
            declared_missing_residues=structure.declared_missing_residues,
            declared_missing_atoms=structure.declared_missing_atoms,
        )
        return HydrogenPlacement(out, tuple(reports), rules.convention, rules.lengths_source)


def _length(
    hydrogen: ExpectedHydrogen,
    comp: IdealComponent | None,
    rules: HydrogenRules,
    aza: AzaResidue | None = None,
) -> float:
    if aza is not None:
        # Élément du porteur lu dans le template, jamais au CCD : un résidu aza n'y est pas.
        # Aucun porteur aromatique n'est possible (`AromaticityDeclaration.NONE_EXPECTED`),
        # et aucun ammonium : les azotes sans longueur sourcée sont refusés par
        # `check_buildable` avant la construction.
        element = aza.template.atom(hydrogen.parent).element
        return rules.length(element, False, hydrogen.ammonium)
    if comp is None:  # pragma: no cover - appelé avec un composant ou un résidu aza
        raise StructureError(f"{hydrogen.name} : ni composant du CCD ni résidu aza-β³")
    parent = comp.atoms.get(hydrogen.parent)
    if parent is None:
        raise StructureError(f"{comp.comp_id} : porteur {hydrogen.parent} absent du CCD")
    return rules.length(parent.element, parent.aromatic, hydrogen.ammonium)


def _ccd_direction(
    hydrogen: str, parent: str, residue: _Residue, comp: IdealComponent, rules: HydrogenRules
) -> tuple[Vec, float]:
    """Direction X–H transportée du fragment idéal (repère sur X et deux atomes lourds)."""
    ideal = comp.atoms
    proxy = rules.link_proxies.get(comp.comp_id)

    def observed(name: str) -> Vec | None:
        if name in residue.heavy:
            return _xyz(residue.heavy[name])
        if proxy and name == proxy[0] and proxy[1] in residue.previous:
            return _xyz(residue.previous[proxy[1]])
        return None

    def usable(name: str) -> bool:
        atom = ideal[name]
        return (atom.element != "H" or (proxy is not None and name == proxy[0])) and (
            observed(name) is not None
        )

    first = [n for n in comp.neighbours(parent) if n != hydrogen and usable(n)]
    if not first:
        raise StructureError(
            f"{residue.site.label} : aucun atome lourd lié à {parent}, {hydrogen} non placé"
        )
    a = first[0]
    if len(first) >= 2:
        b = first[1]
    else:
        second = [n for n in comp.neighbours(a) if n not in (parent, hydrogen) and usable(n)]
        if not second:
            raise StructureError(
                f"{residue.site.label} : repère incomplet autour de {parent}, {hydrogen} non placé"
            )
        b = second[0]
    x_obs = residue.get(parent)
    a_obs, b_obs = observed(a), observed(b)
    assert a_obs is not None and b_obs is not None
    what = f"{residue.site.label}:{hydrogen}"
    ideal_frame = _frame(ideal[parent].ideal, ideal[a].ideal, ideal[b].ideal, what + " (CCD)")
    obs_frame = _frame(x_obs, a_obs, b_obs, what)
    bond = _sub(ideal[hydrogen].ideal, ideal[parent].ideal)
    ccd_length = math.sqrt(_dot(bond, bond))
    unit = _norm(bond, what)
    coords = [_dot(unit, e) for e in ideal_frame]
    direction = _add(
        _add(_scale(obs_frame[0], coords[0]), _scale(obs_frame[1], coords[1])),
        _scale(obs_frame[2], coords[2]),
    )
    return _norm(direction, what), ccd_length


def _aza_position(
    hydrogen: ExpectedHydrogen,
    residue: _Residue,
    expected: Sequence[ExpectedHydrogen],
    aza: AzaResidue,
    aza_data: AzaGeometry | None,
    parent: Vec,
    length: float,
) -> tuple[Vec, float | None]:
    """Hydrogène d'un résidu aza-β³ : trois placements, aucune coordonnée idéale.

    Le second membre du couple rendu est la longueur lue au CCD, qui n'existe pas ici : il vaut
    toujours `None`, et aucun écart de longueur n'est rapporté pour un résidu aza.
    """
    if aza_data is None:  # pragma: no cover - fournie dès qu'un site est aza
        raise StructureError(f"{aza.label} : géométrie aza non chargée, {hydrogen.name} non placé")
    label = f"{residue.site.label}:{hydrogen.name}"
    if hydrogen.placement is Placement.BISECTOR:
        # Règle de M5.1, appliquée à C(i−1)–N–NX : l'azote d'amide d'un résidu aza porte son
        # hydrogène sur la bissectrice extérieure de ses deux voisins lourds, dans leur plan.
        u1 = _norm(_sub(residue.prev("C"), parent), "C(i-1)–N")
        u2 = _norm(_sub(residue.get(BACKBONE_NX), parent), "N–NX")
        direction = _norm(_scale(_add(u1, u2), -1.0), "bissectrice (angle plat)")
        return _add(parent, _scale(direction, length)), None
    names = [h.name for h in expected if h.parent == hydrogen.parent]
    index = names.index(hydrogen.name)
    if hydrogen.placement is Placement.AZA_SP3_PAIR:
        directions = sp3_pair_directions(
            residue.get(BACKBONE_NX),
            parent,
            residue.get("C"),
            aza_data.hydrogen_value("h_ca_h").value,
            label,
        )
        return _add(parent, _scale(directions[index], length)), None
    if hydrogen.placement is Placement.AZA_ROTOR:
        dihedrals = rotor_dihedrals(
            len(names), aza_data.hydrogen_value("side_chain_root_h_dihedral").value
        )
        point = place_by_internal(
            residue.get("N"),
            residue.get(BACKBONE_NX),
            parent,
            length,
            aza_data.hydrogen_value("side_chain_root_h").value,
            dihedrals[index],
        )
        return point, None
    raise StructureError(  # pragma: no cover - placements aza énumérés ci-dessus
        f"{aza.label} : placement {hydrogen.placement} inconnu pour un résidu aza-β³"
    )


def _position(
    hydrogen: ExpectedHydrogen,
    residue: _Residue,
    comp: IdealComponent | None,
    expected: Sequence[ExpectedHydrogen],
    rules: HydrogenRules,
    aza: AzaResidue | None = None,
    aza_data: AzaGeometry | None = None,
) -> tuple[Vec, float | None]:
    length = _length(hydrogen, comp, rules, aza)
    parent = residue.get(hydrogen.parent)
    if aza is not None:
        return _aza_position(hydrogen, residue, expected, aza, aza_data, parent, length)
    if comp is None:  # pragma: no cover - appelé avec un composant ou un résidu aza
        raise StructureError(f"{hydrogen.name} : ni composant du CCD ni résidu aza-β³")
    if hydrogen.placement is Placement.CCD:
        direction, ccd_length = _ccd_direction(hydrogen.name, hydrogen.parent, residue, comp, rules)
        return _add(parent, _scale(direction, length)), ccd_length
    if hydrogen.placement is Placement.BISECTOR:
        # H amide d'un acide aminé : plan C(i-1)–N–CA ; H de NME : plan C(i-1)–N–C (méthyle).
        partner = "C" if comp.comp_id == CAP_COMPONENTS[N_METHYLAMIDE] else "CA"

        u1 = _norm(_sub(residue.prev("C"), parent), "C(i-1)–N")
        u2 = _norm(_sub(residue.get(partner), parent), f"N–{partner}")
        direction = _norm(_scale(_add(u1, u2), -1.0), "bissectrice (angle plat)")
        return _add(parent, _scale(direction, length)), None
    if hydrogen.placement is Placement.NTERM_AMMONIUM:
        index = rules.nterm_ammonium_names.index(hydrogen.name)
        point = place_by_internal(
            residue.get("C"),
            residue.get("CA"),
            parent,
            length,
            rules.nterm_ammonium_angle,
            rules.nterm_ammonium_dihedrals[index],
        )
        return point, None
    if hydrogen.placement is Placement.PROLINE_AMMONIUM:
        direction, ccd_length = _ccd_direction(rules.backbone_hydrogen, "N", residue, comp, rules)
        if hydrogen.name == rules.nterm_proline_ammonium_names[1]:
            normal = _norm(
                _cross(_sub(residue.get("CA"), parent), _sub(residue.get("CD"), parent)),
                "plan CD–N–CA",
            )
            direction = _sub(direction, _scale(normal, 2.0 * _dot(direction, normal)))
        return _add(parent, _scale(direction, length)), ccd_length
    if hydrogen.placement is Placement.AMIDE_CAP:
        anti, syn = rules.amide_cap_dihedrals
        dihedral = anti if hydrogen.name == rules.amide_cap_anti else syn
        point = place_by_internal(
            residue.prev("O"), residue.prev("C"), parent, length, rules.amide_cap_angle, dihedral
        )
        return point, None
    raise StructureError(f"placement {hydrogen.placement} inconnu")  # pragma: no cover
