"""Règles de placement des hydrogènes et géométrie idéale du CCD (module 5, M5.1).

Deux fichiers de données, aucun nombre dans ce module :

- `data/hydrogens.yaml` : convention « noyau », longueurs X–H par classe d'atome porteur,
  règles des groupes que le CCD ne décrit pas en chaîne (H amide, NH3+ N-terminal, NH2 de
  l'extrémité amidée), retraits par état de protonation du module 2, refus ;
- `data/ccd_hydrogens.yaml` : table dérivée des CIF versionnés (atomes, drapeaux, coordonnées
  idéales, liaisons), produite par `validation/ccd_hydrogens.py`.

`expected_hydrogens` dit **quels** hydrogènes un résidu doit porter dans son rôle (position
dans la chaîne, extrémités, état de protonation, pont disulfure) et **sur quel atome** ;
`pepforge.build.hydrogens` dit **où** les placer. Le contrôle `structure.hydrogens` compare
l'inventaire attendu au fichier produit, et mesure chaque liaison X–H.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import StrEnum
from functools import lru_cache
from types import MappingProxyType
from typing import Any

from pepforge.core.protonation import C_TERMINUS_SITE, N_TERMINUS_SITE, ProtonationResult
from pepforge.exceptions import ChemistryError, ReferenceDataError
from pepforge.residues.library import read_data_file

HYDROGEN_RULES = "hydrogens.yaml"
CCD_GEOMETRY = "ccd_hydrogens.yaml"

FREE_AMINE = "free_amine"
FREE_ACID = "free_acid"
ACETYL = "acetyl"
AMIDE = "amide"
N_METHYLAMIDE = "n_methylamide"
NTERM_PROTONATED = "nterm_protonated"
NTERM_DEPROTONATED = "nterm_deprotonated"
CTERM_PROTONATED = "cterm_protonated"
CTERM_DEPROTONATED = "cterm_deprotonated"

CAP_COMPONENTS: Mapping[str, str] = MappingProxyType(
    {ACETYL: "ACE", AMIDE: "NH2", N_METHYLAMIDE: "NME"}
)
"""Extrémité à groupe terminal → composant du CCD qui la porte (`structure_components.yaml`)."""


class Placement(StrEnum):
    """Manière de placer un hydrogène."""

    CCD = "ccd"
    """Direction du CCD idéal par superposition locale, longueur du jeu « noyau »."""

    BISECTOR = "bisector"
    """H amide : bissectrice extérieure de C(i-1)–N–X, dans leur plan."""

    NTERM_AMMONIUM = "nterm_ammonium"
    """NH3+ N-terminal : tétraédrique décalé (plan « nt-amide » de reduce)."""

    PROLINE_AMMONIUM = "proline_ammonium"
    """NH2+ d'une proline N-terminale : H du CCD et son image par le plan CD–N–CA."""

    AMIDE_CAP = "amide_cap"
    """NH2 de l'extrémité amidée : plan « NH2 » de reduce (120°, anti ou syn à O(i-1))."""

    AZA_SP3_PAIR = "aza_sp3_pair"
    """Les deux H du CH2 d'un résidu aza : de part et d'autre du plan NX–CA–C, symétriques
    autour de la bissectrice extérieure, à l'angle H–CA–H de `aza_geometry.yaml` (étape 11B).

    Sans coordonnées idéales — un résidu aza n'est pas au CCD —, la direction ne peut pas être
    transportée comme avec `CCD` : elle est construite, et l'angle qu'elle demande est une
    valeur posée, pas une référence.
    """

    AZA_ROTOR = "aza_rotor"
    """H du premier atome de la chaîne latérale d'un résidu aza : au dièdre N–NX–CB–H déclaré
    dans `aza_geometry.yaml`, les suivants décalés par la symétrie du groupe tournant. Aucune
    optimisation, comme au module 5 (étape 11B)."""


@dataclass(frozen=True)
class IdealAtom:
    element: str
    leaving: bool
    aromatic: bool
    ideal: tuple[float, float, float]


@dataclass(frozen=True)
class IdealComponent:
    """Atomes et liaisons d'un composant du CCD, coordonnées idéales comprises."""

    comp_id: str
    sha256: str
    atoms: Mapping[str, IdealAtom]
    bonds: tuple[tuple[str, str], ...]

    def neighbours(self, name: str) -> tuple[str, ...]:
        """Voisins de `name`, dans l'ordre des liaisons du CIF."""
        out: list[str] = []
        for first, second in self.bonds:
            if first == name:
                out.append(second)
            elif second == name:
                out.append(first)
        return tuple(out)

    def heavy_neighbours(self, name: str) -> tuple[str, ...]:
        return tuple(n for n in self.neighbours(name) if self.atoms[n].element != "H")

    def parent(self, hydrogen: str) -> str:
        """Atome porteur d'un hydrogène du composant."""
        around = self.neighbours(hydrogen)
        if len(around) != 1:
            raise ReferenceDataError(
                f"{CCD_GEOMETRY} : {self.comp_id}:{hydrogen} lié à {len(around)} atomes, 1 attendu"
            )
        return around[0]

    def hydrogens(self, *, leaving: bool) -> tuple[str, ...]:
        """Hydrogènes du composant, partants ou non, dans l'ordre du CIF."""
        return tuple(
            name
            for name, atom in self.atoms.items()
            if atom.element == "H" and atom.leaving is leaving
        )


@dataclass(frozen=True)
class CcdGeometry:
    components: Mapping[str, IdealComponent]
    source: str

    def get(self, comp_id: str) -> IdealComponent | None:
        return self.components.get(comp_id.upper())


@dataclass(frozen=True)
class StateRule:
    remove: tuple[str, ...] = ()
    reason: str = ""
    refuse: str = ""


@dataclass(frozen=True)
class HydrogenRules:
    """Contenu de `hydrogens.yaml`, vérifié à la lecture."""

    convention: str
    convention_source: str
    lengths: Mapping[str, float]
    length_sources: Mapping[str, str]
    """Source de chaque longueur (classe → texte), lue dans les données."""

    lengths_source: str
    ammonium_atoms: frozenset[tuple[str, str, str]]
    """(résidu, atome, état) dont la liaison N–H prend `nitrogen_ammonium`."""

    backbone_hydrogen: str
    nterm_ammonium_angle: float
    nterm_ammonium_dihedrals: tuple[float, ...]
    nterm_ammonium_source: str
    nterm_ammonium_names: tuple[str, ...]
    nterm_proline_ammonium_names: tuple[str, str]
    nterm_amine_names: tuple[str, ...]
    cterm_acid_hydrogen: str
    amide_cap_anti: str
    amide_cap_syn: str
    amide_cap_angle: float
    amide_cap_dihedrals: tuple[float, float]
    """Dièdres H–N–C(i-1)–O(i-1) de l'H anti puis de l'H syn."""

    amide_cap_source: str
    states: Mapping[str, StateRule]
    disulfide_removes: Mapping[str, tuple[str, ...]]
    removed_in_chain: Mapping[str, Mapping[str, str]]
    """Composant → hydrogène du CCD retiré en chaîne → raison."""

    link_proxies: Mapping[str, tuple[str, str]]
    """Composant → (atome partant du CCD, atome du résidu précédent qu'il représente)."""

    methylamide_cap_hydrogen: str
    raw: Mapping[str, Any] = field(default_factory=dict, compare=False)

    def length(self, element: str, aromatic: bool, ammonium: bool) -> float:
        """Longueur X–H (Å) du jeu retenu pour un atome porteur."""
        key = {
            "C": "carbon_aromatic" if aromatic else "carbon_aliphatic",
            "N": "nitrogen_ammonium" if ammonium else "nitrogen",
            "O": "oxygen",
            "S": "sulfur",
        }.get(element.upper())
        if key is None or key not in self.lengths:
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : aucune longueur X–H sourcée pour un porteur {element}"
            )
        return self.lengths[key]


def _float(raw: Any, where: str) -> float:
    if not isinstance(raw, int | float) or isinstance(raw, bool):
        raise ReferenceDataError(f"{HYDROGEN_RULES} : {where} doit être un nombre")
    return float(raw)


def _text(raw: Any, where: str) -> str:
    if not isinstance(raw, str) or not raw.strip():
        raise ReferenceDataError(f"{HYDROGEN_RULES} : {where} absent ou vide")
    return raw.strip()


def _names(raw: Any, where: str) -> tuple[str, ...]:
    if not isinstance(raw, list) or not all(isinstance(n, str) and n for n in raw):
        raise ReferenceDataError(f"{HYDROGEN_RULES} : {where} doit être une liste de noms")
    return tuple(raw)


def parse_hydrogen_rules(data: Mapping[str, Any]) -> HydrogenRules:
    """Vérifie et convertit le contenu de `hydrogens.yaml` (testable sur une copie modifiée)."""
    if data.get("convention") != "nuclear":
        raise ReferenceDataError(
            f"{HYDROGEN_RULES} : convention {data.get('convention')!r} ; seule « nuclear » est "
            "décidée (Q-M5.0-1)"
        )
    lengths_raw = data.get("lengths")
    if not isinstance(lengths_raw, dict):
        raise ReferenceDataError(f"{HYDROGEN_RULES} : `lengths` absent")
    expected_keys = {
        "carbon_aliphatic",
        "carbon_aromatic",
        "nitrogen",
        "nitrogen_ammonium",
        "oxygen",
        "sulfur",
    }
    if set(lengths_raw) != expected_keys:
        raise ReferenceDataError(
            f"{HYDROGEN_RULES} : classes de longueurs {sorted(lengths_raw)}, attendu "
            f"{sorted(expected_keys)}"
        )
    lengths: dict[str, float] = {}
    length_sources: dict[str, str] = {}
    for key, entry in lengths_raw.items():
        if not isinstance(entry, dict):
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : lengths.{key} doit porter `value` et `source`"
            )
        lengths[key] = _float(entry.get("value"), f"lengths.{key}.value")
        length_sources[key] = _text(entry.get("source"), f"lengths.{key}.source")
    for key, value in lengths.items():
        if value <= 0:  # seule vérification sans source : une longueur est positive
            raise ReferenceDataError(f"{HYDROGEN_RULES} : lengths.{key} = {value} non positive")
    ammonium: set[tuple[str, str, str]] = set()
    for entry in data.get("ammonium") or []:
        state = _text(entry.get("state"), "ammonium.state")
        if "terminus" in entry:
            ammonium.add(("*" + _text(entry["terminus"], "ammonium.terminus"), "N", state))
        else:
            ammonium.add(
                (
                    _text(entry.get("residue"), "ammonium.residue"),
                    _text(entry.get("atom"), "atom"),
                    state,
                )
            )
    nt = data.get("nterm_ammonium") or {}
    dihedrals = tuple(_float(v, "nterm_ammonium.dihedrals") for v in nt.get("dihedrals") or [])
    names = _names(data.get("nterm_ammonium_names"), "nterm_ammonium_names")
    if len(dihedrals) != 3 or len(names) != 3:
        raise ReferenceDataError(
            f"{HYDROGEN_RULES} : NH3+ N-terminal : trois noms et trois dièdres"
        )
    pro_names = _names(data.get("nterm_proline_ammonium_names"), "nterm_proline_ammonium_names")
    if len(pro_names) != 2:
        raise ReferenceDataError(f"{HYDROGEN_RULES} : NH2+ de la proline : deux noms")
    cap = data.get("amide_cap") or {}
    cap_names = cap.get("names") or {}
    states: dict[str, StateRule] = {}
    for key, rule in (data.get("states") or {}).items():
        if not isinstance(rule, dict) or bool(rule.get("refuse")) == ("remove" in rule):
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : état {key} : exactement un de `remove` ou `refuse`"
            )
        states[str(key)] = StateRule(
            remove=_names(rule.get("remove", []), f"states.{key}.remove"),
            reason=str(rule.get("reason") or "").strip(),
            refuse=str(rule.get("refuse") or "").strip(),
        )
    removed: dict[str, dict[str, str]] = {}
    for comp, entries in (data.get("removed_in_chain") or {}).items():
        removed[str(comp)] = {
            _text(e.get("name"), "removed_in_chain.name"): _text(e.get("reason"), "raison")
            for e in entries
        }
    proxies = {
        str(comp): (
            _text(p.get("leaving"), "link_proxies.leaving"),
            _text(p.get("neighbour"), "voisin"),
        )
        for comp, p in (data.get("link_proxies") or {}).items()
    }
    backbone = data.get("backbone_amide") or {}
    if backbone.get("rule") != "bisector":
        raise ReferenceDataError(
            f"{HYDROGEN_RULES} : H amide : seule la règle « bisector » est décidée"
        )
    return HydrogenRules(
        convention="nuclear",
        convention_source=_text(data.get("convention_source"), "convention_source"),
        lengths=MappingProxyType(lengths),
        length_sources=MappingProxyType(length_sources),
        lengths_source=_text(data.get("lengths_source"), "lengths_source"),
        ammonium_atoms=frozenset(ammonium),
        backbone_hydrogen=_text(backbone.get("hydrogen"), "backbone_amide.hydrogen"),
        nterm_ammonium_angle=_float(nt.get("angle"), "nterm_ammonium.angle"),
        nterm_ammonium_dihedrals=dihedrals,
        nterm_ammonium_source=_text(nt.get("source"), "nterm_ammonium.source"),
        nterm_ammonium_names=names,
        nterm_proline_ammonium_names=(pro_names[0], pro_names[1]),
        nterm_amine_names=_names(data.get("nterm_amine_names"), "nterm_amine_names"),
        cterm_acid_hydrogen=_text(data.get("cterm_acid_hydrogen"), "cterm_acid_hydrogen"),
        amide_cap_anti=_text(cap_names.get("anti"), "amide_cap.names.anti"),
        amide_cap_syn=_text(cap_names.get("syn"), "amide_cap.names.syn"),
        amide_cap_angle=_float(cap.get("angle"), "amide_cap.angle"),
        amide_cap_dihedrals=(
            _float((cap.get("dihedrals") or {}).get("anti"), "amide_cap.dihedrals.anti"),
            _float((cap.get("dihedrals") or {}).get("syn"), "amide_cap.dihedrals.syn"),
        ),
        amide_cap_source=_text(cap.get("source"), "amide_cap.source"),
        states=MappingProxyType(states),
        disulfide_removes=MappingProxyType(
            {
                str(k): _names(v, "disulfide_removes")
                for k, v in (data.get("disulfide_removes") or {}).items()
            }
        ),
        removed_in_chain=MappingProxyType({k: MappingProxyType(v) for k, v in removed.items()}),
        link_proxies=MappingProxyType(proxies),
        methylamide_cap_hydrogen=_text(
            data.get("methylamide_cap_hydrogen"), "methylamide_cap_hydrogen"
        ),
        raw=MappingProxyType(dict(data)),
    )


@lru_cache(maxsize=1)
def load_hydrogen_rules() -> HydrogenRules:
    return parse_hydrogen_rules(read_data_file(HYDROGEN_RULES))


@lru_cache(maxsize=1)
def load_ccd_geometry() -> CcdGeometry:
    """Table dérivée `ccd_hydrogens.yaml` (lue une fois)."""
    data = read_data_file(CCD_GEOMETRY)
    components = data.get("components")
    if not isinstance(components, dict) or not components:
        raise ReferenceDataError(f"{CCD_GEOMETRY} : aucun composant")
    source = str(data.get("source") or "").strip()
    if not source:
        raise ReferenceDataError(f"{CCD_GEOMETRY} : source absente")
    out: dict[str, IdealComponent] = {}
    for comp_id, raw in components.items():
        atoms = {
            str(name): IdealAtom(
                element=str(a["element"]).upper(),
                leaving=bool(a["leaving"]),
                aromatic=bool(a["aromatic"]),
                ideal=(float(a["ideal"][0]), float(a["ideal"][1]), float(a["ideal"][2])),
            )
            for name, a in raw["atoms"].items()
        }
        out[str(comp_id)] = IdealComponent(
            comp_id=str(comp_id),
            sha256=str(raw["sha256"]),
            atoms=MappingProxyType(atoms),
            bonds=tuple((str(a), str(b)) for a, b in raw["bonds"]),
        )
    return CcdGeometry(components=MappingProxyType(out), source=source)


# --- Inventaire attendu ---------------------------------------------------------------------


@dataclass(frozen=True)
class ResidueRole:
    """Ce qui décide des hydrogènes d'un résidu, hors géométrie."""

    comp_id: str
    first: bool = False
    """Premier acide aminé de la chaîne."""

    last: bool = False
    n_terminus: str = ""
    """Clé de l'extrémité N (seulement pour le premier résidu)."""

    c_terminus: str = ""
    n_state: str = ""
    """État du groupe N-terminal (module 2), pour `free_amine`."""

    c_state: str = ""
    side_chain_state: str = ""
    """État de la chaîne latérale (module 2), vide si non ionisable."""

    disulfide: bool = False
    cap: bool = False
    """Vrai pour un groupe terminal (ACE, NH2, NME)."""


@dataclass(frozen=True)
class ExpectedHydrogen:
    name: str
    parent: str
    placement: Placement
    ammonium: bool = False


def residue_roles(protonation: ProtonationResult) -> tuple[ResidueRole, ...]:
    """Rôle de chaque résidu du peptide protoné, groupes terminaux (ACE, NH2, NME) compris.

    Dans l'ordre de la chaîne : groupe N-terminal éventuel, acides aminés, groupe C-terminal
    éventuel. Les états viennent des affectations du module 2, les ponts du `Peptide`.
    """
    peptide = protonation.peptide
    states = {a.site: a.state for a in protonation.assignments}
    bonded = {p for pair in peptide.disulfides for p in pair}
    n_key, c_key = peptide.n_terminus.key, peptide.c_terminus.key
    count = len(peptide.residues)
    roles: list[ResidueRole] = []
    if n_key in CAP_COMPONENTS:
        roles.append(ResidueRole(CAP_COMPONENTS[n_key], cap=True))
    for position, residue in enumerate(peptide.residues, start=1):
        first, last = position == 1, position == count
        roles.append(
            ResidueRole(
                residue.code,
                first=first,
                last=last,
                n_terminus=n_key if first else "",
                c_terminus=c_key if last else "",
                n_state=states.get(N_TERMINUS_SITE, "") if first else "",
                c_state=states.get(C_TERMINUS_SITE, "") if last else "",
                side_chain_state=states.get(str(position), ""),
                disulfide=position in bonded,
            )
        )
    if c_key in CAP_COMPONENTS:
        roles.append(ResidueRole(CAP_COMPONENTS[c_key], cap=True))
    return tuple(roles)


def expected_hydrogens(
    role: ResidueRole, rules: HydrogenRules, ccd: CcdGeometry
) -> tuple[ExpectedHydrogen, ...]:
    """Hydrogènes attendus d'un résidu dans son rôle, avec leur porteur et leur placement.

    Lève `ChemistryError` pour un état refusé (Arg neutre) ou une extrémité dont l'état
    chimique n'est pas décidé, et `ReferenceDataError` pour un composant hors CCD versionné.
    """
    comp = ccd.get(role.comp_id)
    if comp is None:
        raise ReferenceDataError(
            f"{role.comp_id} : composant absent du CCD versionné, hydrogènes non plaçables"
        )
    if role.cap:
        return _cap_hydrogens(role, comp, rules)
    removed: set[str] = set()
    if role.side_chain_state:
        rule = rules.states.get(role.side_chain_state)
        if rule is None:
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : état {role.side_chain_state!r} sans règle d'hydrogènes"
            )
        if rule.refuse:
            raise ChemistryError(f"{role.comp_id} : {rule.refuse}")
        removed.update(rule.remove)
    if role.disulfide:
        removed.update(rules.disulfide_removes.get(role.comp_id, ()))
    out: list[ExpectedHydrogen] = []
    backbone = rules.backbone_hydrogen
    for name in comp.hydrogens(leaving=False):
        if name in removed:
            continue
        parent = comp.parent(name)
        if name == backbone and parent == "N":
            if role.first:
                continue  # remplacé par les hydrogènes de l'extrémité N
            out.append(ExpectedHydrogen(name, "N", Placement.BISECTOR))
            continue
        ammonium = (role.comp_id, parent, role.side_chain_state) in rules.ammonium_atoms
        out.append(ExpectedHydrogen(name, parent, Placement.CCD, ammonium))
    if role.first:
        out = _n_terminal(role, comp, rules) + out
    if role.last:
        out += _c_terminal(role, rules)
    for name in removed:
        if name not in comp.atoms:
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : {name} à retirer de {role.comp_id}, absent du CCD"
            )
    return tuple(out)


def _n_terminal(
    role: ResidueRole, comp: IdealComponent, rules: HydrogenRules
) -> list[ExpectedHydrogen]:
    key = role.n_terminus
    backbone = comp.atoms.get(rules.backbone_hydrogen)
    if backbone is None:
        raise ReferenceDataError(
            f"{role.comp_id} : pas d'hydrogène {rules.backbone_hydrogen} sur N dans le CCD ; "
            "hydrogènes de l'azote N-terminal non déterminés"
        )
    # PRO, HYP : l'H de l'azote est partant dans le CCD, l'azote porte un cycle.
    ring = backbone.leaving
    if key in CAP_COMPONENTS:
        if ring:
            return []
        return [ExpectedHydrogen(rules.backbone_hydrogen, "N", Placement.BISECTOR)]
    if key != FREE_AMINE:
        raise ChemistryError(
            f"{role.comp_id} N-terminal : extrémité {key or 'non déclarée'!r}, dont l'état "
            "chimique ne fixe pas les hydrogènes de l'azote ; aucun choix par défaut"
        )
    if role.n_state == NTERM_PROTONATED:
        if ring:
            return [
                ExpectedHydrogen(n, "N", Placement.PROLINE_AMMONIUM)
                for n in rules.nterm_proline_ammonium_names
            ]
        ammonium = ("*" + FREE_AMINE, "N", NTERM_PROTONATED) in rules.ammonium_atoms
        return [
            ExpectedHydrogen(n, "N", Placement.NTERM_AMMONIUM, ammonium)
            for n in rules.nterm_ammonium_names
        ]
    if role.n_state == NTERM_DEPROTONATED:
        names = (rules.backbone_hydrogen,) if ring else rules.nterm_amine_names
        for name in names:
            if name not in comp.atoms:
                raise ReferenceDataError(f"{role.comp_id} : {name} absent du CCD")
        return [ExpectedHydrogen(n, "N", Placement.CCD) for n in names]
    raise ChemistryError(
        f"{role.comp_id} N-terminal : amine libre sans état de protonation décidé "
        f"({role.n_state or 'aucun'})"
    )


def _c_terminal(role: ResidueRole, rules: HydrogenRules) -> list[ExpectedHydrogen]:
    key = role.c_terminus
    if key in CAP_COMPONENTS:
        return []
    if key != FREE_ACID:
        raise ChemistryError(
            f"{role.comp_id} C-terminal : extrémité {key or 'non déclarée'!r}, dont l'état "
            "chimique ne fixe pas les hydrogènes ; aucun choix par défaut"
        )
    if role.c_state == CTERM_PROTONATED:
        return [ExpectedHydrogen(rules.cterm_acid_hydrogen, "OXT", Placement.CCD)]
    if role.c_state == CTERM_DEPROTONATED:
        return []
    raise ChemistryError(
        f"{role.comp_id} C-terminal : acide libre sans état de protonation décidé "
        f"({role.c_state or 'aucun'})"
    )


def _cap_hydrogens(
    role: ResidueRole, comp: IdealComponent, rules: HydrogenRules
) -> tuple[ExpectedHydrogen, ...]:
    removed = rules.removed_in_chain.get(role.comp_id, {})
    unknown = sorted(set(removed) - set(comp.hydrogens(leaving=False)))
    if unknown:
        raise ReferenceDataError(
            f"{HYDROGEN_RULES} : removed_in_chain {role.comp_id} : {', '.join(unknown)} n'est "
            "pas un hydrogène non partant du CCD"
        )
    out: list[ExpectedHydrogen] = []
    for name in comp.hydrogens(leaving=False):
        if name in removed:
            continue
        parent = comp.parent(name)
        if role.comp_id == CAP_COMPONENTS[AMIDE]:
            out.append(ExpectedHydrogen(name, parent, Placement.AMIDE_CAP))
        elif (
            name == rules.methylamide_cap_hydrogen and role.comp_id == CAP_COMPONENTS[N_METHYLAMIDE]
        ):
            out.append(ExpectedHydrogen(name, parent, Placement.BISECTOR))
        else:
            out.append(ExpectedHydrogen(name, parent, Placement.CCD))
    if role.comp_id == CAP_COMPONENTS[AMIDE]:
        names = {h.name for h in out}
        if names != {rules.amide_cap_anti, rules.amide_cap_syn}:
            raise ReferenceDataError(
                f"{HYDROGEN_RULES} : noms du NH2 terminal {sorted(names)} contre le CCD"
            )
    return tuple(out)
