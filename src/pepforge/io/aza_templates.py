"""Lecture des templates de résidus aza-β³ versionnés (étape 11B, M11B.1).

Les déclarations sont dans `residues/data/aza_templates.yaml` ; ce module les relit avec
`read_fragment` (étape 11A) et vérifie la convention de nommage du squelette aza. Rien n'est
deviné : un code inconnu, une déclaration incomplète ou un squelette qui ne porte pas les
quatre atomes attendus est refusé par une erreur nommée.

Ce module vit dans `io` parce que la lecture d'un fragment passe par RDKit, confiné à
`io/fragment.py` : `build` ne peut pas importer `io` (matrice de dépendances), et reçoit donc
le `ResidueTemplate` — un objet de `core` — de son appelant.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache
from typing import Any

from pepforge.core.residue_template import (
    AnchorSite,
    BondOrder,
    ResidueTemplate,
    TemplateAnchor,
)
from pepforge.exceptions import ConfigurationError, ReferenceDataError
from pepforge.io.fragment import (
    AromaticityDeclaration,
    FragmentDeclaration,
    FragmentFormat,
    FragmentReading,
    HydrogenDeclaration,
    read_fragment,
)
from pepforge.residues.library import read_data_file

AZA_TEMPLATES = "aza_templates.yaml"

BACKBONE_N = "N"
"""Azote d'amide du résidu aza : il porte la liaison vers C(i−1)."""

BACKBONE_NX = "NX"
"""Azote substitué, pyramidal : il porte la chaîne latérale."""

BACKBONE_CA = "CA"
"""Le CH2 du squelette aza-β³."""

BACKBONE_C = "C"
"""Carbone du carbonyle."""

CARBONYL_O = "O"
ACID_OXT = "OXT"

AZA_BACKBONE_NAMES: tuple[str, ...] = (BACKBONE_N, BACKBONE_NX, BACKBONE_CA, BACKBONE_C)
"""Les quatre atomes de squelette d'un résidu aza-β³, dans l'ordre N vers C.

C'est le fait central de l'étape 11B : quatre atomes au lieu de trois, donc trois torsions.
"""

AZA_BACKBONE_BONDS: tuple[tuple[str, str], ...] = (
    (BACKBONE_N, BACKBONE_NX),
    (BACKBONE_NX, BACKBONE_CA),
    (BACKBONE_CA, BACKBONE_C),
)

_HYDROGEN_POLICIES = {policy.value: policy for policy in HydrogenDeclaration}
_AROMATICITY_POLICIES = {policy.value: policy for policy in AromaticityDeclaration}
_ANCHOR_SITES = {site.value.upper(): site for site in AnchorSite}


@dataclass(frozen=True)
class AzaTemplate:
    """Un template aza-β³ lu, avec ce que la lecture a établi sur son squelette."""

    reading: FragmentReading
    side_chain_root: str | None
    """Premier atome de la chaîne latérale, porté par NX, déduit des liaisons lues.

    `None` pour un résidu sans chaîne latérale (AZGL) : son NX porte un hydrogène.
    """

    source: str
    """Provenance déclarée du template, recopiée dans le journal et le rapport."""

    @property
    def template(self) -> ResidueTemplate:
        return self.reading.template

    @property
    def code(self) -> str:
        return self.reading.template.code

    def side_chain_atoms(self) -> tuple[str, ...]:
        """Atomes lourds de la chaîne latérale, à partir de sa racine, hors squelette.

        Parcours des liaisons du template depuis la racine, sans jamais traverser NX : ce que
        la chaîne latérale contient est lu dans le template, jamais supposé d'un nom.
        """
        if self.side_chain_root is None:
            return ()
        template = self.template
        leaving = template.leaving_atoms
        seen = {BACKBONE_NX}
        order: list[str] = []
        stack = [self.side_chain_root]
        while stack:
            name = stack.pop(0)
            if name in seen:
                continue
            seen.add(name)
            atom = template.atom(name)
            if atom.element == "H" or name in leaving:
                continue
            order.append(name)
            stack.extend(n for n in template.neighbors_of(name) if n not in seen)
        return tuple(order)


def _mapping(raw: object, where: str) -> Mapping[str, Any]:
    if not isinstance(raw, Mapping):
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {where} : dictionnaire attendu")
    return {str(key): value for key, value in raw.items()}


def _names(raw: object, where: str) -> tuple[str, ...]:
    if not isinstance(raw, list) or not all(isinstance(name, str) and name for name in raw):
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {where} : liste de noms attendue")
    return tuple(raw)


def _declaration(code: str, entry: Mapping[str, Any]) -> tuple[FragmentDeclaration, str, str]:
    where = f"templates.{code}"
    unknown = sorted(
        set(entry)
        - {
            "label",
            "smiles",
            "atom_names",
            "net_charge",
            "hydrogens",
            "aromaticity",
            "added_hydrogen_names",
            "anchors",
            "source",
        }
    )
    if unknown:
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {where} : clé(s) inconnue(s) {unknown}")
    label = entry.get("label")
    smiles = entry.get("smiles")
    source = entry.get("source")
    texts: dict[str, str] = {}
    for key, value in (("label", label), ("smiles", smiles), ("source", source)):
        # Les trois champs sont relus dans `texts` plutôt que resserrés par un `assert` de
        # typage : un `assert` disparaît sous `python -O` (décision de Firas du 24 décembre
        # 2026, règle 5), et la boucle serait alors le seul contrôle restant.
        if not isinstance(value, str) or not value.strip():
            raise ReferenceDataError(f"{AZA_TEMPLATES} : {where}.{key} absent ou vide")
        texts[key] = value
    label, smiles, source = texts["label"], texts["smiles"], texts["source"]
    charge = entry.get("net_charge")
    if isinstance(charge, bool) or not isinstance(charge, int):
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {where}.net_charge : entier attendu")
    hydrogens = _HYDROGEN_POLICIES.get(str(entry.get("hydrogens")))
    if hydrogens is None:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {where}.hydrogens : politique inconnue "
            f"(attendues : {', '.join(sorted(_HYDROGEN_POLICIES))})"
        )
    aromaticity = _AROMATICITY_POLICIES.get(str(entry.get("aromaticity")))
    if aromaticity is None:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {where}.aromaticity : politique inconnue "
            f"(attendues : {', '.join(sorted(_AROMATICITY_POLICIES))})"
        )
    added_raw = _mapping(entry.get("added_hydrogen_names", {}), f"{where}.added_hydrogen_names")
    added = {
        parent: _names(value, f"{where}.added_hydrogen_names.{parent}")
        for parent, value in added_raw.items()
    }
    anchors_raw = _mapping(entry.get("anchors"), f"{where}.anchors")
    missing = sorted(set(_ANCHOR_SITES) - set(anchors_raw))
    if missing:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {where}.anchors : ancrage(s) absent(s) {missing}"
        )
    anchors: list[TemplateAnchor] = []
    for key in sorted(anchors_raw):
        site = _ANCHOR_SITES.get(key.upper())
        if site is None:
            raise ReferenceDataError(f"{AZA_TEMPLATES} : {where}.anchors : site {key!r} inconnu")
        value = _mapping(anchors_raw[key], f"{where}.anchors.{key}")
        atom = value.get("atom")
        if not isinstance(atom, str) or not atom:
            raise ReferenceDataError(f"{AZA_TEMPLATES} : {where}.anchors.{key}.atom absent")
        leaving = _names(value.get("leaving", []), f"{where}.anchors.{key}.leaving")
        anchors.append(TemplateAnchor(site, atom, leaving))
    declaration = FragmentDeclaration(
        code=code,
        label=label,
        atom_names=_names(entry.get("atom_names"), f"{where}.atom_names"),
        anchors=tuple(anchors),
        net_charge=charge,
        hydrogens=hydrogens,
        aromaticity=aromaticity,
        added_hydrogen_names=added,
    )
    return declaration, smiles, source


def _check_backbone(template: ResidueTemplate) -> str | None:
    """Vérifie la convention de nommage du squelette aza et déduit la chaîne latérale."""
    code = template.code
    names = {atom.name for atom in template.atoms}
    missing = [name for name in (*AZA_BACKBONE_NAMES, CARBONYL_O) if name not in names]
    if missing:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {code} : atome(s) de squelette absent(s) {missing} ; "
            f"un résidu aza-β³ nomme son squelette {', '.join(AZA_BACKBONE_NAMES)} "
            "(convention de nommage de l'étape 11B)"
        )
    for first, second in AZA_BACKBONE_BONDS:
        if second not in template.neighbors_of(first):
            raise ReferenceDataError(
                f"{AZA_TEMPLATES} : {code} : liaison de squelette {first}–{second} absente ; "
                "le squelette aza-β³ est N–NX–CA–C"
            )
    for name, element in (
        (BACKBONE_N, "N"),
        (BACKBONE_NX, "N"),
        (BACKBONE_CA, "C"),
        (BACKBONE_C, "C"),
        (CARBONYL_O, "O"),
    ):
        found = template.atom(name).element
        if found != element:
            raise ReferenceDataError(
                f"{AZA_TEMPLATES} : {code} : {name} est un atome {found}, {element} attendu"
            )
    if CARBONYL_O not in template.neighbors_of(BACKBONE_C):
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {code} : liaison C–O absente")
    double = [
        bond
        for bond in template.bonds
        if bond.pair == frozenset({BACKBONE_C, CARBONYL_O}) and bond.order is BondOrder.DOUBLE
    ]
    if not double:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {code} : la liaison C–O n'est pas une double liaison"
        )
    if template.anchor(AnchorSite.N).atom != BACKBONE_N:
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {code} : l'ancrage N doit porter sur N")
    if template.anchor(AnchorSite.C).atom != BACKBONE_C:
        raise ReferenceDataError(f"{AZA_TEMPLATES} : {code} : l'ancrage C doit porter sur C")
    leaving = template.leaving_atoms
    roots = sorted(
        name
        for name in template.neighbors_of(BACKBONE_NX)
        if name not in (BACKBONE_N, BACKBONE_CA)
        and name not in leaving
        and template.atom(name).element != "H"
    )
    if len(roots) > 1:
        raise ReferenceDataError(
            f"{AZA_TEMPLATES} : {code} : NX porte plusieurs chaînes latérales ({roots}) ; "
            "un résidu aza-β³ en porte une au plus"
        )
    return roots[0] if roots else None


def available_aza_codes() -> tuple[str, ...]:
    """Codes des templates aza déclarés, dans l'ordre du fichier."""
    data = read_data_file(AZA_TEMPLATES)
    return tuple(_mapping(data.get("templates"), "templates"))


def read_aza_template(code: str) -> AzaTemplate:
    """Lit le template aza déclaré sous ce code ; code inconnu : erreur nommée."""
    data = read_data_file(AZA_TEMPLATES)
    templates = _mapping(data.get("templates"), "templates")
    entry = templates.get(code)
    if entry is None:
        raise ConfigurationError(
            f"Résidu aza-β³ {code!r} inconnu ; templates déclarés : "
            f"{', '.join(sorted(templates))} ({AZA_TEMPLATES})"
        )
    declaration, smiles, source = _declaration(code, _mapping(entry, f"templates.{code}"))
    reading = read_fragment(smiles, declaration, FragmentFormat.SMILES)
    return AzaTemplate(reading, _check_backbone(reading.template), source)


@cache
def aza_template(code: str) -> AzaTemplate:
    """Template aza lu une fois par code."""
    return read_aza_template(code)
