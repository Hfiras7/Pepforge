"""Validation de l'étape 11A (M11A.2) : les vingt acides aminés standards lus comme fragments,
comparés aux composants du CCD versionnés, sur la **topologie seule**.

Instruction de Firas du 26 décembre 2026. Le CCD est la source indépendante à laquelle le
projet se fie déjà depuis le module 4 (atomes, liaisons, centres R/S) ; l'incident des
hydrogènes d'amide d'Asn et de Gln (étape 6) portait sur les **coordonnées idéales**, pas sur
la topologie, et ne s'y oppose donc pas.

BASE DE COMPARAISON, DÉCLARÉE AVANT TOUTE MESURE
------------------------------------------------
Un composant du CCD est un résidu décrit **avec ses atomes partants** ; un fragment lu depuis
un SMILES est une molécule. Comparer l'un à l'autre sans le dire serait comparer deux objets
différents. La base retenue est donc :

    la **molécule d'acide aminé libre** — le composant du CCD pris avec TOUS ses atomes,
    atomes partants compris (OXT, HXT, H2 ; H pour PRO), c'est-à-dire H2N–CHR–COOH.

Pourquoi celle-là, et pas le résidu en chaîne (composant moins atomes partants) : pour les
vingt standards, le composant complet **est** exactement la molécule d'acide aminé libre, donc
les deux objets coïncident sans qu'aucun des deux soit amputé. Le résidu en chaîne, lui,
n'existe comme molécule que coiffé, ce qui ajouterait à la comparaison deux groupes terminaux
que le CCD ne décrit pas dans le même composant. Aucun atome n'est retiré d'un côté ni ajouté
de l'autre pour faire coïncider les deux descriptions, et **un écart qui viendrait de la base
serait un écart, pas une exception**.

Ce qui est comparé, atome par atome et liaison par liaison, la clé étant le nom d'atome :

1. l'élément de chaque atome ;
2. l'ensemble des liaisons (paires de noms), hydrogènes compris ;
3. l'ordre de Kekulé de chaque liaison (voir « Structures de Kekulé » ci-dessous) ;
4. la charge formelle de chaque atome, et la charge nette ;
5. les comptes : atomes lourds, hydrogènes, liaisons ;
6. les atomes partants déclarés sur les deux ancrages, contre `pdbx_leaving_atom_flag`.

Ce qui n'est **pas** comparé, et pourquoi :

- les **coordonnées** : la comparaison est topologique (instruction) ;
- la **stéréochimie** : un template n'a pas de coordonnées, `fragment.stereochemistry` rend
  `NOT_VERIFIED`, et la configuration est jugée après construction 3D (`structure.chirality`).
  Les centres déclarés le sont d'après la perception de RDKit, faute de quoi la lecture serait
  refusée : cette validation ne mesure donc pas la configuration, et la lettre R ou S du CCD
  n'est jamais comparée (CYS est R, les dix-huit autres S, par priorité CIP) ;
- les **noms** eux-mêmes : ils viennent du CCD des deux côtés, ils sont la clé. Le **compte**
  d'hydrogènes par atome porteur, lui, est bien une mesure : la lecture exige un nom déclaré
  par hydrogène ajouté et refuse tout écart.

État de protonation : **lu** dans le CCD (`_chem_comp_atom.charge`), jamais choisi — amine
neutre, acide neutre, Lys ammonium, Arg guanidinium, His imidazolium ; charge nette 0 pour
dix-sept, +1 pour LYS, ARG et HIS.

Structures de Kekulé
--------------------
Le CCD donne, pour chaque cycle aromatique, **une** structure de Kekulé parmi les
descriptions équivalentes de la même molécule, et la kékulisation de RDKit en choisit une
elle aussi. Les deux peuvent différer sans qu'aucune soit fausse. La comparaison des ordres
est donc faite ainsi, déclaré d'avance :

- hors des cycles marqués aromatiques par le CCD : l'ordre de chaque liaison doit être
  identique ;
- dans un cycle marqué aromatique : le squelette de liaisons doit être identique, et le
  nombre de liaisons doubles doit être le même dans le cycle, chaque atome du cycle en
  portant au plus une. Une différence de ce type est rapportée résidu par résidu comme
  **équivalence de Kekulé**, jamais comme une égalité.

Usage : python validation/etape_11a_fragments.py
Résultats dans `validation/results/etape_11a_fragments.yaml`. Code de sortie : 0 si tous les
contrôles passent, 1 sinon. Aucun réseau, aucun outil externe.
"""

from __future__ import annotations

import hashlib
import platform
import sys
from pathlib import Path
from typing import Any

import gemmi
import yaml
from provenance import git_output, modified_paths

from pepforge.core.residue_template import (
    AnchorSite,
    BondOrder,
    ResidueTemplate,
    StereoCenter,
    StereoTag,
    TemplateAnchor,
)
from pepforge.exceptions import PepForgeError
from pepforge.io.fragment import (
    AromaticityDeclaration,
    FragmentDeclaration,
    FragmentFormat,
    HydrogenDeclaration,
    library_version,
    read_fragment,
)

ROOT = Path(__file__).resolve().parent.parent
CCD_DIR = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd"
DECLARATION = ROOT / "validation" / "data" / "etape_11a_fragments_declaration.yaml"
OUTPUT = ROOT / "validation" / "results" / "etape_11a_fragments.yaml"

CCD_ORDERS = {"SING": BondOrder.SINGLE, "DOUB": BondOrder.DOUBLE, "TRIP": BondOrder.TRIPLE}
"""`_chem_comp_bond.value_order` → ordre de Kekulé. Aucune autre valeur n'est acceptée."""


class Ledger:
    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []

    def check(self, name: str, ok: bool, observed: object = None) -> None:
        self.checks.append({"check": name, "ok": bool(ok), "observed": observed})


class CcdComponent:
    """Topologie d'un composant du CCD, atomes partants compris, lue telle quelle."""

    def __init__(self, path: Path) -> None:
        block = gemmi.cif.read(str(path)).sole_block()
        self.elements: dict[str, str] = {}
        self.charges: dict[str, int] = {}
        self.leaving: set[str] = set()
        for row in block.find(
            "_chem_comp_atom.", ["atom_id", "type_symbol", "charge", "pdbx_leaving_atom_flag"]
        ):
            name = str(row[0]).strip('"')
            self.elements[name] = str(row[1]).capitalize()
            self.charges[name] = int(row[2]) if str(row[2]) not in ("?", ".") else 0
            if str(row[3]) == "Y":
                self.leaving.add(name)
        self.stereo_config: dict[str, str] = {}
        for row in block.find("_chem_comp_atom.", ["atom_id", "pdbx_stereo_config"]):
            if str(row[1]) in ("R", "S"):
                self.stereo_config[str(row[0]).strip('"')] = str(row[1])
        self.bonds: dict[frozenset[str], BondOrder] = {}
        self.aromatic: set[frozenset[str]] = set()
        for row in block.find(
            "_chem_comp_bond.",
            ["atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag"],
        ):
            first, second = str(row[0]).strip('"'), str(row[1]).strip('"')
            order = CCD_ORDERS.get(str(row[2]))
            if order is None:
                raise ValueError(f"{path.name} : ordre de liaison inconnu {row[2]!r}")
            pair = frozenset((first, second))
            self.bonds[pair] = order
            if str(row[3]) == "Y":
                self.aromatic.add(pair)

    @property
    def heavy(self) -> set[str]:
        return {name for name, element in self.elements.items() if element != "H"}

    @property
    def hydrogens(self) -> set[str]:
        return {name for name, element in self.elements.items() if element == "H"}

    def hydrogens_by_carrier(self) -> dict[str, tuple[str, ...]]:
        """Hydrogènes du CCD par atome porteur, dans l'ordre du bloc d'atomes."""
        carriers: dict[str, list[str]] = {}
        order = list(self.elements)
        for pair in self.bonds:
            first, second = sorted(pair, key=order.index)
            for atom, other in ((first, second), (second, first)):
                if self.elements[atom] == "H":
                    carriers.setdefault(other, []).append(atom)
        return {name: tuple(sorted(value, key=order.index)) for name, value in carriers.items()}

    def ring_bonds(self) -> list[set[frozenset[str]]]:
        """Systèmes aromatiques marqués par le CCD, comme composantes connexes de ces liaisons.

        Deux cycles accolés n'en font qu'un ici (l'indole du tryptophane, dix liaisons) : c'est
        bien la portée voulue, puisque la kékulisation se joue sur le système entier.
        """
        remaining = set(self.aromatic)
        rings: list[set[frozenset[str]]] = []
        while remaining:
            ring = {remaining.pop()}
            atoms = set(next(iter(ring)))
            grown = True
            while grown:
                grown = False
                for pair in sorted(remaining, key=sorted):
                    if pair & atoms:
                        ring.add(pair)
                        atoms |= set(pair)
                        remaining.discard(pair)
                        grown = True
            rings.append(ring)
        return rings


def _declaration(code: str, entry: dict[str, Any], ccd: CcdComponent) -> FragmentDeclaration:
    names = tuple(str(name) for name in entry["atom_names"])
    # Les ancrages et leurs atomes partants sont **déclarés** (fichier de déclaration), jamais
    # lus dans la référence : les tirer du CCD rendrait la comparaison des atomes partants
    # circulaire de ce côté-là.
    declared = entry["anchors"]
    anchors = (
        TemplateAnchor(AnchorSite.N, "N", tuple(str(name) for name in declared["N"])),
        TemplateAnchor(AnchorSite.C, "C", tuple(str(name) for name in declared["C"])),
    )
    centers = tuple(
        StereoCenter(
            str(center["atom"]),
            tuple(str(name) for name in center["neighbors"]),
            StereoTag(str(center["tag"])),
        )
        for center in entry["stereo"]
    )
    aromaticity = (
        AromaticityDeclaration.KEKULE_DECLARED
        if ccd.aromatic
        else AromaticityDeclaration.NONE_EXPECTED
    )
    return FragmentDeclaration(
        code=code,
        label=f"{code} libre (H2N–CHR–COOH), base de comparaison du CCD",
        atom_names=names,
        anchors=anchors,
        net_charge=int(entry["net_charge"]),
        hydrogens=HydrogenDeclaration.IMPLICIT_FROM_FORMAT,
        aromaticity=aromaticity,
        added_hydrogen_names={
            carrier: value
            for carrier, value in ccd.hydrogens_by_carrier().items()
            if carrier in names
        },
        stereo_centers=centers,
    )


def _cip_labels(smiles: str, names: tuple[str, ...]) -> dict[str, str]:
    """Étiquettes CIP calculées par RDKit sur le graphe, pour la **note sans verdict**.

    Seul endroit de ce script qui importe RDKit directement (la lecture du fragment passe par
    `pepforge.io.fragment`, le seul module de `src/` qui le voie). Cette note n'entre pas dans
    la comparaison : les lettres R et S ne sont pas comparées, puisqu'elles dépendent des
    priorités CIP et non de la configuration (CYS est R et les dix-huit autres S, tous en L).
    Elle sert à montrer que les SMILES déclarés sont bien les formes L ; une différence avec
    `pdbx_stereo_config` du CCD signifierait un SMILES déclaré faux, à corriger, jamais à
    excuser.
    """
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    rdCIPLabeler.AssignCIPLabels(mol)
    labels: dict[str, str] = {}
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels[names[int(atom.GetIdx())]] = str(atom.GetProp("_CIPCode"))
    return labels


def _kekule_equivalent(
    template: ResidueTemplate, ccd: CcdComponent, ring: set[frozenset[str]]
) -> bool:
    """Deux structures de Kekulé d'un même cycle : critère déclaré dans la docstring."""
    read = {bond.pair: bond.order for bond in template.bonds}
    atoms = {name for pair in ring for name in pair}
    ccd_doubles = [pair for pair in ring if ccd.bonds[pair] is BondOrder.DOUBLE]
    read_doubles = [pair for pair in ring if read.get(pair) is BondOrder.DOUBLE]
    if len(ccd_doubles) != len(read_doubles):
        return False
    # La règle est appliquée **aux deux faces** : une référence dont le cycle ne serait plus une
    # structure de Kekulé valable (deux doubles sur un même atome, ou un ordre autre) serait
    # sinon absorbée comme une « équivalence », alors que c'est un écart.
    for doubles in (read_doubles, ccd_doubles):
        for name in atoms:
            if len([pair for pair in doubles if name in pair]) > 1:
                return False
    return all(
        read.get(pair) in (BondOrder.SINGLE, BondOrder.DOUBLE)
        and ccd.bonds[pair] in (BondOrder.SINGLE, BondOrder.DOUBLE)
        for pair in ring
    )


def _compare(code: str, template: ResidueTemplate, ccd: CcdComponent) -> dict[str, Any]:
    """Comparaison déclarée, terme à terme. Aucun écart n'est absorbé."""
    read_elements = {atom.name: atom.element for atom in template.atoms}
    read_charges = {atom.name: atom.formal_charge for atom in template.atoms}
    read_bonds = {bond.pair: bond.order for bond in template.bonds}
    gaps: list[str] = []

    missing = sorted(set(ccd.elements) - set(read_elements))
    extra = sorted(set(read_elements) - set(ccd.elements))
    if missing:
        gaps.append(f"atomes du CCD absents du fragment : {', '.join(missing)}")
    if extra:
        gaps.append(f"atomes du fragment absents du CCD : {', '.join(extra)}")
    for name in sorted(set(ccd.elements) & set(read_elements)):
        if read_elements[name] != ccd.elements[name]:
            gaps.append(f"{name} : élément {read_elements[name]} lu, {ccd.elements[name]} au CCD")
        if read_charges[name] != ccd.charges[name]:
            gaps.append(
                f"{name} : charge formelle {read_charges[name]} lue, {ccd.charges[name]} au CCD"
            )

    absent = sorted(ccd.bonds.keys() - read_bonds.keys(), key=sorted)
    added = sorted(read_bonds.keys() - ccd.bonds.keys(), key=sorted)
    if absent:
        gaps.append("liaisons du CCD absentes : " + ", ".join("–".join(sorted(p)) for p in absent))
    if added:
        gaps.append("liaisons en trop : " + ", ".join("–".join(sorted(p)) for p in added))

    rings = ccd.ring_bonds()
    ring_of = {pair: index for index, ring in enumerate(rings) for pair in ring}
    kekule: list[str] = []
    differing: set[int] = set()
    for pair in sorted(ccd.bonds.keys() & read_bonds.keys(), key=sorted):
        if read_bonds[pair] is ccd.bonds[pair]:
            continue
        label = "–".join(sorted(pair))
        index = ring_of.get(pair)
        if index is None:
            gaps.append(
                f"{label} : ordre {read_bonds[pair]} lu, {ccd.bonds[pair]} au CCD "
                "(hors cycle aromatique)"
            )
        else:
            kekule.append(f"{label} : {read_bonds[pair]} lu, {ccd.bonds[pair]} au CCD")
            differing.add(index)
    for index in sorted(differing):
        if not _kekule_equivalent(template, ccd, rings[index]):
            atoms = ", ".join(sorted({name for pair in rings[index] for name in pair}))
            gaps.append(f"système aromatique ({atoms}) : structures de Kekulé non équivalentes")

    if len(template.atoms) != len(ccd.elements):
        gaps.append(f"{len(template.atoms)} atomes lus, {len(ccd.elements)} au CCD")
    if len(template.bonds) != len(ccd.bonds):
        gaps.append(f"{len(template.bonds)} liaisons lues, {len(ccd.bonds)} au CCD")
    if template.net_charge != sum(ccd.charges.values()):
        gaps.append(f"charge nette {template.net_charge} lue, {sum(ccd.charges.values())} au CCD")
    declared_leaving = set(template.leaving_atoms)
    if declared_leaving != ccd.leaving:
        gaps.append(
            f"atomes partants déclarés {sorted(declared_leaving)}, "
            f"marqués partants au CCD {sorted(ccd.leaving)}"
        )

    return {
        "code": code,
        "atomes": len(template.atoms),
        "atomes_lourds": len([a for a in template.atoms if a.element != "H"]),
        "liaisons": len(template.bonds),
        "charge_nette": template.net_charge,
        "atomes_partants": sorted(declared_leaving),
        "équivalences_de_kekulé": kekule,
        "écarts": gaps,
    }


def main() -> int:
    declaration = yaml.safe_load(DECLARATION.read_text(encoding="utf-8"))
    ledger = Ledger()
    results: list[dict[str, Any]] = []
    for code, entry in sorted(declaration["residues"].items()):
        path = CCD_DIR / f"{code}.cif"
        ccd = CcdComponent(path)
        try:
            reading = read_fragment(
                str(entry["smiles"]), _declaration(code, entry, ccd), FragmentFormat.SMILES
            )
        except PepForgeError as error:
            ledger.check(
                f"{code} : lecture du fragment", False, f"{type(error).__name__} : {error}"
            )
            results.append({"code": code, "refus": f"{type(error).__name__} : {error}"})
            continue
        ledger.check(f"{code} : lecture du fragment", True, reading.library)
        outcome = _compare(code, reading.template, ccd)
        outcome["sha256_cif"] = hashlib.sha256(path.read_bytes()).hexdigest()
        labels = _cip_labels(str(entry["smiles"]), tuple(str(name) for name in entry["atom_names"]))
        outcome["note_sans_verdict_cip"] = {
            "rdkit": labels,
            "ccd_pdbx_stereo_config": dict(ccd.stereo_config),
            "accord": labels == ccd.stereo_config,
            "portée": (
                "note, sans verdict : les lettres ne sont pas comparées (elles dépendent des "
                "priorités CIP, pas de la configuration) ; la configuration est jugée après "
                "construction 3D par structure.chirality"
            ),
        }
        outcome["perceptions"] = list(reading.perceptions)
        results.append(outcome)
        ledger.check(
            f"{code} : topologie identique au composant du CCD",
            not outcome["écarts"],
            outcome["écarts"] or "aucun écart",
        )

    disagreeing = [
        outcome["code"]
        for outcome in results
        if "note_sans_verdict_cip" in outcome and not outcome["note_sans_verdict_cip"]["accord"]
    ]
    porcelain = git_output(ROOT, "status", "--porcelain")
    payload = {
        "provenance": {
            "script": "validation/etape_11a_fragments.py",
            "declaration": str(DECLARATION.relative_to(ROOT)),
            "declaration_sha256": hashlib.sha256(DECLARATION.read_bytes()).hexdigest(),
            "ccd_provenance": "src/pepforge/residues/data/ccd/provenance.md",
            "rdkit": library_version(),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "head": git_output(ROOT, "rev-parse", "HEAD"),
            "modified_paths": modified_paths(porcelain) if porcelain is not None else None,
        },
        "basis": (
            "molécule d'acide aminé libre = composant du CCD avec tous ses atomes, atomes "
            "partants compris ; topologie seule (éléments, liaisons, ordres de Kekulé, "
            "charges formelles, comptes, atomes partants)"
        ),
        "residues": results,
        "note_sans_verdict_désaccords_cip": disagreeing,
        "checks": ledger.checks,
        "passed": sum(1 for c in ledger.checks if c["ok"]),
        "failed": [c["check"] for c in ledger.checks if not c["ok"]],
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    print(f"{payload['passed']}/{len(ledger.checks)} contrôles réussis")
    for name in payload["failed"]:
        print(f"  ÉCHEC {name}")
    if disagreeing:
        # Dit à l'écran, **sans verdict et sans changer le code de sortie** : la configuration
        # n'est pas jugée ici (topologie seule). Un désaccord signifie un SMILES déclaré faux,
        # à corriger ; il ne doit pas pour autant se lire comme un contrôle en échec.
        print(
            "  NOTE SANS VERDICT désaccord des étiquettes CIP avec le CCD : "
            + ", ".join(disagreeing)
            + " (SMILES déclaré à corriger ; la configuration est jugée par "
            "structure.chirality, après construction 3D)"
        )
    return 1 if payload["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
