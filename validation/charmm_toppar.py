"""Table dérivée du toppar CHARMM36m (étape 6, M6.1 ; Q-M6-9 de Firas).

Ce script lit, sans rien recopier à la main :

- les trois fichiers du toppar versionnés dans `src/pepforge/forcefields/data/charmm36m/`
  (SHA-256 contrôlés contre `SHA256SUMS` et contre les déclarations) ;
- les déclarations `src/pepforge/forcefields/data/charmm36m.yaml` (quelle entrée du toppar
  pour quelle clé de PepForge, et pourquoi) ;
- le CCD versionné, par sa table dérivée `residues/data/ccd_hydrogens.yaml` (atomes, partants,
  liaisons, coordonnées idéales), et les règles de nommage des hydrogènes de
  `residues/data/hydrogens.yaml` ;
- les charges formelles des états de `residues/data/ionizable_groups.yaml`.

Il écrit `src/pepforge/forcefields/data/charmm36m_names.yaml` : pour chaque entrée utilisée,
ses atomes (type, charge, ligne) ; pour chaque résidu et chaque extrémité, la correspondance
des noms d'atomes entre PepForge (CCD) et CHARMM. `tests/test_charmm36m.py` régénère la table
et la recompare au fichier versionné.

Règles (décisions de Firas, 5 décembre 2026) :

- la correspondance se décide par la **connectivité** (isomorphisme des graphes : éléments,
  nombre d'H par atome lourd, liaisons), jamais par la ressemblance des noms (Q-M6-6) ;
- parmi des atomes équivalents par la connectivité, de même type et de même charge CHARMM :
  identité si les noms sont les mêmes des deux côtés, sinon l'ordre des noms (Q-M6.0-2) ;
- deux H d'un même azote, de charges différentes : correspondance déclarée par la géométrie
  (cis ou trans à l'oxygène du carbonyle), relue des deux côtés (Q-M6.0-1 et Q-M6.0-3) ;
  sans déclaration, le script s'arrête ;
- la charge de chaque résidu, extrémités comprises, est recalculée depuis les charges du
  .rtf et comparée à la somme des charges formelles du module 2.

Usage :
    python validation/charmm_toppar.py            # compare la table au fichier versionné
    python validation/charmm_toppar.py --write    # réécrit la table

Code de sortie 1 si la table versionnée diffère de la table régénérée, 2 si une vérification
échoue (le message nomme l'entrée, la ligne et l'atome en cause).
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
from collections.abc import Hashable, Iterable
from decimal import Decimal
from math import atan2, degrees, sqrt
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[1]
FF_DATA = ROOT / "src" / "pepforge" / "forcefields" / "data"
RES_DATA = ROOT / "src" / "pepforge" / "residues" / "data"
DECLARATIONS = FF_DATA / "charmm36m.yaml"
TABLE = FF_DATA / "charmm36m_names.yaml"

HEADER = (
    "# Table DÉRIVÉE, ne pas modifier à la main : produite par validation/charmm_toppar.py\n"
    "# depuis le toppar versionné (charmm36m/, provenance.md), les déclarations\n"
    "# charmm36m.yaml et le CCD versionné ; recomparée par tests/test_charmm36m.py.\n"
)

# Les lignes MASS du .rtf ne portent pas d'élément : il se déduit de la masse lue, avec la
# classification déclarée dans charmm36m.yaml (`element_from_mass`, valeurs et source).


class TopparError(Exception):
    """Vérification du toppar en échec : le message nomme l'entrée, la ligne et l'atome."""


Node = Hashable


# --------------------------------------------------------------------------- lecture


def _fields(line: str) -> list[str]:
    return line.split("!")[0].split()


def element_of_types(
    lines: list[str], classification: dict[str, Any], strict: bool = True
) -> dict[str, str]:
    """Élément de chaque type ; `strict=False` (stream de l'eau et des ions) marque `?` une
    masse hors des cinq éléments du .rtf, et l'entrée lue ne doit alors pas l'utiliser."""
    masses = {str(e): float(m) for e, m in classification["masses"].items()}
    tolerance = float(classification["tolerance"])
    out: dict[str, str] = {}
    for number, line in enumerate(lines, 1):
        f = _fields(line)
        if f and f[0].upper() == "MASS":
            mass = float(f[3])
            hits = [e for e, m in masses.items() if abs(m - mass) <= tolerance]
            if len(hits) != 1 and not strict:
                out[f[2]] = "?"
                continue
            if len(hits) != 1:
                raise TopparError(
                    f"ligne {number} : masse {mass} du type {f[2]}, élément non déterminé "
                    f"(candidats : {', '.join(hits) or 'aucun'})"
                )
            out[f[2]] = hits[0]
    return out


def parse_entries(text: str, types: dict[str, str]) -> dict[str, dict[str, Any]]:
    """RESI et PRES d'un fichier CHARMM : atomes, liaisons, suppressions, CMAP, IC."""
    lines = text.splitlines()
    entries: dict[str, dict[str, Any]] = {}
    current: dict[str, Any] | None = None
    for number, line in enumerate(lines, 1):
        f = _fields(line)
        if not f:
            continue
        key = f[0].upper()
        if key in ("RESI", "PRES"):
            if f[1] in entries:
                raise TopparError(f"ligne {number} : {f[1]} défini deux fois")
            current = {
                "kind": key,
                "line": number,
                "charge": f[2],
                "atoms": {},
                "bonds": [],
                "deletes": [],
                "cmap_lines": [],
                "ic": [],
            }
            entries[f[1]] = current
        elif key == "END":
            current = None
        elif current is None:
            continue
        elif key == "ATOM":
            name, typ, charge = f[1], f[2], f[3]
            if typ not in types:
                raise TopparError(f"ligne {number} : type {typ} de {name} sans ligne MASS")
            Decimal(charge)  # charge lisible, sinon InvalidOperation nommée par la ligne
            current["atoms"][name] = {
                "type": typ,
                "charge": charge,
                "line": number,
                "element": types[typ],
            }
        elif key in ("BOND", "DOUBLE", "TRIPLE"):
            if len(f) % 2 != 1:
                raise TopparError(f"ligne {number} : liaison incomplète")
            for i in range(1, len(f), 2):
                current["bonds"].append((f[i], f[i + 1]))
        elif key == "DELETE":
            if len(f) < 3:
                raise TopparError(f"ligne {number} : DELETE non lu ({line.strip()!r})")
            # Seul DELETE ATOM change les atomes ; DELETE ACCE/DONO ne touche que les listes
            # de donneurs et d'accepteurs, hors du périmètre de la table.
            if f[1].upper() == "ATOM":
                current["deletes"].append(f[2])
        elif key == "CMAP":
            current["cmap_lines"].append(number)
        elif key == "IC":
            atoms = [a.lstrip("*") for a in f[1:5]]
            current["ic"].append({"atoms": atoms, "dihedral": float(f[7]), "line": number})
    return entries


def read_toppar(
    declarations: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any], list[str], list[str]]:
    """Contrôle les SHA-256, puis lit le .rtf et le stream de l'eau."""
    sums: dict[str, str] = {}
    for row in (FF_DATA / "charmm36m" / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = row.split()
        sums[name] = digest
    texts: dict[str, str] = {}
    for role, spec in declarations["toppar"]["files"].items():
        path = FF_DATA / spec["path"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != spec["sha256"] or sums.get(path.name) != digest:
            raise TopparError(
                f"{spec['path']} : SHA-256 {digest} différent des déclarations ou de SHA256SUMS"
            )
        texts[role] = path.read_bytes().decode("utf-8")
        first, last = spec["references_lines"]
        lines = texts[role].splitlines()
        if "references" not in lines[first - 1] or not lines[last - 1].startswith("!"):
            raise TopparError(f"{spec['path']} : lignes {first}-{last} ne sont pas ses références")
        for key in spec["sources"]:
            if key not in declarations["sources"]:
                raise TopparError(f"{spec['path']} : source {key} non déclarée")
    classification = declarations["element_from_mass"]
    rtf_lines = texts["topology"].splitlines()
    types = element_of_types(rtf_lines, classification)
    water_lines = texts["water_ions"].splitlines()
    types_water = element_of_types(water_lines, classification, strict=False)
    return (
        parse_entries(texts["topology"], types),
        parse_entries(texts["water_ions"], {**types, **types_water}),
        rtf_lines,
        water_lines,
    )


# --------------------------------------------------------------------------- graphes


class Graph:
    """Atomes (élément) et liaisons ; un nœud est un nom ou un couple (site, nom)."""

    def __init__(self) -> None:
        self.element: dict[Node, str] = {}
        self.adjacent: dict[Node, set[Node]] = {}

    def add(self, node: Node, element: str) -> None:
        self.element[node] = element
        self.adjacent.setdefault(node, set())

    def remove(self, node: Node) -> None:
        for other in self.adjacent.pop(node):
            self.adjacent[other].discard(node)
        del self.element[node]

    def bond(self, a: Node, b: Node) -> None:
        if a not in self.element or b not in self.element:
            raise TopparError(f"liaison {a}–{b} vers un atome absent")
        self.adjacent[a].add(b)
        self.adjacent[b].add(a)

    def hydrogens(self, node: Node) -> list[Node]:
        return [n for n in self.adjacent[node] if self.element[n] == "H"]

    def heavy(self) -> list[Node]:
        return [n for n, e in self.element.items() if e != "H"]


def label(g: Graph, node: Node) -> tuple[str, int, tuple[str, ...]]:
    return (
        g.element[node],
        len(g.hydrogens(node)),
        tuple(sorted(g.element[n] for n in g.adjacent[node] if g.element[n] != "H")),
    )


def heavy_isomorphisms(g1: Graph, g2: Graph, limit: int = 20000) -> list[dict[Node, Node]]:
    """Toutes les bijections lourd → lourd respectant élément, nombre d'H et liaisons."""
    h1, h2 = g1.heavy(), g2.heavy()
    if len(h1) != len(h2) or len(g1.element) != len(g2.element):
        return []
    lab1 = {a: label(g1, a) for a in h1}
    lab2 = {b: label(g2, b) for b in h2}
    order = sorted(h1, key=lambda a: (-len(g1.adjacent[a]), str(a)))
    out: list[dict[Node, Node]] = []

    def extend(i: int, m: dict[Node, Node], used: set[Node]) -> None:
        if len(out) >= limit:
            raise TopparError("plus de 20 000 isomorphismes : symétrie non bornée")
        if i == len(order):
            out.append(dict(m))
            return
        a = order[i]
        for b in h2:
            if b in used or lab1[a] != lab2[b]:
                continue
            if all((m[n] in g2.adjacent[b]) == (n in g1.adjacent[a]) for n in m):
                m[a] = b
                used.add(b)
                extend(i + 1, m, used)
                used.discard(b)
                del m[a]

    extend(0, {}, set())
    return out


def _name(node: Node) -> str:
    return node[1] if isinstance(node, tuple) else str(node)


# --------------------------------------------------------------------------- côté PepForge


class PepForgeSide:
    """Graphes des résidus et des extrémités de PepForge, depuis le CCD versionné."""

    def __init__(self) -> None:
        self.ccd = yaml.safe_load((RES_DATA / "ccd_hydrogens.yaml").read_text(encoding="utf-8"))[
            "components"
        ]
        self.rules = yaml.safe_load((RES_DATA / "hydrogens.yaml").read_text(encoding="utf-8"))
        groups = yaml.safe_load((RES_DATA / "ionizable_groups.yaml").read_text(encoding="utf-8"))[
            "groups"
        ]
        self.formal_charge = {s["key"]: int(s["charge"]) for g in groups for s in g["states"]}

    def charge_of(self, state: str | None, where: str) -> int:
        """Charge formelle d'un état du module 2 ; 0 sans état ; état inconnu = arrêt."""
        if state is None:
            return 0
        if state not in self.formal_charge:
            raise TopparError(f"{where} : état {state} absent de ionizable_groups.yaml")
        return self.formal_charge[state]

    def component(self, comp: str, site: str, removed: Iterable[str] = ()) -> Graph:
        data = self.ccd[comp]
        removed = set(removed)
        g = Graph()
        for name, atom in data["atoms"].items():
            if not atom["leaving"] and name not in removed:
                g.add((site, name), atom["element"])
        for a, b in data["bonds"]:
            if (site, a) in g.element and (site, b) in g.element:
                g.bond((site, a), (site, b))
        return g

    def residue(self, code: str, state: str | None) -> Graph:
        removed = self.rules["states"][state].get("remove", []) if state else []
        return self.component(code, "res", removed)

    def ideal(self, comp: str, name: str) -> list[float]:
        return list(self.ccd[comp]["atoms"][name]["ideal"])

    def with_terminus(
        self, code: str, state: str | None, terminus: str, tstate: str | None
    ) -> Graph:
        g = self.residue(code, state)
        n, c = ("res", "N"), ("res", "C")
        if terminus == "free_amine" and tstate == "nterm_protonated":
            if ("res", "H") in g.element:
                g.remove(("res", "H"))
            key = "nterm_proline_ammonium_names" if code == "PRO" else "nterm_ammonium_names"
            for name in self.rules[key]:
                g.add(("res", name), "H")
                g.bond(("res", name), n)
        elif terminus == "free_amine" and tstate == "nterm_deprotonated":
            for name in self.rules["nterm_amine_names"]:
                if ("res", name) not in g.element:
                    g.add(("res", name), "H")
                    g.bond(("res", name), n)
        elif terminus == "free_acid":
            oxt = [
                a
                for a, v in self.ccd[code]["atoms"].items()
                if v["leaving"] and v["element"] == "O"
            ]
            if len(oxt) != 1:
                raise TopparError(
                    f"{code} : atome partant lourd de l'acide libre non unique ({oxt})"
                )
            g.add(("res", oxt[0]), "O")
            g.bond(("res", oxt[0]), c)
            if tstate == "cterm_protonated":
                h = self.rules["cterm_acid_hydrogen"]
                g.add(("res", h), "H")
                g.bond(("res", h), ("res", oxt[0]))
        elif terminus in ("acetyl", "amide", "n_methylamide"):
            comp = {"acetyl": "ACE", "amide": "NH2", "n_methylamide": "NME"}[terminus]
            removed = [r["name"] for r in self.rules.get("removed_in_chain", {}).get(comp, [])]
            cap = self.component(comp, "cap", removed)
            for node, element in cap.element.items():
                g.add(node, element)
            for node, others in cap.adjacent.items():
                for other in others:
                    g.bond(node, other)
            if terminus == "acetyl":
                g.bond(("cap", "C"), n)
            else:
                g.bond(("cap", "N"), c)
        else:
            raise TopparError(f"extrémité {terminus} ({tstate}) inconnue du script")
        return g


# --------------------------------------------------------------------------- côté CHARMM


def charmm_graph(
    entries: dict[str, Any], resi: str, patches: list[str]
) -> tuple[Graph, dict[str, dict[str, Any]], dict[str, str]]:
    """RESI, puis patches appliqués dans l'ordre : atomes (type, charge), liaisons internes.

    Renvoie aussi, pour chaque atome, l'entrée qui le définit en dernier (pour les décisions
    géométriques). Seules deux liaisons sont ignorées : vers un résidu voisin (`-C`, `+N`…) et
    vers un atome supprimé par un patch ; toute autre extrémité inconnue arrête le script.

    Un patch d'état (ASPP…) et un patch terminal (NTER, CT2…) ne doivent toucher aucun atome
    commun : l'ordre d'application est alors sans effet sur la charge, ici comme dans psfgen.
    """
    atoms: dict[str, dict[str, Any]] = {}
    owner: dict[str, str] = {}
    deleted_atoms: set[str] = set()
    touched: dict[str, str] = {}
    bonds: list[tuple[str, str]] = []
    for name in [resi, *patches]:
        entry = entries[name]
        if name != resi:
            for atom in [*entry["deletes"], *entry["atoms"]]:
                if atom in touched:
                    raise TopparError(
                        f"{touched[atom]} et {name} touchent tous deux {atom} : l'ordre des "
                        "patches changerait la topologie"
                    )
                touched[atom] = name
        for deleted in entry["deletes"]:
            if deleted not in atoms:
                raise TopparError(
                    f"{name} (ligne {entry['line']}) supprime {deleted}, absent de {resi}"
                )
            del atoms[deleted]
            owner.pop(deleted)
            deleted_atoms.add(deleted)
        for atom, spec in entry["atoms"].items():
            atoms[atom] = spec
            owner[atom] = name
            deleted_atoms.discard(atom)
        bonds.extend(entry["bonds"])
    g = Graph()
    for atom, spec in atoms.items():
        g.add(atom, spec["element"])
    for a, b in bonds:
        unknown = [
            x for x in (a, b) if x not in atoms and x not in deleted_atoms and x[0] not in "+-#"
        ]
        if unknown:
            raise TopparError(f"{resi} + {patches} : liaison {a}–{b} vers {unknown}, inconnu")
        if a in atoms and b in atoms:
            g.bond(a, b)
    return g, atoms, owner


# --------------------------------------------------------------------------- correspondance


def dihedral(p0: list[float], p1: list[float], p2: list[float], p3: list[float]) -> float:
    def sub(u: list[float], v: list[float]) -> list[float]:
        return [u[i] - v[i] for i in range(3)]

    def cross(u: list[float], v: list[float]) -> list[float]:
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    def dot(u: list[float], v: list[float]) -> float:
        return sum(u[i] * v[i] for i in range(3))

    b0, b1, b2 = sub(p0, p1), sub(p2, p1), sub(p3, p2)
    n1 = sqrt(dot(b1, b1))
    b1n = [x / n1 for x in b1]
    v = sub(b0, [dot(b0, b1n) * x for x in b1n])
    w = sub(b2, [dot(b2, b1n) * x for x in b1n])
    return degrees(atan2(dot(cross(b1n, v), w), dot(v, w)))


def check_geometric(
    decl: dict[str, Any], entries: dict[str, Any], rtf_lines: list[str], side: PepForgeSide
) -> None:
    """Relit les deux côtés d'une décision géométrique ; TopparError au moindre écart."""
    entry = entries[decl["entry"]]
    where = f"décision géométrique {decl['entry']} {decl['carrier']}"
    ch = decl["charmm"]
    comment = rtf_lines[ch["comment_line"] - 1]
    said = re.findall(r"\(?(\w+) \(cis to (\w+)\)|\((\w+) is cis to (\w+)\)", comment)
    pairs = {(m[0] or m[2], m[1] or m[3]) for m in said}
    if pairs != {(ch["cis"], decl["carbonyl_oxygen"])}:
        raise TopparError(
            f"{where} : ligne {ch['comment_line']} dit {sorted(pairs)}, déclaré "
            f"« {ch['cis']} cis à {decl['carbonyl_oxygen']} »"
        )
    ics = [ic for ic in entry["ic"] if ic["line"] == ch["ic_line"]]
    if len(ics) != 1:
        raise TopparError(f"{where} : aucune ligne IC {ch['ic_line']} dans {decl['entry']}")
    x, _carbon, nitrogen, h = ics[0]["atoms"]
    if nitrogen != decl["carrier"] or h not in (ch["cis"], ch["trans"]):
        raise TopparError(f"{where} : IC ligne {ch['ic_line']} ne porte pas {decl['carrier']}–H")
    cis_to_x = abs(ics[0]["dihedral"]) < 90.0
    is_oxygen = x == decl["carbonyl_oxygen"]
    h_cis_to_o = cis_to_x if is_oxygen else not cis_to_x
    if (h == ch["cis"]) != h_cis_to_o:
        raise TopparError(f"{where} : IC ligne {ch['ic_line']} contredit « {ch['cis']} cis à O »")
    pf = decl["pepforge"]
    if pf["geometry"] == "ccd_ideal":
        comp = decl["entry"]
        cdata = side.ccd[comp]
        carbonyl = [
            b
            for a, b in cdata["bonds"]
            if a == decl["carrier"] and cdata["atoms"][b]["element"] == "C"
        ]
        carbonyl += [
            a
            for a, b in cdata["bonds"]
            if b == decl["carrier"] and cdata["atoms"][a]["element"] == "C"
        ]
        if len(carbonyl) != 1:
            raise TopparError(f"{where} : carbone du carbonyle non unique dans le CCD {comp}")
        for name, expect_cis in ((pf["cis"], True), (pf["trans"], False)):
            d = dihedral(
                side.ideal(comp, decl["carbonyl_oxygen"]),
                side.ideal(comp, carbonyl[0]),
                side.ideal(comp, decl["carrier"]),
                side.ideal(comp, name),
            )
            if (abs(d) < 90.0) != expect_cis:
                raise TopparError(
                    f"{where} : CCD {comp} {name} à {d:.1f}° de {decl['carbonyl_oxygen']}"
                )
    elif pf["geometry"] == "amide_cap":
        cap = side.rules["amide_cap"]
        for name, expect_cis in ((pf["cis"], True), (pf["trans"], False)):
            role = [r for r, n in cap["names"].items() if n == name]
            if len(role) != 1 or (abs(cap["dihedrals"][role[0]]) < 90.0) != expect_cis:
                raise TopparError(
                    f"{where} : hydrogens.yaml amide_cap ne place pas {name} comme déclaré"
                )
    else:
        raise TopparError(f"{where} : géométrie {pf['geometry']} inconnue")


def correspondence(
    pep: Graph,
    charmm: Graph,
    atoms: dict[str, dict[str, Any]],
    owner: dict[str, str],
    geometric: dict[tuple[str, str], dict[str, Any]],
    where: str,
) -> tuple[dict[Node, str], list[dict[str, Any]]]:
    """Correspondance nœud PepForge → atome CHARMM, et trace de chaque choix non unique."""
    isos = heavy_isomorphisms(pep, charmm)
    if not isos:
        raise TopparError(f"{where} : aucun isomorphisme entre le CCD et le toppar")
    mapping: dict[Node, str] = {}
    trace: list[dict[str, Any]] = []
    candidates = {a: frozenset(iso[a] for iso in isos) for a in pep.heavy()}
    classes: dict[frozenset[Node], list[Node]] = {}
    for a, cand in candidates.items():
        classes.setdefault(cand, []).append(a)

    def assign(group: list[Node], targets: list[str], what: str) -> None:
        if len(group) == 1:
            mapping[group[0]] = targets[0]
            return
        kinds = {(atoms[t]["type"], atoms[t]["charge"]) for t in targets}
        if len(kinds) != 1:
            raise TopparError(
                f"{where} : {what} équivalents de types ou charges différents "
                f"({', '.join(sorted(targets))}) sans décision géométrique"
            )
        pnames = sorted(_name(a) for a in group)
        if pnames == sorted(targets):
            rule = "identity"
            for a in group:
                mapping[a] = _name(a)
        else:
            rule = "name_order"
            for a, t in zip(sorted(group, key=_name), sorted(targets), strict=True):
                mapping[a] = t
        trace.append({"pepforge": pnames, "charmm": sorted(targets), "rule": rule})

    for cand, group in sorted(classes.items(), key=lambda kv: sorted(_name(a) for a in kv[1])):
        if len(cand) != len(group):
            raise TopparError(
                f"{where} : classe d'équivalence non bijective ({sorted(map(str, cand))})"
            )
        assign(group, sorted(str(c) for c in cand), "atomes lourds")
    heavy_map = {a: mapping[a] for a in pep.heavy()}
    if heavy_map not in isos:
        raise TopparError(f"{where} : la convention de nommage ne donne pas un isomorphisme")
    for a in pep.heavy():
        b = mapping[a]
        hp, hc = pep.hydrogens(a), [str(h) for h in charmm.hydrogens(b)]
        if len(hp) != len(hc):
            raise TopparError(f"{where} : {_name(a)} porte {len(hp)} H, {b} en porte {len(hc)}")
        decl = geometric.get((owner[b], b))
        if decl is not None:
            pf, ch = decl["pepforge"], decl["charmm"]
            if sorted(_name(h) for h in hp) != sorted([pf["cis"], pf["trans"]]) or sorted(
                hc
            ) != sorted([ch["cis"], ch["trans"]]):
                raise TopparError(
                    f"{where} : décision géométrique {owner[b]} {b} ne couvre pas ces H"
                )
            for h in hp:
                mapping[h] = ch["cis"] if _name(h) == pf["cis"] else ch["trans"]
            trace.append(
                {
                    "pepforge": [pf["cis"], pf["trans"]],
                    "charmm": [ch["cis"], ch["trans"]],
                    "rule": f"geometry (cis, trans à {decl['carbonyl_oxygen']} ; {decl['decision']})",
                }
            )
        elif hp:
            assign(sorted(hp, key=_name), sorted(hc), f"H de {b}")
    if sorted(mapping.values()) != sorted(map(str, charmm.element)):
        raise TopparError(f"{where} : correspondance non bijective")
    return mapping, trace


def charge_sum(atoms: dict[str, dict[str, Any]]) -> Decimal:
    return sum((Decimal(a["charge"]) for a in atoms.values()), Decimal(0))


# --------------------------------------------------------------------------- dérivation


def _check_line(entries: dict[str, Any], name: str, line: int, where: str) -> None:
    if name not in entries:
        raise TopparError(f"{where} : {name} absent du toppar")
    if entries[name]["line"] != line:
        raise TopparError(
            f"{where} : {name} est ligne {entries[name]['line']}, déclaré ligne {line}"
        )


def _residue_codes(
    row: dict[str, Any], rows: list[dict[str, Any]], all_codes: list[str]
) -> list[str]:
    if row["residues"] != "all":
        return list(row["residues"])
    named = {
        c
        for r in rows
        if (r["terminus"], r["state"]) == (row["terminus"], row["state"]) and r["residues"] != "all"
        for c in r["residues"]
    }
    return [c for c in all_codes if c not in named]


def derive() -> dict[str, Any]:
    decl = yaml.safe_load(DECLARATIONS.read_text(encoding="utf-8"))
    entries, water_entries, rtf_lines, water_lines = read_toppar(decl)
    side = PepForgeSide()
    geometric = {}
    for g in decl["geometric_decisions"]:
        check_geometric(g, entries, rtf_lines, side)
        geometric[(g["entry"], g["carrier"])] = g

    used: set[str] = set()
    residues_out: list[dict[str, Any]] = []
    base: dict[tuple[str, str | None], dict[Node, str]] = {}
    for row in decl["residues"]:
        code, state = row["code"], row["state"]
        if "missing" in row:
            residues_out.append({"code": code, "state": state, "missing": row["missing"]})
            continue
        where = f"{code} ({state or 'sans état'})"
        _check_line(entries, row["resi"], row["line"], where)
        patches = []
        if "patch" in row:
            _check_line(entries, row["patch"], row["patch_line"], where)
            patches.append(row["patch"])
        used.update([row["resi"], *patches])
        cgraph, catoms, owner = charmm_graph(entries, row["resi"], patches)
        mapping, trace = correspondence(
            side.residue(code, state), cgraph, catoms, owner, geometric, where
        )
        expected = side.charge_of(state, where)
        if charge_sum(catoms) != expected:
            raise TopparError(f"{where} : charge {charge_sum(catoms)} lue, {expected} attendue")
        base[(code, state)] = mapping
        out = {"code": code, "state": state, "resi": row["resi"], "patches": patches}
        out["names"] = {
            _name(a): b for a, b in sorted(mapping.items(), key=lambda kv: _name(kv[0]))
        }
        out["choices"] = trace
        residues_out.append(out)

    all_codes = sorted({r["code"] for r in decl["residues"]})
    termini_out: dict[str, list[dict[str, Any]]] = {}
    for side_key in ("n_terminus", "c_terminus"):
        rows = decl[side_key]
        termini_out[side_key] = []
        for row in rows:
            codes = _residue_codes(row, rows, all_codes)
            out: dict[str, Any] = {
                "terminus": row["terminus"],
                "state": row["state"],
                "residues": codes,
            }
            if "missing" in row:
                out["missing"] = row["missing"]
                termini_out[side_key].append(out)
                continue
            where0 = f"{row['terminus']} ({row['state'] or 'sans état'})"
            _check_line(entries, row["patch"], row["line"], where0)
            used.add(row["patch"])
            delta: dict[str, Any] | None = None
            for rrow in decl["residues"]:
                if rrow["code"] not in codes or "missing" in rrow:
                    continue
                where = f"{where0} sur {rrow['code']} ({rrow['state'] or 'sans état'})"
                patches = [rrow["patch"]] if "patch" in rrow else []
                cgraph, catoms, owner = charmm_graph(
                    entries, rrow["resi"], [*patches, row["patch"]]
                )
                pep = side.with_terminus(rrow["code"], rrow["state"], row["terminus"], row["state"])
                mapping, trace = correspondence(pep, cgraph, catoms, owner, geometric, where)
                expected = side.charge_of(rrow["state"], where) + side.charge_of(
                    row["state"], where
                )
                if charge_sum(catoms) != expected:
                    raise TopparError(
                        f"{where} : charge {charge_sum(catoms)} lue, {expected} attendue"
                    )
                b = base[(rrow["code"], rrow["state"])]
                residue_part = {_name(a): m for a, m in mapping.items() if a[0] == "res"}
                this = {
                    "removes": sorted(_name(a) for a in b if _name(a) not in residue_part),
                    "site_names": {
                        n: m for n, m in sorted(residue_part.items()) if b.get(("res", n)) != m
                    },
                    "cap_names": {
                        _name(a): m
                        for a, m in sorted(mapping.items(), key=lambda kv: _name(kv[0]))
                        if a[0] == "cap"
                    },
                    "choices": [
                        t
                        for t in trace
                        if any(
                            (n in residue_part and b.get(("res", n)) != residue_part[n])
                            or ("cap", n) in mapping
                            for n in t["pepforge"]
                        )
                    ],
                }
                if delta is None:
                    delta = this
                elif delta != this:
                    raise TopparError(
                        f"{where} : correspondance différente des autres résidus de la même ligne"
                    )
            if delta is None:
                raise TopparError(f"{where0} : aucun résidu auquel appliquer {row['patch']}")
            out.update({"patch": row["patch"], "cap": row.get("cap")})
            out.update(delta)
            termini_out[side_key].append(out)

    dis = decl["disulfide"]
    _check_line(entries, dis["patch"], dis["line"], "pont disulfure")
    used.add(dis["patch"])

    water_out = []
    for w in decl["water"]:
        _check_line(water_entries, w["resi"], w["line"], f"eau {w['key']}")
        lj = {}
        for line in w["lennard_jones_lines"]:
            f = _fields(water_lines[line - 1])
            if len(f) != 4 or f[0] not in {
                a["type"] for a in water_entries[w["resi"]]["atoms"].values()
            }:
                raise TopparError(
                    f"eau {w['key']} : ligne {line} n'est pas un Lennard-Jones de {w['resi']}"
                )
            lj[f[0]] = {"values": f[1:], "line": line}
        entry = water_entries[w["resi"]]
        if any(a["element"] == "?" for a in entry["atoms"].values()):
            raise TopparError(f"eau {w['key']} : élément d'un atome de {w['resi']} non déterminé")
        water_out.append(
            {
                "key": w["key"],
                "resi": w["resi"],
                "line": w["line"],
                "atoms": {
                    n: {k: a[k] for k in ("type", "charge", "line")}
                    for n, a in entry["atoms"].items()
                },
                "lennard_jones": lj,
            }
        )

    def entry_out(name: str) -> dict[str, Any]:
        e = entries[name]
        return {
            "kind": e["kind"],
            "line": e["line"],
            "charge": e["charge"],
            "atoms": {
                n: {k: a[k] for k in ("type", "charge", "line")} for n, a in e["atoms"].items()
            },
            "deletes": list(e["deletes"]),
            "cmap_lines": list(e["cmap_lines"]),
        }

    return {
        "version": 1,
        "derived_by": "validation/charmm_toppar.py",
        "toppar": decl["toppar"]["version"],
        "files": {role: spec["sha256"] for role, spec in decl["toppar"]["files"].items()},
        "naming_convention": decl["naming_convention"],
        "entries": {name: entry_out(name) for name in sorted(used)},
        "residues": residues_out,
        "n_terminus": termini_out["n_terminus"],
        "c_terminus": termini_out["c_terminus"],
        "water": water_out,
    }


def render(data: dict[str, Any]) -> str:
    return HEADER + yaml.safe_dump(
        data, sort_keys=False, allow_unicode=True, width=100, default_flow_style=None
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--write", action="store_true", help="réécrit la table versionnée")
    args = parser.parse_args(argv)
    try:
        text = render(derive())
    except TopparError as error:
        print(f"ÉCHEC : {error}")
        return 2
    if args.write:
        TABLE.write_text(text, encoding="utf-8", newline="\n")
        print(f"table écrite : {TABLE.relative_to(ROOT)}")
        return 0
    current = TABLE.read_text(encoding="utf-8") if TABLE.exists() else ""
    if current != text:
        print("ÉCART : la table versionnée diffère de la table régénérée depuis le toppar")
        return 1
    print("table conforme au toppar, au CCD et aux déclarations")
    return 0


if __name__ == "__main__":
    sys.exit(main())
