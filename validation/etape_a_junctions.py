"""Validation de l'étape A (A5a) : géométrie des jonctions peptidiques sur structures réelles.

Ce script n'est pas un test pytest : il demande le réseau pour les fichiers de Biopython.
Il se relance tel quel :

    pip install -e ".[validation]"
    python validation/etape_a_junctions.py

Ce qu'il fait, sans aucune décision (extraction par défaut, ni `accept_geometry` ni autre) :

1. Il relit les fichiers déjà utilisés par la validation du module 3, **aux mêmes URL**
   (suite de tests de Biopython 1.88), et vérifie qu'ils ont **les mêmes empreintes** que
   celles de `validation/results/module03_structures.yaml`. Il relit aussi les quatre
   structures cis versionnées dans `tests/data/structures/reference/` (1ORC, 1G1Z, 1KV0,
   1NLS, mmCIF et PDB, téléchargées de `files.rcsb.org` le 1er décembre 2026, empreintes
   vérifiées avant usage) et le peptide synthétique `capped_peptide` dans ses deux formats.
2. Il évalue **chaque jonction de chaque modèle** de chaque chaîne et la compare à la table
   attendue de l'étape A5.0 (`validation/data/etape_a_junctions_expected.yaml`), approuvée
   par Firas le 1er décembre 2026 : nombre de jonctions, compte par statut, et pour chaque
   jonction non `normal` son statut, le statut de chaque conformation, ses constatations et
   son caractère bloquant. Toute autre jonction doit être `normal`, sans constatation et non
   bloquante.
3. Il vérifie, avec des attentes recopiées à la main de la table approuvée (et non tirées
   du fichier de données) :
   - le critère du **modèle 1** des fichiers existants : les 9 jonctions bloquantes connues
     (14 occurrences) de `validation/module03_structures.py`, et aucune autre ;
   - les jonctions bloquantes **de chaque modèle** de 1AS5 et de 1G1Z (section 5 de la
     table), comparées à l'identique ;
   - les jonctions nommées des entrées cis (section 3 de la table) ;
   - le compte global par statut (section 7 de la table : 7 164 jonctions).
4. Il compare PDB et mmCIF pour chaque paire lisible (1A8O, 2XHE, 1LCD, 1ORC, 1G1Z, 1KV0,
   1NLS, `capped_peptide`) : mêmes jonctions, statuts, constatations et caractère bloquant ;
   l'écart maximal des mesures est reporté, et tout écart non nul fait échouer la
   comparaison pour être expliqué (Q-A5-8 : aucune tolérance fixée d'avance).
5. Il vérifie que le code de l'étape A n'a pas changé : SHA-256 de chacun des fichiers de
   `src/` dont dépend la géométrie des jonctions (`STEP_A_SOURCES`). Jusqu'à B1, le contrôle
   portait sur tout `src/` (`tree_digest` de A4) ; il a été restreint le 1er décembre 2026,
   sur décision de Firas, pour ne plus échouer quand un autre module évolue.

Les résultats sont écrits dans `validation/results/etape_a_junctions.yaml` : provenance
(URL ou chemin, SHA-256, versions de Python, gemmi et Biopython, commit), compte par statut,
et chaque jonction non `normal` avec ses mesures, ses constatations et son caractère bloquant.
Code de sortie 1 si un contrôle échoue : l'écart est alors à présenter, jamais à corriger en
modifiant une attente.
"""

from __future__ import annotations

import gzip
import hashlib
import platform
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import Bio
import module03_structures as m3
import yaml
from assertion_guard import require_assertions

from pepforge.exceptions import ExtractionRefusedError, PepForgeError, StructureError
from pepforge.io import ExtractionReport, extract_peptides, read_structure
from pepforge.io.retrieval import download_file
from pepforge.io.structure_formats import GEMMI_VERSION
from pepforge.report.journal import Journal

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_TABLE = ROOT / "validation" / "data" / "etape_a_junctions_expected.yaml"
MODULE03_RESULTS = ROOT / "validation" / "results" / "module03_structures.yaml"
OUTPUT = ROOT / "validation" / "results" / "etape_a_junctions.yaml"
STRUCTURES = ROOT / "tests" / "data" / "structures"
REFERENCE = STRUCTURES / "reference"

# Code de l'étape A : SHA-256 de chaque fichier sur main à dcfc00f (étape A close), identiques
# depuis 5c90a11 (tree_digest de src/ alors égal à 174202ab…c6a194). Les autres fichiers de
# src/ peuvent évoluer sans faire échouer cette validation (décision de Firas du 1er décembre
# 2026, après B1). Sous Windows, un checkout en CRLF donne d'autres empreintes
# (ARCHITECTURE.md, section 19.5).
STEP_A_SOURCES: dict[str, str] = {
    "pepforge/io/junction_geometry.py": (
        "f213d115e09a181d8476e2810e471f29525fde3ef293b85e9f8e92793439637a"
    ),
    "pepforge/io/peptide_extraction.py": (
        "f03a867497df654e5599d9ef398723719f1257fdabe81a0acdb56fa21bba3c2d"
    ),
    "pepforge/io/connectivity.py": (
        "d29fae64599dbff6d7072e57d5b63a3f63b85ee081558790e109cea09b65d6bb"
    ),
    "pepforge/residues/structure_components.py": (
        "60ff18a3fb407a6348e57b6d34fdea4959e9476bde929f3f79b061d1af12819f"
    ),
    "pepforge/residues/data/structure_geometry.yaml": (
        "73c0e9eb82fb9136d52fa6210ac6766c43b58126bf452565b0cbc50e02baeae2"
    ),
}

# Structures cis de A5 : SHA-256 du fichier décompressé (README de reference/, téléchargement
# canonique de https://files.rcsb.org/download/<fichier> le 1er décembre 2026, 10 h 57 UTC).
CIS_FILES: dict[str, str] = {
    "1ORC.cif": "761ef55499ef3d4ef70d314327d3b4d14c4f23fd1d35f48279b5c41f0228a2eb",
    "1ORC.pdb": "19696c7c5eea487a537560a29382b8969e60e133836ed54acf2ec5896de089c1",
    "1G1Z.cif": "91a3b682e50962f9477ac4d116e42ee01428d9d9de4883e9c3aea990228ec298",
    "1G1Z.pdb": "724017d7d9a2710d49d306a1f2e1550dc558e3c6f08e4f1e2427e7f607e4bb5a",
    "1KV0.cif": "207519c7e56cc17ca2a1daf10ab337b3677916e8f23e4586fb3a06b170b841fd",
    "1KV0.pdb": "0d1f2c14ecc10f425b0c88dfd1e4bbf5074561ab1628980b8f5d6b3a197996ac",
    "1NLS.cif": "d79c6bdf4e5f2abb8e21a3ca76a2dd8830144c7f69bc9c10b678b032bead979b",
    "1NLS.pdb": "a6a6c366632a1f335ecf377ea361406fad7ef132d559d4662f51508afb40e1ff",
}
CIS_URL = "https://files.rcsb.org/download/"
SYNTHETIC_FILES = ("capped_peptide.cif", "capped_peptide.pdb")
FORMAT_PAIRS = ("1A8O", "2XHE", "1LCD", "1ORC", "1G1Z", "1KV0", "1NLS", "capped_peptide")

# --- Attentes recopiées à la main de la table A5.0 définitive (approuvée le 1/12/2026) ---

# Section 5 : jonctions bloquantes de 1AS5, chaîne A, modèle par modèle (toutes omega_twisted).
_AS5 = {
    1: ["HYP2–HYP3", "CYS16–SER17", "SER17–SER18", "CYS22–GLN23"],
    2: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "CYS21–CYS22", "CYS22–GLN23"],
    3: ["HYP2–HYP3", "CYS10–ARG11", "TYR13–HYP14", "GLY15–CYS16", "CYS16–SER17", "SER20–CYS21"],
    4: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "CYS22–GLN23"],
    5: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "SER17–SER18"],
    6: [
        "HYP2–HYP3",
        "ARG12–TYR13",
        "TYR13–HYP14",
        "CYS16–SER17",
        "SER17–SER18",
        "CYS22–GLN23",
    ],
    7: ["HYP2–HYP3", "CYS10–ARG11", "TYR13–HYP14", "CYS16–SER17", "CYS22–GLN23"],
    8: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17"],
    9: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "SER17–SER18", "CYS22–GLN23"],
    10: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17"],
    11: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "SER20–CYS21"],
    12: ["HYP2–HYP3", "LEU6–TYR7", "TYR13–HYP14", "CYS16–SER17", "CYS22–GLN23"],
    13: ["HYP2–HYP3", "TYR13–HYP14", "CYS16–SER17", "SER17–SER18", "CYS22–GLN23"],
    14: ["HYP2–HYP3", "CYS16–SER17", "SER20–CYS21", "CYS22–GLN23"],
}


def _labels(chain: str, pairs: list[str]) -> list[str]:
    return [f"{chain}:{a}–{chain}:{b}" for a, b in (p.split("–") for p in pairs)]


# (fichier, modèle, chaîne) → jonctions bloquantes attendues, pour chaque modèle RMN.
EXPECTED_BLOCKING_BY_MODEL: dict[tuple[str, int, str], list[str]] = {
    **{("1AS5.cif", model, "A"): _labels("A", pairs) for model, pairs in _AS5.items()},
    # Section 3 : 1G1Z bloque seulement au modèle 15 (ASP1–ASP2, ω 147,8°), dans les deux formats.
    **{
        (name, model, "A"): (["A:ASP1–A:ASP2"] if model == 15 else [])
        for name in ("1G1Z.cif", "1G1Z.pdb")
        for model in range(1, 19)
    },
}

# Section 3 : jonctions nommées des entrées cis → (statut, bloquant), modèles listés ou tous.
ALL = None
EXPECTED_NAMED: list[tuple[str, int | None, str, str, bool]] = [
    ("1ORC", ALL, "A:PHE58–A:PRO59", "cis_imide", False),
    ("1KV0", ALL, "A:PRO9–A:HIS10", "atypical", True),
    ("1KV0", ALL, "A:ILE38–A:VAL39", "atypical", True),
    ("1KV0", ALL, "B:PRO9–B:HIS10", "ambiguous_conformations", True),
    ("1NLS", ALL, "A:THR120–A:HIS121", "atypical", True),
    ("1NLS", ALL, "A:HIS121–A:GLU122", "atypical", True),
    ("1NLS", ALL, "A:ALA207–A:ASP208", "atypical", True),
    ("1G1Z", ALL, "A:LEU12–A:PRO13", "cis_imide", False),
    ("1G1Z", ALL, "A:LYS5–A:HYP6", "not_assessable", False),
    ("1G1Z", ALL, "A:HYP6–A:TYR7", "not_assessable", False),
    ("1G1Z", ALL, "A:LEU32–A:NH233", "terminal_cap", False),
    ("1G1Z", 15, "A:ASP1–A:ASP2", "atypical", True),
]
# Section 4 : 1KV0 B:PRO9–B:HIS10, statut de chaque conformation (aucune n'est retenue).
EXPECTED_1KV0_B_CONFORMATIONS = {"A": "atypical", "B": "normal"}

# Section 7 : compte global par statut, chaque format compté séparément.
EXPECTED_STATUS_TOTALS = {
    "normal": 6850,
    "not_assessable": 128,
    "atypical": 85,
    "terminal_cap": 54,
    "cis_imide": 38,
    "beyond_bond_window": 7,
    "ambiguous_conformations": 2,
}

# Fichiers de Biopython que PepForge refuse de lire (NUMMDL incohérent), comme au module 3.
UNREADABLE = ("2BEG.pdb", "2n0n_M1.pdb")


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def step_a_sources_changed(src: Path) -> list[str]:
    """Fichiers de `STEP_A_SOURCES` absents ou dont le SHA-256 diffère, dans l'ordre déclaré."""
    changed = []
    for relative, expected in STEP_A_SOURCES.items():
        path = src / relative
        if not path.is_file() or _sha256(path.read_bytes()) != expected:
            changed.append(relative)
    return changed


def _check(checks: list[dict[str, Any]], name: str, ok: bool, detail: str) -> None:
    checks.append({"check": name, "ok": bool(ok), "detail": detail})


def _findings(geometry: dict[str, Any]) -> list[str]:
    """Constatations sous la forme conformation:type:mesure, comme dans la table attendue."""
    out = [
        f"{c['label'] or '-'}:{f['kind']}:{f['measure'] or '-'}"
        for c in geometry["conformations"]
        for f in c["findings"]
    ]
    out += [f"*:{f['kind']}:{f['measure'] or '-'}" for f in geometry["junction_findings"]]
    return sorted(out)


def _detail(geometry: dict[str, Any], blocking: bool) -> dict[str, Any]:
    """Jonction non normal, pour le fichier de résultats : mesures, constatations, blocage."""
    return {
        "status": geometry["status"],
        "blocking": blocking,
        "reason": geometry["reason"],
        "conformations": [
            {
                "label": c["label"],
                "status": c["status"],
                "omega_class": c["omega_class"],
                "zone": c["zone"],
                "measures": {
                    m["measure"]: {
                        "value": None if m["value"] is None else round(m["value"], 4),
                        "state": m["state"],
                        "sigma": None
                        if m["deviation_sigma"] is None
                        else round(m["deviation_sigma"], 2),
                    }
                    for m in c["measures"]
                },
                "findings": [f"{f['kind']} : {f['detail']}" for f in c["findings"]],
            }
            for c in geometry["conformations"]
        ],
        "junction_findings": [
            f"{f['kind']} : {f['detail']}" for f in geometry["junction_findings"]
        ],
    }


def _measures(geometry: dict[str, Any]) -> dict[tuple[str, str], float | None]:
    return {
        (c["label"], m["measure"]): m["value"]
        for c in geometry["conformations"]
        for m in c["measures"]
    }


def _models(path: Path) -> list[int | None]:
    """Numéros de modèle, lus par Biopython (lecteur indépendant) ; [None] pour un seul."""
    numbers = m3._models_of(path)
    return [None] if len(numbers) == 1 else numbers


def evaluate(path: Path, name: str) -> list[dict[str, Any]]:
    """Chaque jonction de chaque modèle de chaque chaîne, sans aucune décision."""
    entries = []
    for model in _models(path):
        structure = read_structure(path, journal=Journal(), model=model)
        for chain in structure.chain_ids:
            entry: dict[str, Any] = {"file": name, "model": model, "chain": chain}
            try:
                report = extract_peptides(structure, chain, journal=Journal()).report
            except ExtractionRefusedError as exc:
                assert isinstance(exc.report, ExtractionReport)
                report = exc.report
            except PepForgeError as exc:
                entry["not_peptide"] = str(exc)
                entries.append(entry)
                continue
            counts: Counter[str] = Counter()
            non_normal: dict[str, Any] = {}
            details: dict[str, Any] = {}
            normal_with_findings: list[str] = []
            geometries: dict[str, Any] = {}
            for junction in report.junctions:
                if junction.geometry is None:
                    continue
                g = junction.geometry.to_dict()
                label = str(g["junction"])
                counts[g["status"]] += 1
                geometries[label] = {
                    "status": g["status"],
                    "findings": _findings(g),
                    "blocking": junction.geometry_blocking,
                    "measures": _measures(g),
                }
                if g["status"] == "normal":
                    if _findings(g) or junction.geometry_blocking:
                        normal_with_findings.append(label)
                    continue
                non_normal[label] = {
                    "status": g["status"],
                    "conformations": {(c["label"] or "-"): c["status"] for c in g["conformations"]},
                    "findings": _findings(g),
                    "blocking": junction.geometry_blocking,
                }
                details[label] = _detail(g, junction.geometry_blocking)
            entry.update(
                {
                    "junctions": sum(counts.values()),
                    "counts": dict(sorted(counts.items())),
                    "non_normal": non_normal,
                    "details": details,
                    "normal_with_findings": normal_with_findings,
                    "geometry_blocking": [
                        j.label() for j in report.junctions if j.geometry_blocking
                    ],
                    "_geometries": geometries,
                }
            )
            entries.append(entry)
    return entries


def compare_to_table(
    actual: list[dict[str, Any]], expected: list[dict[str, Any]], checks: list[dict[str, Any]]
) -> None:
    """Chaque (fichier, modèle, chaîne) comparé à la table attendue, jonction par jonction."""
    key = lambda e: (e["file"], e["model"], e["chain"])  # noqa: E731
    got = {key(e): e for e in actual}
    want = {key(e): e for e in expected}
    _check(
        checks,
        "mêmes fichiers, modèles et chaînes que la table attendue",
        got.keys() == want.keys(),
        f"{len(got)} obtenus, {len(want)} attendus ; en trop {sorted(got.keys() - want.keys(), key=str)}, "
        f"manquants {sorted(want.keys() - got.keys(), key=str)}",
    )
    for k in sorted(want.keys() & got.keys(), key=str):
        a, w = got[k], want[k]
        where = f"{k[0]} modèle {k[1] if k[1] is not None else 'unique'} chaîne {k[2]}"
        if "not_peptide" in w or "not_peptide" in a:
            ok = (
                "not_peptide" in a
                and "not_peptide" in w
                and a["not_peptide"].startswith(w["not_peptide"])
            )
            _check(
                checks,
                f"{where} : chaîne non peptidique attendue",
                ok,
                a.get("not_peptide", "lue comme peptide")[:160],
            )
            continue
        problems = []
        if a["junctions"] != w["junctions"] or a["counts"] != w["counts"]:
            problems.append(f"comptes {a['counts']} au lieu de {w['counts']}")
        for label in sorted(a["non_normal"].keys() | w["non_normal"].keys()):
            ga, gw = a["non_normal"].get(label), w["non_normal"].get(label)
            if ga != gw:
                problems.append(f"{label} : obtenu {ga or 'normal'}, attendu {gw or 'normal'}")
        if a["normal_with_findings"]:
            problems.append(
                f"jonctions normal avec constatation ou blocage : {a['normal_with_findings']}"
            )
        expected_blocking = sorted(lbl for lbl, g in w["non_normal"].items() if g["blocking"])
        if sorted(a["geometry_blocking"]) != expected_blocking:
            problems.append(f"bloquantes {a['geometry_blocking']} au lieu de {expected_blocking}")
        _check(
            checks,
            f"{where} : chaque jonction conforme à la table attendue",
            not problems,
            "; ".join(problems)
            or f"{a['junctions']} jonctions, {len(a['non_normal'])} non normal, "
            f"{len(expected_blocking)} bloquante(s)",
        )


def check_explicit(actual: list[dict[str, Any]], checks: list[dict[str, Any]]) -> None:
    """Attentes recopiées à la main de la table approuvée (indépendantes du fichier de données)."""
    by_key = {(e["file"], e["model"], e["chain"]): e for e in actual if "not_peptide" not in e}

    # Critère du modèle 1 des fichiers existants (module 3) : 9 jonctions, 14 occurrences.
    occurrences = sorted(
        (e["file"], e["chain"], label)
        for e in by_key.values()
        if e["file"] in m3.FILES and e["model"] in (None, 1)
        for label in e["geometry_blocking"]
    )
    expected = sorted(
        (name, chain, label)
        for (name, chain), labels in m3.EXPECTED_GEOMETRY_BLOCKING.items()
        for label in labels
    )
    distinct = len({label for _, _, label in occurrences})
    _check(
        checks,
        f"modèle 1 des fichiers existants : {m3.EXPECTED_GEOMETRY_DISTINCT} jonctions bloquantes, "
        f"{m3.EXPECTED_GEOMETRY_OCCURRENCES} occurrences, aucune autre",
        occurrences == expected
        and distinct == m3.EXPECTED_GEOMETRY_DISTINCT
        and len(occurrences) == m3.EXPECTED_GEOMETRY_OCCURRENCES,
        f"{distinct} distinctes, {len(occurrences)} occurrences : "
        + "; ".join(f"{n} {c} {lbl}" for n, c, lbl in occurrences),
    )

    # Jonctions bloquantes de chaque modèle RMN (1AS5, 1G1Z), à l'identique.
    for (name, model, chain), labels in EXPECTED_BLOCKING_BY_MODEL.items():
        entry = by_key.get((name, model, chain))
        got = None if entry is None else entry["geometry_blocking"]
        _check(
            checks,
            f"{name} modèle {model} chaîne {chain} : jonctions bloquantes du modèle",
            got == labels,
            f"obtenues {got if got is not None else 'chaîne absente'}, attendues {labels or 'aucune'}",
        )

    # Jonctions nommées des entrées cis, dans les deux formats.
    for entry_id, model, label, status, blocking in EXPECTED_NAMED:
        chain = label.split(":")[0]
        for fmt in ("cif", "pdb"):
            name = f"{entry_id}.{fmt}"
            found = [
                (e["model"], e["_geometries"].get(label))
                for e in by_key.values()
                if e["file"] == name
                and e["chain"] == chain
                and (model is None or e["model"] == model)
            ]
            bad = [
                f"modèle {m} : {g and (g['status'], g['blocking'])}"
                for m, g in found
                if g is None or (g["status"], g["blocking"]) != (status, blocking)
            ]
            _check(
                checks,
                f"{name} {label}{'' if model is None else f' (modèle {model})'} : {status}, "
                f"{'bloquante' if blocking else 'non bloquante'}",
                bool(found) and not bad,
                "; ".join(bad) or f"{len(found)} modèle(s) conformes",
            )
    for fmt in ("cif", "pdb"):
        entry = by_key.get((f"1KV0.{fmt}", None, "B"))
        got = (
            None
            if entry is None
            else entry["non_normal"].get("B:PRO9–B:HIS10", {}).get("conformations")
        )
        _check(
            checks,
            f"1KV0.{fmt} B:PRO9–B:HIS10 : conformation A atypical, B normal, aucune retenue",
            got == EXPECTED_1KV0_B_CONFORMATIONS,
            f"obtenu {got}",
        )

    totals: Counter[str] = Counter()
    for e in by_key.values():
        totals.update(e["counts"])
    _check(
        checks,
        f"compte global par statut ({sum(EXPECTED_STATUS_TOTALS.values())} jonctions)",
        dict(totals) == EXPECTED_STATUS_TOTALS,
        f"obtenu {dict(sorted(totals.items()))} ({sum(totals.values())} jonctions)",
    )


def cross_format(
    actual: list[dict[str, Any]], checks: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """PDB contre mmCIF : jonctions, statuts, constatations, blocage ; écart maximal des mesures."""
    out = []
    for entry_id in FORMAT_PAIRS:
        sides = []
        for fmt in ("pdb", "cif"):
            table = {
                (e["model"], label): g
                for e in actual
                if e["file"] == f"{entry_id}.{fmt}" and "not_peptide" not in e
                for label, g in e["_geometries"].items()
            }
            sides.append(table)
        a, b = sides
        differing = sorted(
            str(k)
            for k in a.keys() & b.keys()
            if (a[k]["status"], a[k]["findings"], a[k]["blocking"])
            != (b[k]["status"], b[k]["findings"], b[k]["blocking"])
        )
        d_length = d_angle = 0.0
        compared = 0
        for k in a.keys() & b.keys():
            for measure_key, v in a[k]["measures"].items():
                w = b[k]["measures"].get(measure_key)
                if v is None or w is None:
                    if (v is None) != (w is None):
                        differing.append(f"{k} {measure_key} : valeur absente d'un côté")
                    continue
                compared += 1
                delta = abs(v - w)
                if measure_key[1] == "c_n":
                    d_length = max(d_length, delta)
                else:
                    if measure_key[1] == "omega":
                        delta = min(delta, 360 - delta)
                    d_angle = max(d_angle, delta)
        result = {
            "entry": entry_id,
            "junctions_pdb_vs_mmcif": [len(a), len(b)],
            "same_junctions": a.keys() == b.keys(),
            "differing": differing,
            "measures_compared": compared,
            "max_delta_c_n_angstrom": round(d_length, 6),
            "max_delta_angles_degrees": round(d_angle, 6),
        }
        out.append(result)
        _check(
            checks,
            f"{entry_id} : PDB = mmCIF (jonctions, statuts, constatations, blocage, mesures)",
            bool(a) and a.keys() == b.keys() and not differing and d_length == 0 and d_angle == 0,
            f"{len(a)} / {len(b)} jonctions, {len(differing)} différence(s), {compared} mesures, "
            f"Δ max C–N {d_length:.4f} Å, Δ max angles et ω {d_angle:.4f}°"
            + ("" if d_length == 0 and d_angle == 0 else " : écart non nul à expliquer"),
        )
    return out


def _git(*args: str) -> str | None:
    try:
        result = subprocess.run(
            ["git", *args], cwd=ROOT, capture_output=True, text=True, check=False
        )
    except FileNotFoundError:
        return None
    return result.stdout.strip() if result.returncode == 0 else None


def main() -> int:
    module03 = yaml.safe_load(MODULE03_RESULTS.read_text(encoding="utf-8"))
    module03_sha = {f["file"]: f["sha256"] for f in module03["files"] if "sha256" in f}
    expected = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))["entries"]
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "gemmi": GEMMI_VERSION,
            "biopython": Bio.__version__,
            "commit": _git("rev-parse", "HEAD"),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "files": [],
        },
        "checks": [],
    }
    checks: list[dict[str, Any]] = report["checks"]
    files = report["provenance"]["files"]
    actual: list[dict[str, Any]] = []
    with TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        # 1. Fichiers du module 3 : mêmes URL, mêmes empreintes.
        for name in m3.FILES:
            print(f"… {name}", file=sys.stderr)
            url = m3.BASE + name
            retrieved = download_file(url)
            files.append({"file": name, "source": url, "sha256": retrieved.sha256})
            _check(
                checks,
                f"{name} : même empreinte qu'à la validation du module 3",
                retrieved.sha256 == module03_sha.get(name),
                retrieved.sha256,
            )
            local = workdir / name
            local.write_bytes(retrieved.content)
            if name in UNREADABLE:
                try:
                    read_structure(local, journal=Journal())
                except StructureError as exc:
                    _check(
                        checks,
                        f"{name} : refusé à la lecture (NUMMDL)",
                        "NUMMDL" in str(exc),
                        str(exc).replace(str(local), name)[:160],
                    )
                else:
                    _check(checks, f"{name} : refusé à la lecture (NUMMDL)", False, "lu sans refus")
                continue
            actual += evaluate(local, name)
        # 2. Structures cis versionnées : empreinte vérifiée avant usage.
        for name, sha in CIS_FILES.items():
            print(f"… {name}", file=sys.stderr)
            path = REFERENCE / f"{name}.gz"
            content = gzip.decompress(path.read_bytes())
            digest = _sha256(content)
            files.append(
                {
                    "file": name,
                    "source": f"{CIS_URL}{name} (1er décembre 2026), versionné {path.relative_to(ROOT).as_posix()}",
                    "sha256": digest,
                }
            )
            _check(checks, f"{name} : empreinte du fichier versionné", digest == sha, digest)
            if digest != sha:
                continue
            local = workdir / name
            local.write_bytes(content)
            actual += evaluate(local, name)
        # 3. Peptide synthétique, deux formats.
        for name in SYNTHETIC_FILES:
            path = STRUCTURES / name
            files.append(
                {
                    "file": name,
                    "source": path.relative_to(ROOT).as_posix(),
                    "sha256": _sha256(path.read_bytes()),
                }
            )
            actual += evaluate(path, name)

    compare_to_table(actual, expected, checks)
    check_explicit(actual, checks)
    report["cross_format"] = cross_format(actual, checks)
    changed = step_a_sources_changed(ROOT / "src")
    detail = "modifiés : " + ", ".join(changed) if changed else f"{len(STEP_A_SOURCES)} fichiers"
    _check(checks, "code de l'étape A inchangé (SHA-256 par fichier)", not changed, detail)

    totals: Counter[str] = Counter()
    for e in actual:
        totals.update(e.get("counts", {}))
    report["status_counts"] = dict(sorted(totals.items()))
    report["chains"] = [
        {
            "file": e["file"],
            "model": e["model"],
            "chain": e["chain"],
            **(
                {"not_peptide": e["not_peptide"][:160]}
                if "not_peptide" in e
                else {
                    "junctions": e["junctions"],
                    "counts": e["counts"],
                    "geometry_blocking": e["geometry_blocking"],
                    "non_normal": e["details"],
                }
            ),
        }
        for e in actual
    ]
    failed = [c["check"] for c in checks if not c["ok"]]
    report["summary"] = {"checks": len(checks), "failed": failed}
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
