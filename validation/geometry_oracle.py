"""Oracle de `geometry.after_minimization` : calcul indépendant de PepForge (étape 9, M9.3.1).

Versionné ici sur décision de Firas du 22 décembre 2026 (Q-M9.3.0-1 (a)) : c'est le script de la
table attendue de M9.3.0 (hors dépôt, `etape-09/m9.3/m9.3.0/scripts/table_attendue_M9_3_0.py`,
SHA-256 30032bf7…3266), sans import de PepForge, **relancé par `module09_protocol.py` sur le
`.coor` de chaque passage** : la minimisation de 10 000 pas n'est pas reproductible d'un
lancement à l'autre (limitation 10 du document M9.1), donc les valeurs de sortie se comparent à
l'oracle du même passage, jamais à une table. Seules différences avec le script de M9.3.0 : le
dossier du protocole est un argument (`judge(proto, ccd)`), et `main` prend son sous-dossier.

Aucun module de PepForge n'est importé (seuls PyYAML et la bibliothèque standard). Lectures :

- CIF du CCD versionnés dans le dépôt (src/pepforge/residues/data/ccd/, SHA-256 contrôlés contre
  le SHA256SUMS du même dossier) : centres stéréogènes (`pdbx_stereo_config` R ou S), voisins
  liés (`_chem_comp_bond`), coordonnées idéales (`pdbx_model_Cartn_*_ideal`) ;
- dans le dossier du protocole écrit par PepForge : `systeme.psf` (X-PLOR, lu ici par un lecteur
  propre), `systeme.pdb` (entrée de la minimisation, colonnes fixes) et
  `sorties/minimisation.coor` (format « namdbin » du guide de NAMD 3.0, section 3.1.5, p. 26 :
  nombre d'atomes en entier de 32 bits puis X, Y, Z en doubles de 64 bits ; boutisme déduit du
  nombre d'atomes, p. 26 et p. 28).

Définition (Firas, document M9.1 section 8, acceptée le 22 décembre 2026 ; arbitrage M9.3,
Q-M9.3-10 (a) et Q-M9.3-11 (a)) :

1. chiralité inchangée de chaque centre stéréogène du peptide : signe du volume orienté
   V = (a - c) . ((b - c) x (d - c)), c le centre, a, b, d ses trois voisins lourds dans l'ordre
   des atomes du CIF ; le signe sur l'entrée doit être celui de la sortie (le signe du CCD idéal
   est rapporté pour information) ;
2. aucune liaison peptidique passée de trans à cis ou l'inverse : cis si |omega| < 90 degrés,
   trans sinon ; la frontière de 90 degrés est celle de la définition (« frontière de 90°
   déjà retenue à l'étape 7 », Q-M7-6), écrite ici d'après ce texte et non relue dans un
   fichier de PepForge ; groupes terminaux (Q-M9.3-10 (a), noms relevés dans le .rtf versionné) :
   ACE et ACP, omega = CAY-CY-N-CA (rtf l. 1350 et 1399) ; CT3 (NME), omega = CA-C-NT-CAT
   (rtf l. 1571) ; CT2 (NH2), pas de quatrième atome lourd : HT1 doit rester cis à O,
   dièdre O-C-NT-HT1 (rtf l. 1540, « HT1 is cis to O ») ;
3. déplacement maximal et RMSD des atomes lourds du peptide, sans superposition ni recentrage,
   rapportés sans verdict.

Le groupe terminal est reconnu ici par les noms d'atomes du patch (CAY et CY sur le premier
résidu ; CAT sur le dernier ; NT, HT1, HT2 sans CAT sur le dernier), méthode distincte de celle
de PepForge (patch relu sur la ligne « REMARKS patch » du .psf) : c'est voulu, l'oracle ne
recopie pas le code. Atome lourd = masse du .psf supérieure à 2,0 (hydrogène : 1,008).
"""

from __future__ import annotations

import argparse
import hashlib
import math
import struct
import sys
from itertools import pairwise
from pathlib import Path

import yaml

CIS_LIMIT_DEGREES = 90.0
HEAVY_MASS = 2.0
SOLVENT_RESIDUES = {"TIP3", "SOD", "CLA"}
CHARMM_TO_CCD = {"HSD": "HIS", "HSE": "HIS", "HSP": "HIS"}
PROTOCOL_SUBDIR = Path("niveau2") / "protocole"
"""Sous-dossier du protocole de niveau 2 dans un dossier de cas (`module09_protocol.py`)."""


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------- CCD


def _tokens(line: str) -> list[str]:
    out: list[str] = []
    i = 0
    while i < len(line):
        if line[i].isspace():
            i += 1
            continue
        if line[i] in "\"'":
            q = line[i]
            j = line.index(q, i + 1)
            out.append(line[i + 1 : j])
            i = j + 1
        else:
            j = i
            while j < len(line) and not line[j].isspace():
                j += 1
            out.append(line[i:j])
            i = j
    return out


def read_loop(text: str, prefix: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    for start, line in enumerate(lines):
        if line.strip() == "loop_" and lines[start + 1].startswith(prefix):
            break
    else:
        raise ValueError(f"boucle {prefix} absente")
    names: list[str] = []
    k = start + 1
    while lines[k].startswith(prefix):
        names.append(lines[k].strip()[len(prefix) :])
        k += 1
    rows: list[dict[str, str]] = []
    while k < len(lines) and not lines[k].startswith("#"):
        values = _tokens(lines[k])
        if len(values) != len(names):
            raise ValueError(f"ligne {k + 1} : {len(values)} valeurs pour {len(names)} colonnes")
        rows.append(dict(zip(names, values, strict=True)))
        k += 1
    return rows


def load_ccd(ccd_dir: Path) -> dict[str, dict]:
    sums = {}
    for line in (ccd_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, name = line.split()
            sums[name.lstrip("*")] = digest
    out: dict[str, dict] = {}
    for cif in sorted(ccd_dir.glob("*.cif")):
        if sums.get(cif.name) != sha256(cif):
            raise SystemExit(f"{cif.name} : SHA-256 différent de SHA256SUMS")
        text = cif.read_text(encoding="utf-8")
        atoms = read_loop(text, "_chem_comp_atom.")
        bonds = read_loop(text, "_chem_comp_bond.")
        order = [a["atom_id"] for a in atoms]
        element = {a["atom_id"]: a["type_symbol"] for a in atoms}
        ideal = {
            a["atom_id"]: tuple(float(a[f"pdbx_model_Cartn_{x}_ideal"]) for x in "xyz")
            for a in atoms
        }
        neighbours: dict[str, set[str]] = {n: set() for n in order}
        for b in bonds:
            neighbours[b["atom_id_1"]].add(b["atom_id_2"])
            neighbours[b["atom_id_2"]].add(b["atom_id_1"])
        centres = {}
        for a in atoms:
            if a["pdbx_stereo_config"] in ("R", "S"):
                heavy = [n for n in order if n in neighbours[a["atom_id"]] and element[n] != "H"]
                centres[a["atom_id"]] = {"config": a["pdbx_stereo_config"], "heavy": heavy}
        out[cif.stem] = {
            "centres": centres,
            "ideal": ideal,
            "sha256": sums[cif.name],
        }
    return out


# ---------------------------------------------------------------- psf, pdb, coor


def read_psf(path: Path) -> tuple[list[dict], list[tuple[int, int]]]:
    lines = path.read_text(encoding="ascii").splitlines()
    atoms: list[dict] = []
    bonds: list[tuple[int, int]] = []
    k = 0
    while "!NATOM" not in lines[k]:
        k += 1
    natom = int(lines[k].split()[0])
    for line in lines[k + 1 : k + 1 + natom]:
        f = line.split()
        atoms.append(
            {
                "index": int(f[0]) - 1,
                "segid": f[1],
                "resid": f[2],
                "resname": f[3],
                "name": f[4],
                "mass": float(f[7]),
            }
        )
    while "!NBOND" not in lines[k]:
        k += 1
    nbond = int(lines[k].split()[0])
    values: list[int] = []
    k += 1
    while len(values) < 2 * nbond:
        values += [int(v) for v in lines[k].split()]
        k += 1
    bonds = [(values[2 * i] - 1, values[2 * i + 1] - 1) for i in range(nbond)]
    return atoms, bonds


def read_pdb(path: Path, atoms: list[dict]) -> list[tuple[float, float, float]]:
    xyz = []
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            a = atoms[len(xyz) - 1]
            if line[12:16].strip() != a["name"] or line[17:21].strip() != a["resname"]:
                raise SystemExit(f"{path} : atome {len(xyz)} différent du .psf")
    if len(xyz) != len(atoms):
        raise SystemExit(f"{path} : {len(xyz)} atomes, .psf {len(atoms)}")
    return xyz


def read_namdbin(path: Path, natom: int) -> tuple[list[tuple[float, float, float]], str]:
    data = path.read_bytes()
    if len(data) != 4 + 24 * natom:
        raise SystemExit(f"{path} : {len(data)} octets, attendu 4 + 24 x {natom}")
    orders = [o for o in ("<", ">") if struct.unpack(o + "i", data[:4])[0] == natom]
    if len(orders) != 1:
        raise SystemExit(f"{path} : boutisme indécidable ({orders})")
    o = orders[0]
    values = struct.unpack(f"{o}{3 * natom}d", data[4:])
    xyz = [(values[3 * i], values[3 * i + 1], values[3 * i + 2]) for i in range(natom)]
    if not all(math.isfinite(v) for v in values):
        raise SystemExit(f"{path} : coordonnée non finie")
    return xyz, {"<": "petit-boutiste", ">": "gros-boutiste"}[o]


# ---------------------------------------------------------------- géométrie


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def volume(c, a, b, d) -> float:
    return dot(sub(a, c), cross(sub(b, c), sub(d, c)))


def dihedral(p0, p1, p2, p3) -> float:
    b0 = sub(p0, p1)
    b1 = sub(p2, p1)
    b2 = sub(p3, p2)
    n1 = math.sqrt(dot(b1, b1))
    u = (b1[0] / n1, b1[1] / n1, b1[2] / n1)
    v = sub(b0, tuple(dot(b0, u) * x for x in u))
    w = sub(b2, tuple(dot(b2, u) * x for x in u))
    x = dot(v, w)
    y = dot(cross(u, v), w)
    return math.degrees(math.atan2(y, x))


def klass(angle: float) -> str:
    return "cis" if abs(angle) < CIS_LIMIT_DEGREES else "trans"


def sign(v: float) -> str:
    return "+" if v > 0 else ("-" if v < 0 else "0")


# ---------------------------------------------------------------- un cas


def judge(proto: Path, ccd: dict) -> dict:
    """Mesures et verdict attendu sur le dossier du protocole `proto`."""
    case_dir = proto
    psf_path = proto / "systeme.psf"
    pdb_path = proto / "systeme.pdb"
    coor_path = proto / "sorties" / "minimisation.coor"
    atoms, bonds = read_psf(psf_path)
    before = read_pdb(pdb_path, atoms)
    after, endianness = read_namdbin(coor_path, len(atoms))
    seg = atoms[0]["segid"]
    peptide = [a for a in atoms if a["segid"] == seg]
    by_solvent = [a for a in atoms if a["resname"] not in SOLVENT_RESIDUES]
    if [a["index"] for a in peptide] != [a["index"] for a in by_solvent]:
        raise SystemExit(f"{case_dir} : segment du peptide différent des résidus non solvant")
    residues: dict[str, dict[str, int]] = {}
    resnames: dict[str, str] = {}
    for a in peptide:
        residues.setdefault(a["resid"], {})[a["name"]] = a["index"]
        resnames[a["resid"]] = a["resname"]
    order = list(residues)
    bonded = {frozenset(b) for b in bonds}

    def label(i: int) -> str:
        a = atoms[i]
        return f"{a['resname']}{a['resid']}:{a['name']}"

    # (1) centres stéréogènes
    centres = []
    for resid in order:
        comp = CHARMM_TO_CCD.get(resnames[resid], resnames[resid])
        for centre, info in ccd[comp]["centres"].items():
            names = residues[resid]
            if len(info["heavy"]) != 3:
                raise SystemExit(f"{comp} {centre} : {len(info['heavy'])} voisins lourds")
            idx = [names[centre]] + [names[n] for n in info["heavy"]]
            for n in idx[1:]:
                if frozenset((idx[0], n)) not in bonded:
                    raise SystemExit(f"{label(idx[0])}-{label(n)} : liaison absente du .psf")
            ideal = ccd[comp]["ideal"]
            v_ccd = volume(*(ideal[n] for n in [centre, *info["heavy"]]))
            v_in = volume(*(before[i] for i in idx))
            v_out = volume(*(after[i] for i in idx))
            centres.append(
                {
                    "centre": label(idx[0]),
                    "voisins": info["heavy"],
                    "config_ccd": info["config"],
                    "volume_ccd": round(v_ccd, 3),
                    "volume_entree": round(v_in, 3),
                    "volume_sortie": round(v_out, 3),
                    "signe_ccd_entree_sortie": sign(v_ccd) + sign(v_in) + sign(v_out),
                    "inchange": sign(v_in) == sign(v_out),
                }
            )
    # (2) liaisons peptidiques entre résidus, puis groupes terminaux
    omegas = []
    for i, j in bonds:
        for c, n in ((i, j), (j, i)):
            ac, an = atoms[c], atoms[n]
            if (
                ac["segid"] == seg
                and an["segid"] == seg
                and ac["name"] == "C"
                and an["name"] == "N"
                and ac["resid"] != an["resid"]
            ):
                quad = [residues[ac["resid"]]["CA"], c, n, residues[an["resid"]]["CA"]]
                omegas.append(("entre résidus", quad))
    first, last = residues[order[0]], residues[order[-1]]
    terminal = {"N": "aucun (amine libre)", "C": "aucun (acide libre)"}
    if "CAY" in first and "CY" in first:
        terminal["N"] = "ACE/ACP (CAY, CY)"
        omegas.append(("ACE", [first["CAY"], first["CY"], first["N"], first["CA"]]))
    if "CAT" in last:
        terminal["C"] = "CT3 (NT, CAT)"
        omegas.append(("CT3", [last["CA"], last["C"], last["NT"], last["CAT"]]))
    elif "NT" in last and "HT1" in last and "HT2" in last:
        terminal["C"] = "CT2 (NT, HT1, HT2)"
        omegas.append(("CT2 : HT1 cis à O", [last["O"], last["C"], last["NT"], last["HT1"]]))
    omega_rows = []
    for kind, quad in sorted(omegas, key=lambda q: q[1][1]):
        for a, b in pairwise(quad):
            if frozenset((a, b)) not in bonded:
                raise SystemExit(f"{label(a)}-{label(b)} : liaison absente du .psf")
        w_in = dihedral(*(before[i] for i in quad))
        w_out = dihedral(*(after[i] for i in quad))
        expected = "cis" if kind.startswith("CT2") else None
        row = {
            "nature": kind,
            "atomes": [label(i) for i in quad],
            "diedre_entree": round(w_in, 2),
            "diedre_sortie": round(w_out, 2),
            "classe_entree": klass(w_in),
            "classe_sortie": klass(w_out),
            "inchangee": klass(w_in) == klass(w_out),
        }
        if expected is not None:
            row["classe_attendue_rtf"] = expected
        omega_rows.append(row)
    n_between = sum(1 for k, _ in omegas if k == "entre résidus")
    if n_between != len(order) - 1:
        raise SystemExit(f"{case_dir} : {n_between} liaisons peptidiques pour {len(order)} résidus")
    # (3) déplacement et RMSD des atomes lourds, sans superposition
    heavy = [a["index"] for a in peptide if a["mass"] > HEAVY_MASS]
    disp = [math.dist(before[i], after[i]) for i in heavy]
    k_max = max(range(len(heavy)), key=lambda k: disp[k])
    rmsd = math.sqrt(sum(d * d for d in disp) / len(disp))
    verdict = all(c["inchange"] for c in centres) and all(r["inchangee"] for r in omega_rows)
    return {
        "fichiers": {
            "systeme.psf": sha256(psf_path),
            "systeme.pdb": sha256(pdb_path),
            "minimisation.coor": sha256(coor_path),
        },
        "atomes_systeme": len(atoms),
        "coor_boutisme": endianness,
        "atomes_peptide": len(peptide),
        "atomes_lourds_peptide": len(heavy),
        "residus": [f"{resnames[r]}{r}" for r in order],
        "groupes_terminaux": terminal,
        "centres": centres,
        "liaisons": omega_rows,
        "deplacement_max": {"atome": label(heavy[k_max]), "angstrom": round(disp[k_max], 4)},
        "rmsd_lourds_angstrom": round(rmsd, 4),
        "verdict_attendu": "PASS" if verdict else "FAIL",
    }


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--repo", type=Path, required=True, help="worktree propre de main")
    p.add_argument("--cases", type=Path, required=True, help="dossier des 12 cas (casNN/)")
    p.add_argument(
        "--subdir", type=Path, default=PROTOCOL_SUBDIR, help="dossier du protocole dans casNN/"
    )
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    ccd = load_ccd(args.repo / "src/pepforge/residues/data/ccd")
    rtf = args.repo / "src/pepforge/forcefields/data/charmm36m/top_all36_prot.rtf"
    table = yaml.safe_load(
        (args.repo / "validation/data/module07_psfgen_expected.yaml").read_text(encoding="utf-8")
    )
    peptides = {c["id"]: c for c in table["cases"]}
    out = {
        "definition": "document M9.1 section 8 (Firas, 22/12/2026) ; Q-M9.3-10 (a), Q-M9.3-11 (a)",
        "frontiere_cis_degres": CIS_LIMIT_DEGREES,
        "rtf_sha256": sha256(rtf),
        "catalogue_centres_ccd": {
            comp: {c: v["config"] for c, v in d["centres"].items()}
            for comp, d in ccd.items()
            if d["centres"]
        },
        "cases": [],
    }
    for case_dir in sorted(args.cases.glob("cas[0-9][0-9]")):
        number = int(case_dir.name[3:])
        row = judge(case_dir / args.subdir, ccd)
        pep = peptides[number]
        row = {
            "case": number,
            "peptide": pep["sequence"],
            "conformation": pep["conformation"],
            "ph": pep["ph"],
            **row,
        }
        out["cases"].append(row)
    args.out.write_text(yaml.safe_dump(out, allow_unicode=True, sort_keys=False), encoding="utf-8")
    for r in out["cases"]:
        print(
            f"cas {r['case']:02d} {r['peptide']:<13} centres {len(r['centres'])} "
            f"liaisons {len(r['liaisons'])} dmax {r['deplacement_max']['angstrom']:.4f} "
            f"({r['deplacement_max']['atome']}) rmsd {r['rmsd_lourds_angstrom']:.4f} "
            f"{r['verdict_attendu']}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
