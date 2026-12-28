"""Validation de M7.1 (topologie NAMD par psfgen) contre sa table attendue.

Table attendue écrite avant ce script dans `validation/data/module07_psfgen_expected.yaml`,
calculée à partir du seul `.rtf` versionné par un générateur hors dépôt qui n'importe rien
de PepForge (`/mnt/project-files/etape-07/m7.1/table_attendue_M7_1.py`). Elle étend la table
de M7.0 aux liaisons, angles, dièdres et impropres (consigne de Firas du 9 décembre 2026) ;
la conformation est déclarée dans chaque cas (Q-M7.0-9 : Ac-GGG-NHMe étendu).

Pour chaque cas, le résultat est **obtenu réellement** : module 2, constructeur du module 5
(conformation de la table, rotamères `RotamerPolicy.rule()`), adaptateur de l'étape 6, puis
`expected_topology` et `NamdWriter`. Il est comparé à la table, jamais à une valeur tirée du
code :

1. topologie attendue de PepForge : `RESI` et patches par position, atomes par résidu,
   nombre d'atomes, charge nette (décimales exactes), termes CMAP, nombres et empreintes
   SHA-256 des liaisons, angles, dièdres et impropres (même texte que le générateur) ;
2. entrées de psfgen, option désactivée (défaut) : note « option désactivée », aucun
   `.psf` produit, `input.pdb` au bon nombre d'atomes et à occupation `1.00`, script sans
   `guesscoord`, avec `first none`, `last none`, `regenerate angles dihedrals` et
   `writepsf x-plor` ;
3. passage psfgen, **seulement avec `--psfgen CHEMIN`** (arbitrage de Firas, Q-M7.0-7) :
   psfgen figé lancé par `NamdToolchain`, relecture de PepForge (16 contrôles depuis 11A)
   conforme, et
   `.psf` relu **par ce script** (lecteur indépendant de `engines.psf`) contre la table.

Sans `--psfgen`, la partie 3 est rapportée « sautée » avec sa raison, jamais comptée réussie.

Résultats dans `validation/results/module07_psfgen.yaml`. Code de sortie : 0 si tous les
contrôles réussissent, psfgen compris ; 3 si tout réussit mais le passage psfgen est sauté ;
1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en modifiant une attente
ni `src/`).
"""

from __future__ import annotations

import argparse
import hashlib
import platform
import sys
import tempfile
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from decimal import Decimal
from pathlib import Path
from typing import Any

import yaml
from provenance import git_output, modified_paths

from pepforge.build import PeptideBuilder, RotamerPolicy
from pepforge.config import PrepConfig
from pepforge.engines.namd import OPTION_DISABLED, NamdWriter
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.engines.psfgen import INPUT_PDB, OUTPUT_PSF, SCRIPT_NAME
from pepforge.exceptions import ExternalRunFailedError
from pepforge.forcefields import Charmm36mAdapter
from pepforge.forcefields.charmm_rtf import ExpectedTopology, expected_topology, read_rtf
from pepforge.io import parse_sequence
from pepforge.pipeline.stage import StageContext
from pepforge.pipeline.stages import ProtonationStage
from pepforge.report import Journal

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_TABLE = ROOT / "validation" / "data" / "module07_psfgen_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "module07_psfgen.yaml"
RTF = ROOT / "src" / "pepforge" / "forcefields" / "data" / "charmm36m" / "top_all36_prot.rtf"
SKIPPED_REASON = "psfgen non lancé : option désactivée (--psfgen non fourni)"


class Ledger:
    """Contrôles exécutés, et parties sautées avec leur raison."""

    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []
        self.skipped: list[str] = []

    def check(self, name: str, ok: bool, detail: Any) -> None:
        self.checks.append({"check": name, "ok": bool(ok), "detail": detail})

    @contextmanager
    def section(self, name: str) -> Iterator[None]:
        """Une exception inattendue est un échec nommé, jamais une trace sans résultats."""
        try:
            yield
        except Exception as exc:  # tout écart doit être rapporté, jamais une trace
            self.check(
                f"{name} : exécution sans exception inattendue",
                False,
                f"{type(exc).__name__} : {exc}",
            )


def _text_sha256(path: Path) -> str:
    """Empreinte d'un fichier texte, fins de ligne normalisées en LF (ARCHITECTURE 19.5)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


# ---------------------------------------------------------- texte des termes (générateur)


def _text(term: Iterable[tuple[int, str]]) -> str:
    return " ".join(f"{position}:{name}" for position, name in term)


def _digest(items: Iterable[str]) -> str:
    return hashlib.sha256("\n".join(sorted(items)).encode()).hexdigest()


def summarize(topology: ExpectedTopology) -> dict[str, Any]:
    """Même forme que la table : atomes, charge, CMAP, nombres et empreintes des termes."""
    per = topology.atoms_per_residue()
    return {
        "atoms_per_residue": [sorted(per[p]) for p in sorted(per)],
        "atom_count": len(topology.atoms),
        "net_charge": topology.net_charge,
        "cmap_terms": sorted([f"{p}:{n}" for p, n in term] for term in topology.cmaps),
        "cmap_count": len(topology.cmaps),
        "cmap_central_residues": sorted({term[2][0] for term in topology.cmaps}),
        "bond_count": len(topology.bonds),
        "angle_count": len(topology.angles),
        "dihedral_count": len(topology.dihedrals),
        "improper_count": len(topology.impropers),
        "bonds_sha256": _digest(_text(sorted(b)) for b in topology.bonds),
        "angles_sha256": _digest(_text(a) for a in topology.angles),
        "dihedrals_sha256": _digest(_text(d) for d in topology.dihedrals),
        "impropers_sha256": _digest(_text(i) for i in topology.impropers),
    }


# ------------------------------------------------- lecteur .psf indépendant de engines.psf


def read_psf_independent(path: Path) -> dict[str, Any]:
    """Atomes et sections d'un `.psf` X-PLOR, lus sans le code de PepForge.

    Colonnes : numéro, segment, résidu, nom de résidu, atome, type, charge, masse. Les termes
    sont rendus en couples (résidu, atome) ; segment unique attendu.
    """
    lines = path.read_text(encoding="ascii").splitlines()
    atoms: dict[int, tuple[int, str, str, Decimal]] = {}
    sections: dict[str, list[tuple[tuple[int, str], ...]]] = {"!NCRTERM": []}
    width = {"!NBOND": 2, "!NTHETA": 3, "!NPHI": 4, "!NIMPHI": 4, "!NCRTERM": 8}
    index = 0
    while index < len(lines):
        words = lines[index].split()
        index += 1
        if len(words) >= 2 and words[1].startswith("!NATOM"):
            for _ in range(int(words[0])):
                fields = lines[index].split()
                index += 1
                atoms[int(fields[0])] = (int(fields[2]), fields[4], fields[5], Decimal(fields[6]))
        elif len(words) >= 2 and words[1].split(":")[0] in width:
            name = words[1].split(":")[0]
            count, size = int(words[0]), width[name]
            numbers: list[int] = []
            while len(numbers) < count * size:
                numbers.extend(int(x) for x in lines[index].split())
                index += 1
            sections[name] = [
                tuple((atoms[n][0], atoms[n][1]) for n in numbers[i : i + size])
                for i in range(0, len(numbers), size)
            ]
    return {"atoms": atoms, "sections": sections}


def psf_summary(psf: dict[str, Any]) -> dict[str, Any]:
    atoms = psf["atoms"]
    sections = psf["sections"]
    per: dict[int, list[str]] = {}
    for residue, name, _type, _charge in atoms.values():
        per.setdefault(residue, []).append(name)
    angles = [min(t, t[::-1]) for t in sections["!NTHETA"]]
    dihedrals = [min(t, t[::-1]) for t in sections["!NPHI"]]
    return {
        "atoms_per_residue": [sorted(per[p]) for p in sorted(per)],
        "atom_count": len(atoms),
        "net_charge": sum((a[3] for a in atoms.values()), Decimal(0)),
        "cmap_terms": sorted([f"{p}:{n}" for p, n in t] for t in sections["!NCRTERM"]),
        "cmap_count": len(sections["!NCRTERM"]),
        "bond_count": len(sections["!NBOND"]),
        "angle_count": len(angles),
        "dihedral_count": len(dihedrals),
        "improper_count": len(sections["!NIMPHI"]),
        "bonds_sha256": _digest(_text(sorted(b)) for b in sections["!NBOND"]),
        "angles_sha256": _digest(_text(a) for a in angles),
        "dihedrals_sha256": _digest(_text(d) for d in dihedrals),
        "impropers_sha256": _digest(_text(i) for i in sections["!NIMPHI"]),
    }


# ---------------------------------------------------------------------------- cas

COMPARED = (
    "atoms_per_residue",
    "atom_count",
    "cmap_terms",
    "cmap_count",
    "bond_count",
    "angle_count",
    "dihedral_count",
    "improper_count",
    "bonds_sha256",
    "angles_sha256",
    "dihedrals_sha256",
    "impropers_sha256",
)


def compare(where: str, got: dict[str, Any], case: dict[str, Any], ledger: Ledger) -> None:
    for key in COMPARED:
        ledger.check(
            f"{where} : {key}",
            got[key] == case[key],
            got[key]
            if key.endswith(("count", "sha256"))
            else None
            if got[key] == case[key]
            else got[key],
        )
    ledger.check(
        f"{where} : charge nette (décimales exactes)",
        got["net_charge"] == Decimal(case["net_charge"]),
        str(got["net_charge"]),
    )


def build_case(case: dict[str, Any]) -> tuple[Any, Any]:
    peptide = parse_sequence(case["sequence"], notation="one_letter")
    context = StageContext(
        config=PrepConfig(ph=case["ph"], protonation=dict(case["imposed"])), workdir=Path(".")
    )
    protonated = ProtonationStage().run(peptide, context)
    structure = (
        PeptideBuilder(
            case["conformation"],
            protonated,
            proline_puckers=dict(case["puckers"]) or None,
            rotamers=RotamerPolicy.rule(),
        )
        .construct(peptide, Journal())
        .structure
    )
    return structure, Charmm36mAdapter().parametrize(protonated)


def validate_case(
    case: dict[str, Any],
    blocks: Any,
    workdir: Path,
    toolchain: NamdToolchain | None,
    ledger: Ledger,
) -> dict[str, Any]:
    where = f"cas {case['id']} {case['sequence']} pH {case['ph']} ({case['conformation']})"
    structure, params = build_case(case)
    topology = expected_topology(params, blocks)
    ledger.check(
        f"{where} : RESI puis patches par position",
        [list(b) for b in topology.blocks_per_position] == case["residues"],
        [list(b) for b in topology.blocks_per_position],
    )
    compare(f"{where} : topologie attendue de PepForge", summarize(topology), case, ledger)
    ledger.check(
        f"{where} : charge de l'étape 6 = charge de la table",
        Decimal(str(params.net_charge)) == Decimal(case["net_charge"]),
        str(params.net_charge),
    )

    off = workdir / f"cas{case['id']:02d}_option_desactivee"
    files = NamdWriter().write_topology(structure, params, off)
    pdb_lines = [
        line
        for line in (off / INPUT_PDB).read_text(encoding="ascii").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    script = "\n".join(
        line
        for line in (off / SCRIPT_NAME).read_text(encoding="ascii").splitlines()
        if not line.lstrip().startswith("#")
    )
    ledger.check(
        f"{where} : option désactivée, aucun outil lancé",
        files.notes == (OPTION_DISABLED,)
        and files.net_charge is None
        and files.atom_count is None
        and not (off / OUTPUT_PSF).exists(),
        list(files.notes),
    )
    ledger.check(
        f"{where} : input.pdb, un atome par atome attendu, occupation 1.00",
        len(pdb_lines) == case["atom_count"] and all(line[54:60] == "  1.00" for line in pdb_lines),
        len(pdb_lines),
    )
    required = ("first none", "last none", "regenerate angles dihedrals", "writepsf x-plor")
    absent = [text for text in required if text not in script]
    ledger.check(
        f"{where} : commandes du script psfgen (relevées en M7.0, jamais guesscoord)",
        not absent and "guesscoord" not in script,
        absent or "conforme",
    )

    result: dict[str, Any] = {
        "id": case["id"],
        "sequence": case["sequence"],
        "conformation": case["conformation"],
        "atom_count": len(topology.atoms),
        "net_charge": str(topology.net_charge),
        "cmap_count": len(topology.cmaps),
        "terms": [
            len(topology.bonds),
            len(topology.angles),
            len(topology.dihedrals),
            len(topology.impropers),
        ],
    }
    if toolchain is None:
        result["psfgen"] = "sauté : " + " ; ".join(ledger.skipped)
        return result

    on = workdir / f"cas{case['id']:02d}_psfgen"
    try:
        produced = NamdWriter(toolchain).write_topology(structure, params, on)
    except ExternalRunFailedError as error:
        ledger.check(f"{where} : passage psfgen et relecture conformes", False, str(error))
        result["psfgen"] = f"FAIL {error.category}"
        return result
    ok = (
        len(produced.notes) == 1
        and produced.notes[0].startswith("relecture : ")
        and "conformes" in produced.notes[0]
    )
    ledger.check(f"{where} : passage psfgen et relecture conformes", ok, list(produced.notes))
    if not ok:
        result["psfgen"] = "SKIPPED ou non conforme : " + " ; ".join(produced.notes)
        return result
    compare(
        f"{where} : .psf relu par ce script",
        psf_summary(read_psf_independent(produced.files["topology"])),
        case,
        ledger,
    )
    ledger.check(
        f"{where} : charge et atomes relus dans le .psf par l'écrivain",
        produced.atom_count == case["atom_count"]
        and Decimal(str(produced.net_charge)) == Decimal(case["net_charge"]),
        {"atom_count": produced.atom_count, "net_charge": produced.net_charge},
    )
    result["psfgen"] = produced.notes[0]
    result["tool_versions"] = {k: v for k, v in produced.tool_versions.items() if k != "tool_path"}
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--psfgen", type=Path, help="psfgen figé ; sans lui, passage sauté")
    parser.add_argument("--platform", help="plateforme déclarée, exigée avec --psfgen")
    args = parser.parse_args()
    if args.psfgen is not None and args.platform is None:
        parser.error("--platform est exigé avec --psfgen (plateforme déclarée, jamais devinée)")
    ledger = Ledger()
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
    blocks = read_rtf(RTF)
    toolchain = None
    if args.psfgen is not None:
        toolchain = NamdToolchain(platform=args.platform, psfgen=args.psfgen)
        refused = toolchain.check("psfgen")
        if refused is not None:
            # outil absent ou SHA-256 différent : SKIPPED nommé, jamais compté réussi
            ledger.skipped.append(refused.describe())
            toolchain = None
    else:
        ledger.skipped.append(SKIPPED_REASON)
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _text_sha256(EXPECTED_TABLE),
            "psfgen_option": "activée" if toolchain is not None else "désactivée",
            "platform": args.platform if toolchain is not None else None,
        },
        "cases": [],
    }
    with ledger.section("source de la table"):
        ledger.check(
            "SHA-256 du .rtf versionné = celui de la table",
            hashlib.sha256(RTF.read_bytes()).hexdigest() == table["source"]["rtf_sha256"],
            table["source"]["rtf_sha256"],
        )
        lines = {name: blocks[name].line for name in table["source"]["lines"]}
        ledger.check(
            "lignes des RESI et PRES lues par PepForge = lignes de la table",
            lines == table["source"]["lines"],
            None if lines == table["source"]["lines"] else lines,
        )
    with tempfile.TemporaryDirectory(prefix="m71-") as tmp:
        for case in table["cases"]:
            with ledger.section(f"cas {case['id']}"):
                report["cases"].append(validate_case(case, blocks, Path(tmp), toolchain, ledger))
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "skipped": ledger.skipped,
        "cases": len(report["cases"]),
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    if failed:
        return 1
    return 3 if ledger.skipped else 0


if __name__ == "__main__":
    sys.exit(main())
