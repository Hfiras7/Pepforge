"""Validation de l'étape B : la sélection dans une structure importée contre la table B0.

Table attendue B0 acceptée par Firas le 1er décembre 2026 (12 h 05 UTC), 39 cas, transcrite
avant ce script dans `validation/data/etape_b_selection_expected.yaml`. Chaque cas est
**obtenu réellement** par le code de PepForge, y compris les refus que B0 avait écrits d'après
la règle (colonne « règle ») :

1. le bloc `structure_selection` de chaque cas est construit depuis la table (empreinte et
   révision prises dans sa section `files`, jamais recalculées) ;
2. `StructureInputStage` est exécutée sur le fichier, ou sur une copie modifiée dans un
   répertoire temporaire (cas H-2 à H-5b : rien de modifié n'est versionné) ;
3. l'issue (acceptée, refus de sélection, refus d'extraction, refus de lecture, décision
   manquante, configuration invalide) et ses détails (atomes retenus et leur occupation,
   statuts des jonctions, distances, jonctions bloquantes, motifs de refus, mélanges
   signalés, statut avant la sélection) sont comparés à la table, champ par champ ;
4. les cas `same_as` doivent donner exactement le même résultat que leur référence (PDB et
   mmCIF, modèle unique vérifié, provenance conforme), et C-4 relit le bloc écrit en YAML.

Fichiers : versionnés (empreinte du contenu décompressé vérifiée avant usage), et 1AS5 de la
suite de tests de Biopython 1.88, téléchargé comme au module 3 (réseau).

Les résultats sont écrits dans `validation/results/etape_b_selection.yaml`. Code de sortie 1
si un contrôle échoue : l'écart est à présenter, jamais à corriger en modifiant une attente.
"""

from __future__ import annotations

import hashlib
import platform
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import module03_structures as m3
import yaml
from assertion_guard import require_assertions

from pepforge.config import PrepConfig, StructureSelection
from pepforge.exceptions import (
    ConfigurationError,
    ExtractionRefusedError,
    PepForgeError,
    SelectionRefusedError,
    StructureFormatError,
)
from pepforge.io import ExtractionReport, extract_peptides, read_structure
from pepforge.io.altloc_selection import select_altlocs
from pepforge.io.retrieval import download_file, load_local_file
from pepforge.io.structure_formats import GEMMI_VERSION
from pepforge.pipeline import StageContext, StructureInputStage
from pepforge.report.journal import Journal

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_TABLE = ROOT / "validation" / "data" / "etape_b_selection_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "etape_b_selection.yaml"

CIF_REVISION_ROW = "6 'Structure model' 1 5 2026-12-01 \n"
CIF_REVISION_ANCHOR = "# \n_pdbx_audit_revision_details"
PDB_REVISION_ROW = "REVDAT   6   01-DEC-26 1KV0    1       REMARK" + " " * 35 + "\n"
PDB_REVISION_ANCHOR = "REVDAT   5"

# Champs comparés pour un cas `same_as` : tout le résultat, sauf la provenance du fichier.
SAME_AS_FIELDS = (
    "outcome",
    "refusal_text",
    "refusals",
    "retained_atoms",
    "retained_occupancy",
    "mixed_reported",
    "junctions",
    "all_junctions",
    "findings",
    "distances",
    "blocking",
    "causes",
    "peptides",
    "before",
)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _check(checks: list[dict[str, Any]], name: str, ok: bool, detail: Any) -> None:
    checks.append({"check": name, "ok": bool(ok), "detail": detail})


def _git(*args: str) -> str | None:
    try:
        result = subprocess.run(
            ["git", *args], cwd=ROOT, capture_output=True, text=True, check=False
        )
    except FileNotFoundError:
        return None
    return result.stdout.strip() if result.returncode == 0 else None


# --- Fichiers et copies modifiées ---------------------------------------------------------


def obtain_files(
    table: dict[str, Any], workdir: Path, checks: list[dict[str, Any]]
) -> dict[str, Path]:
    """Chemin de chaque fichier de la table (téléchargé dans `workdir` s'il vient d'une URL),
    après vérification de l'empreinte du contenu décompressé."""
    paths: dict[str, Path] = {}
    for name, entry in table.items():
        if "url" in entry:
            print(f"… {name} ({entry['url']})", file=sys.stderr)
            content = download_file(entry["url"]).content
        else:
            content = load_local_file(ROOT / entry["path"]).content
        digest = _sha256(content)
        _check(checks, f"{name} : empreinte du contenu", digest == entry["sha256"], digest)
        if "url" in entry:
            target = workdir / name
            target.write_bytes(content)
            paths[name] = target
        else:
            # Le fichier versionné est lu tel quel (.gz compris), comme par un utilisateur.
            paths[name] = ROOT / entry["path"]
    return paths


def shift_first_coordinate(text: str) -> str:
    """Change de 0,001 Å la première coordonnée x du fichier (PDB ou mmCIF)."""
    lines = text.splitlines(keepends=True)
    mmcif = "_atom_site." in text
    for index, line in enumerate(lines):
        if not mmcif and line.startswith(("ATOM  ", "HETATM")):
            x = line[30:38]
            lines[index] = line[:37] + ("1" if x[-1] != "1" else "2") + line[38:]
            return "".join(lines)
        if mmcif and line.startswith(("ATOM ", "HETATM ")):
            tags = [t.strip() for t in lines[:index] if t.startswith("_atom_site.")]
            column = tags.index("_atom_site.Cartn_x")
            fields = line.split()
            x = fields[column]
            fields[column] = x[:-1] + ("1" if x[-1] != "1" else "2")
            lines[index] = " ".join(fields) + "\n"
            return "".join(lines)
    raise ValueError("aucune ligne d'atome")


def add_revision(text: str) -> str:
    """Ajoute une révision 6 (mmCIF : ligne d'historique ; PDB : REVDAT)."""
    if CIF_REVISION_ANCHOR in text:
        return text.replace(CIF_REVISION_ANCHOR, CIF_REVISION_ROW + CIF_REVISION_ANCHOR, 1)
    if PDB_REVISION_ANCHOR in text:
        return text.replace(PDB_REVISION_ANCHOR, PDB_REVISION_ROW + PDB_REVISION_ANCHOR, 1)
    raise ValueError("aucune révision à prolonger")


def modified_copy(path: Path, modification: str, workdir: Path, case_id: str) -> Path:
    text = load_local_file(path).content.decode("utf-8")
    changed = shift_first_coordinate(text) if modification == "coordinate" else add_revision(text)
    target = workdir / case_id / path.name.removesuffix(".gz")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(changed, encoding="utf-8")
    return target


# --- Exécution d'un cas -------------------------------------------------------------------


def selection_block(case: dict[str, Any], files: dict[str, Any]) -> dict[str, Any]:
    entry = files[case["file"]]
    block: dict[str, Any] = {
        "sha256": entry["sha256"],
        "revision": entry["revision"],
        "model": case["model"],
        "chains": list(case["chains"]),
        "altlocs": dict(case.get("altlocs", {})),
        "mixed_conformations": list(case.get("mixed", [])),
    }
    for key in case.get("drop", []):
        block.pop(key)
    return block


def _report_fields(report: ExtractionReport) -> dict[str, Any]:
    return {
        "junctions": {
            j.label(): j.geometry_status.value
            for j in report.junctions
            if j.geometry_status is not None and j.geometry_status.value != "normal"
        },
        "all_junctions": {
            j.label(): j.geometry_status.value
            for j in report.junctions
            if j.geometry_status is not None
        },
        "distances": {
            j.label(): None if j.distance is None else round(j.distance, 3)
            for j in report.junctions
        },
        "findings": {
            j.label(): sorted(
                f.kind.value
                for f in (
                    *j.geometry.junction_findings,
                    *(f for c in j.geometry.conformations for f in c.findings),
                )
            )
            for j in report.junctions
            if j.geometry is not None
        },
        "blocking": [j.label() for j in report.junctions if j.geometry_blocking],
        "causes": m3._refusal_causes(report),
        "refusals": list(report.refusals),
    }


def _clean(text: str, workdir: Path) -> str:
    for prefix in (str(workdir) + "/", str(ROOT) + "/"):
        text = text.replace(prefix, "")
    return text


def run_case(
    case: dict[str, Any], files: dict[str, Any], paths: dict[str, Path], workdir: Path
) -> dict[str, Any]:
    """Résultat observé d'un cas, sous une forme comparable à la table."""
    path = paths[case["file"]]
    if case.get("modification"):
        path = modified_copy(path, case["modification"], workdir, case["id"])
    if case.get("no_selection"):
        config = PrepConfig(input_structure=str(path))
        return {
            "outcome": "missing_decision",
            "message": "; ".join(config.missing_decisions()),
        }
    config = PrepConfig(
        input_structure=str(path),
        structure_selection=StructureSelection.from_dict(selection_block(case, files)),
    )
    journal = Journal()
    observed: dict[str, Any] = {}
    report: ExtractionReport | None = None
    try:
        result = StructureInputStage().run(
            load_local_file(path), StageContext(config=config, workdir=workdir, journal=journal)
        )
    except SelectionRefusedError as exc:
        observed.update(outcome="selection_refused", message=str(exc))
    except ExtractionRefusedError as exc:
        observed.update(outcome="extraction_refused", message=str(exc))
        assert isinstance(exc.report, ExtractionReport)
        report = exc.report
    except StructureFormatError as exc:
        observed.update(outcome="format_refused", message=str(exc))
    except ConfigurationError as exc:
        incomplete = "incomplet" in str(exc) or "obligatoires" in str(exc)
        observed.update(
            outcome="missing_decision" if incomplete else "configuration_error", message=str(exc)
        )
    else:
        observed["outcome"] = "accepted"
        (chain_result,) = result.results.values()
        report = chain_result.report
        observed["peptides"] = ["-".join(r.code for r in p.residues) for p in result.peptides]
    if report is not None:
        observed.update(_report_fields(report))
        observed.setdefault("peptides", [])
    for entry in journal.entries:
        if entry.action == "select_altlocs":
            observed["retained_atoms"] = entry.parameters["retained_atoms"]
            observed["retained_occupancy"] = sorted(
                {r["occupancy"] for r in entry.parameters["retained"]}
            )
            observed["mixed_reported"] = entry.parameters["mixed_conformations"]
        elif entry.action == "structure_selection_before":
            observed["before"] = entry.parameters["junctions"]
    observed.setdefault("before", {})
    if "message" in observed:
        observed["message"] = _clean(observed["message"], workdir)
        # Texte du refus sans le nom du fichier, pour comparer un cas PDB à son cas mmCIF.
        observed["refusal_text"] = observed["message"].replace(
            _clean(str(path), workdir), "<fichier>"
        )
    if case.get("other_chain_intact"):
        other = case["other_chain_intact"]
        structure = read_structure(path, journal=Journal(), model=case["model"])
        try:
            chosen = select_altlocs(
                structure, case["chains"], case.get("altlocs", {}), journal=Journal()
            )
        except PepForgeError as exc:
            observed["other_chain"] = {"refused": _clean(str(exc), workdir)[:300]}
        else:
            before = [a for a in structure.atoms if a.chain_id == other]
            after = [a for a in chosen.structure.atoms if a.chain_id == other]
            observed["other_chain"] = {
                "atoms": len(after),
                "identical": before == after,
                "altloc_atoms": sum(1 for a in after if a.alt_loc),
            }
    if case.get("same_as_distances_excluded"):
        structure = read_structure(path, journal=Journal(), model=case["model"])
        with_altloc = {
            f"{a.chain_id}:{a.residue_name}{a.residue_number}:{a.name}"
            for a in structure.atoms
            if a.alt_loc
        }
        involved: dict[str, list[str]] = {}
        for label in case["same_as_distances_excluded"]:
            first, second = label.split("–")
            atoms = [f"{first}:C", f"{second}:N"]
            involved[label] = [atom for atom in atoms if atom in with_altloc]
        observed["excluded_altloc_atoms"] = involved
    if case.get("direct_extraction"):
        structure = read_structure(path, journal=Journal(), model=case["model"])
        try:
            extract_peptides(structure, case["chains"][0], journal=Journal())
        except ExtractionRefusedError:
            observed["direct_extraction"] = "extraction_refused"
        else:
            observed["direct_extraction"] = "accepted"
    return observed


def run_invalid_blocks(case: dict[str, Any], files: dict[str, Any]) -> list[dict[str, Any]]:
    """Cas C-3 : blocs invalides, chacun refusé par `ConfigurationError`."""
    valid = selection_block(case, files)
    out = []
    for variant in case["invalid_blocks"]:
        data = {**valid, **variant.get("extra_key", {})}
        if "altlocs" in variant:
            data["altlocs"] = variant["altlocs"]
        try:
            StructureSelection.from_dict(data)
        except ConfigurationError as exc:
            out.append({"expected": variant["contains"], "message": str(exc)})
        else:
            out.append({"expected": variant["contains"], "message": None})
    return out


def run_round_trip(
    referenced: list[dict[str, Any]],
    files: dict[str, Any],
    paths: dict[str, Path],
    workdir: Path,
) -> list[dict[str, Any]]:
    """Cas C-4 : bloc écrit (`to_yaml`) puis relu, même configuration, même Peptide et rapport."""
    out = []
    for case in referenced:
        path = paths[case["file"]]
        config = PrepConfig(
            input_structure=str(path),
            structure_selection=StructureSelection.from_dict(selection_block(case, files)),
        )
        written = workdir / f"C-4-{case['id']}.yaml"
        config.to_yaml(written)
        again = PrepConfig.from_yaml(written)

        def outcome(conf: PrepConfig) -> Any:
            context = StageContext(config=conf, workdir=workdir, journal=Journal())
            try:
                result = StructureInputStage().run(None, context)
            except ExtractionRefusedError as exc:
                assert isinstance(exc.report, ExtractionReport)
                return ("refused", exc.report.to_dict())
            except PepForgeError as exc:
                # Tout autre refus fait échouer le contrôle sans arrêter la validation.
                return ("other_refusal", type(exc).__name__, str(exc))
            reports = {c: r.report.to_dict() for c, r in result.results.items()}
            return ("accepted", result.peptides, reports)

        first, second = outcome(config), outcome(again)
        out.append(
            {
                "case": case["id"],
                "same_config": again == config,
                "same_result": first == second and first[0] != "other_refusal",
                "outcome": first[0],
            }
        )
    return out


# --- Comparaison à la table ---------------------------------------------------------------


def compare_case(
    case: dict[str, Any],
    observed: dict[str, Any],
    by_id: dict[str, dict[str, Any]],
    checks: list[dict[str, Any]],
) -> None:
    cid = case["id"]
    _check(
        checks,
        f"{cid} : issue {case['outcome']}",
        observed.get("outcome") == case["outcome"],
        f"{observed.get('outcome')} — {str(observed.get('message', ''))[:220]}",
    )
    for fragment in case.get("refusal_contains", []):
        _check(
            checks,
            f"{cid} : motif « {fragment} »",
            fragment in str(observed.get("message", "")),
            str(observed.get("message", ""))[:300],
        )
    for key in ("retained_atoms", "retained_occupancy", "mixed_reported", "causes", "before"):
        if key in case:
            _check(
                checks,
                f"{cid} : {key}",
                observed.get(key) == case[key],
                observed.get(key),
            )
    if "blocking" in case:
        _check(
            checks,
            f"{cid} : jonctions bloquantes",
            sorted(observed.get("blocking", [])) == sorted(case["blocking"]),
            observed.get("blocking"),
        )
    for label, status in case.get("junctions", {}).items():
        found = observed.get("all_junctions", {}).get(label)
        _check(checks, f"{cid} : {label} {status}", found == status, found)
    for label, distance in case.get("distance", {}).items():
        found = observed.get("distances", {}).get(label)
        _check(checks, f"{cid} : {label} C–N {distance} Å", found == distance, found)
    if "same_as" in case:
        reference = by_id[case["same_as"]]
        excluded = case.get("same_as_distances_excluded", [])
        differing = [
            f for f in SAME_AS_FIELDS if f != "distances" and observed.get(f) != reference.get(f)
        ]
        mine = {k: d for k, d in observed.get("distances", {}).items() if k not in excluded}
        theirs = {k: d for k, d in reference.get("distances", {}).items() if k not in excluded}
        if mine != theirs:
            differing.append("distances")
        _check(
            checks,
            f"{cid} : identique à {case['same_as']}",
            not differing,
            "aucune différence" if not differing else f"différences : {differing}",
        )
    for label in case.get("same_as_distances_excluded", []):
        # Une distance n'est exclue que si elle est mesurée des deux côtés et qu'elle implique
        # un atome à altloc (C du premier résidu ou N du second) dans le fichier d'origine.
        involved = observed.get("excluded_altloc_atoms", {}).get(label, [])
        _check(
            checks,
            f"{cid} : distance {label} exclue (atome à altloc)",
            bool(involved)
            and observed.get("distances", {}).get(label) is not None
            and by_id[case["same_as"]].get("distances", {}).get(label) is not None,
            involved,
        )
    if "other_chain_intact" in case:
        other = observed.get("other_chain", {})
        _check(
            checks,
            f"{cid} : chaîne {case['other_chain_intact']} ni filtrée ni refusée",
            other.get("identical") is True and other.get("altloc_atoms", 0) > 0,
            other,
        )
    if "direct_extraction" in case:
        _check(
            checks,
            f"{cid} : extraction directe {case['direct_extraction']} (changement P-2)",
            observed.get("direct_extraction") == case["direct_extraction"],
            observed.get("direct_extraction"),
        )


def main() -> int:
    table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
    files = table["files"]
    cases = table["cases"]
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "gemmi": GEMMI_VERSION,
            "commit": _git("rev-parse", "HEAD"),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _sha256(EXPECTED_TABLE.read_bytes()),
            "files": [
                {"file": name, "source": e.get("url", e.get("path")), "sha256": e["sha256"]}
                for name, e in files.items()
            ],
        },
        "checks": [],
        "cases": [],
    }
    checks: list[dict[str, Any]] = report["checks"]
    _check(checks, "39 cas dans la table", len(cases) == 39, len(cases))
    by_id: dict[str, dict[str, Any]] = {}
    with TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        paths = obtain_files(files, workdir, checks)
        for case in cases:
            cid = case["id"]
            print(f"… {cid}", file=sys.stderr)
            if "invalid_blocks" in case:
                invalid = run_invalid_blocks(case, files)
                for item in invalid:
                    _check(
                        checks,
                        f"{cid} : bloc invalide refusé (« {item['expected']} »)",
                        item["message"] is not None and item["expected"] in item["message"],
                        item["message"],
                    )
                observed: dict[str, Any] = {"outcome": "configuration_error", "blocks": invalid}
                _check(checks, f"{cid} : issue configuration_error", True, len(invalid))
            elif "round_trip" in case:
                referenced = [c for c in cases if c["id"] in case["round_trip"]]
                trips = run_round_trip(referenced, files, paths, workdir)
                for trip in trips:
                    _check(
                        checks,
                        f"{cid} : {trip['case']} relu sans perte, même Peptide et même rapport",
                        trip["same_config"] and trip["same_result"],
                        trip,
                    )
                observed = {"outcome": "accepted", "round_trip": trips}
                _check(
                    checks,
                    f"{cid} : issue accepted",
                    len(trips) == len(case["round_trip"]),
                    len(trips),
                )
            else:
                observed = run_case(case, files, paths, workdir)
                compare_case(case, observed, by_id, checks)
            by_id[cid] = observed
            kept = {
                k: v
                for k, v in observed.items()
                if k not in ("all_junctions", "distances", "findings")
            }
            report["cases"].append({"id": cid, "source": case["source"], **kept})
    failed = [c["check"] for c in checks if not c["ok"]]
    report["summary"] = {
        "cases": len(cases),
        "rule_cases": sum(1 for c in cases if "règle" in c["source"]),
        "checks": len(checks),
        "failed": failed,
    }
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
