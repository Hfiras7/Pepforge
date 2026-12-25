"""Validation de l'étape 6 (adaptateur CHARMM36m) contre sa table attendue (M6.2).

Table attendue transcrite avant ce script dans `validation/data/module06_charmm36m_expected.yaml`
(acceptée par Firas le 7 décembre 2026, 09 h 13 UTC ; cadrage Q-M6.2-1 à 7, 09 h 07 UTC).
Les peptides de référence sont ceux de `tests/reference/charges.yaml` (Q-M6.2-2), plus les
cases vides de M6.0 et le peptide d'un seul résidu.

Pour chaque cas, le résultat est **obtenu réellement** : le module 2 protone le peptide,
puis `Charmm36mAdapter.parametrize` le paramètre. Il est comparé à la table, jamais à une
valeur tirée du code :

1. cas paramétrés : états du module 2 = états de la table (raisonnement à la main) ; RESI à
   chaque position ; patches (nom, position, raison) ; `net_charge` = charge à la main =
   somme des charges relue **dans le `.rtf` par ce script** (lecteur indépendant de
   l'adaptateur et de la table dérivée) ; `missing` vide ; trois fichiers du toppar déclarés ;
   `assert_forcefield_contract` (tests/contracts.py) ;
2. refus attendus : exception du **type exact** attendu (décision de Firas du 7/12), à
   l'étape attendue (module 2 ou adaptateur), message portant chaque fragment attendu ; un
   refus n'est jamais compté comme un peptide paramétré ;
3. cohérence : chaque charge de la table est celle de `charges.yaml` pour la même séquence,
   au même pH ; chaque ligne d'entrée déclarée est celle d'un `RESI` ou `PRES` du `.rtf`.

Résultats dans `validation/results/module06_charmm36m.yaml`. Code de sortie : 0 si tous les
contrôles réussissent ; 1 si un contrôle échoue (l'écart est à présenter, jamais à corriger en
modifiant une attente ni `src/`).
"""

from __future__ import annotations

import hashlib
import platform
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from decimal import Decimal
from pathlib import Path
from typing import Any

import yaml
from assertion_guard import require_assertions
from provenance import git_output, modified_paths

from pepforge.core.peptide import Link, LinkKind, Peptide
from pepforge.core.protonation import ProtonationResult
from pepforge.exceptions import PepForgeError
from pepforge.forcefields import Charmm36mAdapter
from pepforge.io import parse_sequence
from pepforge.residues.protonation import assign_protonation

# Un verdict de ce script dépend d'au moins une assertion : le lancement est refusé quand
# les assertions ne sont pas exécutées (décision de Firas du 24 décembre 2026, 18 h 07 UTC).
require_assertions(__file__)

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_TABLE = ROOT / "validation" / "data" / "module06_charmm36m_expected.yaml"
OUTPUT = ROOT / "validation" / "results" / "module06_charmm36m.yaml"
TOPPAR_FILES = {"top_all36_prot.rtf", "par_all36m_prot.prm", "toppar_water_ions.str"}

sys.path.insert(0, str(ROOT / "tests"))
from contracts import assert_forcefield_contract  # noqa: E402


class Ledger:
    """Contrôles exécutés ; aucun n'est sauté dans cette validation (hors réseau)."""

    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []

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


# --------------------------------------------------------------------- lecture du .rtf


def read_rtf(path: Path) -> dict[str, dict[str, Any]]:
    """RESI et PRES du `.rtf` : ligne, charges des atomes, `DELETE ATOM`.

    Lecteur volontairement indépendant de `validation/charmm_toppar.py` et de l'adaptateur :
    la somme des charges ne doit pas venir du code qu'elle juge.
    """
    entries: dict[str, dict[str, Any]] = {}
    current: dict[str, Any] | None = None
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        fields = line.split("!")[0].split()
        if not fields:
            continue
        key = fields[0].upper()
        if key in ("RESI", "PRES"):
            current = {"line": number, "atoms": {}, "deletes": []}
            entries[fields[1]] = current
        elif key == "END":
            current = None
        elif current is None:
            continue
        elif key == "ATOM":
            current["atoms"][fields[1]] = Decimal(fields[3])
        elif key == "DELETE" and len(fields) > 2 and fields[1].upper() == "ATOM":
            current["deletes"].append(fields[2])
    return entries


def residue_charge(rtf: dict[str, dict[str, Any]], names: list[str]) -> Decimal:
    """RESI puis ses patches dans l'ordre : suppressions, puis atomes ajoutés ou remplacés."""
    atoms: dict[str, Decimal] = {}
    for name in names:
        entry = rtf[name]
        for deleted in entry["deletes"]:
            atoms.pop(deleted, None)
        atoms.update(entry["atoms"])
    return sum(atoms.values(), Decimal(0))


# --------------------------------------------------------------------- cas


def build(case: dict[str, Any]) -> Peptide:
    peptide = parse_sequence(case["sequence"], notation="one_letter")
    for position, state in (case.get("imposed") or {}).items():
        peptide = peptide.with_protonation(int(position), state)
    if "disulfide" in case:
        first, second = case["disulfide"]
        peptide = peptide.with_link(Link(LinkKind.DISULFIDE, first, second))
    return peptide


def _states(result: ProtonationResult) -> dict[str, str]:
    return {a.site: a.state for a in result.assignments}


def validate_parametrized(
    case: dict[str, Any],
    rtf: dict[str, dict[str, Any]],
    adapter: Charmm36mAdapter,
    ledger: Ledger,
) -> dict[str, Any]:
    where = f"cas {case['id']} {case['sequence']} pH {case['ph']}"
    result = assign_protonation(build(case), case["ph"])
    states = _states(result)
    ledger.check(f"{where} : états du module 2 = états à la main", states == case["states"], states)
    params = adapter.parametrize(result)
    expected_resi = [names[0] for names in case["residues"]]
    ledger.check(
        f"{where} : RESI par position",
        params.residue_names == expected_resi,
        list(params.residue_names),
    )
    patches = [[p.name, *p.positions, p.reason] for p in params.patches]
    applied = [
        [p.name for p in params.patches if p.positions == (position,)]
        for position in range(1, len(params.residue_names) + 1)
    ]
    ledger.check(
        f"{where} : patches sommés dans le .rtf = patches appliqués, par position",
        applied == [names[1:] for names in case["residues"]],
        [list(a) for a in applied],
    )
    ledger.check(
        f"{where} : patches (nom, position, raison)",
        all(len(p.positions) == 1 for p in params.patches) and patches == case["patches"],
        [list(p) for p in patches],
    )
    rtf_sum = sum((residue_charge(rtf, names) for names in case["residues"]), Decimal(0))
    ledger.check(
        f"{where} : charge nette = charge à la main = somme relue dans le .rtf",
        params.net_charge == case["net_charge"] == rtf_sum
        and result.net_charge == case["net_charge"],
        {
            "adapter": params.net_charge,
            "module2": result.net_charge,
            "rtf": str(rtf_sum),
            "hand": case["net_charge"],
        },
    )
    ledger.check(f"{where} : aucun paramètre manquant", params.missing == [], params.missing)
    files = sorted(source.name for source in params.parameter_files)
    ledger.check(f"{where} : fichiers du toppar déclarés", set(files) == TOPPAR_FILES, files)
    try:
        assert_forcefield_contract(adapter, [result])
        contract: str = "passe"
    except AssertionError as error:
        contract = f"échoue : {error}"
    ledger.check(f"{where} : assert_forcefield_contract", contract == "passe", contract)
    return {
        "id": case["id"],
        "sequence": case["sequence"],
        "ph": case["ph"],
        "residue_names": params.residue_names,
        "patches": patches,
        "net_charge": params.net_charge,
        "rtf_charge": str(rtf_sum),
    }


def validate_refused(
    case: dict[str, Any], adapter: Charmm36mAdapter, ledger: Ledger
) -> dict[str, Any]:
    where = f"refus {case['id']} {case['sequence']} pH {case['ph']}"
    stage = "build"
    raised: Exception | None = None
    try:
        peptide = build(case)
        stage = "module2"
        result = assign_protonation(peptide, case["ph"])
        stage = "adapter"
        states = _states(result)
        ledger.check(
            f"{where} : états du module 2 avant le refus = états de la table",
            states == case.get("states"),
            states,
        )
        ledger.check(
            f"{where} : charge du module 2 = charge à la main",
            result.net_charge == case.get("hand_net_charge"),
            result.net_charge,
        )
        adapter.parametrize(result)
    except Exception as error:  # le type exact est jugé ci-dessous, jamais accepté d'office
        raised = error
    name = type(raised).__name__ if raised is not None else None
    message = str(raised) if raised is not None else ""
    ledger.check(
        f"{where} : refusé par {case['stage']}, {case['error']}",
        raised is not None
        and isinstance(raised, PepForgeError)
        and name == case["error"]
        and stage == case["stage"],
        {"stage": stage, "error": name},
    )
    missing = [fragment for fragment in case["contains"] if fragment not in message]
    ledger.check(f"{where} : message nommé", raised is not None and not missing, missing or message)
    return {"id": case["id"], "stage": stage, "error": name, "message": message}


def validate_consistency(
    table: dict[str, Any], rtf: dict[str, dict[str, Any]], ledger: Ledger
) -> None:
    reference = yaml.safe_load((ROOT / table["reference_peptides"]).read_text(encoding="utf-8"))
    hand = {(p["sequence"], p["ph"], str(p.get("imposed"))): p for p in reference["peptides"]}
    for case in table["parametrized"]:
        key = (case["sequence"], case["ph"], str(case.get("imposed")))
        ref = hand.get(key)
        ledger.check(
            f"cas {case['id']} : charge de la table = charges.yaml",
            ref is not None and ref["net_charge"] == case["net_charge"],
            None if ref is None else ref["net_charge"],
        )
    for case in table["refused"]:
        if "disulfide" in case:
            ref = hand.get((case["sequence"], case["ph"], "None"))
            ledger.check(
                f"refus {case['id']} : pont et charge de charges.yaml",
                ref is not None
                and ref.get("disulfide") == case["disulfide"]
                and ref["net_charge"] == case["hand_net_charge"],
                None if ref is None else {"disulfide": ref.get("disulfide")},
            )
    refused = {(r["sequence"], r["ph"], r["error"]) for r in reference.get("refused", [])}
    table_module2 = {
        (c["sequence"], c["ph"], c["error"]) for c in table["refused"] if c["stage"] == "module2"
    }
    ledger.check(
        "refus du module 2 = ceux de charges.yaml", refused == table_module2, sorted(refused)
    )
    keys = [
        (c["sequence"], c["ph"], str(c.get("imposed")))
        for c in [*table["parametrized"], *(c for c in table["refused"] if "disulfide" in c)]
    ]
    reference_keys = [
        (p["sequence"], p["ph"], str(p.get("imposed"))) for p in reference["peptides"]
    ]
    ledger.check(
        "chaque cas de charges.yaml couvert une fois, et seulement eux",
        sorted(keys) == sorted(reference_keys) and len(set(keys)) == len(keys),
        {"table": len(keys), "charges.yaml": len(reference_keys)},
    )
    lines = {name: rtf[name]["line"] if name in rtf else None for name in table["entry_lines"]}
    ledger.check("lignes des entrées = lignes du .rtf", lines == table["entry_lines"], lines)


def main() -> int:
    ledger = Ledger()
    try:
        table = yaml.safe_load(EXPECTED_TABLE.read_text(encoding="utf-8"))
        rtf_path = ROOT / table["topology"]
        rtf = read_rtf(rtf_path)
        adapter = Charmm36mAdapter()
    except (OSError, ValueError, KeyError, TypeError, yaml.YAMLError, PepForgeError) as error:
        # table, .rtf ou données illisibles ou refusés : échec nommé, résultats écrits
        ledger.check(
            "chargement de la table, du .rtf et de l'adaptateur",
            False,
            f"{type(error).__name__} : {error}",
        )
        return _write(
            {"provenance": {"commit": git_output(ROOT, "rev-parse", "HEAD")}}, ledger, [], []
        )
    report: dict[str, Any] = {
        "provenance": {
            "python": platform.python_version(),
            "pyyaml": yaml.__version__,
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
            # Arbre de travail modifié : le commit seul ne suffit pas à reproduire.
            "working_tree_modified": modified_paths(
                git_output(ROOT, "status", "--porcelain") or ""
            ),
            "expected_table": EXPECTED_TABLE.relative_to(ROOT).as_posix(),
            "expected_table_sha256": _text_sha256(EXPECTED_TABLE),
            "toppar": adapter.table.version,
            "topology_sha256": hashlib.sha256(rtf_path.read_bytes()).hexdigest(),
        },
        "parametrized": [],
        "refused": [],
    }
    with ledger.section("cohérence de la table"):
        validate_consistency(table, rtf, ledger)
    for case in table["parametrized"]:
        with ledger.section(f"cas {case['id']}"):
            report["parametrized"].append(validate_parametrized(case, rtf, adapter, ledger))
    for case in table["refused"]:
        with ledger.section(f"refus {case['id']}"):
            report["refused"].append(validate_refused(case, adapter, ledger))
    return _write(report, ledger, report["parametrized"], report["refused"])


def _write(
    report: dict[str, Any], ledger: Ledger, parametrized: list[Any], refused: list[Any]
) -> int:
    failed = [c["check"] for c in ledger.checks if not c["ok"]]
    report["summary"] = {
        "checks": len(ledger.checks),
        "passed": len(ledger.checks) - len(failed),
        "failed": failed,
        "parametrized": len(parametrized),
        "refused": len(refused),
    }
    report["checks"] = ledger.checks
    OUTPUT.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=100), encoding="utf-8"
    )
    print(yaml.safe_dump(report["summary"], allow_unicode=True))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
