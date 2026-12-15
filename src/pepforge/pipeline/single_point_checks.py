"""Contrôle `energy.single_point` : énergie en point unique de NAMD, peptide libre dans le
vide (étape X1, M7.2a).

Arbitrage de Firas (cadrage M7.2 du 10 décembre 2026, cadrage M7.2a et M7.2a.0 du
15 décembre 2026) :

- niveau 1 (cohérence numérique) ; jugé seulement quand ce niveau est demandé
  (`PrepConfig.validation_level`), jamais au niveau 0 ;
- **non exécuté** (option désactivée, fichiers déclarés, psfgen ou NAMD `SKIPPED`) : `FAIL`
  « non exécuté : … », jamais `NOT_VERIFIED` ;
- `FAIL` classé de NAMD : catégorie, code, ligne exacte, journal ; fichiers « non vérifiés
  par NAMD » ; ni correction, ni relance, ni repli ;
- `PASS` de NAMD : six comptes du bloc STRUCTURE SUMMARY (jamais ceux de « SUMMARY OF
  PARAMETERS ») égaux à la topologie attendue du `.rtf` (M7.1), `TOTAL CHARGE` égale à la
  charge relue sur le `.psf` à `CHARGE_TOLERANCE` près (Q-M7.2-3), toutes les colonnes de la
  ligne `ENERGY:` finies. Aucune borne sur une énergie (Q-M7.2-3) ;
- rapportés sans verdict : lignes `ETITLE:` et `ENERGY:` telles qu'imprimées, DIHED qui
  comprend CMAP, KINETIC et TEMP non interprétés (`temperature 0`), lignes du résumé non
  jugées telles qu'imprimées (Q-M7.2a-4), sorties de NAMD avec leur SHA-256 (Q-M7.2a-6).
"""

from __future__ import annotations

from dataclasses import replace
from decimal import Decimal, InvalidOperation

from pepforge.checks.base import CheckResult, Status
from pepforge.checks.inventory import CHARGE_TOLERANCE
from pepforge.checks.levels import CONTROLS
from pepforge.engines.namd_single_point import (
    COUNT_LINE,
    OUTPUTS_NOTE,
    TOTAL_CHARGE,
    SinglePointRun,
    load_single_point_table,
    non_finite_columns,
)
from pepforge.engines.namd_tools import RunStatus
from pepforge.forcefields.charmm_rtf import ExpectedTopology

ENERGY_SINGLE_POINT = "energy.single_point"
MISSING_PARAMETERS_CATEGORY = "missing_parameters"
"""Catégorie de `namd_tools.yaml` (E13, E14) : fait aussi échouer `script.missing_parameters`."""

NOT_VERIFIED_BY_NAMD = "fichiers conservés, non vérifiés par NAMD"
KINETIC_NOTE = "KINETIC et TEMP rapportés, non interprétés (temperature 0, décision de Firas)"
PRODUCED_DETAIL = "face_produite"
NOTE_DETAIL = "note"


def not_executed_reason(cause: str) -> str:
    """Texte d'un `energy.single_point` non exécuté : jamais `NOT_VERIFIED`."""
    return f"non exécuté : {cause}, aucun journal NAMD produit"


OPTION_DISABLED_CAUSE = "option psfgen et NAMD désactivée"
DECLARED_FILES_CAUSE = "fichiers déclarés, NAMD non lancé"


def _control_text() -> tuple[str, str, str | None]:
    control = next(c for c in CONTROLS if c.control_id == ENERGY_SINGLE_POINT)
    return (
        f"niveau {int(control.level)} — {control.label}",
        control.expected_face,
        (control.checklist_item),
    )


def _result(ok: bool, message: str, produced: str, **details: str) -> CheckResult:
    prefix, face, item = _control_text()
    return CheckResult(
        ENERGY_SINGLE_POINT,
        Status.PASS if ok else Status.FAIL,
        f"{prefix} : {message}",
        checklist_item=item,
        details={"face_attendue": face, PRODUCED_DETAIL: produced, **details},
    )


def single_point_not_executed(reason: str) -> CheckResult:
    """`FAIL` « non exécuté » (aucun journal NAMD)."""
    return _result(False, reason, reason)


def expected_counts(expected: ExpectedTopology) -> dict[str, int]:
    """Les six comptes attendus, depuis la topologie attendue du `.rtf` (M7.1)."""
    return {
        "ATOMS": len(expected.atoms),
        "BONDS": len(expected.bonds),
        "ANGLES": len(expected.angles),
        "DIHEDRALS": len(expected.dihedrals),
        "IMPROPERS": len(expected.impropers),
        "CROSSTERMS": len(expected.cmaps),
    }


def _judged_line(line: str, judged: tuple[str, ...]) -> bool:
    """Ligne du résumé jugée : un des six comptes, ou TOTAL CHARGE."""
    count = COUNT_LINE.match(line)
    if count is not None:
        return count.group(2) in judged
    return TOTAL_CHARGE.match(line) is not None


def judge_single_point(
    run: SinglePointRun, expected: ExpectedTopology, psf_charge: Decimal
) -> CheckResult:
    """Verdict de `energy.single_point` sur un lancement de NAMD (aucune relance)."""
    verdict = run.verdict
    outputs = "; ".join(f"{k} {v}" for k, v in sorted((run.outputs or {}).items())) or "aucune"
    common = {"sorties_NAMD": f"{outputs} ({OUTPUTS_NOTE})"}
    if verdict.status is RunStatus.SKIPPED:
        reason = not_executed_reason(verdict.describe())
        return _result(False, reason, reason)
    if verdict.status is RunStatus.FAIL:
        described = verdict.describe()
        return _result(
            False,
            f"NAMD en échec : {described} ; {NOT_VERIFIED_BY_NAMD}",
            described,
            catégorie=verdict.category or "aucune",
            code=str(verdict.returncode),
            ligne=verdict.line or "aucune",
            journal=str(verdict.log) if verdict.log else "aucun",
            **common,
        )
    log = run.log
    if log is None:
        error = run.read_error or "journal absent"
        return _result(
            False,
            f"journal NAMD illisible : {error} ; {NOT_VERIFIED_BY_NAMD}",
            error,
            journal=str(verdict.log) if verdict.log else "aucun",
            **common,
        )
    table = load_single_point_table()
    want = expected_counts(expected)
    problems: list[str] = []
    for key in table.judged_counts:
        got = log.counts.get(key)
        if got != want[key]:
            read = "absent" if got is None else str(got)
            problems.append(f"{key} {read} relu, {want[key]} attendu")
    tolerance = Decimal(str(CHARGE_TOLERANCE))
    try:
        charge = Decimal(log.total_charge)
        charge_ok = charge.is_finite() and abs(charge - psf_charge) <= tolerance
    except InvalidOperation:
        charge_ok = False
    if not charge_ok:
        problems.append(
            f"TOTAL CHARGE {log.total_charge} relu, {psf_charge:+.6f} relu sur le .psf, "
            f"tolérance {tolerance}"
        )
    bad = non_finite_columns(log)
    if bad:
        problems.append(f"colonnes ENERGY: non finies ou illisibles : {', '.join(bad)}")
    counts = ", ".join(f"{k} {log.counts.get(k)}" for k in table.judged_counts)
    produced = f"{counts} ; TOTAL CHARGE {log.total_charge}"
    unjudged = [line for line in log.summary_lines if not _judged_line(line, table.judged_counts)]
    message = (
        "; ".join(problems)
        if problems
        else f"six comptes égaux à la topologie attendue (.rtf), TOTAL CHARGE dans la "
        f"tolérance {tolerance} du .psf, colonnes ENERGY: finies ({produced})"
    )
    return _result(
        not problems,
        message,
        produced,
        attendu=", ".join(f"{k} {want[k]}" for k in table.judged_counts)
        + f" ; charge du .psf {psf_charge:+.6f}",
        ETITLE=log.etitle_line,
        ENERGY=log.energy_line,
        DIHED=table.dihed_note,
        KINETIC=KINETIC_NOTE,
        lignes_non_jugées=" | ".join(unjudged) or "aucune",
        journal=str(verdict.log),
        **common,
    )


def with_namd_parameters(result: CheckResult, run: SinglePointRun | None) -> CheckResult:
    """`script.missing_parameters` complété par le verdict de NAMD (M7.2a) : un `FAIL`
    `missing_parameters` de NAMD le fait échouer, ligne exacte citée ; sinon le verdict de NAMD
    est rapporté dans les détails, sans changer le statut."""
    if run is None:
        return replace(result, details={**result.details, "verdict_NAMD": "NAMD non lancé (M7.2a)"})
    verdict = run.verdict
    if verdict.status is RunStatus.FAIL and verdict.category == MISSING_PARAMETERS_CATEGORY:
        return replace(
            result,
            status=Status.FAIL,
            message=f"{result.message} ; NAMD : ligne « {verdict.line} »",
            details={
                **result.details,
                PRODUCED_DETAIL: f"{result.details.get(PRODUCED_DETAIL, '')} ; NAMD : "
                f"{verdict.category}, ligne « {verdict.line} »",
                "verdict_NAMD": verdict.describe(),
            },
        )
    return replace(result, details={**result.details, "verdict_NAMD": verdict.describe()})
