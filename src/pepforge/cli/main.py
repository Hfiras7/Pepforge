"""Point d'entrée de la commande `pepforge`."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

import yaml

from pepforge import __version__
from pepforge.checks.base import CheckResult, Status
from pepforge.config import PrepConfig, StructureSelection
from pepforge.core import C_TERMINUS_DEFAULTED, N_TERMINUS_DEFAULTED, Peptide
from pepforge.exceptions import (
    ConfigurationError,
    ExtractionRefusedError,
    PepForgeError,
    SequenceParseError,
)
from pepforge.io.peptide_extraction import (
    BREAK_DECISIONS,
    COMPONENT_DECISIONS,
    CONTACT_DECISIONS,
    GEOMETRY_DECISIONS,
    STRUCTURE_GEOMETRY_ACCEPTED,
    STRUCTURE_SEGMENT,
    UNOBSERVED_TERMINUS_DECISIONS,
    Decision,
    ExtractionDecisions,
    ExtractionReport,
    extract_peptides,
)
from pepforge.io.retrieval import DownloadLimits, RetrievedFile, download_file, load_local_file
from pepforge.io.sequence import SequenceNotation, format_sequence, parse_sequence
from pepforge.io.structure import declared_revision, read_structure, read_structure_url
from pepforge.io.structure_inventory import inventory
from pepforge.pipeline import StageContext, StructureInput, StructureInputStage
from pepforge.pipeline.preparation import PreparationTools, run_preparation
from pepforge.pipeline.protocol_checks import analyse_equilibration, check_run, write_check
from pepforge.report.journal import Journal
from pepforge.report.preparation import read_config_section

_NOTATION_CHOICES: dict[str, SequenceNotation] = {
    "1": SequenceNotation.ONE_LETTER,
    "3": SequenceNotation.THREE_LETTER,
    SequenceNotation.ONE_LETTER.value: SequenceNotation.ONE_LETTER,
    SequenceNotation.THREE_LETTER.value: SequenceNotation.THREE_LETTER,
}
_NOTATION_HELP = (
    "mode de lecture, à préciser dès le départ : 1 = code à une lettre (monolitère), "
    "3 = code à trois lettres (trilitère)"
)


def _notation(value: str | None) -> SequenceNotation:
    """Mode de lecture demandé en ligne de commande ; jamais deviné."""
    if value is None:
        raise SequenceParseError(
            "Mode de lecture non précisé : ajouter --notation 1 (code à une lettre, "
            "monolitère) ou --notation 3 (code à trois lettres, trilitère)"
        )
    try:
        return _NOTATION_CHOICES[value]
    except KeyError:
        raise SequenceParseError(
            f"Mode de lecture inconnu : {value!r} ; --notation 1 (code à une lettre, "
            "monolitère) ou --notation 3 (code à trois lettres, trilitère)"
        ) from None


def _termini_warnings(peptide: Peptide) -> list[str]:
    return [
        f"Attention : extrémité {side} non déclarée, valeur par défaut."
        for side, key in (("N", N_TERMINUS_DEFAULTED), ("C", C_TERMINUS_DEFAULTED))
        if key in peptide.metadata
    ]


def _cmd_parse(args: argparse.Namespace) -> int:
    notation = _notation(args.notation)
    peptide = parse_sequence(args.sequence, notation=notation)
    one_letter = format_sequence(peptide, SequenceNotation.ONE_LETTER)
    three_letter = format_sequence(peptide, SequenceNotation.THREE_LETTER)
    print(f"Mode de lecture      : {notation.label}")
    print(f"Code à une lettre    : {one_letter}")
    print(f"Code à trois lettres : {three_letter}")
    print(f"Longueur             : {len(peptide)}")
    print(f"Extrémité N          : {peptide.n_terminus.label}")
    print(f"Extrémité C          : {peptide.c_terminus.label}")
    composition = ", ".join(f"{k}×{v}" for k, v in sorted(peptide.composition().items()))
    print(f"Composition          : {composition}")
    for warning in _termini_warnings(peptide):
        print(warning)
    return 0


def _cmd_convert(args: argparse.Namespace) -> int:
    """Bascule la séquence dans l'autre code ; seul le résultat va sur la sortie standard."""
    notation = _notation(args.notation)
    peptide = parse_sequence(args.sequence, notation=notation)
    print(format_sequence(peptide, notation.other))
    for warning in _termini_warnings(peptide):
        print(warning, file=sys.stderr)
    return 0


def _extraction_summary(report: ExtractionReport) -> dict[str, object]:
    """Rapport d'extraction lisible : une ligne par jonction et par composant (eaux comptées)."""
    data = report.to_dict()
    junctions = []
    geometry: list[str] = []
    for junction in report.junctions:
        atoms = "; ".join(
            f"{m.c_atom}–{m.n_atom} {m.distance:.3f} Å" for m in junction.measurements
        )
        junctions.append(
            f"{junction.before} → {junction.after} | {atoms or 'non mesurable'} | "
            f"{junction.category.value} | {junction.decision.value}"
        )
        # Étape A3 (exigence E2) : section à part, pour que les lignes de continuité du
        # module 3 restent identiques ; statut géométrique initial, caractère
        # intrinsèquement bloquant et décision sur la géométrie, chacun dans sa colonne.
        status = junction.geometry_status
        blocking = "bloquante" if junction.geometry_blocking else "non bloquante"
        decided = junction.geometry_decision.value if junction.geometry_decision else "—"
        geometry.append(
            f"{junction.label()} | "
            + ("non évaluée" if status is None else f"{status.value} | {blocking} | {decided}")
        )
        if junction.geometry is not None:
            geometry.extend(
                f"    {f.kind.value}{f' [{f.conformation}]' if f.conformation else ''}"
                f"{' (bloquante)' if f.blocking else ''} : {f.detail}"
                for f in junction.geometry.findings
                if f.blocking or f.kind.value in _SHOWN_NON_BLOCKING
            )
    waters = [c for c in report.components if c.category.value == "water"]
    return {
        "chaîne": report.chain_id,
        "acceptée": report.accepted,
        "critère": data["criterion"],
        "décisions": data["decisions"],
        "jonctions_par_catégorie": data["junctions_by_category"],
        "jonctions_par_géométrie": data["junctions_by_geometry"],
        "géométrie_des_jonctions": geometry,
        "géométries_acceptées": [
            f"{j.label()} | {j.geometry_status.value if j.geometry_status else '—'} | "
            f"bloquante | {Decision.ACCEPT_GEOMETRY.value}"
            for j in report.geometry_accepted()
        ],
        "jonctions": junctions,
        "composants": [
            f"{c.residue} | {c.category.value} | {c.decision.value} | {c.evidence}"
            + (
                f" | distance minimale à la chaîne {c.min_distance_to_chain:.3f} Å"
                if c.min_distance_to_chain is not None
                else ""
            )
            + (f" | {'; '.join(c.bonds)}" if c.bonds else "")
            for c in report.components
            if c not in waters
        ],
        "eaux": len(waters),
        "liaisons": [
            f"{b.first.label()} – {b.second.label()} | "
            + (f"{b.distance:.3f} Å" if b.distance is not None else "non mesurée")
            + f" | {b.evidence.value}"
            + (f" ({'+'.join(b.records)})" if b.records else "")
            + f" | {b.certainty.value} | {b.status.value} | {b.reason}"
            for b in report.bonds
        ],
        "critère_covalent": data["covalent_criteria"],
        "extrémités_non_observées": data["unobserved_termini"],
        "résidus_déclarés_non_observés": len(report.declared_missing_residues),
        "atomes_déclarés_non_observés": list(report.declared_missing_atoms),
        "atomes_de_squelette_absents": list(report.absent_backbone_atoms),
        "segments": data["segments"],
        "refus": list(report.refusals),
    }


_SHOWN_NON_BLOCKING = frozenset(
    {"measure_not_assessable", "cis_imide", "terminal_cap", "beyond_bond_window"}
)
"""Constatations non bloquantes affichées sous la jonction : jamais converties en normal,
elles restent visibles (décision A0, point 4). Les données insuffisantes restent dans le
rapport complet (`junctions[].geometry`)."""


def _named(values: Sequence[str] | None, option: str) -> dict[str, str]:
    """`--component A:DOT201=exclude_as_unbound` répété → tableau ; un doublon est refusé."""
    named: dict[str, str] = {}
    for value in values or ():
        label, sep, decision = value.rpartition("=")
        if not sep or not label or not decision:
            raise ConfigurationError(f"{option} {value!r} : forme attendue ÉTIQUETTE=DÉCISION")
        if label in named:
            raise ConfigurationError(f"{option} : {label} nommé deux fois")
        named[label] = decision
    return named


def _limits(args: argparse.Namespace) -> DownloadLimits:
    return DownloadLimits(
        timeout_s=args.timeout,
        max_bytes=int(args.max_mb * 1024 * 1024),
        allow_http=args.allow_http,
    )


def _cli_decisions(args: argparse.Namespace) -> ExtractionDecisions:
    """Décisions d'extraction des options ; sans --chain, aucune extraction à décider."""
    decisions = ExtractionDecisions()
    if args.chain:
        decisions = ExtractionDecisions.from_dict(
            {
                "breaks": args.breaks,
                "unobserved_termini": args.unobserved_termini,
                "components": _named(args.component, "--component"),
                "contacts": _named(args.contact, "--contact"),
                "junctions": _named(args.junction, "--junction"),
            },
            "décisions de la ligne de commande",
        )
    return decisions


def _decision_options_used(args: argparse.Namespace) -> bool:
    return bool(
        args.component
        or args.contact
        or args.junction
        or args.breaks != Decision.REJECT.value
        or args.unobserved_termini != Decision.REJECT.value
    )


def _peptides_summary(peptides: Sequence[Peptide]) -> list[dict[str, object]]:
    return [
        {
            "segment": peptide.metadata.get(STRUCTURE_SEGMENT),
            "résidus": "-".join(residue.code for residue in peptide.residues),
            "extrémité_N": peptide.n_terminus.label,
            "extrémité_C": peptide.c_terminus.label,
            "ponts_disulfure": [list(link.positions) for link in peptide.links],
            "géométries_acceptées": peptide.metadata.get(STRUCTURE_GEOMETRY_ACCEPTED),
            "avertissements": _termini_warnings(peptide),
        }
        for peptide in peptides
    ]


def _print_report(report: dict[str, object]) -> None:
    print(yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000), end="")


def _retrieve(args: argparse.Namespace, fallback: str | None = None) -> tuple[RetrievedFile, str]:
    """Fichier désigné par la ligne de commande (chemin ou --url), sinon par la configuration."""
    if args.url:
        return download_file(args.url, _limits(args)), args.url
    source = args.path or fallback
    if not source:
        raise SequenceParseError("Indiquer un fichier, ou une adresse avec --url")
    if source.startswith(("https://", "http://")):
        return download_file(source, _limits(args)), source
    return load_local_file(source, max_bytes=int(args.max_mb * 1024 * 1024)), source


_SELECTION_ONLY_OPTIONS = ("model", "chain", "altloc", "mixed", "write_selection")


def _selection_from_options(
    args: argparse.Namespace, retrieved: RetrievedFile, source: str
) -> PrepConfig:
    """Bloc `structure_selection` issu des options : mêmes objets que le YAML (Q-B9)."""
    if not args.chain or args.model is None:
        raise ConfigurationError(
            "--altloc, --mixed et --write-selection demandent --chain et --model, "
            "explicitement : aucune chaîne ni aucun modèle n'est pris par défaut"
        )
    decisions = _cli_decisions(args)
    selection = StructureSelection(
        sha256=retrieved.content_sha256,
        revision=declared_revision(retrieved, args.format),
        model=args.model,
        chains=(args.chain,),
        decisions={} if decisions == ExtractionDecisions() else {args.chain: decisions.to_dict()},
        altlocs=_named(args.altloc, "--altloc"),
        mixed_conformations=tuple(args.mixed or ()),
    )
    return PrepConfig(input_structure=source, structure_selection=selection)


def _selection_from_file(args: argparse.Namespace) -> PrepConfig:
    used = [f"--{o.replace('_', '-')}" for o in _SELECTION_ONLY_OPTIONS if getattr(args, o)]
    if args.model is not None and "--model" not in used:
        used.append("--model")
    if _decision_options_used(args):
        used.append("décisions d'extraction")
    if used:
        raise ConfigurationError(
            f"--selection donne déjà toute la sélection : {', '.join(used)} en plus est refusé"
        )
    config = PrepConfig.from_yaml(Path(args.selection))
    if config.structure_selection is None:
        raise ConfigurationError(f"{args.selection} : aucun bloc `structure_selection`")
    return config


def _write_selection(config: PrepConfig, path: str) -> None:
    assert config.structure_selection is not None
    block = {
        "input_structure": config.input_structure,
        "structure_selection": config.structure_selection.to_dict(),
    }
    Path(path).write_text(
        yaml.safe_dump(block, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )


def _selection_summary(result: StructureInput, config: PrepConfig) -> dict[str, object]:
    assert config.structure_selection is not None
    chosen = result.selection
    return {
        "bloc": config.structure_selection.to_dict(),
        "conformations_choisies": dict(chosen.choices),
        "conformations_présentes": {k: list(v) for k, v in chosen.available.items()},
        "atomes_retenus": len(chosen.retained),
        "atomes_écartés": chosen.discarded_atoms,
        "mélanges_déclarés": list(chosen.mixed_conformations),
        "liaisons_retirées": list(chosen.connections_dropped),
        "jonctions_avant_sélection": result.before_selection,
    }


def _inspect_with_selection(args: argparse.Namespace) -> int:
    """Étape B2 : la sélection vient du YAML (--selection) ou des options, même chemin."""
    if args.selection:
        config = _selection_from_file(args)
        retrieved, _ = _retrieve(args, config.input_structure)
    else:
        retrieved, source = _retrieve(args)
        config = _selection_from_options(args, retrieved, source)
    journal = Journal()
    context = StageContext(config=config, workdir=Path.cwd(), journal=journal)
    report: dict[str, object] = {}
    try:
        result = StructureInputStage(limits=_limits(args)).run(retrieved, context)
    except ExtractionRefusedError as exc:
        if args.write_selection:
            _write_selection(config, args.write_selection)
        if isinstance(exc.report, ExtractionReport):
            report["extraction"] = _extraction_summary(exc.report)
            _print_report(report)
        raise
    if args.write_selection:
        _write_selection(config, args.write_selection)
    report["provenance"] = dict(journal.entries[0].parameters)
    report["sélection"] = _selection_summary(result, config)
    report["inventaire_après_sélection"] = inventory(result.structure).to_dict()
    report["extraction"] = {
        chain: _extraction_summary(r.report) for chain, r in result.results.items()
    }
    report["peptides"] = _peptides_summary(result.peptides)
    _print_report(report)
    return 0


def _cmd_inspect(args: argparse.Namespace) -> int:
    """Importe une structure (fichier ou URL), sans la modifier, et affiche son inventaire."""
    if args.selection or args.altloc or args.mixed or args.write_selection:
        return _inspect_with_selection(args)
    journal = Journal()
    if args.url:
        limits = DownloadLimits(
            timeout_s=args.timeout,
            max_bytes=int(args.max_mb * 1024 * 1024),
            allow_http=args.allow_http,
        )
        structure = read_structure_url(
            args.url, journal=journal, model=args.model, fmt=args.format, limits=limits
        )
    else:
        if not args.path:
            raise SequenceParseError("Indiquer un fichier, ou une adresse avec --url")
        structure = read_structure(args.path, journal=journal, model=args.model, fmt=args.format)
    report: dict[str, object] = {
        "provenance": dict(journal.entries[0].parameters),
        "inventaire": inventory(structure).to_dict(),
    }
    if args.chain:
        decisions = _cli_decisions(args)
        try:
            result = extract_peptides(structure, args.chain, journal=journal, decisions=decisions)
        except ExtractionRefusedError as exc:
            if isinstance(exc.report, ExtractionReport):
                report["extraction"] = _extraction_summary(exc.report)
                print(
                    yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000), end=""
                )
            raise
        report["extraction"] = _extraction_summary(result.report)
        report["peptides"] = _peptides_summary(result.peptides)
    print(yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000), end="")
    return 0


def _cmd_config_template(_: argparse.Namespace) -> int:
    config = PrepConfig()
    print("# Modèle de configuration PepForge : toutes les décisions sont à prendre.")
    print(yaml.safe_dump(config.to_dict(), allow_unicode=True, sort_keys=False), end="")
    print("# À décider : " + "; ".join(config.missing_decisions()))
    return 0


def _cmd_prepare(args: argparse.Namespace) -> int:
    """Préparation complète depuis une configuration (ou depuis le rapport d'une préparation).

    0 : préparation terminée, rapport écrit. 1 : arrêt sur un échec, **rapport partiel écrit**
    (Q-M10-5 (a)) ; la cause est imprimée, sans trace Python, pour tout refus nommé, dont un
    rapport qui n'a pas pu s'écrire (`ReportWriteError` : disque plein, droits). Toute autre
    exception Python, défaut de PepForge, est relancée avec sa trace, après le rapport partiel
    qui la nomme (revues de code n° 4, 8 et 9 de M10.1).
    """
    path = Path(args.config)
    config = PrepConfig.from_dict(read_config_section(path))
    tools = PreparationTools(
        psfgen=Path(args.psfgen) if args.psfgen else None,
        namd3=Path(args.namd3) if args.namd3 else None,
        platform=args.platform,
        water_box=Path(args.water_box) if args.water_box else None,
    )
    result = run_preparation(config, Path(args.workdir), tools)
    for name, report in result.report_paths.items():
        print(f"rapport ({name}) : {report}")
    verdicts = result.sections.get("5_audit_et_niveaux", {}).get("verdicts_par_niveau", {})
    for level, verdict in verdicts.items():
        state = "atteint" if verdict["atteint"] else "non atteint"
        print(f"niveau {level} : {state} ({verdict['comptes']})")
    if result.failure is not None:
        print(
            f"Échec à l'étape « {result.failure['étape']} » "
            f"({result.failure['type']}) : {result.failure['message']}",
            file=sys.stderr,
        )
        return 1
    print(f"préparation terminée : {len(result.sections['10_fichiers_produits'])} fichiers écrits")
    return 0


def _result_dict(result: CheckResult) -> dict[str, object]:
    return {
        "check_id": result.check_id,
        "status": str(result.status),
        "message": result.message,
        "details": dict(result.details),
    }


def _cmd_check_run(args: argparse.Namespace) -> int:
    """Contrôle d'une phase lancée par le script de pilotage (étape 9) : 0 réussi, 1 échec."""
    directory = Path(args.directory)
    outcome = check_run(directory, args.phase, args.platform)
    path = write_check(directory, args.phase, outcome)
    print(f"{outcome.status} {outcome.check_id} ({args.phase}) : {outcome.message}")
    print(f"contrôle écrit : {path}")
    return 0 if outcome.status is Status.PASS else 1


def _cmd_analyse_equilibration(args: argparse.Namespace) -> int:
    """Contrôles de niveau 2 sur l'équilibration d'une réplique : 0 si tous réussis, sinon 1."""
    directory = Path(args.directory)
    results = analyse_equilibration(directory, args.replica, args.platform)
    report = {
        "replica": args.replica,
        "platform": args.platform,
        "results": [_result_dict(r) for r in results],
    }
    path = directory / f"equilibration_r{args.replica}.controle.yaml"
    path.write_text(
        yaml.safe_dump(report, allow_unicode=True, sort_keys=False, width=1000), encoding="utf-8"
    )
    for result in results:
        print(f"{result.status} {result.check_id} : {result.message}")
    print(f"contrôles écrits : {path}")
    return 0 if all(r.status is Status.PASS for r in results) else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pepforge",
        description="PepForge — Universal Peptide Design, Engineering and Simulation Platform",
    )
    parser.add_argument("--version", action="version", version=f"pepforge {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_parse = sub.add_parser("parse", help="Analyser une séquence et ses extrémités")
    p_parse.add_argument(
        "sequence", help="ex. Ac-RGDS-NH2 (code à une lettre) ou Ac-Arg-Gly-Asp-Ser-NH2"
    )
    p_parse.add_argument("-n", "--notation", help=_NOTATION_HELP)
    p_parse.set_defaults(func=_cmd_parse)

    p_convert = sub.add_parser(
        "convert", help="Réécrire une séquence dans l'autre code (une lettre ↔ trois lettres)"
    )
    p_convert.add_argument("sequence", help="séquence à réécrire, dans le code donné par -n")
    p_convert.add_argument("-n", "--notation", help=_NOTATION_HELP)
    p_convert.set_defaults(func=_cmd_convert)

    p_inspect = sub.add_parser(
        "inspect",
        help="Importer une structure (fichier local ou URL) et afficher son inventaire",
    )
    p_inspect.add_argument("path", nargs="?", help="fichier PDB ou mmCIF (éventuellement .gz)")
    p_inspect.add_argument("--url", help="adresse du fichier, téléchargé sous contrôle")
    p_inspect.add_argument(
        "--model", type=int, help="modèle à lire (obligatoire si le fichier en a plusieurs)"
    )
    p_inspect.add_argument(
        "--format", choices=["pdb", "mmcif"], help="format attendu, vérifié sur le contenu"
    )
    p_inspect.add_argument("--chain", help="établir le peptide décrit par cette chaîne")
    p_inspect.add_argument(
        "--breaks",
        choices=[d.value for d in BREAK_DECISIONS],
        default="reject",
        help="ruptures de chaîne : refuser (défaut) ou découper en segments",
    )
    p_inspect.add_argument(
        "--unobserved-termini",
        choices=[d.value for d in UNOBSERVED_TERMINUS_DECISIONS],
        default="reject",
        help="résidus non observés aux extrémités : refuser (défaut) ou garder le segment observé",
    )
    p_inspect.add_argument(
        "--component",
        action="append",
        metavar="ÉTIQUETTE=DÉCISION",
        help="décision pour un composant nommé, par exemple A:DOT201=exclude_as_unbound "
        f"(décisions : {', '.join(d.value for d in COMPONENT_DECISIONS)}) ; répétable",
    )
    p_inspect.add_argument(
        "--contact",
        action="append",
        metavar="PAIRE=DÉCISION",
        help="décision pour un contact covalent possible, par exemple "
        f"'A:CYS3–A:CYS10=disulfide' (décisions : {', '.join(d.value for d in CONTACT_DECISIONS)}) "
        "; répétable",
    )
    p_inspect.add_argument(
        "--junction",
        action="append",
        metavar="PAIRE=DÉCISION",
        help="décision pour une jonction à géométrie bloquante, par exemple "
        f"'A:LYS457–A:PRO458=accept_geometry' (décisions : "
        f"{', '.join(d.value for d in GEOMETRY_DECISIONS)}) ; répétable ; jamais possible "
        "sur overlap ni ambiguous_distance",
    )
    p_inspect.add_argument(
        "--altloc",
        action="append",
        metavar="CIBLE=ÉTIQUETTE",
        help="conformation alternative choisie (étape B), par résidu ('B:PRO9=A') ou par "
        "chaîne ('B=A') ; répétable ; demande --chain et --model ; jamais de choix par défaut",
    )
    p_inspect.add_argument(
        "--mixed",
        action="append",
        metavar="PAIRE",
        help="mélange de conformations déclaré sur une jonction, par exemple "
        "'B:PRO9–B:HIS10' ; répétable ; refusé s'il n'existe pas",
    )
    p_inspect.add_argument(
        "--write-selection",
        metavar="FICHIER",
        help="écrire le bloc structure_selection issu des options (YAML, relu par --selection)",
    )
    p_inspect.add_argument(
        "--selection",
        metavar="FICHIER",
        help="appliquer le bloc structure_selection d'un fichier YAML (seul, sans --chain, "
        "--model, --altloc ni décision)",
    )
    p_inspect.add_argument(
        "--timeout", type=float, default=DownloadLimits.timeout_s, help="délai réseau (s)"
    )
    p_inspect.add_argument(
        "--max-mb",
        type=float,
        default=DownloadLimits.max_bytes / (1024 * 1024),
        help="taille maximale acceptée (Mio)",
    )
    p_inspect.add_argument(
        "--allow-http", action="store_true", help="accepter une adresse http non chiffrée"
    )
    p_inspect.set_defaults(func=_cmd_inspect)

    p_check = sub.add_parser(
        "check-run",
        help="Contrôler une phase du protocole NAMD lancée par le script de pilotage (étape 9)",
    )
    p_check.add_argument("directory", help="dossier du protocole (protocole.yaml)")
    p_check.add_argument("--phase", required=True, help="phase lancée, ex. nvt_r1")
    p_check.add_argument(
        "--platform", required=True, help="plateforme NAMD figée, ex. Linux-x86_64-multicore"
    )
    p_check.set_defaults(func=_cmd_check_run)

    p_eq = sub.add_parser(
        "analyse-equilibration",
        help="Juger la NVT et la NPT d'une réplique (stabilité, pavage, marge ; étape 9)",
    )
    p_eq.add_argument("directory", help="dossier du protocole (protocole.yaml)")
    p_eq.add_argument("--replica", required=True, type=int, help="numéro de réplique (1, 2…)")
    p_eq.add_argument(
        "--platform", required=True, help="plateforme NAMD figée, ex. Linux-x86_64-multicore"
    )
    p_eq.set_defaults(func=_cmd_analyse_equilibration)

    p_prep = sub.add_parser(
        "prepare",
        help="Préparer un peptide depuis une séquence : toutes les étapes, puis le rapport",
    )
    p_prep.add_argument(
        "config",
        help="configuration YAML, ou rapport d'une préparation (`rapport.yaml`, relance)",
    )
    p_prep.add_argument("--workdir", required=True, help="dossier de travail (créé au besoin)")
    p_prep.add_argument(
        "--psfgen", help="chemin de psfgen figé (option psfgen et NAMD ; jamais dans le YAML)"
    )
    p_prep.add_argument("--namd3", help="chemin de NAMD figé (avec --psfgen et --platform)")
    p_prep.add_argument("--platform", help="plateforme NAMD figée, ex. Linux-x86_64-multicore")
    p_prep.add_argument("--water-box", help="chemin de la boîte d'eau déclarée (hors dépôt)")
    p_prep.set_defaults(func=_cmd_prepare)

    p_tpl = sub.add_parser("config-template", help="Afficher un modèle de configuration")
    p_tpl.set_defaults(func=_cmd_config_template)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        code: int = args.func(args)
    except PepForgeError as exc:
        print(f"Erreur : {exc}", file=sys.stderr)
        # Notes attachées à l'erreur, par exemple « rapport partiel non écrit » (M10.1).
        for note in getattr(exc, "__notes__", ()):
            print(f"  {note}", file=sys.stderr)
        return 1
    return code


if __name__ == "__main__":
    sys.exit(main())
