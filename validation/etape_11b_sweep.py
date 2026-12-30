"""Balayage des triplets de torsions des trois cas construits de l'étape 11B (M11B.2).

Ce script **mesure**, il ne juge rien : il n'écrit aucun verdict de contrôle et n'est donc pas
dans le périmètre de la garde `require_assertions` (même raison que
`validation/module05_pro_figure2a.py`, décision de Firas du 24 décembre 2026, 18 h 07 UTC).

Pourquoi il existe (exigence 3 de Firas, 30 décembre 2026). La décision 1 (e) du même jour a
écarté toute liste ordonnée de conformations dans `BuildSpec` : le constructeur n'essaie qu'un
seul triplet, celui qui est déclaré. Le balayage des candidats appartient donc à la validation
et à son rapport, et non au constructeur — c'est exactement ce que dit le critère 6 du plan
depuis sa reformulation. Les trois cas construits déclarent leur triplet contre un critère
**écrit** et **mesuré par PepForge**, et jamais contre les chiffres d'un diagnostic extérieur.

Le critère écrit, en toutes lettres
-----------------------------------
Un triplet **dégage** quand `structure.clashes_intrachain` rend `PASS` sur le peptide entier,
c'est-à-dire : aucun chevauchement sérieux (≥ 0,4 Å, Word 1999a p. 1718) sur **toutes** les
paires jugées du peptide, et non sur les seules cinq paires du résidu aza. La distinction n'est
pas formelle (exigence 3) : les cinq paires aza sont indépendantes de la conformation des
voisins α, mesuré à 1,3 × 10⁻¹⁵ Å près en M11B.1, donc un seul balayage suffirait pour elles ;
mais un triplet qui dégage le carbonyle du résidu aza peut amener `CB` ou ses hydrogènes contre
une chaîne latérale voisine, ce qui dépend, lui, de la conformation et des rotamères. Le
balayage se fait donc **par cas**, dans la conformation et la forme de rotamères de ce cas.

Un triplet dont la construction est **refusée** (garde de contact covalent, refus nommé) ne
dégage pas : il est compté à part, avec son motif, et jamais confondu avec un chevauchement.

La grille et l'ordre, déclarés avant de balayer
-----------------------------------------------
- **Pas de 10°**, et c'est la seule valeur déclarée : le même pas que celui des balayages
  dièdres de toute la bibliothèque aza-β³ (arbitrage de Firas du 26 décembre 2026, Q2 de
  M11.0 : « 10° en un seul passage » par entrée). Rien n'oblige les deux à coïncider, mais
  prendre un autre pas ici demanderait une raison que je n'ai pas.
- **Domaine** : −180° inclus à +180° exclu, soit 36 valeurs par torsion et **46 656 triplets**
  par invertomère et par cas.
- **Ordre de parcours** : θ₁ la plus externe, puis θ₂, puis θ₃, chacune croissante depuis
  −180°. L'ordre ne change aucun résultat du balayage ; il est déclaré parce qu'il départage
  les ex æquo de la règle de choix ci-dessous.
- **Règle de choix du triplet retenu**, écrite avant de mesurer : parmi les triplets qui
  dégagent, celui dont le **pire chevauchement jugé est le plus petit** (la plus grande marge
  sous la borne de 0,4 Å) ; à égalité exacte, le premier dans l'ordre de parcours. Aucune autre
  préférence n'est appliquée : il n'existe **aucune bibliothèque de conformations aza-β³** pour
  ordonner les candidats, et c'est la raison même pour laquelle la décision 1 (e) a refusé une
  liste ordonnée dans la configuration.
- **Les deux invertomères sont balayés**, et le choix se déclare d'après la mesure. Les deux
  sont images exactes l'un de l'autre par le plan N–NX–CA, donc toute grandeur **interne** au
  résidu leur est identique (décision 3 du 30 décembre 2026) ; mais le reste du peptide n'est
  pas symétrique de ce plan, et c'est tout le peptide que le critère juge.

Ce que le balayage ne démontre pas
-----------------------------------
Rien de conformationnel. Choisir le triplet pour que `clashes_intrachain` rende `PASS` prive ce
contrôle de toute valeur de preuve sur le résidu : il n'établit plus que la cohérence interne
de la déclaration. La préférence conformationnelle de l'aza-β³ se mesure à l'étape 11D.

Un mot sur le coût, et sur la mémoire des fichiers de données
--------------------------------------------------------------
`residues.library.read_data_file` relit et analyse son YAML à chaque appel, une quinzaine de
fois par construction : 72 ms par triplet, soit 56 minutes par balayage. Ce script **mémorise**
donc ces lectures, et rend une copie profonde à chaque appel pour qu'aucun appelant ne puisse
voir la modification d'un autre. Le patch est posé ici, dans la validation, et **`src/` n'est
pas touché**. Il ne peut rien changer au résultat, et ce n'est pas un raisonnement : l'option
`--verify-cache` recalcule un échantillon de triplets sans le patch et compare terme à terme.
"""

from __future__ import annotations

import argparse
import copy
import functools
import pathlib
import sys
import tempfile
import time
from dataclasses import dataclass
from typing import Any

import yaml

GRID_STEP = 10.0
"""Pas de la grille, en degrés. Déclaré avant de balayer (voir le module)."""

GRID_START = -180.0
"""Première valeur de chaque torsion ; le domaine est [-180, 180)."""

GRID_SIZE = 36
"""Nombre de valeurs par torsion : (180 − (−180)) / 10."""

GRID_ORDER = "θ₁ externe, puis θ₂, puis θ₃ ; chacune croissante depuis −180°"
"""Ordre de parcours, déclaré parce qu'il départage les ex æquo de la règle de choix."""

CHOICE_RULE = (
    "parmi les triplets qui dégagent, celui dont le pire chevauchement jugé est le plus petit "
    "(plus grande marge sous 0,4 Å), la valeur étant celle que le contrôle IMPRIME, arrondie au "
    "centième d'ångström ; à égalité sur cette valeur imprimée, le premier dans l'ordre de "
    "parcours ; un triplet qui dégage sans aucune paire jugée serait rangé en tête et compté à "
    "part, mais il n'en existe aucun dans les huit balayages mesurés"
)
"""Règle de choix, écrite avant de mesurer.

La précision est celle du contrôle, pas celle d'un second calcul : le chevauchement est lu dans
la description que `structure.clashes_intrachain` écrit de sa pire paire, donc au centième
d'ångström. Le départage ne porte donc pas sur une égalité exacte des valeurs réelles, et la
règle le dit, pour que la règle écrite soit exactement la règle codée (correction de la revue de
code n° 38, constat 8). Recalculer la valeur avec plus de chiffres demanderait une seconde
implémentation du chevauchement, et ce n'est alors plus ce que le contrôle a jugé.
"""

CRITERION = (
    "un triplet dégage quand structure.clashes_intrachain rend PASS sur le peptide entier : "
    "aucun chevauchement sérieux (≥ 0,4 Å) sur toutes les paires jugées du peptide, et non sur "
    "les seules cinq paires du résidu aza ; une construction refusée ne dégage pas"
)
"""Le critère écrit de la décision 1 (d), tel qu'il est appliqué ici."""

NO_PROOF = (
    "choisir le triplet pour que structure.clashes_intrachain rende PASS prive ce contrôle de "
    "toute valeur de preuve sur le résidu : il n'établit plus que la cohérence interne de la "
    "déclaration. La préférence conformationnelle de l'aza-β³ se mesure à l'étape 11D."
)
"""Recopié tel quel dans la table de sortie, à côté de chaque triplet retenu."""


@dataclass(frozen=True)
class Case:
    """Un cas construit, avec sa conformation et sa forme de rotamères déclarées."""

    name: str
    sequence: str
    label: str
    code: str
    conformation: str
    rotamers: str
    reason: str
    """Pourquoi cette conformation : la mesure qui l'impose ou la laisse libre."""


CASES: tuple[Case, ...] = (
    Case(
        name="P2",
        sequence="Ac-GGG-NH2",
        label="GLY2",
        code="AZAL",
        conformation="extended",
        rotamers="ccd_ideal",
        reason="aucune chaîne latérale α : la forme étendue se construit",
    ),
    Case(
        name="P4",
        sequence="Ac-RGDS-NH2",
        label="GLY2",
        code="AZAL",
        conformation="alpha_helix",
        rotamers="ccd_ideal",
        reason=(
            "la forme étendue est hors d'atteinte, et la substitution n'y est pour rien : le "
            "peptide TOUT STANDARD est refusé de la même façon (exigence 2, mesurée)"
        ),
    ),
    Case(
        name="P6",
        sequence="Ac-RGDS-NH2",
        label="ASP3",
        code="AZAL",
        conformation="alpha_helix",
        rotamers="ccd_ideal",
        reason=(
            "la forme étendue se construit (la substitution retire l'Asp, donc l'OD1 du contact "
            "qui refuse le peptide tout standard), mais AUCUN de ses 46 656 triplets ne dégage, "
            "et la cause n'est pas la substitution : voir P6E"
        ),
    ),
    Case(
        name="P6E",
        sequence="Ac-RGDS-NH2",
        label="ASP3",
        code="AZAL",
        conformation="extended",
        rotamers="ccd_ideal",
        reason=(
            "mesure conservée, et c'est elle qui impose la conformation de P6 : zéro triplet sur "
            "46 656 dégage, pour les deux invertomères. La paire bloquante est "
            "A:AZAL3:O–A:SER4:OG à 0,710 Å, INVARIANTE sur tout le balayage (une seule valeur "
            "distincte sur les 46 656 triplets) parce que l'oxygène du carbonyle tourne avec "
            "N(i+1) autour de CA–C, donc θ₃ ne change pas leur géométrie relative ; et c'est "
            "EXACTEMENT la paire et la valeur du peptide TOUT STANDARD en forme étendue "
            "(A:ASP3:O–A:SER4:OG : 0,71 Å, d 2,09 Å). La cause est la limitation du module 5 "
            "(chaîne latérale de la sérine tirée du CCD idéal, sans rotamère), pas la "
            "substitution"
        ),
    ),
)
"""Les cas balayés : les trois cas construits de M11B.0 (section 5.2), plus P6E, la mesure en
forme étendue qui impose la conformation de P6 et que le bilan cite."""

INVERTOMERS: tuple[str, ...] = ("positive", "negative")


def _install_cache() -> int:
    """Mémorise les lectures de `residues/data/`, en rendant une copie profonde à chaque appel.

    Rend le nombre de modules dont la liaison a été remplacée. Plusieurs modules font
    `from pepforge.residues.library import read_data_file`, donc remplacer l'attribut du seul
    module `library` ne suffirait pas : chaque liaison est remplacée, et seulement si elle est
    bien la fonction d'origine.
    """
    from pepforge.residues import library

    original = library.read_data_file
    cached = functools.lru_cache(maxsize=None)(original)

    def patched(name: str) -> dict[str, Any]:
        return copy.deepcopy(cached(name))

    count = 0
    for module in list(sys.modules.values()):
        if module is None:
            continue
        if getattr(module, "read_data_file", None) is original:
            module.read_data_file = patched
            count += 1
    return count


def _grid() -> tuple[float, ...]:
    return tuple(GRID_START + GRID_STEP * i for i in range(GRID_SIZE))


def _triplets() -> list[tuple[float, float, float]]:
    """Les triplets, dans l'ordre de parcours déclaré."""
    values = _grid()
    return [(a, b, c) for a in values for b in values for c in values]


@dataclass(frozen=True)
class Measured:
    """Ce qu'un triplet rend : son statut, son pire chevauchement, ou son refus."""

    torsions: tuple[float, float, float]
    status: str
    worst_overlap: float | None
    worst_pair: str
    refusal: str


def _measure_case(
    case: Case, invertomer: str, triplets: list[tuple[float, float, float]] | None = None
) -> list[Measured]:
    """Balaye un cas et un invertomère, et rend une ligne par triplet.

    `triplets` restreint la mesure à un échantillon nommé, par le **même chemin** que le
    balayage entier : c'est ce que `--verify-cache` compare.
    """
    from pepforge.checks.base import run_checks
    from pepforge.config import BuildSpec, PrepConfig
    from pepforge.exceptions import BuildRefusedError
    from pepforge.io.sequence import SequenceNotation
    from pepforge.pipeline.build_checks import BuildInput, BuildStage, build_checks_for
    from pepforge.pipeline.stage import StageContext
    from pepforge.pipeline.stages import ProtonationStage, SequenceInputStage
    from pepforge.pipeline.structure_checks import CLASHES_INTRACHAIN

    def config(torsions: tuple[float, float, float]) -> Any:
        spec = BuildSpec(
            conformation=case.conformation,
            rotamers=case.rotamers,
            aza_substitutions={case.label: case.code},
            aza_torsions={case.label: list(torsions)},
            aza_invertomers={case.label: invertomer},
        )
        return PrepConfig(
            engine="namd",
            forcefield="charmm36m",
            water_model="charmm_modified_tip3p",
            goal="free_peptide",
            ph=7.4,
            sequence=case.sequence,
            sequence_notation="one_letter",
            build=spec,
        )

    workdir = pathlib.Path(tempfile.mkdtemp())
    first = config((GRID_START, GRID_START, GRID_START))
    context = StageContext(config=first, workdir=workdir)
    # Le peptide substitué et sa protonation ne dépendent pas des torsions : les deux premières
    # étapes tournent une fois, et le balayage ne reprend que la construction et ses contrôles.
    peptide = SequenceInputStage(SequenceNotation("one_letter")).run(case.sequence, context)
    protonated = ProtonationStage().run(peptide, context)

    out: list[Measured] = []
    for torsions in _triplets() if triplets is None else triplets:
        current = config(torsions)
        context = StageContext(config=current, workdir=workdir)
        try:
            built = BuildStage().run(BuildInput(peptide, protonated), context)
        except BuildRefusedError as error:
            out.append(Measured(torsions, "refused", None, "", error.refusal))
            continue
        results = run_checks(build_checks_for(current.build), built)
        clashes = next(r for r in results if r.check_id == CLASHES_INTRACHAIN)
        pair = str(clashes.details.get("pire_paire", ""))
        out.append(
            Measured(
                torsions,
                clashes.status.value,
                _overlap_of(pair),
                pair,
                "",
            )
        )
    return out


def _overlap_of(pair: str) -> float | None:
    """Chevauchement lu dans la description de la pire paire, en ångströms.

    La description a la forme `A:AZAL2:O–A:AZAL2:HB1 : 0.58 Å (d 1.99 Å, > 4 liaisons)`. Une
    description qui ne porte pas de valeur (« aucune », topologie incomplète) rend `None`, et
    n'est jamais lue comme un zéro.
    """
    if " : " not in pair:
        return None
    tail = pair.rsplit(" : ", 1)[1]
    head = tail.split(" Å", 1)[0].strip()
    try:
        return float(head)
    except ValueError:
        return None


def _counted(values: Any) -> dict[str, int]:
    """Compte les occurrences de chaque valeur, là où un dictionnaire en compréhension les
    écrasait toutes à 1 (revue n° 38, constat 7)."""
    counts: dict[str, int] = {}
    for value in values:
        counts[value] = counts.get(value, 0) + 1
    return counts


def _summarise(case: Case, invertomer: str, rows: list[Measured]) -> dict[str, Any]:
    """Résumé d'un balayage : comptes, triplet retenu, meilleur et pire, distribution."""
    clearing = [r for r in rows if r.status == "pass"]
    clashing = [r for r in rows if r.status == "fail"]
    refused = [r for r in rows if r.status == "refused"]
    other = [r for r in rows if r.status not in ("pass", "fail", "refused")]
    chosen = None
    if clearing:
        # Règle de choix déclarée. `min` garde le premier des ex æquo, et `rows` est dans
        # l'ordre de parcours déclaré : le départage est donc celui qui est écrit.
        # Un triplet qui dégage et dont le contrôle ne nomme aucune paire n'a aucun
        # chevauchement du tout : il est le MEILLEUR candidat, jamais le pire. Le ranger à
        # `+inf` le plaçait en queue, c'est-à-dire l'inverse de la règle (revue n° 38,
        # constat 8). Le compte de ces triplets est rapporté à côté, pour que le cas ne passe
        # pas en silence s'il se présente un jour.
        chosen = min(
            clearing,
            key=lambda r: float("-inf") if r.worst_overlap is None else r.worst_overlap,
        )
    motives: dict[str, int] = {}
    for row in refused:
        motives[row.refusal] = motives.get(row.refusal, 0) + 1
    return {
        "cas": case.name,
        "séquence": case.sequence,
        "substitution": f"{case.label} → {case.code}",
        "conformation": case.conformation,
        "rotamères": case.rotamers,
        "raison_de_la_conformation": case.reason,
        "invertomère": invertomer,
        "triplets_balayés": len(rows),
        "triplets_qui_dégagent": len(clearing),
        "triplets_en_chevauchement_sérieux": len(clashing),
        "triplets_refusés_avant_tout_jugement": len(refused),
        "motifs_de_refus": motives or "aucun",
        "autres_statuts": _counted(r.status for r in other) or "aucun",
        "triplets_qui_dégagent_sans_paire_jugée": sum(
            1 for r in clearing if r.worst_overlap is None
        ),
        "triplet_retenu": list(chosen.torsions) if chosen else None,
        "pire_chevauchement_du_triplet_retenu": chosen.worst_overlap if chosen else None,
        "pire_paire_du_triplet_retenu": chosen.worst_pair if chosen else "",
        "marge_sous_la_borne": (
            None
            if chosen is None or chosen.worst_overlap is None
            else round(0.4 - chosen.worst_overlap, 6)
        ),
        # Le domaine déclaré est [−180, 180), donc le point tout anti de la grille est
        # (−180, −180, −180) et non (180, 180, 180), qui n'y figure pas : écrit ainsi, le résumé
        # rendait « hors de la grille balayée » pour les huit balayages, c'est-à-dire qu'il
        # cachait précisément le verdict que Firas a demandé de mettre à côté du retenu (revue
        # n° 38, constat 5).
        "tout_anti": _row_summary(rows, (-180.0, -180.0, -180.0)),
        "sans_valeur_de_preuve": NO_PROOF,
    }


def _row_summary(rows: list[Measured], torsions: tuple[float, float, float]) -> dict[str, Any]:
    """Le verdict d'un triplet nommé, pour le mettre à côté du retenu dans le rapport."""
    found = next((r for r in rows if r.torsions == torsions), None)
    if found is None:
        return {"torsions": list(torsions), "statut": "hors de la grille balayée"}
    return {
        "torsions": list(found.torsions),
        "statut": found.status,
        "pire_chevauchement": found.worst_overlap,
        "pire_paire": found.worst_pair,
        "refus": found.refusal or "aucun",
    }


def _full_listing(case: Case, invertomer: str, rows: list[Measured]) -> str:
    """Le balayage entier, une ligne par triplet, pour le paquet d'inspection (hors dépôt)."""
    lines = [
        f"# balayage {case.name} ({case.sequence}, {case.label} → {case.code}), "
        f"conformation {case.conformation}, rotamères {case.rotamers}, "
        f"invertomère {invertomer}",
        f"# pas {GRID_STEP:g}°, domaine [{GRID_START:g}, {GRID_START + 360:g}), "
        f"ordre : {GRID_ORDER}",
        "# theta1\ttheta2\ttheta3\tstatut\tpire_chevauchement_A\tpire_paire_ou_refus",
    ]
    for row in rows:
        value = "" if row.worst_overlap is None else f"{row.worst_overlap:.3f}"
        lines.append(
            f"{row.torsions[0]:.0f}\t{row.torsions[1]:.0f}\t{row.torsions[2]:.0f}\t"
            f"{row.status}\t{value}\t{row.worst_pair or row.refusal}"
        )
    return "\n".join(lines) + "\n"


def _rows_from_listing(path: pathlib.Path) -> list[Measured]:
    """Relit un balayage entier déposé, une ligne par triplet, tel que `_full_listing` l'écrit.

    Pourquoi cette entrée existe (revue de code n° 38). Les corrections de la revue ne touchent
    que le **résumé** d'un balayage — le point tout anti cherché dans la grille, le comptage des
    statuts et le rang d'un triplet sans paire jugée — et **aucune mesure** : `_measure_case`,
    `_triplets` et `_overlap_of` sont inchangés, ce que le `git diff` montre. Mesuré : les
    relevés de P2, dans les deux invertomères, sont **identiques octet pour octet** avant et
    après les corrections. Les huit résumés sont donc régénérés depuis les relevés déjà produits
    plutôt que par 70 minutes de nouvelles constructions, et cette fonction rend l'opération
    reproductible par quiconque a les relevés, au lieu d'un calcul fait à la main une fois.

    La colonne unique de fin porte la pire paire **ou** le motif de refus : c'est le statut qui
    les départage, comme à l'écriture.
    """
    rows: list[Measured] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 6:
            raise ValueError(f"{path} : ligne à {len(fields)} colonne(s), six attendues : {line}")
        first, second, third, status, value, tail = fields
        rows.append(
            Measured(
                (float(first), float(second), float(third)),
                status,
                None if not value else float(value),
                "" if status == "refused" else tail,
                tail if status == "refused" else "",
            )
        )
    if len(rows) != GRID_SIZE**3:
        raise ValueError(f"{path} : {len(rows)} triplet(s), {GRID_SIZE**3} attendus")
    return rows


def _verify_cache(sample: int) -> int:
    """Recalcule un échantillon sans le patch et compare terme à terme ; 0 si tout concorde.

    Lancé dans un processus neuf (`--verify-cache`), donc sans mémorisation : les lignes sont
    comparées à celles du même échantillon mesuré avec la mémorisation dans ce même processus.
    """
    case = CASES[0]
    everything = _triplets()
    step = max(1, len(everything) // sample)
    chosen = everything[::step][:sample]
    plain = _measure_case(case, INVERTOMERS[0], chosen)
    _install_cache()
    cached = _measure_case(case, INVERTOMERS[0], chosen)
    gaps = [(a, b) for a, b in zip(plain, cached, strict=True) if a != b]
    for before, after in gaps[:10]:
        print(f"ÉCART : sans mémorisation {before} / avec {after}")
    print(
        f"{len(chosen)} triplet(s) de {case.name} recalculés sans mémorisation : "
        f"{len(chosen) - len(gaps)} identiques, {len(gaps)} écart(s)"
    )
    return 1 if gaps else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path("validation/data/etape_11b_sweep.yaml"),
        help="table de résumé écrite par le balayage",
    )
    parser.add_argument(
        "--listings",
        type=pathlib.Path,
        default=None,
        help="dossier où écrire le balayage entier, une ligne par triplet (hors dépôt)",
    )
    parser.add_argument(
        "--verify-cache",
        type=int,
        default=0,
        metavar="N",
        help="recalcule N triplets sans mémorisation et compare terme à terme",
    )
    parser.add_argument("--case", default=None, help="ne balayer que ce cas (P2, P4, P6)")
    parser.add_argument(
        "--from-listings",
        type=pathlib.Path,
        default=None,
        metavar="DOSSIER",
        help="régénérer les résumés depuis des balayages déjà déposés, sans rien mesurer",
    )
    args = parser.parse_args()

    if args.verify_cache:
        return _verify_cache(args.verify_cache)

    if args.from_listings is None:
        patched = _install_cache()
        print(f"lectures de residues/data/ mémorisées dans {patched} module(s)")
    else:
        print(f"résumés régénérés depuis les relevés de {args.from_listings}, sans rien mesurer")
    summaries: list[dict[str, Any]] = []
    for case in CASES:
        if args.case and case.name != args.case:
            continue
        for invertomer in INVERTOMERS:
            start = time.time()
            if args.from_listings is None:
                rows = _measure_case(case, invertomer)
            else:
                rows = _rows_from_listing(
                    args.from_listings / f"balayage-{case.name}-{invertomer}.tsv"
                )
            summary = _summarise(case, invertomer, rows)
            summary["durée_s"] = round(time.time() - start, 1)
            if args.from_listings is not None:
                summary["durée_s"] = "non mesurée (résumé régénéré depuis un relevé déposé)"
            summaries.append(summary)
            print(
                f"{case.name} / {invertomer} : {summary['triplets_qui_dégagent']} triplet(s) "
                f"dégagent sur {summary['triplets_balayés']}, retenu "
                f"{summary['triplet_retenu']} (pire chevauchement "
                f"{summary['pire_chevauchement_du_triplet_retenu']} Å) "
                f"en {summary['durée_s']} s"
            )
            if args.listings:
                args.listings.mkdir(parents=True, exist_ok=True)
                path = args.listings / f"balayage-{case.name}-{invertomer}.tsv"
                path.write_text(_full_listing(case, invertomer, rows), encoding="utf-8")
                print(f"  balayage entier : {path}")
    document = {
        "critère": CRITERION,
        "pas_de_la_grille_deg": GRID_STEP,
        "domaine": f"[{GRID_START:g}, {GRID_START + 360:g})",
        "valeurs_par_torsion": GRID_SIZE,
        "ordre_de_parcours": GRID_ORDER,
        "règle_de_choix": CHOICE_RULE,
        "sans_valeur_de_preuve": NO_PROOF,
        "origine_des_résumés": (
            "régénérés depuis les relevés par triplet produits par ce même script, dont les "
            "mesures sont inchangées par la revue de code n° 38 (relevés de P2 identiques octet "
            "pour octet avant et après) : voir `_rows_from_listing`"
            if args.from_listings is not None
            else "mesurés par ce lancement"
        ),
        "balayages": summaries,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        yaml.safe_dump(document, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    print(f"table de résumé : {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
