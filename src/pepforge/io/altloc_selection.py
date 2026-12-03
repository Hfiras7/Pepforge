"""Choix des conformations alternatives déclaré par l'utilisateur (étape B2).

Filtre journalisé, appliqué avant l'extraction (cadrage de l'étape B, Q-B4) : la
géométrie des jonctions (étape A) est ensuite évaluée sur la conformation choisie.
Ce module ne modifie aucun fichier de l'étape A ; il ne fait que choisir parmi ce
que le fichier contient.

Règles (cadrage accepté par Firas le 1er décembre 2026, table attendue B0) :

- seuls les altlocs des **chaînes sélectionnées** sont résolus ; ceux des autres
  chaînes ne sont ni filtrés ni refusés (B0, section 2 bis) ;
- chaque résidu à conformations alternatives d'une chaîne sélectionnée reçoit une
  étiquette, par résidu (`B:PRO9`) ou par chaîne (`B`) ; sinon refus « non résolu »,
  tous les résidus nommés. Aucun défaut, ni par l'occupation ni par l'étiquette `A` ;
- une étiquette absente d'un résidu est refusée, y compris par la forme par chaîne
  (précision 2 de Firas) : aucun repli ;
- deux résidus consécutifs d'une chaîne sélectionnée qui reçoivent des étiquettes
  différentes forment un **mélange de conformations**, refusé sauf déclaration
  (`mixed_conformations`), et signalé quand il est déclaré (précision 1) ;
- une décision qui ne vise rien (résidu absent ou sans conformation alternative,
  chaîne sans altloc, mélange déclaré qui n'existe pas) est refusée ;
- la microhétérogénéité (deux noms de résidu à la même position) reste refusée,
  même avec un choix ;
- sur les atomes retenus, l'étiquette est effacée (Q-B6) ; l'étiquette d'origine et
  l'occupation de chaque atome retenu sont gardées dans la provenance (`retained`)
  et au journal. L'occupation reste aussi portée par l'atome.

La sortie ne garde aucun altloc dans les chaînes sélectionnées : c'est vérifié avant
de la rendre (Q-B8, contrôle propre à l'étape B).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from itertools import pairwise
from types import MappingProxyType
from typing import Any

from pepforge.core.structure import Atom, Connection, ResidueId, Structure
from pepforge.exceptions import RefusalCategory, SelectionRefusedError, StructureError
from pepforge.report.journal import Journal

JUNCTION_SEPARATOR = "–"
"""Séparateur des jonctions (`B:PRO9–B:HIS10`), le même que pour les décisions d'extraction."""


@dataclass(frozen=True)
class RetainedAtom:
    """Provenance d'un atome retenu dont l'étiquette d'altloc a été effacée."""

    atom: str
    """`B:PRO9:CA`."""

    alt_loc: str
    occupancy: float | None

    def to_dict(self) -> dict[str, Any]:
        return {"atom": self.atom, "alt_loc": self.alt_loc, "occupancy": self.occupancy}


@dataclass(frozen=True)
class AltlocSelection:
    """Résultat du filtre : structure sans altloc dans les chaînes sélectionnées, et provenance."""

    structure: Structure
    chains: tuple[str, ...]
    choices: Mapping[str, str] = field(default_factory=dict)
    """Résidu à conformations alternatives (`B:PRO9`) → étiquette retenue, ordre du fichier."""

    available: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    """Résidu → étiquettes présentes dans le fichier (pour le rapport : rien n'est caché)."""

    retained: tuple[RetainedAtom, ...] = ()
    discarded_atoms: int = 0
    mixed_conformations: tuple[str, ...] = ()
    """Mélanges déclarés et présents : signalés dans le rapport (précision 1 de Firas)."""

    connections_cleared: tuple[str, ...] = ()
    """Liaisons déclarées pour la conformation retenue : étiquette effacée."""

    connections_dropped: tuple[str, ...] = ()
    """Liaisons déclarées pour une conformation écartée : retirées avec elle."""

    def __post_init__(self) -> None:
        object.__setattr__(self, "choices", MappingProxyType(dict(self.choices)))
        object.__setattr__(self, "available", MappingProxyType(dict(self.available)))

    def to_dict(self) -> dict[str, Any]:
        return {
            "chains": list(self.chains),
            "choices": dict(self.choices),
            "available": {k: list(v) for k, v in self.available.items()},
            "retained_atoms": len(self.retained),
            "discarded_atoms": self.discarded_atoms,
            "retained": [r.to_dict() for r in self.retained],
            "mixed_conformations": list(self.mixed_conformations),
            "connections_cleared": list(self.connections_cleared),
            "connections_dropped": list(self.connections_dropped),
        }


def _position(rid: ResidueId) -> tuple[str, int, str]:
    return (rid.chain_id, rid.number, rid.insertion_code)


def _connection_label(conn: Connection) -> str:
    first = f"{conn.first.label()}:{conn.first_atom}"
    second = f"{conn.second.label()}:{conn.second_atom}"
    if conn.first_alt_loc:
        first += f"[{conn.first_alt_loc}]"
    if conn.second_alt_loc:
        second += f"[{conn.second_alt_loc}]"
    return f"{first}{JUNCTION_SEPARATOR}{second}"


def _add(reasons: list[tuple[RefusalCategory, str]], category: RefusalCategory, text: str) -> None:
    """Ajoute un motif de refus avec sa catégorie typée (M4.2b)."""
    reasons.append((category, text))


def _refuse(origin: str, reasons: list[tuple[RefusalCategory, str]]) -> SelectionRefusedError:
    texts = tuple(text for _, text in reasons)
    return SelectionRefusedError(
        f"{origin} : sélection refusée ({len(reasons)} motif(s)) : " + " ; ".join(texts),
        texts,
        tuple(category for category, _ in reasons),
    )


def select_altlocs(
    structure: Structure,
    chains: Sequence[str],
    altlocs: Mapping[str, str],
    mixed_conformations: Sequence[str] = (),
    *,
    journal: Journal,
) -> AltlocSelection:
    """Applique les choix d'altloc aux chaînes `chains`, ou lève `SelectionRefusedError`.

    `altlocs` et `mixed_conformations` ont la forme du bloc `structure_selection`
    (`pepforge.config.StructureSelection`), déjà validée pour sa forme. Tous les
    motifs de refus sont réunis dans une seule exception.
    """
    origin = structure.source or "structure"
    selected = tuple(chains)
    absent = [c for c in selected if c not in structure.chain_ids]
    if absent:
        raise StructureError(
            f"{origin} : chaîne(s) {absent} absente(s) ; chaînes présentes : {structure.chain_ids}"
        )
    in_selection = set(selected)
    residues = [rid for rid in structure.residue_ids() if rid.chain_id in in_selection]

    reasons: list[tuple[RefusalCategory, str]] = []

    # Microhétérogénéité : deux noms de résidu à la même position. Elle reste refusée,
    # même avec un choix, puisque filtrer une étiquette la ferait disparaître sans le dire.
    names: dict[tuple[str, int, str], list[str]] = {}
    for rid in residues:
        names.setdefault(_position(rid), []).append(rid.name)
    for (chain, number, icode), found in names.items():
        if len(found) > 1:
            _add(
                reasons,
                RefusalCategory.MICROHETEROGENEITY,
                f"microhétérogénéité refusée en {chain}:{number}{icode} "
                f"({' / '.join(found)}), même avec un choix d'altloc",
            )

    labels: dict[ResidueId, list[str]] = {}
    for atom in structure.atoms:
        if atom.chain_id in in_selection and atom.alt_loc:
            found_labels = labels.setdefault(atom.residue_id, [])
            if atom.alt_loc not in found_labels:
                found_labels.append(atom.alt_loc)
    available = {rid: tuple(sorted(v)) for rid, v in labels.items()}
    by_label = {rid.label(): rid for rid in available}

    # Décisions sans objet : rien n'est ignoré en silence.
    chains_with_altlocs = {rid.chain_id for rid in available}
    for key in altlocs:
        if ":" in key:
            if key not in by_label:
                _add(
                    reasons,
                    RefusalCategory.DECISION,
                    f"décision sans objet : {key} n'existe pas ou n'a pas de conformation "
                    "alternative dans le fichier",
                )
        elif key not in chains_with_altlocs:
            _add(
                reasons,
                RefusalCategory.DECISION,
                f"décision sans objet : la chaîne {key} n'a aucune conformation alternative",
            )

    choices: dict[ResidueId, str] = {}
    unresolved: list[str] = []
    for rid in residues:
        if rid not in available:
            continue
        requested = altlocs.get(rid.label(), altlocs.get(rid.chain_id))
        if requested is None:
            unresolved.append(rid.label())
        elif requested not in available[rid]:
            form = "par résidu" if rid.label() in altlocs else f"par chaîne ({rid.chain_id})"
            _add(
                reasons,
                RefusalCategory.LABEL_ABSENT,
                f"conformation {requested} absente de {rid.label()} (choix {form}) ; "
                f"étiquettes présentes : {', '.join(available[rid])} ; aucun repli",
            )
        else:
            choices[rid] = requested
    if unresolved:
        _add(
            reasons,
            RefusalCategory.UNRESOLVED,
            f"conformations alternatives non résolues ({len(unresolved)} résidu(s)) : "
            + ", ".join(unresolved)
            + " ; choisir une étiquette par résidu ou par chaîne (`altlocs`)",
        )

    # Mélange : deux résidus consécutifs d'une chaîne, chacun avec un choix, d'étiquettes
    # différentes. Les deux conformations n'ont peut-être jamais coexisté.
    declared = list(mixed_conformations)
    found_mixed: list[str] = []
    for chain in selected:
        ordered = [rid for rid in residues if rid.chain_id == chain]
        for before, after in pairwise(ordered):
            if before in choices and after in choices and choices[before] != choices[after]:
                label = f"{before.label()}{JUNCTION_SEPARATOR}{after.label()}"
                if label in declared:
                    found_mixed.append(label)
                else:
                    _add(
                        reasons,
                        RefusalCategory.MIXED,
                        f"mélange de conformations non déclaré sur {label} "
                        f"({choices[before]} puis {choices[after]}) ; à déclarer dans "
                        "`mixed_conformations` pour l'admettre",
                    )
    for label in declared:
        if label not in found_mixed:
            _add(
                reasons,
                RefusalCategory.DECISION,
                f"décision sans objet : mélange déclaré {label} absent (résidus non "
                "consécutifs, sans conformation alternative, ou de même étiquette)",
            )
    if reasons:
        error = _refuse(origin, reasons)
        journal.record(
            "select_altlocs_refused",
            "choix des conformations alternatives refusé : rien n'est filtré",
            source=origin,
            chains=list(selected),
            altlocs=dict(altlocs),
            mixed_conformations=declared,
            available={rid.label(): list(v) for rid, v in available.items()},
            refusals=[text for _, text in reasons],
            refusal_categories=[category.value for category, _ in reasons],
        )
        raise error

    kept: list[Atom] = []
    retained: list[RetainedAtom] = []
    discarded = 0
    for atom in structure.atoms:
        if atom.chain_id not in in_selection or not atom.alt_loc:
            kept.append(atom)
            continue
        if atom.alt_loc == choices[atom.residue_id]:
            retained.append(
                RetainedAtom(f"{atom.residue_id.label()}:{atom.name}", atom.alt_loc, atom.occupancy)
            )
            kept.append(replace(atom, alt_loc=None))
        else:
            discarded += 1

    cleared: list[str] = []
    dropped: list[str] = []
    connections: list[Connection] = []
    for conn in structure.connections:
        updated: Connection | None = conn
        for first, rid, alt in (
            (True, conn.first, conn.first_alt_loc),
            (False, conn.second, conn.second_alt_loc),
        ):
            if updated is None or rid.chain_id not in in_selection or not alt:
                continue
            if choices.get(rid) != alt:
                updated = None
            elif first:
                updated = replace(updated, first_alt_loc="")
            else:
                updated = replace(updated, second_alt_loc="")
        if updated is None:
            dropped.append(_connection_label(conn))
        elif updated is not conn:
            cleared.append(_connection_label(conn))
            connections.append(updated)
        else:
            connections.append(conn)

    # Contrôle de sortie (Q-B8) : aucun altloc ouvert ni atome en double dans la sélection.
    seen: set[tuple[ResidueId, str]] = set()
    for atom in kept:
        if atom.chain_id not in in_selection:
            continue
        identity = (atom.residue_id, atom.name)
        if atom.alt_loc or identity in seen:
            raise SelectionRefusedError(
                f"{origin} : sortie de la sélection non résolue sur "
                f"{atom.residue_id.label()}:{atom.name} (altloc ou atome en double)",
                ("sortie non résolue",),
                (RefusalCategory.OUTPUT_UNRESOLVED,),
            )
        seen.add(identity)

    result = AltlocSelection(
        structure=replace(structure, atoms=tuple(kept), connections=tuple(connections)),
        chains=selected,
        choices={rid.label(): label for rid, label in choices.items()},
        available={rid.label(): v for rid, v in available.items()},
        retained=tuple(retained),
        discarded_atoms=discarded,
        mixed_conformations=tuple(found_mixed),
        connections_cleared=tuple(cleared),
        connections_dropped=tuple(dropped),
    )
    journal.record(
        "select_altlocs",
        "choix des conformations alternatives déclaré par l'utilisateur ; étiquette effacée "
        "sur les atomes retenus, gardée ici avec leur occupation",
        source=origin,
        altlocs=dict(altlocs),
        **result.to_dict(),
    )
    return result
