"""Face attendue des quatre contrôles de fin de script (module 4, M4.3).

Les contrôles `script.net_charge`, `script.atom_count`, `script.missing_parameters` et
`script.termini` comparent un inventaire **attendu**, construit depuis la représentation
interne, à ce que le script a **réellement produit** (méthode de la section 17 de
l'architecture). Depuis M7.2b, la face produite est relue dans le `.psf`
(`pipeline.topology_checks`) ; sans `.psf` relu, chaque contrôle est un `FAIL` « non exécuté »
(`NOT_EXECUTED`, ou `NOT_EXECUTED_OPTION_DISABLED` quand l'option psfgen est désactivée), dont
les détails portent la face attendue calculée.

Conception acceptée par Firas le 3 décembre 2026 (13 h 03 UTC, Q-M43-1 à 3) :

- atomes **lourds** seulement, depuis le CCD versionné : atomes lourds non partants de chaque
  résidu, plus l'atome partant de l'acide C-terminal libre (OXT), plus les atomes lourds du
  groupe terminal déclaré (ACE, NH2, NME) ; les hydrogènes dépendent de la protonation et des
  patches du champ de force, ils sont renvoyés à l'étape 6 ;
- charge du module 2 au pH **lu dans la configuration**, détaillée groupe par groupe et
  extrémité par extrémité ; pour un complexe, par chaîne puis au total, l'objectif étant lu
  dans la configuration lui aussi ;
- extrémités décrites par leurs atomes lourds et leurs liaisons (règle de M4.2b), jamais par
  un nom : `NHE` n'est jamais un indice ;
- « aucun paramètre manquant », sans calcul ;
- un peptide que la bibliothèque ne sait pas encore décrire (résidu absent du CCD versionné,
  aza-β³ compris, modification, cyclisation) donne un `FAIL` « non calculable (11) » qui nomme
  les éléments en cause, distinct de « non exécuté ».

Ce module vit dans `pipeline` parce qu'il lit le CCD versionné (`pepforge.residues`), que
`checks` n'a pas le droit d'importer (Q-M43-2) : la matrice de dépendances est inchangée.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from pepforge.checks.base import CheckResult, Status
from pepforge.checks.levels import CONTROLS, Control
from pepforge.config import SIMULATION_GOAL_LABELS, PrepConfig, SimulationGoal
from pepforge.core.peptide import Peptide
from pepforge.core.protonation import ProtonationResult
from pepforge.exceptions import ConfigurationError, ReferenceDataError
from pepforge.residues.ccd import CcdComponent, CcdTable, load_ccd_components
from pepforge.residues.structure_components import (
    StructureComponents,
    load_structure_components,
)

NET_CHARGE = "script.net_charge"
ATOM_COUNT = "script.atom_count"
MISSING_PARAMETERS = "script.missing_parameters"
TERMINI = "script.termini"
SCRIPT_CONTROLS = (NET_CHARGE, ATOM_COUNT, MISSING_PARAMETERS, TERMINI)
"""Les quatre contrôles de fin de script, dans l'ordre du catalogue."""

NOT_EXECUTED = "non exécuté : aucun .psf produit ni déclaré"
"""Face produite absente : aucun `.psf` n'a été relu (M7.2b ; arbitrage de Firas du
10 décembre 2026, Q-M7.2b.0-2). Jamais `NOT_VERIFIED` : un contrôle non exécuté reste `FAIL`."""

NOT_EXECUTED_OPTION_DISABLED = (
    "non exécuté : option psfgen désactivée, aucun .psf produit ni déclaré"
)
"""Texte de Firas (Q-M7.2b.0-2) quand l'option psfgen est désactivée et qu'aucun fichier
n'est déclaré : le niveau 0 n'est alors pas atteint."""

NOT_COMPUTABLE_STEP = "11"
"""Étape de la bibliothèque qui saura décrire les résidus aujourd'hui non calculables."""

HYDROGENS_STEP = "6"
"""Étape qui fixera le compte des hydrogènes (protonation et patches du champ de force)."""

NOT_COMPUTABLE_DETAIL = "non_calculable"
"""Clé des détails d'un `FAIL` « non calculable » : l'étape qui le rendra calculable."""

CAUSES_DETAIL = "en_cause"
"""Clé des détails qui nomme les résidus, modifications ou extrémités en cause."""

EXPECTED_FACE_DETAIL = "face_attendue"
COMPUTED_DETAIL = "face_attendue_calculée"
PRODUCED_DETAIL = "face_produite"

NO_MISSING_PARAMETER = "aucun paramètre manquant"


@dataclass(frozen=True)
class ScriptChain:
    """Une chaîne du système préparé : son étiquette, son `Peptide`, et l'état de
    protonation choisi par le module 2 (`None` si l'étape de protonation n'a pas produit de
    résultat pour elle)."""

    label: str
    peptide: Peptide
    protonation: ProtonationResult | None


# --- Ce que la bibliothèque ne sait pas encore décrire ---------------------------------------


def not_computable(peptide: Peptide, table: CcdTable, components: StructureComponents) -> list[str]:
    """Éléments du peptide qui empêchent de calculer sa face attendue avant l'étape 11 :
    résidus absents du CCD versionné (aza-β³ compris) ou qui n'y sont que des groupes
    terminaux (ACE, NH2, NME ne sont jamais des résidus de la chaîne), modifications,
    cyclisation."""
    caps = set(components.n_terminal_caps) | set(components.c_terminal_caps)
    causes = [
        f"{residue.code}{position} absent du CCD versionné (aza-β³ ou résidu non standard)"
        if table.get(residue.code) is None
        else f"{residue.code}{position} : groupe terminal du CCD, pas un résidu de la chaîne"
        for position, residue in enumerate(peptide.residues, start=1)
        if table.get(residue.code) is None or residue.code.upper() in caps
    ]
    causes += [m.describe() for m in peptide.modifications]
    if peptide.is_cyclic:
        causes.append("cyclisation tête-queue")
    return causes


def _unobserved_ends(peptide: Peptide) -> list[str]:
    """Extrémités non chimiques (`unobserved`) : aucun état ni aucun atome à attendre."""
    return [
        f"extrémité {side} non observée ({terminus.key})"
        for side, terminus in (("N", peptide.n_terminus), ("C", peptide.c_terminus))
        if not terminus.chemical
    ]


# --- Extrémités : atomes lourds et liaisons, jamais un nom -----------------------------------


@dataclass(frozen=True)
class ExpectedEnd:
    """Atomes lourds qu'une extrémité déclarée ajoute à la chaîne, et leur liaison."""

    side: str
    key: str
    heavy_atoms: tuple[tuple[str, str], ...]
    """Couples (atome, élément) ajoutés au-delà des atomes lourds non partants des résidus."""

    bonds: tuple[tuple[str, str], ...]
    """Liaisons entre ces atomes (CCD)."""

    link: str
    """Liaison au résidu terminal, écrite `atome ajouté–atome du résidu`, ou `aucune`."""

    source: str
    """D'où vient l'attente (composant du CCD, atome partant du CCD)."""

    def describe(self) -> str:
        atoms = ", ".join(f"{name} ({element})" for name, element in self.heavy_atoms) or "aucun"
        bonds = ", ".join(f"{a}–{b}" for a, b in self.bonds) or "aucune"
        return (
            f"extrémité {self.side} {self.key} : atomes lourds ajoutés {atoms} ; liaisons "
            f"internes {bonds} ; liaison au résidu {self.link} ; source {self.source}"
        )


def _cap_component(key: str, components: StructureComponents) -> str | None:
    caps = {k: name for name, k in components.n_terminal_caps.items()}
    caps.update({k: name for name, k in components.c_terminal_caps.items()})
    return caps.get(key)


def _component(table: CcdTable, comp_id: str, where: str) -> CcdComponent:
    component = table.get(comp_id)
    if component is None:
        raise ReferenceDataError(f"{where} : composant {comp_id} absent du CCD versionné")
    return component


def expected_end(
    peptide: Peptide, side: str, table: CcdTable, components: StructureComponents
) -> ExpectedEnd:
    """Atomes lourds attendus d'une extrémité chimique déclarée.

    Amine libre : aucun atome lourd ajouté (l'azote est celui du premier résidu). Acide libre :
    les atomes partants lourds du CCD du dernier résidu (OXT, avec leur liaison C–OXT), qui
    doivent être exactement ceux de `free_c_terminus_atoms`. Groupe terminal (acétyle, amide,
    N-méthylamide) : les atomes lourds non partants de son composant du CCD, liés par l'atome
    de liaison de la règle de M4.2b (C du groupe N-terminal à N du premier résidu, N du groupe
    C-terminal à C du dernier).
    """
    if side not in ("N", "C"):
        raise ValueError(f"côté {side!r} invalide (« N » ou « C » attendu)")
    terminus = peptide.n_terminus if side == "N" else peptide.c_terminus
    key = terminus.key
    residue = peptide.residues[0] if side == "N" else peptide.residues[-1]
    where = f"extrémité {side} {key}"
    if side == "N" and key == components.free_n_terminus:
        return ExpectedEnd(side, key, (), (), "aucune", f"CCD {residue.code} (N du résidu)")
    if side == "C" and key == components.free_c_terminus:
        component = _component(table, residue.code, where)
        added = dict(component.leaving_heavy_atoms)
        if set(added) != set(components.free_c_terminus_atoms):
            raise ReferenceDataError(
                f"{where} : atomes partants lourds de {residue.code} dans le CCD "
                f"({', '.join(added) or 'aucun'}) différents de `free_c_terminus_atoms` "
                f"({', '.join(sorted(components.free_c_terminus_atoms))})"
            )
        return ExpectedEnd(
            side,
            key,
            tuple(added.items()),
            (),
            ", ".join(
                f"{a}–{b}" if a in added else f"{b}–{a}" for a, b in component.leaving_heavy_bonds
            ),
            f"atome partant lourd du CCD {residue.code}",
        )
    comp_id = _cap_component(key, components)
    if comp_id is None:
        raise ReferenceDataError(
            f"{where} : aucune règle d'atomes pour cette extrémité (ni libre, ni groupe "
            "terminal de `structure_components`)"
        )
    cap = _component(table, comp_id, where)
    link = "C–N" if side == "N" else "N–C"
    if link.split("–")[0] not in cap.heavy_atoms:
        raise ReferenceDataError(f"{where} : atome de liaison absent de {comp_id} dans le CCD")
    return ExpectedEnd(
        side,
        key,
        tuple(cap.heavy_atoms.items()),
        cap.heavy_bonds,
        link,
        f"CCD {comp_id}",
    )


# --- Les quatre résultats ------------------------------------------------------------------


def _control(control_id: str) -> Control:
    return next(c for c in CONTROLS if c.control_id == control_id)


def _pending(control_id: str, computed: str, details: dict[str, str], reason: str) -> CheckResult:
    """`FAIL` « non exécuté » portant la face attendue calculée (`COMPUTED_DETAIL`) ; la
    relecture du `.psf` (`pipeline.topology_checks`) le remplace par son verdict."""
    control = _control(control_id)
    return CheckResult(
        control_id,
        Status.FAIL,
        f"niveau {int(control.level)} — {control.label} (face attendue calculée) : {reason}",
        checklist_item=control.checklist_item,
        details={
            EXPECTED_FACE_DETAIL: control.expected_face,
            COMPUTED_DETAIL: computed,
            PRODUCED_DETAIL: reason,
            **details,
        },
    )


def _not_computable(
    control_id: str, causes: Sequence[str], step: str | None, why: str, reason: str
) -> CheckResult:
    """`FAIL` « non calculable », distinct de « non exécuté »."""
    control = _control(control_id)
    suffix = f" ({step})" if step else ""
    return CheckResult(
        control_id,
        Status.FAIL,
        f"niveau {int(control.level)} — {control.label} : face attendue non calculable"
        f"{suffix}, {why} : " + " ; ".join(causes),
        checklist_item=control.checklist_item,
        details={
            EXPECTED_FACE_DETAIL: control.expected_face,
            NOT_COMPUTABLE_DETAIL: step or "aucune étape",
            CAUSES_DETAIL: " ; ".join(causes),
            PRODUCED_DETAIL: reason,
        },
    )


def _blocking(
    control_id: str,
    chains: Sequence[ScriptChain],
    table: CcdTable,
    components: StructureComponents,
    reason: str,
) -> CheckResult | None:
    """Premier obstacle au calcul : un élément non calculable avant 11, puis une extrémité non
    observée (aucune étape ne sait aujourd'hui lui donner un état chimique)."""
    eleven = [
        f"{chain.label}: {cause}"
        for chain in chains
        for cause in not_computable(chain.peptide, table, components)
    ]
    if eleven:
        return _not_computable(
            control_id,
            eleven,
            NOT_COMPUTABLE_STEP,
            "bibliothèque de résidus de l'étape 11",
            reason,
        )
    unobserved = [
        f"{chain.label}: {cause}" for chain in chains for cause in _unobserved_ends(chain.peptide)
    ]
    if unobserved:
        return _not_computable(control_id, unobserved, None, "extrémité sans état chimique", reason)
    return None


def expected_atom_count(
    chains: Sequence[ScriptChain],
    table: CcdTable,
    components: StructureComponents,
    reason: str = NOT_EXECUTED,
) -> CheckResult:
    """`script.atom_count` : atomes lourds attendus, chaîne par chaîne puis au total."""
    blocked = _blocking(ATOM_COUNT, chains, table, components, reason)
    if blocked is not None:
        return blocked
    details: dict[str, str] = {}
    total = 0
    for chain in chains:
        peptide = chain.peptide
        per_residue = [
            (position, residue.code, len(_component(table, residue.code, chain.label).heavy_atoms))
            for position, residue in enumerate(peptide.residues, start=1)
        ]
        ends = [expected_end(peptide, side, table, components) for side in ("N", "C")]
        count = sum(n for _, _, n in per_residue) + sum(len(e.heavy_atoms) for e in ends)
        total += count
        details[f"chaîne {chain.label} : atomes lourds"] = str(count)
        details[f"chaîne {chain.label} : par résidu"] = ", ".join(
            f"{code}{position}={n}" for position, code, n in per_residue
        )
        details[f"chaîne {chain.label} : extrémités"] = " ; ".join(
            f"{e.side} {e.key} +{len(e.heavy_atoms)}" for e in ends
        )
    details["atomes_lourds_total"] = str(total)
    details["hydrogènes"] = (
        f"renvoyés à l'étape {HYDROGENS_STEP} (protonation et patches du champ de force)"
    )
    return _pending(ATOM_COUNT, f"{total} atomes lourds", details, reason)


def expected_termini(
    chains: Sequence[ScriptChain],
    table: CcdTable,
    components: StructureComponents,
    reason: str = NOT_EXECUTED,
) -> CheckResult:
    """`script.termini` : chaque extrémité décrite par ses atomes lourds et ses liaisons."""
    blocked = _blocking(TERMINI, chains, table, components, reason)
    if blocked is not None:
        return blocked
    details: dict[str, str] = {}
    for chain in chains:
        for side in ("N", "C"):
            end = expected_end(chain.peptide, side, table, components)
            details[f"chaîne {chain.label} : extrémité {side}"] = end.describe()
    return _pending(
        TERMINI,
        f"{2 * len(chains)} extrémités décrites par leurs atomes lourds et leurs liaisons",
        details,
        reason,
    )


def expected_net_charge(
    chains: Sequence[ScriptChain],
    ph: float,
    goal: SimulationGoal,
    table: CcdTable,
    components: StructureComponents,
    reason: str = NOT_EXECUTED,
) -> CheckResult:
    """`script.net_charge` : charge du module 2 au pH de la configuration, détaillée.

    Chaque chaîne doit porter un résultat de protonation calculé au pH de la configuration ;
    un pH différent est un `FAIL` « incohérent », une protonation absente un `FAIL` « non
    exécuté ». Complexe : par chaîne, puis au total (le nombre de chaînes est vérifié contre
    l'objectif par `script_expectations`).
    """
    blocked = _blocking(NET_CHARGE, chains, table, components, reason)
    if blocked is not None:
        return blocked
    control = _control(NET_CHARGE)
    problems: list[str] = []
    for chain in chains:
        result = chain.protonation
        if result is None:
            problems.append(f"{chain.label} : protonation du module 2 non exécutée")
        elif result.ph != ph:
            problems.append(
                f"{chain.label} : protonation calculée à pH {result.ph}, configuration à pH {ph}"
            )
        elif _identity(result.peptide) != _identity(chain.peptide):
            problems.append(f"{chain.label} : protonation d'un autre peptide")
    if problems:
        return CheckResult(
            NET_CHARGE,
            Status.FAIL,
            f"niveau {int(control.level)} — {control.label} : face attendue incohérente : "
            + " ; ".join(problems),
            checklist_item=control.checklist_item,
            details={
                EXPECTED_FACE_DETAIL: control.expected_face,
                CAUSES_DETAIL: " ; ".join(problems),
                PRODUCED_DETAIL: reason,
            },
        )
    details = {"pH": str(ph), "objectif": SIMULATION_GOAL_LABELS[goal]}
    total = 0
    for chain, result in _protonated(chains):
        total += result.net_charge
        details[f"chaîne {chain.label} : charge"] = f"{result.net_charge:+d}"
        details[f"chaîne {chain.label} : détail"] = (
            " ; ".join(a.describe() for a in result.assignments) or "aucun groupe ionisable"
        )
        details[f"chaîne {chain.label} : somme"] = (
            " ".join(f"{a.charge:+d}" for a in result.assignments) + f" = {result.net_charge:+d}"
        )
    details["charge_totale"] = f"{total:+d}"
    computed = (
        "charge totale " + f"{total:+d}"
        if goal is SimulationGoal.FREE_PEPTIDE
        else " ; ".join(f"{c.label} {details[f'chaîne {c.label} : charge']}" for c in chains)
        + f" ; total {total:+d}"
    )
    return _pending(NET_CHARGE, computed, details, reason)


def _identity(peptide: Peptide) -> tuple[object, ...]:
    """Codes, extrémités, liaisons (ponts disulfure) et modifications : un état imposé change
    le `Peptide`, pas son identité ; un pont absent change la charge attendue (thiol)."""
    return (
        tuple(r.code for r in peptide.residues),
        peptide.n_terminus.key,
        peptide.c_terminus.key,
        peptide.links,
        peptide.modifications,
    )


def _protonated(chains: Sequence[ScriptChain]) -> list[tuple[ScriptChain, ProtonationResult]]:
    return [(chain, chain.protonation) for chain in chains if chain.protonation is not None]


def expected_missing_parameters(reason: str = NOT_EXECUTED) -> CheckResult:
    """`script.missing_parameters` : face attendue « aucun paramètre manquant », sans calcul."""
    return _pending(MISSING_PARAMETERS, NO_MISSING_PARAMETER, {}, reason)


def script_expectations(
    chains: Sequence[ScriptChain],
    config: PrepConfig,
    table: CcdTable | None = None,
    components: StructureComponents | None = None,
    reason: str = NOT_EXECUTED,
) -> list[CheckResult]:
    """Les quatre résultats de fin de script, face attendue calculée, dans l'ordre du
    catalogue. Le pH et l'objectif sont **lus** dans `config`, jamais déduits : absents, une
    `ConfigurationError`. Chaque résultat est un `FAIL` « non exécuté » (`reason`) qui porte
    la face attendue calculée ; `pipeline.topology_checks` le juge sur le `.psf` relu."""
    if config.ph is None:
        raise ConfigurationError(
            "pH absent de la configuration (`ph`) : la charge attendue en dépend, sans valeur "
            "par défaut"
        )
    if config.goal is None:
        raise ConfigurationError(
            "objectif absent de la configuration (`goal`) : la charge attendue d'un complexe se "
            "rapporte par chaîne puis au total, sans objectif deviné"
        )
    if not chains:
        raise ConfigurationError("aucune chaîne : la face attendue n'a rien à décrire")
    labels = [chain.label for chain in chains]
    if len(set(labels)) != len(labels):
        raise ConfigurationError(f"étiquettes de chaîne en double : {', '.join(labels)}")
    expected = "une chaîne" if config.goal is SimulationGoal.FREE_PEPTIDE else "au moins deux"
    if (config.goal is SimulationGoal.FREE_PEPTIDE) != (len(chains) == 1):
        raise ConfigurationError(
            f"objectif {SIMULATION_GOAL_LABELS[config.goal]} avec {len(chains)} chaîne(s) "
            f"({expected} attendue(s)) : la face attendue ne se calcule pas sur un système "
            "incohérent avec l'objectif"
        )
    table = table or load_ccd_components()
    components = components or load_structure_components()
    return [
        expected_net_charge(chains, config.ph, config.goal, table, components, reason),
        expected_atom_count(chains, table, components, reason),
        expected_missing_parameters(reason),
        expected_termini(chains, table, components, reason),
    ]
