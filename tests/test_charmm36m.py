"""Adaptateur CHARMM36m (étape 6, M6.1) : données, table dérivée, correspondances, refus.

Décisions de Firas du 5 décembre 2026 : cadrage Q-M6-1 à 10 (21 h 29 UTC), arbitrage de M6.0
Q-M6.0-1 à 10 (21 h 54 UTC). Aucun nom CHARMM n'est écrit ici de mémoire : chaque valeur
attendue est celle relevée en M6.0 dans `top_all36_prot.rtf` (ligne citée).
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import shutil
from collections.abc import Callable
from dataclasses import replace
from decimal import Decimal
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest
import yaml

from contracts import assert_forcefield_contract
from pepforge.config import Engine
from pepforge.core.peptide import Link, LinkKind, Modification, Peptide, Residue, Terminus
from pepforge.core.protonation import ProtonationResult
from pepforge.exceptions import (
    ChemistryError,
    ConfigurationError,
    MissingParameterError,
    ReferenceDataError,
    UnsupportedFeatureError,
)
from pepforge.forcefields import Charmm36mAdapter, ParameterSet
from pepforge.forcefields import charmm36m as module
from pepforge.io import parse_sequence
from pepforge.residues.protonation import assign_protonation

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "pepforge" / "forcefields" / "data"
TOPPAR = DATA / "charmm36m"
FILES = ["top_all36_prot.rtf", "par_all36m_prot.prm", "toppar_water_ions.str"]


def _script() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "charmm_toppar", ROOT / "validation" / "charmm_toppar.py"
    )
    assert spec is not None and spec.loader is not None
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    return script


@pytest.fixture(scope="module")
def adapter() -> Charmm36mAdapter:
    return Charmm36mAdapter()


def _params(adapter: Charmm36mAdapter, text: str, ph: float = 7.0, **states: str) -> ParameterSet:
    peptide = parse_sequence(text, notation="one_letter")
    for site, state in states.items():
        peptide = peptide.with_protonation(int(site.lstrip("p")), state)
    return adapter.parametrize(assign_protonation(peptide, ph))


def _charge(adapter: Charmm36mAdapter, entry: str, atom: str | None) -> str | None:
    spec = adapter.table.entries.get(entry, {}).get("atoms", {}).get(atom)
    return None if spec is None else str(spec["charge"])


def _error(call: Callable[[], object]) -> Exception:
    """Exception levée par `call` ; échec par une assertion si aucune ne l'est.

    Les tests de garde vérifient ensuite le type et le message par des assertions : une
    exception d'un autre type (KeyError, AttributeError…) fait échouer une assertion au
    lieu d'interrompre le test. C'est ce qui tue A09 par une assertion (décision de Firas
    du 6 décembre 2026) : sans la garde de type, `parametrize(peptide)` lève une
    `AttributeError`, que `pytest.raises(ConfigurationError)` laisserait passer.
    """
    try:
        call()
    except Exception as error:
        return error
    raise AssertionError("aucune exception levée")


def _declarations() -> dict[str, Any]:
    data = yaml.safe_load((DATA / "charmm36m.yaml").read_text(encoding="utf-8"))
    assert isinstance(data, dict)
    return data


# --------------------------------------------------------------------- données versionnées


def test_the_three_toppar_files_are_versioned_with_their_sha256() -> None:
    sums: dict[str, str] = {}
    for line in (TOPPAR / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split()
        sums[name] = digest
    assert sorted(sums) == sorted(FILES)
    decl = yaml.safe_load((DATA / "charmm36m.yaml").read_text(encoding="utf-8"))
    declared = {Path(f["path"]).name: f["sha256"] for f in decl["toppar"]["files"].values()}
    for name in FILES:
        digest = hashlib.sha256((TOPPAR / name).read_bytes()).hexdigest()
        assert digest == sums[name] == declared[name]
    assert decl["toppar"]["archive"] == "toppar_c36_feb26.tgz"
    assert decl["toppar"]["archive_sha256"].startswith("7d4d21eb")
    assert decl["toppar"]["url"] is None, "URL non fournie : jamais inventée"


def test_toppar_files_are_never_converted() -> None:
    rules = (ROOT / ".gitattributes").read_text(encoding="utf-8").splitlines()
    assert "src/pepforge/forcefields/data/charmm36m/** -text" in rules


def test_derived_table_is_regenerated_identically() -> None:
    script = _script()
    current = (DATA / "charmm36m_names.yaml").read_text(encoding="utf-8")
    assert script.render(script.derive()) == current


def test_corrupted_toppar_file_is_refused_at_load(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "data"
    shutil.copytree(DATA, root)
    rtf = root / "charmm36m" / "top_all36_prot.rtf"
    rtf.write_bytes(rtf.read_bytes().replace(b"HD21 H       0.32", b"HD21 H       0.30"))
    monkeypatch.setattr(module, "_data_path", lambda relative: root / relative)
    with pytest.raises(ReferenceDataError, match="SHA-256"):
        module.load_charmm36m.__wrapped__()


# --------------------------------------------------------------------- contrat


def test_contract(adapter: Charmm36mAdapter) -> None:
    peptides = ["Ac-RGDS-NH2", "H-KHCEY-OH", "Ac-PGY-NHMe", "H-PA-OH", "H-GW-NH2"]
    protonations: list[ProtonationResult] = []
    for text in peptides:
        peptide = parse_sequence(text, notation="one_letter")
        for position, residue in enumerate(peptide.residues, start=1):
            if residue.code == "HIS":
                peptide = peptide.with_protonation(position, "his_epsilon")
        protonations.extend(assign_protonation(peptide, ph) for ph in (2.0, 7.0))
    assert_forcefield_contract(adapter, protonations)
    assert adapter.supported_engines == frozenset({Engine.NAMD})


def test_parametrize_requires_a_protonation_result(adapter: Charmm36mAdapter) -> None:
    """A09 : un `Peptide` à la place du `ProtonationResult` est arrêté par la garde nommée."""
    peptide = parse_sequence("Ac-AA-NH2", notation="one_letter")
    error = _error(lambda: adapter.parametrize(peptide))  # type: ignore[arg-type]
    assert isinstance(error, ConfigurationError), repr(error)
    assert str(error) == (
        "parametrize attend le ProtonationResult du module 2 (Q-M6-4), reçu Peptide"
    )


def test_protonation_is_read_not_ignored(adapter: Charmm36mAdapter) -> None:
    """Q-M6-4 : un même peptide, deux pH, deux topologies (ASPP, CTER/PCTE, NTER/NNEU)."""
    acid = _params(adapter, "H-RGDS-OH", ph=2.0)
    base = _params(adapter, "H-RGDS-OH", ph=7.0)
    assert [(p.name, p.positions) for p in acid.patches] == [
        ("NTER", (1,)),
        ("ASPP", (3,)),
        ("PCTE", (4,)),
    ]
    assert [(p.name, p.positions) for p in base.patches] == [("NTER", (1,)), ("CTER", (4,))]
    assert (acid.net_charge, base.net_charge) == (2.0, 0.0)
    assert acid.atom_names.get("4", {}).get("HXT") == "HT2" and "HXT" not in base.atom_names.get(
        "4", {}
    )
    high = _params(adapter, "H-KA-OH", ph=11.0)
    assert [p.name for p in high.patches] == ["LSN", "NNEU", "CTER"]
    assert "HZ3" not in high.atom_names.get("1", {})


def test_his_tautomers_follow_the_imposed_state(adapter: Charmm36mAdapter) -> None:
    for state, resi in (
        ("his_delta", "HSD"),
        ("his_epsilon", "HSE"),
        ("his_protonated", "HSP"),
    ):
        params = _params(adapter, "Ac-AHA-NH2", p2=state)
        assert params.residue_names[1] == resi
    hsd = _params(adapter, "Ac-AHA-NH2", p2="his_delta").atom_names.get("2", {})
    hse = _params(adapter, "Ac-AHA-NH2", p2="his_epsilon").atom_names.get("2", {})
    assert "HD1" in hsd and "HE2" not in hsd
    assert "HE2" in hse and "HD1" not in hse


def test_cys_deprotonated_is_cym(adapter: Charmm36mAdapter) -> None:
    params = _params(adapter, "Ac-ACA-NH2", p2="cys_deprotonated")
    assert params.residue_names == ["ALA", "CYM", "ALA"]
    assert "HG" not in params.atom_names.get("2", {})
    assert _params(adapter, "Ac-ACA-NH2").atom_names.get("2", {}).get("HG") == "HG1"


# --------------------------------------------------------------------- géométrie (Q-M6.0-1, 3)


def test_asn_amide_hydrogens_follow_geometry_and_keep_their_charges(
    adapter: Charmm36mAdapter,
) -> None:
    """Q-M6.0-1 : CCD HD22 (cis à OD1) → CHARMM HD21 (0,32, ligne 215), et l'inverse."""
    names = _params(adapter, "Ac-ANA-NH2").atom_names.get("2", {})
    assert names.get("HD22") == "HD21" and names.get("HD21") == "HD22"
    assert _charge(adapter, "ASN", names.get("HD22")) == "0.32"
    assert _charge(adapter, "ASN", names.get("HD21")) == "0.30"


def test_gln_keeps_he21(adapter: Charmm36mAdapter) -> None:
    """Q-M6.0-1 : Gln HE21 est cis à OE1 des deux côtés (ligne 328)."""
    names = _params(adapter, "Ac-AQA-NH2").atom_names.get("2", {})
    assert names.get("HE21") == "HE21" and names.get("HE22") == "HE22"
    assert _charge(adapter, "GLN", "HE21") == "0.32"
    assert _charge(adapter, "GLN", "HE22") == "0.30"


def test_amide_cap_hydrogens_follow_geometry_and_keep_their_charges(
    adapter: Charmm36mAdapter,
) -> None:
    """Q-M6.0-3 : HN2 (syn à O) → HT1 « cis to O » (ligne 1540), 0,32 ; HN1 → HT2, 0,30."""
    cap = _params(adapter, "Ac-AA-NH2").atom_names.get("C", {})
    assert cap == {"N": "NT", "HN2": "HT1", "HN1": "HT2"}
    assert _charge(adapter, "CT2", cap.get("HN2")) == "0.32"
    assert _charge(adapter, "CT2", cap.get("HN1")) == "0.30"


@pytest.mark.parametrize("entry", ["ASN", "GLN", "CT2"])
def test_swapped_geometric_declaration_stops_the_derivation(entry: str) -> None:
    script = _script()
    decl = yaml.safe_load((DATA / "charmm36m.yaml").read_text(encoding="utf-8"))
    for row in decl["geometric_decisions"]:
        if row["entry"] == entry:
            swapped = copy.deepcopy(row)
            swapped["charmm"]["cis"], swapped["charmm"]["trans"] = (
                row["charmm"]["trans"],
                row["charmm"]["cis"],
            )
            entries, _, lines, _ = script.read_toppar(decl)
            with pytest.raises(script.TopparError, match=r"contredit|ligne \d+ dit"):
                script.check_geometric(swapped, entries, lines, script.PepForgeSide())
            swapped = copy.deepcopy(row)
            pf = swapped["pepforge"]
            pf["cis"], pf["trans"] = pf["trans"], pf["cis"]
            with pytest.raises(script.TopparError, match=r"CCD|amide_cap"):
                script.check_geometric(swapped, entries, lines, script.PepForgeSide())


def test_unequal_charges_without_geometric_decision_stop_the_derivation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    script = _script()
    original = yaml.safe_load((DATA / "charmm36m.yaml").read_text(encoding="utf-8"))
    without = copy.deepcopy(original)
    without["geometric_decisions"] = [
        g for g in without["geometric_decisions"] if g["entry"] != "ASN"
    ]
    real_load = script.yaml.safe_load

    def load(text: str) -> Any:
        data = real_load(text)
        return without if isinstance(data, dict) and "geometric_decisions" in data else data

    monkeypatch.setattr(script.yaml, "safe_load", load)
    with pytest.raises(script.TopparError, match=r"ASN.*sans décision géométrique"):
        script.derive()


# --------------------------------------------------------------------- extrémités par les atomes


def test_amide_and_n_methylamide_are_distinct_patches_by_their_atoms(
    adapter: Charmm36mAdapter,
) -> None:
    """Critère reformulé : CT2 et CT3 se distinguent par leurs atomes lourds, pas leur nom."""
    amide = _params(adapter, "Ac-AA-NH2")
    methyl = _params(adapter, "Ac-AA-NHMe")
    ct2, ct3 = amide.patches[-1].name, methyl.patches[-1].name
    assert ct2 != ct3
    heavy = {
        name: {a for a, s in adapter.table.entries[name]["atoms"].items() if s["type"][0] != "H"}
        for name in (ct2, ct3)
    }
    assert heavy[ct3] - heavy[ct2] == {"CAT"}
    assert set(amide.atom_names.get("C", {})) == {"N", "HN1", "HN2"}
    assert methyl.atom_names.get("C", {}).get("C") == "CAT"


def test_patches_are_always_named(adapter: Charmm36mAdapter) -> None:
    """Q-M6.0-8 : une extrémité N et une extrémité C, chacune avec son patch explicite."""
    for text in ("H-AG-OH", "Ac-GA-NH2", "H-GP-NHMe", "Ac-PA-OH"):
        params = _params(adapter, text)
        names = [p.name for p in params.patches]
        assert len(names) == 2
        assert params.patches[0].positions == (1,)
        assert params.patches[1].positions == (len(params.residue_names),)
    assert [p.name for p in _params(adapter, "H-GA-OH").patches] == ["GLYP", "CTER"]
    assert [p.name for p in _params(adapter, "Ac-PA-OH").patches] == ["ACP", "CTER"]


def test_every_declared_residue_and_terminus_parametrizes(adapter: Charmm36mAdapter) -> None:
    """Chaque ligne de la table, sur un dipeptide, rend la charge du module 2."""
    count = 0
    for row in adapter.table.residues:
        if row.missing is not None:
            continue
        for terminal in adapter.table.n_terminus:
            if terminal.missing is not None or row.code not in terminal.residues:
                continue
            peptide = _dipeptide(row.code, row.state, terminal.terminus, terminal.state)
            params = adapter.parametrize(assign_protonation(peptide, 7.0))
            assert params.residue_names[0] == row.resi
            assert terminal.patch in [p.name for p in params.patches]
            count += 1
    assert count > 40


def _dipeptide(code: str, state: str | None, terminus: str, tstate: str | None) -> Peptide:
    n = {"free_amine": "H", "acetyl": "Ac"}[terminus]
    peptide = parse_sequence(f"{n}-AA-OH", notation="one_letter")
    peptide = peptide.mutate(1, Residue(code))
    if state is not None:
        peptide = peptide.with_protonation(1, state)
    if tstate is not None:
        peptide = peptide.with_n_terminus_protonation(tstate)
    return peptide


def test_every_declared_residue_and_c_terminus_parametrizes(adapter: Charmm36mAdapter) -> None:
    """Constat n° 7 de la revue high : boucle symétrique sur les extrémités C (CTER, PCTE,
    CT2, CT3), sur chaque résidu et chaque état de la table, en dernière position."""
    count = 0
    seen: set[str] = set()
    for row in adapter.table.residues:
        if row.missing is not None:
            continue
        for terminal in adapter.table.c_terminus:
            if terminal.missing is not None or row.code not in terminal.residues:
                continue
            c = {"free_acid": "OH", "amide": "NH2", "n_methylamide": "NHMe"}[terminal.terminus]
            peptide = parse_sequence(f"Ac-AA-{c}", notation="one_letter").mutate(
                2, Residue(row.code)
            )
            if row.state is not None:
                peptide = peptide.with_protonation(2, row.state)
            if terminal.state is not None:
                peptide = peptide.with_c_terminus_protonation(terminal.state)
            result = assign_protonation(peptide, 7.0)
            params = adapter.parametrize(result)
            assert params.residue_names[1] == row.resi, (row.code, row.state)
            state_patches = [p for p in params.patches if p.name in row.patches]
            assert [(p.name, p.positions, p.reason) for p in state_patches] == [
                (name, (2,), row.state or row.code) for name in row.patches
            ], (row.code, row.state)
            assert params.patches[-1] == replace(
                params.patches[-1], name=terminal.patch, positions=(2,)
            ), (row.code, row.state, terminal.terminus, terminal.state)
            assert params.net_charge == result.net_charge
            seen.add(terminal.patch)
            count += 1
    assert seen == {"CTER", "PCTE", "CT2", "CT3"}
    assert count > 100


# --------------------------------------------------------------------- cases vides et refus


@pytest.mark.parametrize(
    ("text", "ph", "states", "expected"),
    [
        ("H-PA-OH", 10.0, {}, "Pro N-terminale neutre"),
        ("Ac-AYA-NH2", 12.0, {}, "Tyr déprotonée"),
        ("Ac-ARA-NH2", 14.0, {}, "Arg neutre"),
    ],
)
def test_empty_cases_raise_a_named_missing_parameter_error(
    adapter: Charmm36mAdapter, text: str, ph: float, states: dict[str, str], expected: str
) -> None:
    peptide = parse_sequence(text, notation="one_letter")
    with pytest.raises(MissingParameterError, match=expected) as error:
        adapter.parametrize(assign_protonation(peptide, ph))
    assert "top_all36_prot.rtf" in str(error.value)
    assert "toppar_c36_feb26" in str(error.value)


def test_arg0_stream_is_named_as_a_future_lead_not_loaded(adapter: Charmm36mAdapter) -> None:
    peptide = parse_sequence("Ac-ARA-NH2", notation="one_letter")
    with pytest.raises(MissingParameterError, match=r"toppar_all36_prot_arg0\.str"):
        adapter.parametrize(assign_protonation(peptide, 14.0))
    assert not any("arg0" in str(p) for p in adapter.table.files.values())


def test_all_missing_items_are_named_at_once(adapter: Charmm36mAdapter) -> None:
    peptide = parse_sequence("H-PYRA-OH", notation="one_letter")
    result = assign_protonation(peptide, 14.0)
    missing = adapter.missing(result)
    assert len(missing) == 3
    with pytest.raises(MissingParameterError) as error:
        adapter.parametrize(result)
    for item in missing:
        assert item in str(error.value)


def test_residue_outside_the_toppar_is_a_missing_parameter(adapter: Charmm36mAdapter) -> None:
    result = assign_protonation(parse_sequence("Ac-AAA-NH2", notation="one_letter"), 7.0)
    peptide = result.peptide.mutate(2, Residue("HYP", standard=False))
    with pytest.raises(MissingParameterError, match=r"HYP 2.*Q-M6-3"):
        adapter.parametrize(replace(result, peptide=peptide))


def test_disulfide_is_refused_by_name(adapter: Charmm36mAdapter) -> None:
    peptide = parse_sequence("Ac-CGC-NH2", notation="one_letter").with_link(
        Link(LinkKind.DISULFIDE, 1, 3)
    )
    with pytest.raises(UnsupportedFeatureError, match="DISU"):
        adapter.parametrize(assign_protonation(peptide, 7.0))


def test_single_residue_is_refused(adapter: Charmm36mAdapter) -> None:
    """Accepté par Firas (6/12) : ACE et ACP portent « do NOT use to create dipeptides »."""
    peptide = parse_sequence("Ac-A-NHMe", notation="one_letter")
    error = _error(lambda: adapter.parametrize(assign_protonation(peptide, 7.0)))
    assert isinstance(error, UnsupportedFeatureError), repr(error)
    assert "peptide d'un seul résidu refusé" in str(error)
    assert "do NOT use to create dipeptides, see ACED" in str(error)


def test_wrong_net_charge_is_a_chemistry_error(adapter: Charmm36mAdapter) -> None:
    result = assign_protonation(parse_sequence("Ac-RGDS-NH2", notation="one_letter"), 7.0)
    with pytest.raises(ChemistryError, match=r"charge nette 0\.00 .*\+1 attendue"):
        adapter.parametrize(replace(result, net_charge=1))


def test_inconsistent_protonation_result_is_refused(adapter: Charmm36mAdapter) -> None:
    result = assign_protonation(parse_sequence("Ac-RGDS-NH2", notation="one_letter"), 7.0)
    peptide = result.peptide.with_protonation(3, "asp_protonated")
    with pytest.raises(ChemistryError, match="site 3"):
        adapter.parametrize(replace(result, peptide=peptide))


def test_result_with_unknown_state_names_the_state(adapter: Charmm36mAdapter) -> None:
    result = assign_protonation(parse_sequence("Ac-RGDS-NH2", notation="one_letter"), 7.0)
    assignments = tuple(
        replace(a, state="asp_unknown") if a.site == "3" else a for a in result.assignments
    )
    peptide = result.peptide.with_protonation(3, "asp_unknown")
    bad = ProtonationResult(
        peptide=peptide,
        ph=result.ph,
        assignments=assignments,
        net_charge=result.net_charge,
        theoretical_net_charge=result.theoretical_net_charge,
        near_pka_window=result.near_pka_window,
        data_source=result.data_source,
    )
    with pytest.raises(MissingParameterError, match="'asp_unknown'"):
        adapter.parametrize(bad)


# --------------------------------------------------------------------- eau


def test_only_charmm_modified_tip3p_is_inscribed(adapter: Charmm36mAdapter) -> None:
    assert adapter.compatible_water_models == frozenset({"charmm_modified_tip3p"})
    water = adapter.water_model("charmm_modified_tip3p")
    assert (water.resi, water.line) == ("TIP3", 69)
    assert {"jorgensen1983", "huang2017"} <= set(water.sources)
    for key in ("tip3p", "TP3M", "tip4p"):
        with pytest.raises(ConfigurationError, match="pas inscrites"):
            adapter.water_model(key)


def test_tip3p_values_are_those_read_in_the_stream(adapter: Charmm36mAdapter) -> None:
    """Jorgensen 1983 (tableau I) et Huang 2017 (manuscrit p. 7), recoupés avec le stream."""
    table = yaml.safe_load((DATA / "charmm36m_names.yaml").read_text(encoding="utf-8"))
    (water,) = table["water"]
    assert {a["charge"] for a in water["atoms"].values()} == {"-0.834", "0.417"}
    assert water["lennard_jones"]["HT"] == {"values": ["0.0", "-0.046", "0.2245"], "line": 292}


# ------------------------------------------------------------- charge par la topologie (A40)


@pytest.fixture(scope="module")
def rtf_entries() -> dict[str, Any]:
    """RESI et PRES relus dans le `.rtf` versionné lui-même, pas dans la table dérivée."""
    entries, _, _, _ = _script().read_toppar(_declarations())
    assert isinstance(entries, dict)
    return entries


def _topology_charge(rtf_entries: dict[str, Any], params: ParameterSet) -> Decimal:
    """Somme des charges des atomes de la topologie, recalculée ici sans le module 2 et
    sans la table dérivée : RESI de chaque position, puis ses patches dans l'ordre,
    suppressions comprises, charges lues dans le `.rtf`."""
    assert all(len(p.positions) == 1 for p in params.patches), "patch sur plusieurs positions"
    total = Decimal(0)
    for position, resi in enumerate(params.residue_names, start=1):
        atoms: dict[str, Decimal] = {}
        names = [resi, *(p.name for p in params.patches if p.positions == (position,))]
        for name in names:
            entry = rtf_entries[name]
            for deleted in entry["deletes"]:
                atoms.pop(deleted, None)
            for atom, spec in entry["atoms"].items():
                atoms[atom] = Decimal(spec["charge"])
        total += sum(atoms.values(), Decimal(0))
    return total


@pytest.mark.parametrize(
    ("text", "ph"),
    [
        ("Ac-RGDS-NH2", 7.0),
        ("H-RGDS-OH", 2.0),
        ("H-KCEY-OH", 7.0),
        ("H-KA-OH", 11.0),
        ("Ac-PGY-NHMe", 7.0),
        ("H-GW-NH2", 2.0),
    ],
)
def test_net_charge_is_the_sum_of_topology_charges(
    adapter: Charmm36mAdapter, rtf_entries: dict[str, Any], text: str, ph: float
) -> None:
    """A40 : `net_charge` est la somme des charges des atomes de la topologie, recalculée
    depuis le `.rtf` sans passer par le module 2. Ce test ne tue pas A40 : l'équivalence est
    acceptée par Firas (la garde de charge, A39, rend la copie de la charge du module 2 sans
    effet) ; il vérifie la valeur rendue indépendamment de cette garde."""
    params = _params(adapter, text, ph=ph)
    assert params.net_charge == float(_topology_charge(rtf_entries, params))


# --------------------------------------------------------------------- gardes du chargement


def _load_altered(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, alter: Callable[[Path], None]
) -> Exception:
    root = tmp_path / "data"
    shutil.copytree(DATA, root)
    alter(root)
    monkeypatch.setattr(module, "_data_path", lambda relative: root / relative)
    return _error(module.load_charmm36m.__wrapped__)


def _edit_names_table(root: Path, change: Callable[[dict[str, Any]], None]) -> None:
    path = root / "charmm36m_names.yaml"
    table = yaml.safe_load(path.read_text(encoding="utf-8"))
    change(table)
    path.write_text(yaml.safe_dump(table, allow_unicode=True), encoding="utf-8")


def test_names_table_with_another_fingerprint_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A02 : empreinte de la table dérivée différente du fichier du toppar."""

    def change(table: dict[str, Any]) -> None:
        table["files"]["topology"] = "0" * 64

    error = _load_altered(tmp_path, monkeypatch, lambda root: _edit_names_table(root, change))
    assert isinstance(error, ReferenceDataError), repr(error)
    assert "empreinte de charmm36m/top_all36_prot.rtf différente du fichier" in str(error)


def test_names_table_with_another_version_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A03 : version de la table dérivée différente de la version déclarée."""

    def change(table: dict[str, Any]) -> None:
        table["toppar"] = "toppar_c36_jul22"

    error = _load_altered(tmp_path, monkeypatch, lambda root: _edit_names_table(root, change))
    assert isinstance(error, ReferenceDataError), repr(error)
    assert "version 'toppar_c36_jul22' différente" in str(error)


def test_names_table_with_other_water_models_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A04 : modèles d'eau de la table dérivée différents des déclarations."""

    def change(table: dict[str, Any]) -> None:
        table["water"] = []

    error = _load_altered(tmp_path, monkeypatch, lambda root: _edit_names_table(root, change))
    assert isinstance(error, ReferenceDataError), repr(error)
    assert "modèles d'eau différents des déclarations" in str(error)


def test_missing_names_table_is_a_named_reference_data_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A47 : fichier de données absent → `ReferenceDataError` « illisible »."""
    error = _load_altered(
        tmp_path, monkeypatch, lambda root: (root / "charmm36m_names.yaml").unlink()
    )
    assert isinstance(error, ReferenceDataError), repr(error)
    assert str(error).startswith("charmm36m_names.yaml illisible : FileNotFoundError")


@pytest.mark.parametrize(
    "raw",
    [
        {"code": "ALA", "state": None, "resi": "ALA", "missing": "case vide"},
        {"code": "ALA", "state": None},
    ],
)
def test_row_needs_exactly_one_of_resi_and_missing(raw: dict[str, Any]) -> None:
    """A05 : une ligne porte `resi` ou `missing`, jamais les deux, jamais aucun."""
    error = _error(lambda: module._residue_row(raw))
    assert isinstance(error, ReferenceDataError), repr(error)
    assert "`resi` et `missing` s'excluent" in str(error)


def test_atoms_differing_from_the_names_table_are_refused(adapter: Charmm36mAdapter) -> None:
    """A38 : correspondance des noms amputée d'un atome → contrôle de cohérence des atomes."""
    rows = []
    for row in adapter.table.residues:
        if row.code == "ALA":
            names = {k: v for k, v in row.names.items() if k != "HB3"}
            row = replace(row, names=names)
        rows.append(row)
    altered = Charmm36mAdapter(table=replace(adapter.table, residues=tuple(rows)))
    result = assign_protonation(parse_sequence("Ac-GAG-NH2", notation="one_letter"), 7.0)
    error = _error(lambda: altered.parametrize(result))
    assert isinstance(error, ReferenceDataError), repr(error)
    assert "atomes du résidu ALA 2 (ALA) différents de la correspondance des noms" in str(error)


# --------------------------------------------------------------------- gardes de l'adaptateur


def _rgds() -> ProtonationResult:
    return assign_protonation(parse_sequence("Ac-RGDS-NH2", notation="one_letter"), 7.0)


def test_site_assigned_twice_is_refused(adapter: Charmm36mAdapter) -> None:
    """A10 : `ProtonationResult` forgé, un site affecté deux fois."""
    result = _rgds()
    forged = replace(result, assignments=(*result.assignments, result.assignments[0]))
    error = _error(lambda: adapter.parametrize(forged))
    assert isinstance(error, ChemistryError), repr(error)
    site = result.assignments[0].site
    assert str(error) == f"ProtonationResult : site {site} affecté deux fois"


def test_site_outside_the_peptide_is_refused(adapter: Charmm36mAdapter) -> None:
    """A12 : `ProtonationResult` forgé, un site hors du peptide."""
    result = _rgds()
    extra = replace(result.assignments[0], site="9")
    forged = replace(result, assignments=(*result.assignments, extra))
    error = _error(lambda: adapter.parametrize(forged))
    assert isinstance(error, ChemistryError), repr(error)
    assert str(error) == "ProtonationResult : site 9 hors du peptide"


def test_missing_c_terminus_names_the_last_residue(adapter: Charmm36mAdapter) -> None:
    """A23 : l'extrémité C se cherche avec le code du dernier résidu (SER), pas du premier."""
    result = _rgds()
    forged_state = replace(result.assignments[0], site="C", state="cterm_unknown")
    forged = replace(
        result,
        peptide=result.peptide.with_c_terminus_protonation("cterm_unknown"),
        assignments=(*result.assignments, forged_state),
    )
    error = _error(lambda: adapter.parametrize(forged))
    assert isinstance(error, MissingParameterError), repr(error)
    assert "extrémité C amide (cterm_unknown) sur SER : aucun patch" in str(error)


def test_modification_is_refused_by_name(adapter: Charmm36mAdapter) -> None:
    """A30 : une modification déclarée est refusée, jamais ignorée."""
    result = assign_protonation(parse_sequence("Ac-ASA-NH2", notation="one_letter"), 7.0)
    peptide = result.peptide.with_modification(Modification("phosphorylation", 2))
    error = _error(lambda: adapter.parametrize(replace(result, peptide=peptide)))
    assert isinstance(error, UnsupportedFeatureError), repr(error)
    assert str(error) == "CHARMM36m : modifications refusées (Q-M6-3) : phosphorylation 2"


def test_non_chemical_terminus_is_refused_by_name(adapter: Charmm36mAdapter) -> None:
    """A31 : une extrémité non chimique (`unobserved`) est refusée par son nom."""
    result = assign_protonation(parse_sequence("Ac-AA-NH2", notation="one_letter"), 7.0)
    peptide = result.peptide.with_c_terminus(
        Terminus("unobserved", "extrémité non observée", chemical=False)
    )
    error = _error(lambda: adapter.parametrize(replace(result, peptide=peptide)))
    assert isinstance(error, UnsupportedFeatureError), repr(error)
    assert str(error) == "CHARMM36m : extrémité C non chimique (unobserved) refusée"


def test_state_patch_reason_is_the_state(adapter: Charmm36mAdapter) -> None:
    """A44 : la raison d'un patch d'état est l'état du module 2, pas le code du résidu."""
    params = _params(adapter, "H-RGDS-OH", ph=2.0)
    reasons = {p.name: p.reason for p in params.patches}
    assert reasons.get("ASPP") == "asp_protonated"
    assert reasons.get("PCTE") == "cterm_protonated"


def test_each_toppar_file_cites_its_own_references(adapter: Charmm36mAdapter) -> None:
    """A46 (revue high n° 3) : la citation de chaque fichier est celle qu'il porte."""
    params = _params(adapter, "Ac-AA-NH2")
    citations = {source.name: source.citation for source in params.parameter_files}
    assert set(citations) == set(FILES)
    assert "Best" in citations["top_all36_prot.rtf"]
    assert "Huang" not in citations["top_all36_prot.rtf"]
    assert "Huang" in citations["par_all36m_prot.prm"]
    assert "Jorgensen" in citations["toppar_water_ions.str"]
    assert "Huang" not in citations["toppar_water_ions.str"]


# --------------------------------------------------------------------- gardes du script


GEOMETRIC = ["ASN", "GLN", "CT2"]


def _geometric(entry: str) -> dict[str, Any]:
    (row,) = [g for g in _declarations()["geometric_decisions"] if g["entry"] == entry]
    assert isinstance(row, dict)
    return row


@pytest.mark.parametrize("entry", GEOMETRIC)
def test_ic_line_contradicting_a_correct_comment_stops_the_derivation(entry: str) -> None:
    """V01 : commentaire juste, IC tournée de 180° → la ligne IC seule arrête."""
    script = _script()
    decl = _geometric(entry)
    entries, _, lines, _ = script.read_toppar(_declarations())
    entries = copy.deepcopy(entries)
    ics = [ic for ic in entries[entry]["ic"] if ic["line"] == decl["charmm"]["ic_line"]]
    assert len(ics) == 1, "ligne IC déclarée introuvable"
    ics[0]["dihedral"] = ((ics[0]["dihedral"] + 360.0) % 360.0) - 180.0
    error = _error(lambda: script.check_geometric(decl, entries, lines, script.PepForgeSide()))
    assert isinstance(error, script.TopparError), repr(error)
    assert f"IC ligne {decl['charmm']['ic_line']} contredit" in str(error)


@pytest.mark.parametrize("entry", GEOMETRIC)
def test_comment_naming_the_other_hydrogen_stops_the_derivation(entry: str) -> None:
    """V04 : IC juste, commentaire qui nomme l'autre H → le commentaire seul arrête."""
    script = _script()
    decl = _geometric(entry)
    ch = decl["charmm"]
    entries, _, lines, _ = script.read_toppar(_declarations())
    lines = list(lines)
    line = ch["comment_line"] - 1
    assert ch["cis"] in lines[line]
    lines[line] = lines[line].replace(ch["cis"], ch["trans"])
    error = _error(lambda: script.check_geometric(decl, entries, lines, script.PepForgeSide()))
    assert isinstance(error, script.TopparError), repr(error)
    assert f"ligne {ch['comment_line']} dit [('{ch['trans']}'" in str(error)


def test_naming_convention_that_breaks_the_isomorphism_stops() -> None:
    """V07 : deux C=O équivalents, noms croisés côté CHARMM : l'ordre des noms ne donne pas
    un isomorphisme (graphes synthétiques)."""
    script = _script()
    pep = script.Graph()
    for name, element in (("CA", "C"), ("CB", "C"), ("OA", "O"), ("OB", "O")):
        pep.add(("res", name), element)
    pep.bond(("res", "CA"), ("res", "OA"))
    pep.bond(("res", "CB"), ("res", "OB"))
    charmm = script.Graph()
    for name, element in (("C1", "C"), ("C2", "C"), ("O1", "O"), ("O2", "O")):
        charmm.add(name, element)
    charmm.bond("C1", "O2")
    charmm.bond("C2", "O1")
    atoms = {n: {"type": n[0], "charge": "0.00"} for n in ("C1", "C2", "O1", "O2")}
    owner = dict.fromkeys(atoms, "SYN")
    error = _error(lambda: script.correspondence(pep, charmm, atoms, owner, {}, "synthétique"))
    assert isinstance(error, script.TopparError), repr(error)
    assert str(error) == "synthétique : la convention de nommage ne donne pas un isomorphisme"


def test_residue_charge_differing_from_module_2_stops_the_derivation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """V08 : charge formelle d'un état altérée → arrêt sur le résidu lui-même."""
    script = _script()
    real = script.PepForgeSide.charge_of

    def altered(self: Any, state: str | None, where: str) -> int:
        return 0 if state == "asp_deprotonated" else int(real(self, state, where))

    monkeypatch.setattr(script.PepForgeSide, "charge_of", altered)
    error = _error(script.derive)
    assert isinstance(error, script.TopparError), repr(error)
    assert str(error).startswith("ASP (asp_deprotonated) : charge -1.00 lue, 0 attendue")


def test_terminal_patch_mapping_differing_between_residues_stops(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """V09 : même patch terminal, correspondance différente pour un seul résidu (ALA)."""
    script = _script()
    real = script.PepForgeSide.with_terminus

    def renamed(self: Any, code: str, state: Any, terminus: str, tstate: Any) -> Any:
        graph = real(self, code, state, terminus, tstate)
        if code != "ALA":
            return graph

        def rename(node: Any) -> Any:
            return ("res", "HAX") if node == ("res", "HA") else node

        out = script.Graph()
        for node, element in graph.element.items():
            out.add(rename(node), element)
        for node, others in graph.adjacent.items():
            for other in others:
                out.bond(rename(node), rename(other))
        return out

    monkeypatch.setattr(script.PepForgeSide, "with_terminus", renamed)
    error = _error(script.derive)
    assert isinstance(error, script.TopparError), repr(error)
    assert "correspondance différente des autres résidus de la même ligne" in str(error)


def test_declared_sha256_differing_from_the_file_stops_the_script() -> None:
    """V10 : SHA-256 déclarée différente du fichier versionné."""
    script = _script()
    decl = _declarations()
    decl["toppar"]["files"]["topology"]["sha256"] = "0" * 64
    error = _error(lambda: script.read_toppar(decl))
    assert isinstance(error, script.TopparError), repr(error)
    assert "différent des déclarations ou de SHA256SUMS" in str(error)


def test_wrong_declared_line_stops_the_script() -> None:
    """V13 : ligne déclarée différente de celle du toppar."""
    script = _script()
    entries, _, _, _ = script.read_toppar(_declarations())
    line = entries["ALA"]["line"]
    error = _error(lambda: script._check_line(entries, "ALA", line + 1, "essai"))
    assert isinstance(error, script.TopparError), repr(error)
    assert str(error) == f"essai : ALA est ligne {line}, déclaré ligne {line + 1}"


def test_patches_touching_a_same_atom_stop_the_script() -> None:
    """V14 (revue high n° 4) : deux patches qui touchent un même atome."""
    script = _script()
    entries, _, _, _ = script.read_toppar(_declarations())
    error = _error(lambda: script.charmm_graph(entries, "ASP", ["ASPP", "ASPP"]))
    assert isinstance(error, script.TopparError), repr(error)
    assert "ASPP et ASPP touchent tous deux" in str(error)


def test_bond_to_an_unknown_atom_stops_the_script() -> None:
    """V15 (revue high n° 5) : liaison vers un atome qui n'existe pas."""
    script = _script()
    entries, _, _, _ = script.read_toppar(_declarations())
    entries = copy.deepcopy(entries)
    entries["ALA"]["bonds"].append(("CA", "ZZZ"))
    error = _error(lambda: script.charmm_graph(entries, "ALA", []))
    assert isinstance(error, script.TopparError), repr(error)
    assert "liaison CA–ZZZ vers ['ZZZ'], inconnu" in str(error)


def test_state_absent_from_ionizable_groups_stops_the_script() -> None:
    """V16 (revue high n° 1) : état absent de `ionizable_groups.yaml`."""
    script = _script()
    side = script.PepForgeSide()
    error = _error(lambda: side.charge_of("asp_inconnu", "essai"))
    assert isinstance(error, script.TopparError), repr(error)
    assert str(error) == "essai : état asp_inconnu absent de ionizable_groups.yaml"


def test_wrong_references_lines_stop_the_script() -> None:
    """V17 : lignes de références déclarées qui ne sont pas celles du fichier."""
    script = _script()
    decl = _declarations()
    decl["toppar"]["files"]["topology"]["references_lines"] = [1, 2]
    error = _error(lambda: script.read_toppar(decl))
    assert isinstance(error, script.TopparError), repr(error)
    assert "lignes 1-2 ne sont pas ses références" in str(error)


@pytest.mark.parametrize(
    ("tolerance", "expected"),
    [
        (2.0, "masse 12.011 du type C, élément non déterminé (candidats : C, N)"),
        (0.0001, "masse 15.9994 du type O, élément non déterminé (candidats : aucun)"),
    ],
)
def test_mass_classification_tolerance_names_the_undetermined_mass(
    tolerance: float, expected: str
) -> None:
    """V18 : la tolérance déclarée est appliquée telle quelle ; l'arrêt nomme la masse
    ambiguë (2 u : C et N) ou non classée (0,0001 u : O du .rtf à 15,9994).

    Pourquoi 2 u et non 1 u (proposition du 5/12, corrigée et acceptée par Firas le
    7 décembre 2026) : les masses du .rtf (H 1,008, C 12,011, N 14,007, O 15,9994,
    S 32,06) sont séparées d'au moins 1,996 u (C–N) ; à 1 u aucune n'est ambiguë et le
    test n'arrêterait rien. 2 u est la plus petite tolérance entière qui rend une masse
    ambiguë. La vérification à 0,0001 u tue le défaut qui multiplie la tolérance par 100.
    """
    script = _script()
    decl = _declarations()
    _, _, lines, _ = script.read_toppar(decl)
    classification = {**decl["element_from_mass"], "tolerance": tolerance}
    error = _error(lambda: script.element_of_types(lines, classification))
    assert isinstance(error, script.TopparError), repr(error)
    assert expected in str(error)
