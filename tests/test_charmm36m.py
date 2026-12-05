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
from dataclasses import replace
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest
import yaml

from contracts import assert_forcefield_contract
from pepforge.config import Engine
from pepforge.core.peptide import Link, LinkKind, Peptide, Residue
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
    peptide = parse_sequence("Ac-AA-NH2", notation="one_letter")
    with pytest.raises(ConfigurationError, match="ProtonationResult"):
        adapter.parametrize(peptide)  # type: ignore[arg-type]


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
    peptide = parse_sequence("Ac-A-NHMe", notation="one_letter")
    with pytest.raises(UnsupportedFeatureError, match="ACED"):
        adapter.parametrize(assign_protonation(peptide, 7.0))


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
