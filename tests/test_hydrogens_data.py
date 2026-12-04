"""Données des hydrogènes (module 5, M5.1) : table dérivée du CCD et règles versionnées.

La table `ccd_hydrogens.yaml` n'est jamais écrite à la main : elle est régénérée ici depuis
les 25 CIF versionnés et recomparée octet par octet. Les règles de `hydrogens.yaml` sont
vérifiées à la lecture ; chaque refus est provoqué sur une copie modifiée.
"""

from __future__ import annotations

import copy
import dataclasses
import hashlib
import importlib.util
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest
import yaml

from pepforge.exceptions import ReferenceDataError
from pepforge.residues.hydrogens import (
    CAP_COMPONENTS,
    load_ccd_geometry,
    load_hydrogen_rules,
    parse_hydrogen_rules,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "pepforge" / "residues" / "data"
SCRIPT = ROOT / "validation" / "ccd_hydrogens.py"
CCD = load_ccd_geometry()


def _script() -> ModuleType:
    spec = importlib.util.spec_from_file_location("ccd_hydrogens_script", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _raw_rules() -> dict[str, Any]:
    data = yaml.safe_load((DATA / "hydrogens.yaml").read_text(encoding="utf-8"))
    assert isinstance(data, dict)
    return data


# --- Table dérivée du CCD -------------------------------------------------------------------


def test_the_ccd_table_is_regenerated_identically_from_the_versioned_cifs() -> None:
    script = _script()
    expected = script.render(script.derive())
    assert (DATA / "ccd_hydrogens.yaml").read_text(encoding="utf-8") == expected


def test_the_ccd_table_carries_the_sha256_of_each_versioned_cif() -> None:
    sums = {}
    for line in (DATA / "ccd" / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split()
        sums[name.lstrip("*").removesuffix(".cif")] = digest
    geometry = load_ccd_geometry()
    assert set(geometry.components) == set(sums)
    for comp_id, component in geometry.components.items():
        assert component.sha256 == sums[comp_id]
        cif = DATA / "ccd" / f"{comp_id}.cif"
        assert hashlib.sha256(cif.read_bytes()).hexdigest() == component.sha256


def test_the_script_check_mode_detects_a_modified_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    script = _script()
    altered = tmp_path / "ccd_hydrogens.yaml"
    altered.write_text(
        (DATA / "ccd_hydrogens.yaml").read_text(encoding="utf-8").replace("HA2", "HA9", 1),
        encoding="utf-8",
    )
    monkeypatch.setattr(script, "TABLE", altered)
    assert script.main([]) == 1


def test_the_ideal_side_chains_are_in_their_acid_form() -> None:
    """Le retrait par état suppose les formes acides du CCD (`hydrogens.yaml`, `states`)."""
    geometry = load_ccd_geometry()
    acid_hydrogens = {
        "LYS": {"HZ1", "HZ2", "HZ3"},
        "HIS": {"HD1", "HE2"},
        "ARG": {"HH11", "HH12", "HH21", "HH22", "HE"},
        "ASP": {"HD2"},
        "GLU": {"HE2"},
        "CYS": {"HG"},
        "TYR": {"HH"},
    }
    for comp_id, names in acid_hydrogens.items():
        component = geometry.components[comp_id]
        assert names <= set(component.hydrogens(leaving=False)), comp_id


def test_the_ace_aldehyde_hydrogen_is_not_flagged_leaving_in_the_ccd() -> None:
    """Motif de la règle `removed_in_chain` (Q-M5.0-6) : le CCD ne le marque pas partant."""
    ace = load_ccd_geometry().components["ACE"]
    assert "H" in ace.hydrogens(leaving=False)
    assert ace.parent("H") == "C"


# --- Règles versionnées ---------------------------------------------------------------------


def test_the_rules_declare_the_nuclear_convention_and_their_sources() -> None:
    rules = load_hydrogen_rules()
    assert rules.convention == "nuclear"
    assert "Q-M5.0-1" in rules.convention_source
    assert "lu le 4 décembre 2026" in rules.convention_source
    assert "StdResH.cpp" in rules.lengths_source
    assert "tableau I « x-H distances used in Reduce », colonne nuclear, p. 59" in (
        rules.lengths_source
    )
    assert "non lu" not in rules.lengths_source
    assert "10.1006/jmbi.1998.2401" in rules.nterm_ammonium_source


def test_the_nuclear_lengths_are_those_of_reduce() -> None:
    """Valeurs `dist_nuclear` de reduce relevées en M5.0 (SHA-256 c6b6eb75…)."""
    assert dict(load_hydrogen_rules().lengths) == {
        "carbon_aliphatic": 1.09,
        "carbon_aromatic": 1.08,
        "nitrogen": 1.02,
        "nitrogen_ammonium": 1.04,
        "oxygen": 0.98,
        "sulfur": 1.3,
    }


REDUCE_SHA256 = "c6b6eb752bcc2f5d10d97a1ff8dc933318ffbefe7877ac5f9fdfb0669b36326d"


WILLIAMS_TABLE_I = (
    "Williams et al. 2018 (Protein Science, DOI 10.1002/pro.3330), manuscrit accepté, tableau I "
    "« x-H distances used in Reduce », colonne nuclear, p. 59 (PDF SHA-256 "
    "79e2c2a69be8fb9461f117a46485bd0b195c0a5c4e6b44d80fab43156d3b1719) : "
)
WILLIAMS_ROWS = {
    "carbon_aliphatic": "tetra CH1/CH2/CH3 1,09 ; ",
    "carbon_aromatic": "planar CH 1,08 (exemple Phe Hd1) ; ",
    "nitrogen": "planar NH 1,02 (exemple peptide H) ; ",
    "nitrogen_ammonium": "tetra NH3 1,04 (exemple Lys Hz1,2,3) ; ",
    "oxygen": "tetra OH 0,98 (exemple Ser Hg) ; ",
    "sulfur": "tetra SH 1,30 (exemple Cys Hg) ; ",
}
"""Ligne du tableau I de Williams (manuscrit p. 59), exemple compris, pour chaque classe."""


def test_each_length_cites_williams_table_i_and_keeps_the_reduce_provenance() -> None:
    """Décision de Firas Q-M5.3-8 (M5.3) : source Williams 2018, tableau I, colonne noyau,
    lu ; la provenance du code de reduce est gardée (revue de la PR #27, point 2)."""
    rules = load_hydrogen_rules()
    assert set(rules.length_sources) == set(rules.lengths)
    for key, source in rules.length_sources.items():
        assert source.startswith(WILLIAMS_TABLE_I + WILLIAMS_ROWS[key]), key
        assert (
            f"provenance d'origine (M5.1), code de reduce (StdResH.cpp, dist_nuclear, "
            f"SHA-256 {REDUCE_SHA256})" in source
        ), key
        assert "StdResH.cpp ligne" in source, key
        assert "non lu" not in source, key


def test_the_nterm_names_cite_the_reduce_lines() -> None:
    text = (DATA / "hydrogens.yaml").read_text(encoding="utf-8")
    assert "lignes 119 à 121" in text and "USENEWNAMES" in text


def test_every_side_chain_state_of_module_2_has_a_hydrogen_rule() -> None:
    groups = yaml.safe_load((DATA / "ionizable_groups.yaml").read_text(encoding="utf-8"))
    keys = {
        state["key"]
        for group in groups["groups"]
        for state in group["states"]
        if not state["key"].startswith(("nterm_", "cterm_"))
    }
    assert keys == set(load_hydrogen_rules().states)


def test_neutral_arginine_is_a_refusal_and_neutral_lysine_a_journaled_convention() -> None:
    states = load_hydrogen_rules().states
    assert states["arg_deprotonated"].refuse
    assert not states["arg_deprotonated"].remove
    assert states["lys_deprotonated"].remove == ("HZ3",)
    assert "Q-M5.0-4" in states["lys_deprotonated"].reason


def test_every_removed_hydrogen_exists_in_its_ccd_component() -> None:
    rules, geometry = load_hydrogen_rules(), load_ccd_geometry()
    prefixes = {"asp": "ASP", "glu": "GLU", "his": "HIS", "cys": "CYS", "tyr": "TYR", "lys": "LYS"}
    for key, rule in rules.states.items():
        comp = geometry.components[prefixes.get(key.split("_")[0], "ARG")]
        for name in rule.remove:
            assert name in comp.atoms, (key, name)
    for comp_id, names in rules.disulfide_removes.items():
        assert set(names) <= set(geometry.components[comp_id].atoms)
    for comp_id, removed in rules.removed_in_chain.items():
        assert set(removed) <= set(geometry.components[comp_id].atoms)
        assert all(reason for reason in removed.values())


def test_the_caps_and_their_link_proxy_are_ccd_components() -> None:
    rules, geometry = load_hydrogen_rules(), load_ccd_geometry()
    assert set(CAP_COMPONENTS.values()) <= set(geometry.components)
    leaving, neighbour = rules.link_proxies["NME"]
    assert geometry.components["NME"].atoms[leaving].leaving
    assert neighbour == "C"
    amide = geometry.components["NH2"]
    assert set(amide.hydrogens(leaving=False)) == {rules.amide_cap_anti, rules.amide_cap_syn}


def _mutate(path: tuple[str, ...], value: Any) -> dict[str, Any]:
    data = copy.deepcopy(_raw_rules())
    target = data
    for key in path[:-1]:
        target = target[key]
    if value is _DELETE:
        del target[path[-1]]
    else:
        target[path[-1]] = value
    return data


_DELETE = object()


@pytest.mark.parametrize(
    ("path", "value", "message"),
    [
        (("convention",), "electron_cloud", "convention"),
        (("lengths", "sulfur"), _DELETE, "classes de longueurs"),
        (("lengths", "oxygen", "value"), "0.98", "doit être un nombre"),
        (("lengths", "oxygen"), 0.98, "`value` et `source`"),
        (("lengths", "oxygen", "source"), "", "lengths.oxygen.source"),
        (("lengths", "nitrogen", "value"), 0.0, "non positive"),
        (("lengths_source",), "", "lengths_source"),
        (("convention_source",), _DELETE, "convention_source"),
        (("nterm_ammonium_names",), ["H1", "H2"], "trois noms"),
        (("nterm_ammonium", "dihedrals"), [180.0, -60.0], "trois dièdres"),
        (("nterm_proline_ammonium_names",), ["H2"], "deux noms"),
        (("backbone_amide", "rule"), "ccd", "bisector"),
        (("states", "asp_deprotonated"), {"remove": ["HD2"], "refuse": "x"}, "exactement un"),
        (("states", "arg_deprotonated"), {}, "exactement un"),
        (("amide_cap", "dihedrals"), _DELETE, "amide_cap.dihedrals"),
        (("removed_in_chain", "ACE"), [{"name": "H"}], "raison"),
    ],
)
def test_an_invalid_rule_file_is_refused(path: tuple[str, ...], value: Any, message: str) -> None:
    with pytest.raises(ReferenceDataError, match=message):
        parse_hydrogen_rules(_mutate(path, value))


def test_a_length_class_without_source_is_refused_at_use() -> None:
    with pytest.raises(ReferenceDataError, match="aucune longueur X–H sourcée"):
        load_hydrogen_rules().length("SE", False, False)


def test_the_placement_rules_are_those_of_reduce_and_the_decisions() -> None:
    """Plans « nt-amide » et « NH2 » de reduce (StdResH.cpp) ; noms : carte du 3 décembre."""
    rules = load_hydrogen_rules()
    assert rules.nterm_ammonium_angle == 109.5
    assert rules.nterm_ammonium_dihedrals == (180.0, -60.0, 60.0)
    assert rules.nterm_ammonium_names == ("H1", "H2", "H3")
    assert rules.nterm_proline_ammonium_names == ("H2", "H3")
    assert rules.nterm_amine_names == ("H", "H2")
    assert rules.amide_cap_angle == 120.0
    assert rules.amide_cap_dihedrals == (180.0, 0.0)
    assert (rules.amide_cap_anti, rules.amide_cap_syn) == ("HN1", "HN2")
    assert rules.cterm_acid_hydrogen == "HXT"
    assert rules.backbone_hydrogen == "H"
    assert rules.methylamide_cap_hydrogen == "HN2"


def test_a_removed_in_chain_name_outside_the_ccd_is_refused() -> None:
    from pepforge.residues.hydrogens import ResidueRole, expected_hydrogens

    rules = dataclasses.replace(
        load_hydrogen_rules(), removed_in_chain={"ACE": {"HH": "faute de frappe"}}
    )
    try:
        names = [h.name for h in expected_hydrogens(ResidueRole("ACE", cap=True), rules, CCD)]
        message = ""
    except ReferenceDataError as error:
        names, message = [], str(error)
    assert "removed_in_chain ACE : HH" in message, f"aucun refus, hydrogènes placés : {names}"


def test_a_first_residue_without_backbone_hydrogen_in_the_ccd_is_refused() -> None:
    from pepforge.residues.hydrogens import ResidueRole, expected_hydrogens

    geometry = load_ccd_geometry()
    ala = geometry.components["ALA"]
    atoms = {k: v for k, v in ala.atoms.items() if k != "H"}
    bonds = tuple(b for b in ala.bonds if "H" not in b)
    stripped = dataclasses.replace(
        geometry,
        components={
            **geometry.components,
            "ALA": dataclasses.replace(ala, atoms=atoms, bonds=bonds),
        },
    )
    role = ResidueRole("ALA", first=True, n_terminus="acetyl")
    try:
        expected_hydrogens(role, load_hydrogen_rules(), stripped)
        message = ""
    except ReferenceDataError as error:
        message = str(error)
    except Exception as error:  # toute autre exception : refus non nommé
        message = f"{type(error).__name__} : {error}"
    assert "pas d'hydrogène H sur N" in message, message
