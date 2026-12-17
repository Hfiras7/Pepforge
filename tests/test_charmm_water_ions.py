"""Eau et ions dérivés du `.str` figé (étape 8, M8.1 ; Q-M8.0-4 (b) et Q-M8.0-5 (b)).

Les deux fichiers dérivés versionnés doivent être exactement la régénération depuis le `.str`
versionné ; toute différence fait échouer le test (comme `validation/charmm_water_ions.py`).
"""

from __future__ import annotations

from decimal import Decimal

import pytest

from pepforge.engines.namd_solvation import load_segment_limits, parse_segment_limits
from pepforge.exceptions import ReferenceDataError
from pepforge.forcefields.charmm_water_ions import (
    NbfixEntry,
    active_nbfix,
    block2_nbfix,
    compare_manifest,
    derive,
    ion_resi,
    load_water_ions,
    nbfix_entries,
    read_manifest,
    water_geometry,
    water_residue,
)
from pepforge.residues.library import read_data_file
from pepforge.residues.solvation_rules import load_solvation_rules, parse_solvation_rules


def _derived():  # type: ignore[no-untyped-def]
    manifest = read_manifest()
    source = manifest.source_path.read_text(encoding="utf-8")
    protein = manifest.protein_parameters_path.read_text(encoding="utf-8")
    return manifest, derive(source, protein, manifest)


def test_derived_files_are_the_regeneration_from_the_frozen_str() -> None:
    manifest, derived = _derived()
    assert manifest.topology_file.read_text(encoding="utf-8") == derived.topology
    assert manifest.parameters_file.read_text(encoding="utf-8") == derived.parameters
    assert compare_manifest(derived, manifest) == []
    assert "ERROR" not in derived.topology.upper().replace("ERRORS", "")


def test_kept_and_excluded_nbfix_are_computed_not_frozen() -> None:
    """Q-M8.0-5 (b) : 8 gardées pour par_all36m_prot.prm + bloc 1 ; chaque écartée a sa
    raison ; le partage se recalcule sur ces fichiers."""
    _, derived = _derived()
    assert [e.line for e in derived.kept] == [373, 374, 391, 392, 393, 397, 403, 409]
    assert len(derived.excluded) == 17 and all(x.reason for x in derived.excluded)
    assert len(block2_nbfix()) == 25


def test_water_geometry_and_residues_are_read_with_their_lines() -> None:
    geometry = water_geometry()
    assert (geometry.oh, geometry.hh, geometry.hoh_degrees) == (
        Decimal("0.9572"),
        Decimal("1.5139"),
        Decimal("104.52"),
    )
    assert (geometry.oh_line, geometry.hh_line, geometry.hoh_line) == (241, 240, 260)
    assert [a[:2] for a in water_residue()] == [("OH2", "OT"), ("H1", "HT"), ("H2", "HT")]
    sodium, chloride = ion_resi("sodium"), ion_resi("chloride")
    assert (sodium.name, sodium.charge, chloride.name, chloride.charge) == (
        "SOD",
        Decimal("1.00"),
        "CLA",
        Decimal("-1.00"),
    )
    with pytest.raises(ReferenceDataError, match="non déclaré"):
        ion_resi("potassium")


def test_active_nbfix_is_judged_on_the_types_present() -> None:
    loaded = nbfix_entries(load_water_ions().parameters.read_text(encoding="utf-8"))
    active, inactive = active_nbfix({"SOD", "OC", "CLA", "OT", "HT"}, loaded)
    assert [e.describe() for e in active] == ["SOD–OC (l. 373)", "CLA–SOD (l. 392)"]
    assert inactive == []
    without = [e for e in loaded if e.line != 373 and e.types != ("SOD", "OC")]
    _, missing = active_nbfix({"SOD", "OC"}, without)
    assert [e.describe() for e in missing] == ["SOD–OC (l. 373)"]
    changed = [
        NbfixEntry(e.types, e.emin + 1, e.rmin, e.line) if e.types == ("SOD", "OC") else e
        for e in loaded
    ]
    assert active_nbfix({"SOD", "OC"}, changed)[1]


def test_rules_and_limits_refuse_a_missing_value() -> None:
    rules = load_solvation_rules()
    assert rules.grid_step == 0.1 and rules.order_decimals == 6
    assert rules.avogadro == 6.02214076e23 and "à sourcer" in rules.avogadro_source
    data = read_data_file("solvation.yaml")
    del data["ions"]["avogadro_source"]
    with pytest.raises(ReferenceDataError, match="avogadro_source"):
        parse_solvation_rules(data)
    limits = load_segment_limits()
    assert (limits.max_waters, limits.prefix, limits.digits) == (9999, "W", 3)
    raw = {
        "segments": {
            "water_prefix": "W",
            "water_digits": 3,
            "source": "s",
            "max_atoms_source": "s",
            "ion_segment_rule": "s",
            "max_atoms": 99999,
        }
    }
    with pytest.raises(ReferenceDataError, match="max_waters"):
        parse_segment_limits(raw)
    raw["segments"]["max_waters"] = 9999
    raw["segments"]["water_digits"] = 4
    with pytest.raises(ReferenceDataError, match="4 caractères"):
        parse_segment_limits(raw)
