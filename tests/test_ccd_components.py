"""CCD versionné et table dérivée (module 4, M4.2b ; Q-M42b-4 et Q-M42b-9 de Firas).

Les 25 CIF sont versionnés octet pour octet ; la table `ccd_components.yaml` est régénérée
ici depuis les CIF (gemmi, hors du paquet) et comparée au fichier versionné : aucune valeur
n'est recopiée à la main.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

from pepforge.residues.ccd import CCD_TABLE, load_ccd_components

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "pepforge" / "residues" / "data"
CCD = DATA / "ccd"
STANDARD = [
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
]


def _script() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "ccd_components", ROOT / "validation" / "ccd_components.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_25_components_are_versioned() -> None:
    names = sorted(p.stem for p in CCD.glob("*.cif"))
    assert names == sorted([*STANDARD, "ACE", "NH2", "NME", "HYP", "MSE"])


def test_sha256sums_match_the_versioned_files() -> None:
    lines = (CCD / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    sums = {name: digest for digest, name in (line.split("  ") for line in lines)}
    assert set(sums) == {p.name for p in CCD.glob("*.cif")}
    for name, digest in sums.items():
        assert hashlib.sha256((CCD / name).read_bytes()).hexdigest() == digest, name


def test_the_provenance_names_each_file_its_url_size_and_digest() -> None:
    with (CCD / "provenance.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 25
    for row in rows:
        path = CCD / f"{row['id']}.cif"
        content = path.read_bytes()
        assert row["url"] == f"https://files.rcsb.org/ligands/download/{row['id']}.cif"
        assert row["sha256"] == hashlib.sha256(content).hexdigest()
        assert int(row["taille_octets"]) == len(content)
        assert row["http"] == "200"
        assert f"_chem_comp.pdbx_modified_date                    {row['pdbx_modified_date']}" in (
            content.decode("ascii")
        )
    added = {row["id"]: row["telechargement_utc"] for row in rows if row["id"] in ("HYP", "MSE")}
    assert added == {"HYP": "2026-12-03T11:31:56Z", "MSE": "2026-12-03T11:31:56Z"}
    assert "files.wwpdb.org` n'a jamais été appelé" in (CCD / "provenance.md").read_text(
        encoding="utf-8"
    )


def test_the_derived_table_is_regenerated_identically_from_the_cif() -> None:
    pytest.importorskip("gemmi")
    script = _script()
    assert (DATA / CCD_TABLE).read_text(encoding="utf-8") == script.render(script.derive())


def test_the_table_carries_the_sha256_of_each_cif() -> None:
    table = load_ccd_components()
    for comp_id, component in table.components.items():
        digest = hashlib.sha256((CCD / f"{comp_id}.cif").read_bytes()).hexdigest()
        assert component.sha256 == digest


def test_hyp_centres_were_checked_before_use() -> None:
    """Précision Q-M42b-4 : trans-4-hydroxy-L-proline, CA S et CG R dans `pdbx_stereo_config`."""
    hyp = load_ccd_components().get("HYP")
    assert hyp is not None
    assert [(c.atom, c.config) for c in hyp.stereo_centers] == [("CA", "S"), ("CG", "R")]
    assert list(hyp.heavy_atoms) == ["N", "CA", "C", "O", "CB", "CG", "CD", "OD1"]
    text = (CCD / "HYP.cif").read_text(encoding="ascii")
    assert "HYP CA   CA  C 0 1 N N S" in text and "HYP CG   CG  C 0 1 N N R" in text


def test_leaving_atoms_are_not_heavy_atoms_to_expect() -> None:
    table = load_ccd_components()
    ala = table.get("ala")
    assert ala is not None
    assert "OXT" in ala.leaving_atoms and "OXT" not in ala.heavy_atoms
    nme = table.get("NME")
    assert nme is not None and nme.leaving_atoms == ("HN1",)
    assert table.get("HOH") is None


def test_leaving_heavy_atoms_are_oxt_for_every_amino_acid_and_none_for_caps() -> None:
    """M4.3 : l'acide C-terminal libre ajoute les atomes partants lourds du CCD (OXT, lié à C)."""
    table = load_ccd_components()
    for comp_id, component in table.components.items():
        if comp_id in ("ACE", "NH2", "NME"):
            assert dict(component.leaving_heavy_atoms) == {}
            assert component.leaving_heavy_bonds == ()
        else:
            assert dict(component.leaving_heavy_atoms) == {"OXT": "O"}, comp_id
            assert component.leaving_heavy_bonds == (("C", "OXT"),), comp_id


def test_rule_atoms_of_the_terminal_caps_come_from_the_ccd() -> None:
    table = load_ccd_components()
    elements = {name: table.components[name].heavy_elements for name in ("NH2", "NME", "ACE")}
    assert elements == {"NH2": ("N",), "NME": ("C", "N"), "ACE": ("C", "C", "O")}
    ace = table.components["ACE"]
    assert {frozenset(b) for b in ace.heavy_bonds} == {
        frozenset(("C", "O")),
        frozenset(("C", "CH3")),
    }


def test_every_chiral_standard_residue_has_its_ca_centre() -> None:
    table = load_ccd_components()
    for code in STANDARD:
        centres = {c.atom for c in table.components[code].stereo_centers}
        assert centres == (
            set() if code == "GLY" else {"CA"} | ({"CB"} if code in ("ILE", "THR") else set())
        )
