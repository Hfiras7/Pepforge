"""Géométrie idéale des hydrogènes du CCD versionné (module 5, M5.1 ; Q-M5-1 et Q-M5.0-2).

`residues` ne peut pas lire un CIF (gemmi est confiné à `io`) : ce script lit, avec gemmi,
les CIF versionnés dans `src/pepforge/residues/data/ccd/` et écrit la table
`src/pepforge/residues/data/ccd_hydrogens.yaml`, que lit le placement des hydrogènes
(`pepforge.build.hydrogens`). Aucune valeur n'y est recopiée à la main ;
`tests/test_hydrogens_data.py` régénère la table et la recompare au fichier versionné.

Pour chaque composant, la table contient uniquement des faits du CIF :

- chaque atome (partants compris), avec son élément, ses drapeaux « partant » et
  « aromatique » (`pdbx_leaving_atom_flag`, `pdbx_aromatic_flag`) et ses coordonnées
  idéales (`pdbx_model_Cartn_*_ideal`), dans l'ordre du CIF ;
- chaque liaison (`_chem_comp_bond`), dans l'ordre du CIF.

Le placement n'en retient que des **directions** (Q-M5.0-2) : la longueur des liaisons X–H
vient du jeu « noyau » de `hydrogens.yaml`, jamais des coordonnées idéales.

Usage :
    python validation/ccd_hydrogens.py            # compare la table au fichier versionné
    python validation/ccd_hydrogens.py --write    # réécrit la table (après ajout d'un CIF)

Code de sortie 1 si la table versionnée diffère de la table régénérée.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import sys
from pathlib import Path
from typing import Any

import gemmi
import yaml

ROOT = Path(__file__).resolve().parents[1]
CCD_DIR = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd"
TABLE = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd_hydrogens.yaml"

HEADER = (
    "# Table DÉRIVÉE, ne pas modifier à la main : produite par validation/ccd_hydrogens.py\n"
    "# depuis les CIF du CCD versionnés dans ccd/ (provenance : ccd/provenance.md), et\n"
    "# recomparée aux CIF par tests/test_hydrogens_data.py.\n"
)

SOURCE = (
    "wwPDB Chemical Component Dictionary (CCD), fichiers individuels "
    "https://files.rcsb.org/ligands/download/<ID>.cif versionnés dans ccd/ "
    "(SHA256SUMS, provenance.tsv) ; coordonnées idéales pdbx_model_Cartn_*_ideal ; "
    "Westbrook J. D. et al., Bioinformatics 31(8), 1274-1278 (2015), DOI 10.1093/bioinformatics/btu789"
)


def component(path: Path) -> dict[str, Any]:
    """Entrée de la table pour un CIF du CCD."""
    block = gemmi.cif.read(str(path)).sole_block()
    comp_id = block.find_value("_chem_comp.id")
    if comp_id != path.stem:
        raise ValueError(f"{path.name} : _chem_comp.id {comp_id!r} différent du nom de fichier")
    rows = block.find(
        "_chem_comp_atom.",
        [
            "atom_id",
            "type_symbol",
            "pdbx_leaving_atom_flag",
            "pdbx_aromatic_flag",
            "pdbx_model_Cartn_x_ideal",
            "pdbx_model_Cartn_y_ideal",
            "pdbx_model_Cartn_z_ideal",
        ],
    )
    atoms: dict[str, dict[str, Any]] = {}
    for row in rows:
        name = gemmi.cif.as_string(row[0])
        ideal = [gemmi.cif.as_number(row[i]) for i in (4, 5, 6)]
        if not all(math.isfinite(v) for v in ideal):
            raise ValueError(f"{comp_id}:{name} : coordonnées idéales absentes (?)")
        atoms[name] = {
            "element": row[1].upper(),
            "leaving": row[2] == "Y",
            "aromatic": row[3] == "Y",
            "ideal": ideal,
        }
    bonds = [
        [gemmi.cif.as_string(row[0]), gemmi.cif.as_string(row[1])]
        for row in block.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2"])
    ]
    for first, second in bonds:
        if first not in atoms or second not in atoms:
            raise ValueError(f"{comp_id} : liaison {first}–{second} vers un atome inconnu")
    return {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "atoms": atoms,
        "bonds": bonds,
    }


def derive() -> dict[str, Any]:
    """Table complète, dans l'ordre alphabétique des composants."""
    paths = sorted(CCD_DIR.glob("*.cif"))
    if not paths:
        raise FileNotFoundError(f"aucun CIF dans {CCD_DIR}")
    return {
        "version": 1,
        "source": SOURCE,
        "derived_by": "validation/ccd_hydrogens.py",
        "components": {p.stem: component(p) for p in paths},
    }


def render(data: dict[str, Any]) -> str:
    return HEADER + yaml.safe_dump(
        data, sort_keys=False, allow_unicode=True, width=100, default_flow_style=None
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="réécrit la table versionnée")
    args = parser.parse_args(argv)
    text = render(derive())
    if args.write:
        TABLE.write_text(text, encoding="utf-8", newline="\n")
        print(f"table écrite : {TABLE.relative_to(ROOT)}")
        return 0
    current = TABLE.read_text(encoding="utf-8") if TABLE.exists() else ""
    if current != text:
        print("ÉCART : la table versionnée diffère de la table régénérée depuis les CIF")
        return 1
    print(f"table conforme aux {len(derive()['components'])} CIF")
    return 0


if __name__ == "__main__":
    sys.exit(main())
