"""Table dérivée des composants du CCD versionnés (module 4, M4.2b ; Q-M42b-9 de Firas).

`residues` ne peut pas lire un CIF (gemmi est confiné à `io`) : ce script lit, avec gemmi,
les CIF versionnés dans `src/pepforge/residues/data/ccd/` et écrit la table
`src/pepforge/residues/data/ccd_components.yaml`, que lisent les contrôles de structure.
Aucune valeur n'y est recopiée à la main ; `tests/test_ccd_components.py` régénère la table
et la recompare au fichier versionné, ainsi que les SHA-256 des CIF.

Pour chaque composant, la table contient uniquement des faits du CIF :

- les atomes lourds hors atomes partants (`pdbx_leaving_atom_flag` = Y), avec leur élément ;
- les liaisons entre ces atomes (`_chem_comp_bond`), dans l'ordre du CIF ;
- les hydrogènes non partants ;
- les atomes partants ;
- les atomes partants lourds, avec leur élément et leurs liaisons aux atomes lourds non
  partants (OXT de l'acide C-terminal libre : face attendue de `script.atom_count`, M4.3) ;
- chaque centre R/S de `pdbx_stereo_config`, avec ses trois voisins lourds non partants
  (dans l'ordre des atomes du CIF) et le **signe** du volume orienté
  `(a - c) · ((b - c) × (d - c))` calculé sur les coordonnées idéales
  (`pdbx_model_Cartn_*_ideal`). Aucune borne de planéité (Q-M42b-5 : à déterminer).

Usage :
    python validation/ccd_components.py            # compare la table au fichier versionné
    python validation/ccd_components.py --write    # réécrit la table (après ajout d'un CIF)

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
TABLE = ROOT / "src" / "pepforge" / "residues" / "data" / "ccd_components.yaml"

HEADER = (
    "# Table DÉRIVÉE, ne pas modifier à la main : produite par validation/ccd_components.py\n"
    "# depuis les CIF du CCD versionnés dans ccd/ (provenance : ccd/provenance.md), et\n"
    "# recomparée aux CIF par tests/test_ccd_components.py.\n"
)

SOURCE = (
    "wwPDB Chemical Component Dictionary (CCD), fichiers individuels "
    "https://files.rcsb.org/ligands/download/<ID>.cif versionnés dans ccd/ "
    "(SHA256SUMS, provenance.tsv) ; Westbrook J. D. et al., Bioinformatics 31(8), "
    "1274-1278 (2015), DOI 10.1093/bioinformatics/btu789"
)


def _signed_volume(c: list[float], a: list[float], b: list[float], d: list[float]) -> float:
    u = [a[i] - c[i] for i in range(3)]
    v = [b[i] - c[i] for i in range(3)]
    w = [d[i] - c[i] for i in range(3)]
    cross = [v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0]]
    return sum(u[i] * cross[i] for i in range(3))


def _flag(value: str) -> bool:
    return value == "Y"


def component(path: Path) -> dict[str, Any]:
    """Entrée de la table pour un CIF du CCD."""
    block = gemmi.cif.read(str(path)).sole_block()
    comp_id = block.find_value("_chem_comp.id")
    if comp_id != path.stem:
        raise ValueError(f"{path.name} : _chem_comp.id {comp_id!r} différent du nom de fichier")
    table = block.find(
        "_chem_comp_atom.",
        [
            "atom_id",
            "type_symbol",
            "pdbx_leaving_atom_flag",
            "pdbx_stereo_config",
            "pdbx_model_Cartn_x_ideal",
            "pdbx_model_Cartn_y_ideal",
            "pdbx_model_Cartn_z_ideal",
        ],
    )
    atoms: list[str] = []
    element: dict[str, str] = {}
    leaving: set[str] = set()
    stereo: dict[str, str] = {}
    ideal: dict[str, list[float]] = {}
    for row in table:
        name = gemmi.cif.as_string(row[0])
        atoms.append(name)
        element[name] = row[1].upper()
        if _flag(row[2]):
            leaving.add(name)
        if row[3] in ("R", "S"):
            stereo[name] = row[3]
        ideal[name] = [gemmi.cif.as_number(row[i]) for i in (4, 5, 6)]
    neighbours: dict[str, list[str]] = {name: [] for name in atoms}
    bonds: list[tuple[str, str]] = []
    for row in block.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2"]):
        first, second = gemmi.cif.as_string(row[0]), gemmi.cif.as_string(row[1])
        neighbours[first].append(second)
        neighbours[second].append(first)
        bonds.append((first, second))
    heavy = [n for n in atoms if element[n] != "H" and n not in leaving]
    centers: list[dict[str, Any]] = []
    for name in atoms:
        if name not in stereo:
            continue
        around = [n for n in atoms if n in neighbours[name] and n in heavy]
        if len(around) != 3:
            raise ValueError(
                f"{comp_id}:{name} : {len(around)} voisins lourds non partants, 3 attendus"
            )
        points = [ideal[name], *(ideal[n] for n in around)]
        if not all(math.isfinite(v) for p in points for v in p):
            raise ValueError(f"{comp_id}:{name} : coordonnées idéales absentes (?), signe indéfini")
        volume = _signed_volume(ideal[name], *(ideal[n] for n in around))
        if volume == 0:
            raise ValueError(f"{comp_id}:{name} : volume idéal nul, signe indéfini")
        centers.append(
            {
                "atom": name,
                "config": stereo[name],
                "neighbours": around,
                "ideal_volume_sign": 1 if volume > 0 else -1,
            }
        )
    return {
        "name": block.find_value("_chem_comp.name").strip('"'),
        "pdbx_modified_date": block.find_value("_chem_comp.pdbx_modified_date"),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "heavy_atoms": {n: element[n] for n in heavy},
        "heavy_bonds": [[a, b] for a, b in bonds if a in heavy and b in heavy],
        "hydrogens": [n for n in atoms if element[n] == "H" and n not in leaving],
        "leaving_atoms": [n for n in atoms if n in leaving],
        "leaving_heavy_atoms": {n: element[n] for n in atoms if n in leaving and element[n] != "H"},
        "leaving_heavy_bonds": [
            [a, b]
            for a, b in bonds
            if (a in leaving and element[a] != "H" and b in heavy)
            or (b in leaving and element[b] != "H" and a in heavy)
        ],
        "stereo_centers": centers,
    }


def derive() -> dict[str, Any]:
    """Table complète, dans l'ordre alphabétique des composants."""
    paths = sorted(CCD_DIR.glob("*.cif"))
    if not paths:
        raise FileNotFoundError(f"aucun CIF dans {CCD_DIR}")
    return {
        "version": 1,
        "source": SOURCE,
        "derived_by": "validation/ccd_components.py",
        "components": {p.stem: component(p) for p in paths},
    }


def render(data: dict[str, Any]) -> str:
    return HEADER + yaml.safe_dump(data, sort_keys=False, allow_unicode=True, width=100)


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
