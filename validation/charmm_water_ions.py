"""Étape 8 (M8.1) : fichiers dérivés de l'eau et des ions recomparés au `.str` versionné.

Décision de Firas (Q-M8.0-4 (b), 16 décembre 2026) : la topologie et les paramètres lus par
psfgen et NAMD sont extraits ligne à ligne de `toppar_water_ions.str` ; ce script les régénère
(`pepforge.forcefields.charmm_water_ions.derive`) et **échoue si l'un des fichiers change** :
SHA-256 du `.str` ou du `.prm` protéique différent du manifeste, fichier dérivé différent de la
régénération, entrées NBFIX gardées ou écartées différentes.

Usage :
    python validation/charmm_water_ions.py          # comparaison (code 0 si identiques, 1 sinon)
    python validation/charmm_water_ions.py --write  # réécrit les dérivés et les parties
                                                    # calculées du manifeste (après décision écrite)
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path
from typing import Any

import yaml

from pepforge.forcefields.charmm_water_ions import (
    DERIVED_DIR,
    MANIFEST,
    compare_manifest,
    derive,
    read_manifest,
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="réécrire les fichiers dérivés")
    args = parser.parse_args()
    manifest = read_manifest()
    failures: list[str] = []
    for path, expected in (
        (manifest.source_path, manifest.source_sha256),
        (manifest.protein_parameters_path, manifest.protein_parameters_sha256),
    ):
        found = _sha(path)
        if found != expected:
            failures.append(f"{path.name} : SHA-256 {found} ≠ {expected} (manifeste)")
    if failures:
        print("\n".join(failures))
        return 1
    derived = derive(
        manifest.source_path.read_text(encoding="utf-8"),
        manifest.protein_parameters_path.read_text(encoding="utf-8"),
        manifest,
    )
    if args.write:
        manifest.topology_file.write_bytes(derived.topology.encode("utf-8"))
        manifest.parameters_file.write_bytes(derived.parameters.encode("utf-8"))
        path = DERIVED_DIR / MANIFEST
        text = path.read_text(encoding="utf-8")
        raw: dict[str, Any] = yaml.safe_load(text)
        head = text[: text.index("version:")]
        raw["topology"]["sha256"] = _sha(manifest.topology_file)
        raw["parameters"]["sha256"] = _sha(manifest.parameters_file)
        raw["parameters"]["kept"] = [{"line": e.line, "types": list(e.types)} for e in derived.kept]
        raw["parameters"]["excluded"] = [
            {"line": x.entry.line, "types": list(x.entry.types), "reason": x.reason}
            for x in derived.excluded
        ]
        path.write_text(
            head + yaml.safe_dump(raw, allow_unicode=True, sort_keys=False, width=100),
            encoding="utf-8",
        )
        print(f"écrit : {manifest.topology_file.name}, {manifest.parameters_file.name}, {MANIFEST}")
        return 0
    for path, text in (
        (manifest.topology_file, derived.topology),
        (manifest.parameters_file, derived.parameters),
    ):
        if not path.exists() or path.read_bytes() != text.encode("utf-8"):
            failures.append(f"{path.name} : différent de la régénération depuis le .str versionné")
    failures += compare_manifest(derived, manifest)
    print(
        f"topologie : {len(manifest.topology_lines)} lignes ; NBFIX du bloc 2 : "
        f"{len(derived.kept)} gardées, {len(derived.excluded)} écartées"
    )
    if failures:
        print("ÉCHEC :\n" + "\n".join(failures))
        return 1
    print("fichiers dérivés identiques à la régénération")
    return 0


if __name__ == "__main__":
    sys.exit(main())
