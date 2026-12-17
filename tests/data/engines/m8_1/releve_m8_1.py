"""Relevé de M8.1 : système solvaté par psfgen 2.0 figé sur la boîte synthétique des tests.

Lancé hors CI (psfgen figé exigé) : `python tests/data/engines/m8_1/releve_m8_1.py PSFGEN`.
Soluté : cas 9 des relevés de M7.0 (`m7_0/peptides/cas09.psf` et `.pdb`, Ac-GHG-NH2) ; boîte :
`tests/solvation_synthetic.py` (jamais la boîte de CHARMM-GUI, non versionnée) ; marge 10 Å,
NaCl 0,15 M, ions à 5,0 Å, graine 1, découpage direct. Copie `systeme.psf`, `systeme.pdb`,
`cellule.namd`, `solvate.pgn` et le journal de psfgen dans ce dossier, puis écrit
`SHA256SUMS`. Les tests rejugent ces fichiers en CI, sans psfgen.
"""

from __future__ import annotations

import hashlib
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[2]
sys.path.insert(0, str(TESTS))

from pepforge.config import Engine, PrepConfig, SimulationGoal, SolvationSpec  # noqa: E402
from pepforge.engines.base import EngineFiles  # noqa: E402
from pepforge.engines.namd import NamdWriter  # noqa: E402
from pepforge.engines.namd_tools import NamdToolchain  # noqa: E402
from pepforge.pipeline import solvation_checks  # noqa: E402
from pepforge.pipeline.stage import StageContext  # noqa: E402
from solvation_synthetic import write_box  # noqa: E402

PRM = TESTS.parent / "src/pepforge/forcefields/data/charmm36m/par_all36m_prot.prm"
SOLUTE = TESTS / "data/engines/m7_0/peptides"
COPIED = ("systeme.psf", "systeme.pdb", "cellule.namd", "solvate.pgn", "solvatation.log")


def spec() -> SolvationSpec:
    return SolvationSpec(
        box_shape="cube",
        margin_angstrom=10.0,
        salt_concentration_molar=0.15,
        neutralize=True,
        cation="sodium",
        anion="chloride",
        ion_count_method="cell_minus_solute_volume",
        water_box="synthetique_tests",
        water_box_tiling=False,
        ion_solute_min_angstrom=5.0,
        ion_ion_min_angstrom=5.0,
        seed=1,
    )


def main() -> int:
    psfgen = Path(sys.argv[1])
    with tempfile.TemporaryDirectory() as raw:
        work = Path(raw)
        box, reference = write_box(work / "boite.crd")
        solvation_checks.water_box_reference = lambda key: reference  # type: ignore[assignment]
        config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, solvation=spec())
        files = EngineFiles(
            Engine.NAMD,
            {
                "topology": SOLUTE / "cas09.psf",
                "coordinates": SOLUTE / "cas09.pdb",
                "parameters_prm": PRM,
            },
        )
        toolchain = NamdToolchain("Linux-x86_64-multicore", psfgen=psfgen)
        stage = solvation_checks.SolvationStage(NamdWriter(toolchain), box)
        output = stage.run(files, StageContext(config, work))
        for result in output.results:
            print(result.status, result.message)
        for name in COPIED:
            shutil.copyfile(work / "solvatation" / name, HERE / name)
    sums = [f"{hashlib.sha256((HERE / n).read_bytes()).hexdigest()}  {n}" for n in sorted(COPIED)]
    (HERE / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="ascii")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
