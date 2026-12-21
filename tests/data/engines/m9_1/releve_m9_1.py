"""Relevé de M9.1 : protocole écrit puis lancé par NAMD 3.0.3 figé sur le système de M8.1.

Lancé hors CI (NAMD figé exigé) : `python tests/data/engines/m9_1/releve_m9_1.py NAMD3`.
Système : `m8_1/` (Ac-GHG-NH2 dans la boîte synthétique des tests, jamais la boîte de
CHARMM-GUI) ; ProtocolSpec de TEST (`tests/protocol_test_spec.py`). Phases lancées une fois
chacune à +p1 (Q-M9-30) : point unique, minimisation, NVT et NPT de la réplique 1. Copie les
journaux et codes de retour (minimisation compressée), le .xst et le .dcd de la NVT et de la
NPT, puis écrit `SHA256SUMS`. Les tests rejugent ces fichiers en CI, sans NAMD.
"""

from __future__ import annotations

import gzip
import hashlib
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[2]
sys.path.insert(0, str(TESTS))

from pepforge.config import Engine  # noqa: E402
from pepforge.engines.base import EngineFiles  # noqa: E402
from pepforge.engines.namd_protocol import write_protocol  # noqa: E402
from pepforge.report.journal import Journal  # noqa: E402
from protocol_test_spec import make_test_spec  # noqa: E402

M8_1 = HERE.parent / "m8_1"
WATER_PRM = (
    TESTS.parent / "src/pepforge/forcefields/data/charmm36m_derived/water_ions_parameters.prm"
)
PHASES = ("point_unique", "minimisation", "nvt_r1", "npt_r1")
TRAJECTORIES = ("nvt_r1.xst", "nvt_r1.dcd", "npt_r1.xst", "npt_r1.dcd")


def main() -> int:
    namd3 = Path(sys.argv[1])
    copied: list[str] = []
    with tempfile.TemporaryDirectory() as raw:
        work = Path(raw) / "protocole"
        files = EngineFiles(
            Engine.NAMD,
            {
                "topology": M8_1 / "systeme.psf",
                "coordinates": M8_1 / "systeme.pdb",
                "cell": M8_1 / "cellule.namd",
                "water_ions_prm": WATER_PRM,
            },
        )
        write_protocol(files, make_test_spec(), work, Journal(), tiling=None)
        for phase in PHASES:
            done = subprocess.run(
                [str(namd3), "+p1", f"{phase}.namd"],
                cwd=work,
                capture_output=True,
                text=True,
                check=False,
            )
            (work / f"{phase}.log").write_text(done.stdout + done.stderr, encoding="utf-8")
            (work / f"{phase}.rc").write_text(f"{done.returncode}\n", encoding="ascii")
            print(phase, done.returncode)
            if phase == "minimisation":
                data = (work / f"{phase}.log").read_bytes()
                (HERE / f"{phase}.log.gz").write_bytes(gzip.compress(data, mtime=0))
                copied.append(f"{phase}.log.gz")
            else:
                shutil.copyfile(work / f"{phase}.log", HERE / f"{phase}.log")
                copied.append(f"{phase}.log")
            shutil.copyfile(work / f"{phase}.rc", HERE / f"{phase}.rc")
            copied.append(f"{phase}.rc")
        for name in TRAJECTORIES:
            shutil.copyfile(work / "sorties" / name, HERE / name)
            copied.append(name)
    sums = [f"{hashlib.sha256((HERE / n).read_bytes()).hexdigest()}  {n}" for n in sorted(copied)]
    (HERE / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="ascii")
    return 0


if __name__ == "__main__":
    sys.exit(main())
