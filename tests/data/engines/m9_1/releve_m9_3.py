"""Relevé de M9.3.1 : sortie `.coor` d'une minimisation du système de M8.1, pour
`geometry.after_minimization`.

Décision de Firas du 22 décembre 2026 (Q-M9.3.0-1 (a)) : le relevé M9.1 est complété d'un
`.coor` de minimisation **sous un autre nom, avec son propre journal**, les fichiers existants
restant inchangés. Raison : une minimisation de 10 000 pas n'est pas reproductible octet pour
octet d'un lancement à l'autre (limitation 10 du document M9.1), donc le `.coor` d'un nouveau
lancement ne correspond pas forcément au journal `minimisation.log.gz` déjà versionné.

Lancé hors CI (NAMD figé exigé) : `python tests/data/engines/m9_1/releve_m9_3.py NAMD3`.
Système : `m8_1/` (H-CG-OH dans la boîte synthétique des tests, jamais la boîte de CHARMM-GUI) ;
ProtocolSpec de TEST (`tests/protocol_test_spec.py`). Seule la minimisation est lancée, une
fois, à +p1 (Q-M9-30). Copie le journal compressé (`minimisation_m9_3.log.gz`), le code de
retour (`minimisation_m9_3.rc`) et les coordonnées (`minimisation_m9_3.coor`, format « namdbin »,
guide p. 26), puis réécrit `SHA256SUMS` en gardant les lignes existantes telles quelles.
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
PHASE = "minimisation"
PREFIX = "minimisation_m9_3"


def main() -> int:
    namd3 = Path(sys.argv[1])
    sums = HERE / "SHA256SUMS"
    kept = [line for line in sums.read_text(encoding="ascii").splitlines() if line.strip()]
    wanted = [f"{PREFIX}.log.gz", f"{PREFIX}.rc", f"{PREFIX}.coor"]
    clash = [n for n in wanted if n in {line.split()[1] for line in kept} or (HERE / n).exists()]
    if clash:
        raise SystemExit(f"déjà relevés, rien n'est remplacé : {clash}")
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
        done = subprocess.run(
            [str(namd3), "+p1", f"{PHASE}.namd"],
            cwd=work,
            capture_output=True,
            text=True,
            check=False,
        )
        log = (done.stdout + done.stderr).encode("utf-8")
        (HERE / f"{PREFIX}.log.gz").write_bytes(gzip.compress(log, mtime=0))
        (HERE / f"{PREFIX}.rc").write_text(f"{done.returncode}\n", encoding="ascii")
        print(PHASE, done.returncode)
        shutil.copyfile(work / "sorties" / f"{PHASE}.coor", HERE / f"{PREFIX}.coor")
        copied += wanted
    added = [f"{hashlib.sha256((HERE / n).read_bytes()).hexdigest()}  {n}" for n in copied]
    lines = sorted(kept + added, key=lambda line: line.split()[1])
    sums.write_text("\n".join(lines) + "\n", encoding="ascii")
    return 0


if __name__ == "__main__":
    sys.exit(main())
