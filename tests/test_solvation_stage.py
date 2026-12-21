"""Étape de solvatation, écriture NAMD et contrôles `solvation.*` (étape 8, M8.1).

Ce que la CI teste **sans** la boîte de CHARMM-GUI (non versionnée, licence) : la configuration
lue, les refus nommés, l'écriture des entrées de psfgen, et le jugement des sept contrôles sur un
système **réellement assemblé par psfgen 2.0 figé** autour de la boîte synthétique des tests
(`tests/data/engines/m8_1/`, relevé hors CI), défauts injectés compris. Les tests marqués
`external` demandent psfgen (`PEPFORGE_PSFGEN`) ou la boîte déclarée (`PEPFORGE_WATER_BOX`) et
ne tournent qu'avec `--run-external`.
"""

from __future__ import annotations

import os
import shutil
from dataclasses import replace
from decimal import Decimal
from pathlib import Path

import pytest

from pepforge.build.solvation import IonRequest, solvate_solute
from pepforge.checks.base import Status
from pepforge.checks.levels import CONTROLS, ValidationLevel
from pepforge.config import Engine, PrepConfig, SimulationGoal, SolvationSpec
from pepforge.core.solvent import IonPlacement, SolventSystem
from pepforge.engines.base import EngineFiles
from pepforge.engines.namd import NamdWriter
from pepforge.engines.namd_solvation import (
    SegmentLimits,
    psf_is_extended,
    read_cell,
    water_segment_names,
    write_cell,
    write_solvated_inputs,
)
from pepforge.engines.namd_tools import NamdToolchain
from pepforge.engines.namd_water_exception import (
    WATER_EXCEPTION,
    apply_water_exception,
    classify_namd_with_water,
)
from pepforge.engines.psf import PsfAtom, PsfFile, read_psf, read_psfgen_pdb
from pepforge.exceptions import (
    ConfigurationError,
    QualityCheckError,
    ReferenceDataError,
    SolvationRefusedError,
    UnsupportedFeatureError,
    WaterBoxError,
)
from pepforge.forcefields.charmm_water_ions import load_water_ions
from pepforge.io.water_box import read_water_box
from pepforge.pipeline import solvation_checks
from pepforge.pipeline.solvation_checks import (
    SOLVATION_CHECKS,
    SOLVATION_CONTROLS,
    SolvationStage,
    judge_solvation,
    read_settings,
    water_tolerances,
)
from pepforge.pipeline.stage import StageContext, run_stage
from pepforge.residues.solvation_rules import load_solvation_rules
from pepforge.residues.steric import load_steric_overlap
from solvation_synthetic import write_box

DATA = Path(__file__).parent / "data" / "engines"
M8_1 = DATA / "m8_1"
SOLUTE = DATA / "m7_0" / "peptides"
PRM = Path(__file__).parents[1] / "src/pepforge/forcefields/data/charmm36m/par_all36m_prot.prm"
LINUX = "Linux-x86_64-multicore"
RULES = load_solvation_rules()


def _spec(**changes: object) -> SolvationSpec:
    spec = SolvationSpec(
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
    return replace(spec, **changes)  # type: ignore[arg-type]


def _solute_files(case: str = "cas09") -> EngineFiles:
    return EngineFiles(
        Engine.NAMD,
        {
            "topology": SOLUTE / f"{case}.psf",
            "coordinates": SOLUTE / f"{case}.pdb",
            "parameters_prm": PRM,
        },
    )


@pytest.fixture()
def synthetic_box(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    path, reference = write_box(tmp_path / "boite.crd")
    monkeypatch.setattr(
        solvation_checks,
        "water_box_reference",
        lambda key: reference if key == reference.key else pytest.fail(key),
    )
    return path


def _run(tmp_path: Path, box: Path | None, writer: NamdWriter | None = None, **spec: object):  # type: ignore[no-untyped-def]
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, solvation=_spec(**spec))
    stage = SolvationStage(writer or NamdWriter(), box)
    return stage.run(_solute_files(), StageContext(config, tmp_path / "travail"))


# ------------------------------------------------------------------ configuration lue


def test_seven_level_0_controls_in_the_catalogue() -> None:
    ids = [c.control_id for c in CONTROLS if c.control_id.startswith("solvation.")]
    assert ids == list(SOLVATION_CONTROLS) and len(ids) == 7
    assert all(
        c.level is ValidationLevel.FILE_CONFORMITY and c.available and c.expected_face
        for c in CONTROLS
        if c.control_id in ids
    )


def test_missing_decisions_are_all_named() -> None:
    with pytest.raises(ConfigurationError) as info:
        read_settings(SolvationSpec(), RULES)
    message = str(info.value)
    for label in ("forme de la boîte", "graine du placement des ions", "pavage de la boîte"):
        assert label in message


@pytest.mark.parametrize(
    ("change", "error", "text"),
    [
        ({"box_shape": "octaèdre"}, UnsupportedFeatureError, "forme"),
        ({"neutralize": False}, SolvationRefusedError, "non neutralisé"),
        ({"ion_count_method": "autoionize"}, ConfigurationError, "méthode"),
        ({"cation": "potassium"}, ReferenceDataError, "non déclaré"),
        ({"water_box": "inconnue"}, ReferenceDataError, "inconnue"),
        ({"margin_angstrom": -1.0}, ConfigurationError, "hors du domaine"),
        ({"margin_angstrom": 0.0}, ConfigurationError, "hors du domaine"),
        ({"ion_ion_min_angstrom": float("nan")}, ConfigurationError, "hors du domaine"),
        ({"salt_concentration_molar": -0.1}, ConfigurationError, "hors du domaine"),
    ],
)
def test_settings_refusals(change: dict[str, object], error: type[Exception], text: str) -> None:
    with pytest.raises(error, match=text) as info:
        read_settings(_spec(**{"water_box": "charmm_gui_9743015367", **change}), RULES)
    if error is SolvationRefusedError:
        assert info.value.refusal == "not_neutralized"  # type: ignore[attr-defined]


def test_zero_salt_is_read_as_declared() -> None:
    settings = read_settings(
        _spec(water_box="charmm_gui_9743015367", salt_concentration_molar=0.0), RULES
    )
    assert settings.salt_molar == 0.0
    assert settings.request.cation == "SOD" and settings.request.anion == "CLA"
    assert (settings.request.cation_charge, settings.request.anion_charge) == (1, -1)


def test_complex_goal_is_step_12(tmp_path: Path) -> None:
    """F20 (campagne M8.1) : l'exception est capturée, son type exact et son message jugés par
    assertion ; toute autre exception (une garde plus loin) fait échouer le test."""
    config = PrepConfig(goal=SimulationGoal.PEPTIDE_RECEPTOR_COMPLEX, solvation=_spec())
    raised: Exception | None = None
    try:
        SolvationStage(NamdWriter(), None).run(_solute_files(), StageContext(config, tmp_path))
    except Exception as error:
        raised = error
    assert type(raised) is UnsupportedFeatureError
    assert "étape 12" in str(raised)
    with pytest.raises(ConfigurationError, match="objectif absent"):
        SolvationStage(NamdWriter(), None).run(
            _solute_files(), StageContext(PrepConfig(solvation=_spec()), tmp_path)
        )


# ------------------------------------------------------------------ « non exécuté »


def _all_not_executed(results, cause: str) -> None:  # type: ignore[no-untyped-def]
    assert [r.check_id for r in results] == list(SOLVATION_CONTROLS)
    assert all(r.status is Status.FAIL and "non exécuté" in r.message for r in results)
    assert all(cause in r.message for r in results)
    assert all(r.details["face_attendue"] for r in results)


def test_without_the_water_box_the_seven_controls_fail_not_executed(tmp_path: Path) -> None:
    output = _run(tmp_path, None, water_box="charmm_gui_9743015367")
    assert output.system is None
    _all_not_executed(output.results, "boîte d'eau non désignée")


def test_without_the_solute_psf_the_seven_controls_fail_not_executed(tmp_path: Path) -> None:
    config = PrepConfig(
        goal=SimulationGoal.FREE_PEPTIDE, solvation=_spec(water_box="charmm_gui_9743015367")
    )
    files = EngineFiles(Engine.NAMD, {})
    output = SolvationStage(NamdWriter(), tmp_path / "x.crd").run(
        files, StageContext(config, tmp_path)
    )
    _all_not_executed(output.results, "aucun .psf du soluté")


def test_without_the_psfgen_option_the_system_is_placed_written_and_not_judged(
    tmp_path: Path, synthetic_box: Path
) -> None:
    output = _run(tmp_path, synthetic_box)
    assert output.system is not None and output.files.solvated
    _all_not_executed(output.results, "option psfgen désactivée")
    written = output.files.files
    assert "topology" not in written
    assert (M8_1 / "solvate.pgn").read_text() == written["solvation_script"].read_text()
    assert (M8_1 / "cellule.namd").read_text() == written["cell"].read_text()


def test_skipped_psfgen_is_not_executed_with_its_reason(
    tmp_path: Path, synthetic_box: Path
) -> None:
    writer = NamdWriter(NamdToolchain(LINUX, psfgen=tmp_path / "absent"))
    output = _run(tmp_path, synthetic_box, writer)
    _all_not_executed(output.results, "outil absent")


def test_box_with_another_fingerprint_is_refused(tmp_path: Path, synthetic_box: Path) -> None:
    synthetic_box.write_text(synthetic_box.read_text() + "\n")
    with pytest.raises(WaterBoxError, match="fichier refusé"):
        _run(tmp_path, synthetic_box)


def test_tiling_requested_on_a_box_without_declared_tiling_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path, reference = write_box(tmp_path / "boite.crd")
    monkeypatch.setattr(
        solvation_checks, "water_box_reference", lambda key: replace(reference, tiling=None)
    )
    with pytest.raises(ConfigurationError, match="aucun pavage déclaré"):
        _run(tmp_path, path, water_box_tiling=True)


def test_run_stage_judges_every_result(tmp_path: Path, synthetic_box: Path) -> None:
    config = PrepConfig(goal=SimulationGoal.FREE_PEPTIDE, solvation=_spec())
    context = StageContext(config, tmp_path)
    with pytest.raises(QualityCheckError):
        run_stage(
            SolvationStage(NamdWriter(), synthetic_box), _solute_files(), context, SOLVATION_CHECKS
        )
    assert [r.check_id for r in context.check_results["solvatation NAMD"]] == list(
        SOLVATION_CONTROLS
    )
    with pytest.raises(ConfigurationError, match="sans contrôle passé"):
        run_stage(
            SolvationStage(NamdWriter(), synthetic_box),
            _solute_files(),
            StageContext(config, tmp_path / "b"),
            SOLVATION_CHECKS[:-1],
        )


# ------------------------------------------------------------------ jugement du relevé psfgen


@pytest.fixture()
def relevé(tmp_path: Path, synthetic_box: Path):  # type: ignore[no-untyped-def]
    """Système placé à nouveau (sans psfgen) et fichiers relevés de psfgen copiés."""
    output = _run(tmp_path, synthetic_box)
    work = tmp_path / "produit"
    work.mkdir()
    for name in ("systeme.psf", "systeme.pdb", "cellule.namd"):
        shutil.copyfile(M8_1 / name, work / name)
    files = replace(
        output.files,
        files={
            **output.files.files,
            "topology": work / "systeme.psf",
            "coordinates": work / "systeme.pdb",
            "cell": work / "cellule.namd",
        },
    )
    settings = read_settings(_spec(), RULES)
    return files, output.system, settings, work


def _judge(relevé):  # type: ignore[no-untyped-def]
    files, system, settings, _ = relevé
    from pepforge.residues.hydrogens import load_ccd_geometry

    results = judge_solvation(
        files, _solute_files(), system, settings, load_steric_overlap(), RULES, load_ccd_geometry()
    )
    return {r.check_id: r for r in results}


def test_psfgen_system_on_the_synthetic_box_passes_the_seven_controls(relevé) -> None:  # type: ignore[no-untyped-def]
    results = _judge(relevé)
    assert list(results) == list(SOLVATION_CONTROLS)
    assert all(r.status is Status.PASS for r in results.values()), [
        r.message for r in results.values() if r.status is not Status.PASS
    ]
    assert "SOD–OC (l. 373)" in results["solvation.nbfix"].message
    assert "711 eaux" in results["solvation.inventory"].message


def _edit(path: Path, old: str, new: str, count: int = 1) -> None:
    text = path.read_text()
    assert old in text, old
    path.write_text(text.replace(old, new, count))


def _pdb_line(path: Path, contains: str) -> str:
    return next(line for line in path.read_text().splitlines() if contains in line)


def _move(path: Path, contains: str, dx: float) -> None:
    line = _pdb_line(path, contains)
    x = float(line[30:38]) + dx
    _edit(path, line, f"{line[:30]}{x:8.3f}{line[38:]}")


@pytest.mark.parametrize(
    ("defect", "failed"),
    [
        ("water_charge", {"solvation.inventory", "solvation.net_charge"}),
        ("ext_header", {"solvation.inventory"}),
        ("hydrogen_moved", {"solvation.coordinates"}),
        ("occupancy", {"solvation.coordinates"}),
        ("solute_moved", {"solvation.coordinates"}),
        ("cell_side", {"solvation.box_margin", "solvation.ion_count"}),
        ("cell_origin", {"solvation.box_margin"}),
        ("ion_renamed", {"solvation.inventory", "solvation.ion_count", "solvation.net_charge"}),
        ("ion_near_solute", {"solvation.clashes"}),
        ("water_on_water", {"solvation.clashes"}),
        ("nbfix_removed", {"solvation.nbfix"}),
        # Campagne M8.1, passage 2 (arbitrage de Firas du 17 décembre 2026).
        ("solute_type", {"solvation.inventory"}),  # F03
        ("pdb_name", {"solvation.inventory"}),  # F05
        ("cell_side_drift", {"solvation.box_margin"}),  # F08
        ("cell_shrunk", {"solvation.box_margin", "solvation.clashes"}),  # F10
        ("ions_close", {"solvation.clashes"}),  # F12
        ("hydrogen_rotated", {"solvation.coordinates"}),  # F16
        ("duplicate", {"solvation.coordinates"}),  # F19
        ("not_cubic", {"solvation.box_margin"}),  # F22
    ],
)
def test_injected_defects_fail_their_control(relevé, defect: str, failed: set[str]) -> None:  # type: ignore[no-untyped-def]
    files, _, _, work = relevé
    psf, pdb, cell = work / "systeme.psf", work / "systeme.pdb", work / "cellule.namd"
    if defect == "water_charge":
        _edit(psf, "OH2  OT    -0.834000", "OH2  OT    -0.830000")
    elif defect == "ext_header":
        _edit(psf, "PSF", "PSF EXT")
    elif defect == "hydrogen_moved":
        _move(pdb, " H1  TIP3  100 ", 0.05)
    elif defect == "occupancy":
        line = _pdb_line(pdb, " OH2 TIP3  200 ")
        _edit(pdb, line, f"{line[:54]}  0.00{line[60:]}")
    elif defect == "solute_moved":
        line = pdb.read_text().splitlines()[1]
        x = float(line[30:38]) + 0.001
        _edit(pdb, line, f"{line[:30]}{x:8.3f}{line[38:]}")
    elif defect == "cell_side":
        text = cell.read_text().replace("28.6784", "31.6784")
        cell.write_text(text)
    elif defect == "cell_origin":
        lines = cell.read_text().splitlines()
        lines[-1] = "cellOrigin 0.0000 0.0000 0.0000"
        cell.write_text("\n".join(lines) + "\n")
    elif defect == "ion_renamed":
        _edit(psf, "CLA  CLA  CLA   -1.000000", "SOD  SOD  SOD    1.000000")
    elif defect == "ion_near_solute":
        solute_line = pdb.read_text().splitlines()[1]
        ion = _pdb_line(pdb, " SOD SOD     1 ")
        _edit(
            pdb,
            ion,
            f"{ion[:30]}{float(solute_line[30:38]) + 2.0:8.3f}{solute_line[38:54]}{ion[54:]}",
        )
    elif defect == "water_on_water":
        # Eau 301 entière translatée de −1,9 Å : O–O à 1,2 Å de l'eau 300, géométrie intacte.
        for atom in ("OH2", "H1 ", "H2 "):
            _move(pdb, f" {atom} TIP3  301 ", -1.9)
    elif defect == "nbfix_removed":
        prm = files.files["water_ions_prm"]
        lines = [
            line
            for line in prm.read_text(encoding="utf-8").splitlines()
            if not line.startswith("SOD    OC ")
        ]
        prm.write_text("\n".join(lines) + "\n", encoding="utf-8")
    elif defect == "solute_type":
        _edit(psf, " N    NH3 ", " N    NH2 ")
    elif defect == "pdb_name":
        _edit(pdb, " H1  TIP3  100 ", " HX  TIP3  100 ")
    elif defect == "cell_side_drift":
        # Côté porté à 28,6884 Å sur les trois vecteurs (cube gardé) : 0,01 Å d'écart.
        cell.write_text(cell.read_text().replace("28.6784", "28.6884"))
    elif defect == "cell_shrunk":
        # Côté réduit de 3 Å sur les trois vecteurs : écart soluté–image entre 1 et 2 marges.
        cell.write_text(cell.read_text().replace("28.6784", "25.6784"))
    elif defect == "ions_close":
        # CLA 1 à 2 Å de SOD 1 (12,204 ; −15,111 ; −10,326), à plus de 18 Å du soluté.
        ion = _pdb_line(pdb, " CLA CLA     1 ")
        _edit(pdb, ion, f"{ion[:30]}{14.204:8.3f}{-15.111:8.3f}{-10.326:8.3f}{ion[54:]}")
    elif defect == "hydrogen_rotated":
        _rotate_hydrogen(pdb, 100, 6.0)
    elif defect == "duplicate":
        ion = _pdb_line(pdb, " CLA CLA     2 ")
        oxygen = _far_oxygen(pdb)
        _edit(pdb, ion, f"{ion[:30]}{oxygen[30:54]}{ion[54:]}")
    elif defect == "not_cubic":
        _edit(cell, "cellBasisVector2 0.0 28.6784 0.0", "cellBasisVector2 0.0 28.6784 0.5")
    results = _judge(relevé)
    got = {cid for cid, r in results.items() if r.status is Status.FAIL}
    assert got == failed, {cid: results[cid].message for cid in got}
    message = {
        "ions_close": ("solvation.clashes", "ions "),
        "cell_side_drift": ("solvation.box_margin", "côté relu 28.6884"),
        "cell_shrunk": ("solvation.box_margin", "écart soluté–image"),
        "hydrogen_rotated": ("solvation.coordinates", "géométrie d'eau"),
        "duplicate": ("solvation.coordinates", "coordonnées identiques"),
        "not_cubic": ("solvation.box_margin", "non cubique"),
    }.get(defect)
    if message is not None:
        assert message[1] in results[message[0]].message, results[message[0]].message


def _xyz(line: str) -> tuple[float, float, float]:
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def _rotate_hydrogen(pdb: Path, residue: int, degrees: float) -> None:
    """Tourne H1 de l'eau `residue` autour de la normale du plan de la molécule : O–H gardée,
    H–O–H changé de `degrees`."""
    import math

    lines = {a: _pdb_line(pdb, f" {a} TIP3  {residue} ") for a in ("OH2", "H1 ", "H2 ")}
    o, h1, h2 = (_xyz(lines[a]) for a in ("OH2", "H1 ", "H2 "))
    u = tuple(h1[k] - o[k] for k in range(3))
    v = tuple(h2[k] - o[k] for k in range(3))
    n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    norm = math.sqrt(sum(c * c for c in n))
    n = tuple(c / norm for c in n)
    t = math.radians(degrees)
    cross = (n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0])
    rotated = tuple(o[k] + u[k] * math.cos(t) + cross[k] * math.sin(t) for k in range(3))
    line = lines["H1 "]
    _edit(pdb, line, f"{line[:30]}{rotated[0]:8.3f}{rotated[1]:8.3f}{rotated[2]:8.3f}{line[54:]}")


def _far_oxygen(pdb: Path) -> str:
    """Ligne d'un oxygène d'eau à plus de 6 Å du soluté et des ions (images comprises)."""
    side = 28.6784
    atoms = [line for line in pdb.read_text().splitlines() if line.startswith("ATOM")]
    others = [_xyz(a) for a in atoms if a[72:76].strip() in ("P", "SOD", "CLA")]

    def far(p: tuple[float, float, float]) -> bool:
        return all(
            sum(((p[k] - q[k] + side / 2) % side - side / 2) ** 2 for k in range(3)) > 36.0
            for q in others
        )

    return next(a for a in atoms if a[12:16] == " OH2" and far(_xyz(a)))


def test_r6_oxygen_and_hydrogen_swapped_fail_the_water_geometry_only(relevé) -> None:  # type: ignore[no-untyped-def]
    """Relevé R6 de M8.0 rejoué exactement (demande de Firas du 21 décembre 2026) : OH2 et H1 de
    la première eau du `.pdb` échangés, noms gardés. psfgen et NAMD n'en disent rien (code 0,
    aucune ligne) ; seul `solvation.coordinates` le voit, par la géométrie de chaque eau relue.
    Système versionné construit sur la boîte synthétique, jamais sur celle de CHARMM-GUI."""
    _, _, _, work = relevé
    pdb = work / "systeme.pdb"
    lines = pdb.read_text().splitlines()
    first = next(k for k, line in enumerate(lines) if line[12:16] == " OH2" and "TIP3" in line)
    oxygen, hydrogen = lines[first], lines[first + 1]
    assert oxygen[17:21] == hydrogen[17:21] == "TIP3" and hydrogen[12:16] == " H1 "
    assert oxygen[72:76].strip() == "W001" and oxygen[22:26].strip() == "1"
    lines[first] = f"{oxygen[:30]}{hydrogen[30:54]}{oxygen[54:]}"
    lines[first + 1] = f"{hydrogen[:30]}{oxygen[30:54]}{hydrogen[54:]}"
    pdb.write_text("\n".join(lines) + "\n")
    results = _judge(relevé)
    failed = {cid for cid, r in results.items() if r.status is Status.FAIL}
    assert failed == {"solvation.coordinates"}, {cid: results[cid].message for cid in failed}
    assert "géométrie d'eau hors tolérance déduite : W001:1" in (
        results["solvation.coordinates"].message
    )


def test_ion_count_judges_every_placed_ion(relevé) -> None:  # type: ignore[no-untyped-def]
    """F24 : un ion placé de plus que dans les fichiers relus : `solvation.inventory` en échec."""
    files, system, settings, _ = relevé
    extra = replace(system, ions=(*system.ions, IonPlacement("SOD", (0.0, 0.0, 0.0))))
    from pepforge.residues.hydrogens import load_ccd_geometry

    results = judge_solvation(
        files, _solute_files(), extra, settings, load_steric_overlap(), RULES, load_ccd_geometry()
    )
    failed = {r.check_id: r.message for r in results if r.status is Status.FAIL}
    assert set(failed) == {"solvation.inventory"}
    assert "ions relus" in failed["solvation.inventory"]


def _ion_psf(charge: str, sodium: int, chloride: int) -> tuple[PsfFile, PsfFile]:
    solute_atom = PsfAtom(1, "P", 1, "ACE", "C", "C", Decimal(charge), Decimal(12))
    ions = tuple(
        PsfAtom(2 + i, name, i + 1, name, name, name, Decimal(sign), Decimal(23))
        for i, (name, sign) in enumerate([("SOD", "1")] * sodium + [("CLA", "-1")] * chloride)
    )
    solute = PsfFile(("PSF",), (), (solute_atom,), {})
    return solute, PsfFile(("PSF",), (), (solute_atom, *ions), {})


@pytest.mark.parametrize(
    ("charge", "sodium", "chloride", "passed"),
    [("-1", 1, 0, True), ("-1", 0, 0, False), ("1", 0, 1, True), ("1", 1, 1, False)],
)
def test_ion_count_adds_the_counter_ions_of_a_charged_solute(
    charge: str, sodium: int, chloride: int, passed: bool
) -> None:
    """F07 : soluté chargé, cellule de 10 Å (0 paire de sel à 0,15 M) : un contre-ion de signe
    opposé à la charge, et lui seul."""
    solute, system_psf = _ion_psf(charge, sodium, chloride)
    back = solvation_checks.Readback(solute, system_psf, (), 10.0, (0.0, 0.0, 0.0), True, False)
    settings = read_settings(_spec(water_box="charmm_gui_9743015367"), RULES)
    result = solvation_checks._ion_count(back, _system(0), settings, RULES)
    assert "→ 0 paires" in result.message
    assert (result.status is Status.PASS) is passed, result.message


def test_water_tolerances_are_deduced_from_three_decimals() -> None:
    distance, angle = water_tolerances(3)
    assert distance == pytest.approx(2 * 3**0.5 * 0.0005)
    assert 0.2 < angle < 0.21


# ------------------------------------------------------------------ écriture NAMD


def _system(waters: int, ions: tuple[IonPlacement, ...] = ()) -> SolventSystem:
    return SolventSystem(
        side=30.0,
        center=(1.0, 2.0, 3.0),
        extent=6.0,
        waters=tuple(
            ((float(i), 0.0, 0.0), (float(i), 0.9572, 0.0), (float(i), -0.24, 0.93))
            for i in range(waters)
        ),
        ions=ions,
        solute_volume=0.0,
        salt_pairs_exact=0.0,
        salt_pairs=0,
        net_charge=0,
    )


def _limits(max_waters: int = 2, max_atoms: int = 99999) -> SegmentLimits:
    return SegmentLimits(max_waters, "W", 3, max_atoms, "test", "test")


def _write(tmp_path: Path, system: SolventSystem, limits: SegmentLimits, segments=None):  # type: ignore[no-untyped-def]
    derived = load_water_ions()
    return write_solvated_inputs(
        SOLUTE / "cas09.psf",
        SOLUTE / "cas09.pdb",
        system,
        segments if segments is not None else {"SOD": "SOD", "CLA": "CLA"},
        derived.topology,
        derived.topology_sha256,
        derived.parameters,
        derived.parameters_sha256,
        limits,
        tmp_path,
    )


def test_water_segments_are_split_and_numbering_restarts(tmp_path: Path) -> None:
    ions = (IonPlacement("SOD", (9.0, 9.0, 9.0)), IonPlacement("CLA", (-9.0, 9.0, 9.0)))
    inputs = _write(tmp_path, _system(5, ions), _limits(max_waters=2))
    assert inputs.water_segments == ("W001", "W002", "W003")
    assert inputs.ion_segments == ("SOD", "CLA")
    w2 = (tmp_path / "W002.pdb").read_text().splitlines()
    atoms = [line for line in w2 if line.startswith("ATOM")]
    assert [line[22:26].strip() for line in atoms] == ["1", "1", "1", "2", "2", "2"]
    assert atoms[0] == (
        "ATOM     28 OH2  TIP3    1       2.000   0.000   0.000  1.00  0.00      W002"
    )
    script = inputs.script.read_text()
    assert "segment W003 { auto none; first NONE; last NONE; pdb W003.pdb }" in script
    assert script.splitlines()[-2:] == ["writepsf x-plor systeme.psf", "writepdb systeme.pdb"]
    assert script.isascii() and inputs.cell.read_text().isascii()


def test_segment_names_and_limits() -> None:
    assert water_segment_names(0, _limits()) == ()
    assert water_segment_names(9999, _limits(9999)) == ("W001",)
    assert water_segment_names(10000, _limits(9999)) == ("W001", "W002")
    with pytest.raises(ConfigurationError, match="segments"):
        water_segment_names(2 * 999 + 1, _limits(2))


def test_too_many_atoms_or_an_undeclared_ion_segment_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ConfigurationError, match="PSF EXT refusé"):
        _write(tmp_path / "a", _system(10), _limits(max_waters=9999, max_atoms=40))
    with pytest.raises(ConfigurationError, match="aucun segment déclaré"):
        _write(tmp_path / "b", _system(1, (IonPlacement("POT", (0.0, 0.0, 0.0)),)), _limits(), {})


def test_copy_of_the_derived_files_is_checked_against_its_fingerprint(tmp_path: Path) -> None:
    """E02 : SHA-256 déclaré différent de la copie : refus nommé."""
    derived = load_water_ions()
    with pytest.raises(ConfigurationError, match="SHA-256"):
        write_solvated_inputs(
            SOLUTE / "cas09.psf",
            SOLUTE / "cas09.pdb",
            _system(1),
            {"SOD": "SOD", "CLA": "CLA"},
            derived.topology,
            "0" * 64,
            derived.parameters,
            derived.parameters_sha256,
            _limits(),
            tmp_path,
        )


def test_cell_with_a_repeated_keyword_is_refused(tmp_path: Path) -> None:
    """E07 : deux `cellOrigin` dans `cellule.namd` : refus nommé, jamais le dernier retenu."""
    write_cell(30.0, (0.0, 0.0, 0.0), tmp_path)
    path = tmp_path / "cellule.namd"
    path.write_text(path.read_text() + "cellOrigin 1.0 1.0 1.0\n")
    with pytest.raises(ConfigurationError, match="répété"):
        read_cell(path)


def test_cell_is_written_and_read_back(tmp_path: Path) -> None:
    cell = read_cell(write_cell(31.98674, (1.0, -2.0, 0.5), tmp_path))
    assert cell.vectors == ((31.9867, 0.0, 0.0), (0.0, 31.9867, 0.0), (0.0, 0.0, 31.9867))
    assert cell.origin == (1.0, -2.0, 0.5)
    (tmp_path / "cellule.namd").write_text("cellBasisVector1 1 0 0\nPME yes\n")
    with pytest.raises(ConfigurationError, match="inattendu"):
        read_cell(tmp_path / "cellule.namd")


def test_extended_psf_is_detected(tmp_path: Path) -> None:
    path = tmp_path / "x.psf"
    path.write_text("PSF EXT CMAP\n")
    assert psf_is_extended(path)
    path.write_text("PSF CMAP\n")
    assert not psf_is_extended(path)


# ------------------------------------------------------------------ exception NAMD (Q-M8.0-12)

# Lignes recopiées du relevé R5 de M8.0 (etape-08/m8.0/releves/r5-r7/systeme_namd.log, l. 9, 94,
# 95, 101 à 103), système de 1 698 eaux.
R5_LINES = (
    "Info: NAMD 3.0.3 for Linux-x86_64-multicore",
    "Warning: Ignored 1698 bonds with zero force constants.",
    "Warning: Will get H-H distance in rigid H2O from H-O-H angle.",
    "Info: STRUCTURE SUMMARY:",
    "Info: 5157 ATOMS",
    "Info: 3458 BONDS",
    "Info: *****************************",
)


def _water_psf(waters: int, solute_bonds: int) -> PsfFile:
    atoms = tuple(
        PsfAtom(
            i + 1,
            "W001",
            i // 3 + 1,
            "TIP3",
            ("OH2", "H1", "H2")[i % 3],
            "OT",
            Decimal(0),
            Decimal(1),
        )
        for i in range(3 * waters)
    )
    bonds = tuple((1, 2) for _ in range(3 * waters + solute_bonds))
    return PsfFile(("PSF",), (), atoms, {"NBOND": bonds})


def test_water_exception_accepts_the_two_r5_lines_with_their_controls() -> None:
    output = "\n".join(R5_LINES)
    verdict, outcome = classify_namd_with_water(0, output, _water_psf(1698, 5156 - 3 * 1698))
    assert verdict.status.name == "PASS", verdict.describe()
    assert outcome.accepted == R5_LINES[1:3]
    assert any("sans effet numérique" in note and "1,5139" in note for note in outcome.notes)


@pytest.mark.parametrize(
    ("lines", "psf", "text"),
    [
        (R5_LINES, _water_psf(1697, 5156 - 3 * 1697), "1698 ≠ 1697"),
        (
            tuple(line.replace("3458", "3459") for line in R5_LINES),
            _water_psf(1698, 5156 - 3 * 1698),
            "BONDS de NAMD 3459",
        ),
        (
            tuple(line.replace("3.0.3", "3.0.2") for line in R5_LINES),
            _water_psf(1698, 5156 - 3 * 1698),
            "liée à NAMD 3.0.3",
        ),
    ],
)
def test_water_exception_fails_when_a_control_fails(lines, psf, text: str) -> None:  # type: ignore[no-untyped-def]
    verdict, outcome = classify_namd_with_water(0, "\n".join(lines), psf)
    assert verdict.status.name == "FAIL" and verdict.category == WATER_EXCEPTION
    assert any(text in problem for problem in outcome.problems), outcome.problems


def test_water_exception_refuses_the_rigid_line_without_the_ignored_line() -> None:
    """Revue M8.1 : la seconde ligne seule ne passe jamais sans les contrôles de Q-M8.0-12."""
    lines = tuple(line for line in R5_LINES if "Ignored" not in line)
    verdict, outcome = classify_namd_with_water(
        0, "\n".join(lines), _water_psf(1698, 5156 - 3 * 1698)
    )
    assert verdict.status.name == "FAIL" and verdict.category == WATER_EXCEPTION
    assert any("contrôles de Q-M8.0-12 impossibles" in p for p in outcome.problems)
    assert outcome.accepted == ()


def test_water_exception_refuses_a_repeated_line() -> None:
    """G05 : ligne « Ignored » écrite deux fois : contrôles en échec, rien d'accepté."""
    lines = (*R5_LINES[:2], R5_LINES[1], *R5_LINES[2:])
    verdict, outcome = classify_namd_with_water(
        0, "\n".join(lines), _water_psf(1698, 5156 - 3 * 1698)
    )
    assert verdict.status.name == "FAIL" and verdict.category == WATER_EXCEPTION
    assert any("répétée" in p for p in outcome.problems)


def test_water_exception_is_tied_to_the_frozen_toppar(tmp_path: Path) -> None:
    other = tmp_path / "toppar_water_ions.str"
    other.write_text("modifié\n")
    outcome = apply_water_exception("\n".join(R5_LINES), _water_psf(1698, 0), toppar=other)
    assert any("SHA-256" in problem for problem in outcome.problems)


def test_other_warnings_are_still_flagged() -> None:
    output = "\n".join((*R5_LINES, "Warning: something else"))
    verdict, _ = classify_namd_with_water(0, output, _water_psf(1698, 5156 - 3 * 1698))
    assert verdict.status.name == "FAIL" and verdict.line == "Warning: something else"


# ------------------------------------------------------------------ external


@pytest.mark.external
def test_real_psfgen_reproduces_the_versioned_system(tmp_path: Path, synthetic_box: Path) -> None:
    """psfgen figé (`PEPFORGE_PSFGEN`) : le système de la boîte synthétique est identique,
    octet pour octet, au relevé versionné ; les sept contrôles passent."""
    path = os.environ.get("PEPFORGE_PSFGEN")
    if not path:
        pytest.skip("PEPFORGE_PSFGEN non déclaré : psfgen figé introuvable")
    toolchain = NamdToolchain(LINUX, psfgen=Path(path))
    assert toolchain.check("psfgen") is None
    output = _run(tmp_path, synthetic_box, NamdWriter(toolchain))
    assert all(r.status is Status.PASS for r in output.results)
    for name in ("systeme.psf", "systeme.pdb", "cellule.namd", "solvate.pgn"):
        assert (tmp_path / "travail/solvatation" / name).read_bytes() == (M8_1 / name).read_bytes()


def _real_box():  # type: ignore[no-untyped-def]
    path = os.environ.get("PEPFORGE_WATER_BOX")
    if not path:
        pytest.skip("PEPFORGE_WATER_BOX non déclaré : boîte déclarée (hors Git) introuvable")
    from pepforge.residues.solvation_rules import water_box_reference

    reference = water_box_reference("charmm_gui_9743015367")
    return read_water_box(Path(path), reference), reference


@pytest.mark.external
@pytest.mark.parametrize("case", [f"cas{n:02d}" for n in range(1, 13)])
def test_v_tiling_equals_direct_cut_on_the_declared_box(case: str) -> None:
    """Test V (Q-M8.0-15, précision 3) : pour les 12 cas, les eaux du pavage sont identiques,
    coordonnée par coordonnée, à celles du découpage direct de la boîte (marge 12 Å)."""
    box, reference = _real_box()
    psf, pdb = read_psf(SOLUTE / f"{case}.psf"), read_psfgen_pdb(SOLUTE / f"{case}.pdb")
    from pepforge.residues.hydrogens import load_ccd_geometry

    steric = load_steric_overlap()
    solute = solvation_checks.solute_atoms(psf, pdb, len(psf.atoms), steric, load_ccd_geometry())
    charge = solvation_checks.solute_charge(psf)
    request = IonRequest(0.15, "SOD", "CLA", 1, -1, 5.0, 5.0, 1)
    direct = solvate_solute(solute, charge, box, 12.0, 14.0, None, request, steric, RULES)
    tiled = solvate_solute(
        solute, charge, box, 12.0, 14.0, reference.tiling, request, steric, RULES
    )
    assert tiled.waters == direct.waters
    assert tiled.ions == direct.ions
    assert tiled.counts == direct.counts


def test_final_density_is_reported_from_the_reread_masses() -> None:
    """Q-M8.0-13 : densité finale rapportée par cas (non jugée), masses du `.psf` relu."""
    psf = read_psf(M8_1 / "systeme.psf")
    mass = sum(float(a.mass) for a in psf.atoms)
    side = read_cell(M8_1 / "cellule.namd").vectors[0][0]
    by_hand = mass / 6.02214076e23 / (side**3 * 1e-24)
    assert solvation_checks.final_density(psf, side, RULES) == pytest.approx(by_hand, rel=1e-12)
