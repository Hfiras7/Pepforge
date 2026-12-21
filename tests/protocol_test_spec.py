"""`ProtocolSpec` de TEST de l'étape 9 (consigne de Firas du 21 décembre 2026 : « les tests
utilisent un ProtocolSpec de test déclaré comme tel »).

Les valeurs encore en attente (température de l'étude, durées, répliques, graines, contraintes,
ordre PME) portent la source « TEST » : elles ne valent pour aucune étude. Les réglages tranchés
par Firas reprennent leur source d'arbitrage.
"""

from __future__ import annotations

from typing import Any

from pepforge.config import ProtocolSpec, SourcedValue

TEST = "TEST : ProtocolSpec de test (M9.1), valeur non retenue pour une étude"
FIRAS = "arbitrage de Firas du 21 décembre 2026"


def make_test_spec(**over: Any) -> ProtocolSpec:
    """Spec complète de test ; `over` remplace des champs (valeurs `SourcedValue` ou `None`)."""
    values: dict[str, Any] = {
        "purpose": "test",
        "temperature_kelvin": SourcedValue(300.0, TEST),
        "pressure_bar": SourcedValue(1.01325, f"{FIRAS}, Q-M9-3 ; guide NAMD p. 97"),
        "timestep_fs": SourcedValue(2.0, f"{FIRAS}, Q-M9-4 ; guide NAMD p. 88"),
        "langevin_damping_per_ps": SourcedValue(5.0, f"{FIRAS}, Q-M9-5 ; Huang 2017 suppl. p. 46"),
        "piston_period_fs": SourcedValue(200.0, f"{FIRAS}, Q-M9-7 ; guide NAMD p. 97"),
        "piston_decay_fs": SourcedValue(100.0, f"{FIRAS}, Q-M9-7 ; guide NAMD p. 98"),
        "pme_grid_spacing_angstrom": SourcedValue(1.0, f"{FIRAS}, Q-M9-7 ; guide NAMD p. 59"),
        "pme_interp_order": SourcedValue(4, f"{TEST} (ordre à déterminer, Q-M9-25)"),
        "pairlistdist_angstrom": SourcedValue(14.0, f"{FIRAS}, Q-M9-8 (a) ; guide NAMD p. 197"),
        "minimization_steps": SourcedValue(
            10000, f"{FIRAS}, Q-M9-26 (pratique du générateur, step4_equilibration.inp l. 143)"
        ),
        "minimization_seed": SourcedValue(7, TEST),
        "nvt_ps": SourcedValue(0.2, TEST),
        "npt_ps": SourcedValue(0.4, TEST),
        "production_ps": SourcedValue(0.2, TEST),
        "replicas": SourcedValue(2, TEST),
        "seeds": SourcedValue(
            [
                {"nvt": 11, "npt": 12, "production": 13},
                {"nvt": 21, "npt": 22, "production": 23},
            ],
            TEST,
        ),
        "position_restraints": SourcedValue("none", f"{TEST} (Q-M9-6 en attente)"),
        "output_energies_steps": SourcedValue(10, TEST),
        "output_xst_steps": SourcedValue(10, TEST),
        "output_dcd_steps": SourcedValue(20, TEST),
        "output_restart_steps": SourcedValue(100, TEST),
        "output_pairlists_steps": SourcedValue(10, TEST),
        "throughput_reference": SourcedValue("aucune : spec de test", TEST),
    }
    values.update(over)
    return ProtocolSpec(**values)
