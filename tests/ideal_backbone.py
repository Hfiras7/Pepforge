"""Squelette synthétique à jonctions trans idéales, pour les chaînes construites à la main.

Étape A3 (décision Q-A3-1 de Firas, 28 novembre 2026) : depuis que l'extraction
juge la géométrie de chaque jonction C(i)–N(i+1), les chaînes des tests doivent
avoir une géométrie de jonction normale. Les anciennes aides plaçaient N, CA et
C dans un même plan avec CA(i) et CA(i+1) du même côté (ω ≈ 0°, CA–C–N ≈ 153°),
ce que l'étape A classe, à juste titre, `atypical` (cis non-imide).

Ce que l'aide garantit, et seulement cela :

- les quatre mesures que A2 juge (CA–C–N, O–C–N, C–N–CA et ω) sont **lues** dans
  `structure_geometry.yaml` par `load_geometry_context()`, jamais recopiées, avec la
  classe du résidu i+1 et la référence trans pour la proline ;
- ω vaut 180° : N, C et N(i+1) sont sur l'axe x, CA et O dans le plan xz, CA
  alternativement en +z et en −z d'un résidu au suivant ;
- la distance C–N est celle que donne le test (`gap`), comme avant ;
- les positions sur x sont **inchangées** : N(i) en x, C(i) en x + 2,0 Å, N(i+1)
  en x + 2,0 Å + `gap`, si bien que les composants placés par les tests à côté de
  la chaîne (en y = −3 Å ou y ≥ 2 Å) gardent leurs distances au squelette.

Ce que l'aide ne prétend pas : les longueurs internes N–CA et CA–C (environ 2,0 Å)
découlent des angles de jonction et de l'écart fixe de 2,0 Å entre N et C. Elles
ne sont pas physiques, comme celles des anciennes aides (1,12 Å). Aucune étape ne
les juge : A2 ne mesure que la jonction, et l'étape C exclut les paires d'un même
résidu.
"""

from __future__ import annotations

import math

from pepforge.io.junction_geometry import load_geometry_context

CONTEXT = load_geometry_context()
N_TO_C = 2.0
"""Écart N(i)–C(i) le long de x, celui des anciennes aides (positions des tests conservées)."""

C_O = 1.23
"""Longueur C=O de la chaîne synthétique (non jugée par A2, qui ne mesure que des angles
autour de O)."""


def reference(code: str | None, measure: str) -> float:
    """Valeur de référence trans de A1 pour la classe du résidu `code` (i+1).

    `code=None` (pas de résidu suivant) prend la classe `general`. Une mesure qui
    dépend de ω (`c_n_ca` de la proline) prend sa variante trans.
    """
    geometry = CONTEXT.geometry
    class_name = geometry.residue_classes.get(code, "general") if code else "general"
    grouped = geometry.reference(class_name, measure)
    if grouped is None:
        grouped = geometry.reference(class_name, f"{measure}_trans")
    if grouped is None:
        raise AssertionError(f"aucune référence {measure} pour la classe {class_name}")
    return grouped.value


def backbone_positions(
    code: str, next_code: str | None, x: float, sign: int
) -> dict[str, tuple[float, float, float]]:
    """Positions de N, CA, C et O d'un résidu dont l'azote est en (x, 0, 0).

    `sign` (+1 ou −1) place CA du côté +z ou −z ; il alterne d'un résidu au suivant.
    L'angle C(i−1)–N–CA est celui de la classe de `code` ; CA–C–N(i+1) et
    O–C–N(i+1) celles de la classe de `next_code`.
    """
    at_n = math.radians(180.0 - reference(code, "c_n_ca"))
    at_c = math.radians(180.0 - reference(next_code, "ca_c_n"))
    # Triangle N–CA–C de base N_TO_C : CA à l'intersection des deux demi-droites.
    n_ca = N_TO_C * math.sin(at_c) / math.sin(at_n + at_c)
    ca = (x + n_ca * math.cos(at_n), 0.0, sign * n_ca * math.sin(at_n))
    o_c_n = math.radians(reference(next_code, "o_c_n"))
    o = (x + N_TO_C + C_O * math.cos(o_c_n), 0.0, -sign * C_O * math.sin(o_c_n))
    return {"N": (x, 0.0, 0.0), "CA": ca, "C": (x + N_TO_C, 0.0, 0.0), "O": o}
