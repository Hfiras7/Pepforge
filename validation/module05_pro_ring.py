"""Reproduction de la figure 2A de Ho et al. 2005 (χ1 en fonction de φ, Pro trans).

M5.2.2, décision Q5 de Firas (4 décembre 2026, 9 h 28 UTC) : avant tout code du
constructeur, la relation φ–χ1 du cycle de Pro est recalculée par une fonction
**indépendante** du constructeur (aucun import de `pepforge`), puis comparée à la figure.

Modèle (Ho, Coutsias, Seok et Dill 2005, *Protein Sci.* 14, 1011-1018, p. 1014-1016) :
- longueurs fixes du tableau 1 (p. 1013) ;
- trois angles fixes, moyennes UP du tableau 2 (p. 1016) : N–Cα–Cβ, Cα–Cβ–Cγ, Cδ–N–Cα ;
- χ5 = Cδ–N–Cα–Cβ = φ + 60° (N plan, Cα tétraédrique, p. 1012 et fig. 2B) ;
- Cγ sur le cercle d'axe Cα–Cβ ; la fermeture |Cγ–Cδ| = longueur fixe s'écrit
  A cos χ1 + B sin χ1 = D, résolue en forme fermée : deux solutions si |D| ≤ √(A² + B²),
  aucune sinon. (Le script hors dépôt de M5.2.0 balayait χ1 par pas de 0,1° : méthode
  différente, mêmes données.)
- pucker de chaque solution par le signe de χ2 = Cα–Cβ–Cγ–Cδ (UP χ2 > 0, DOWN χ2 < 0 ;
  Ho p. 1012 définit UP χ2 > 10°, DOWN χ2 < −10°, PLANAR entre les deux : rapporté).

Deux jeux sont calculés : `ho_2005` (N–Cα 1,464 Å du tableau 1, celui de la figure) et
`pepforge` (N–Cα 1,468 Å, colonne Proline du tableau 18.3.2.3 d'Engh et Huber, éd. 2012,
p. 482 : décision Q1 de Firas).

Usage : python validation/module05_pro_ring.py
Sorties versionnées : `validation/results/module05_pro_ring.yaml` (courbes au pas de 0,5°,
plage de fermeture, χ1 à φ = −62° et aux φ moyens du tableau 2) et
`validation/results/module05_pro_ring.svg` (tracé au cadre de la figure 2A : φ de −120° à 0°,
χ1 de −60° à 60°). La lecture de l'écart à la figure est rapportée dans le rapport de M5.2.2.
Code de sortie 0. Aucun réseau.
"""

from __future__ import annotations

import math
import platform
from pathlib import Path
from typing import Any

import yaml
from provenance import git_output

ROOT = Path(__file__).resolve().parent.parent
OUTPUT = ROOT / "validation" / "results" / "module05_pro_ring.yaml"
FIGURE = ROOT / "validation" / "results" / "module05_pro_ring.svg"

Vec = tuple[float, float, float]

# Ho et al. 2005, tableau 1 (p. 1013) : longueurs (Å) ; tableau 2 (p. 1016), colonne UP.
HO_LENGTHS = {"CA_CB": 1.530, "CB_CG": 1.501, "CG_CD": 1.513, "CD_N": 1.476}
HO_ANGLES_UP = {"N_CA_CB": 103.7, "CA_CB_CG": 103.8, "CD_N_CA": 111.3}
N_CA = {"ho_2005": 1.464, "pepforge": 1.468}
PUBLISHED = {"UP": (-58.9, -24.9), "DOWN": (-69.8, 27.5)}  # tableau 2 : φ moyen, χ1 moyen
HELIX_PHI = -62.0  # Barlow et Thornton 1988 (conformation `alpha_helix`)
STEP = 0.5


def _sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _mul(a: Vec, k: float) -> Vec:
    return (a[0] * k, a[1] * k, a[2] * k)


def _dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a: Vec) -> Vec:
    return _mul(a, 1.0 / math.sqrt(_dot(a, a)))


def dihedral(p0: Vec, p1: Vec, p2: Vec, p3: Vec) -> float:
    """Dièdre IUPAC (degrés), formule atan2 : sens horaire positif vu le long de p1→p2."""
    b0, b1, b2 = _sub(p0, p1), _sub(p2, p1), _sub(p3, p2)
    b1u = _unit(b1)
    v = _sub(b0, _mul(b1u, _dot(b0, b1u)))
    w = _sub(b2, _mul(b1u, _dot(b2, b1u)))
    return math.degrees(math.atan2(_dot(_cross(b1u, v), w), _dot(v, w)))


def angle(a: Vec, b: Vec, c: Vec) -> float:
    u, v = _unit(_sub(a, b)), _unit(_sub(c, b))
    return math.degrees(math.acos(max(-1.0, min(1.0, _dot(u, v)))))


def _circle(
    axis_from: Vec, axis_to: Vec, ref: Vec, length: float, theta: float
) -> tuple[Vec, Vec, Vec]:
    """Centre et deux vecteurs (a, b) du cercle des points X liés à `axis_to`, à l'angle
    `theta` de `axis_from`–`axis_to`–X : X(χ) = centre + a cos χ + b sin χ, où χ est le
    dièdre ref–axis_from–axis_to–X."""
    u = _unit(_sub(axis_to, axis_from))
    r = _sub(ref, axis_from)
    m = _unit(_sub(r, _mul(u, _dot(r, u))))
    n = _cross(u, m)
    t = math.radians(theta)
    centre = _add(axis_to, _mul(u, -length * math.cos(t)))
    return centre, _mul(m, length * math.sin(t)), _mul(n, length * math.sin(t))


def ring_solutions(phi: float, n_ca: float) -> list[dict[str, float | str]]:
    """Cycles fermés pour φ donné : χ1 à χ5, angles libres, pucker par le signe de χ2."""
    n: Vec = (0.0, 0.0, 0.0)
    ca: Vec = (n_ca, 0.0, 0.0)
    ref: Vec = (0.0, 1.0, 0.0)  # repère arbitraire : seuls les dièdres internes comptent
    centre, a, b = _circle(n, ca, ref, HO_LENGTHS["CA_CB"], HO_ANGLES_UP["N_CA_CB"])
    cb = _add(centre, a)  # dièdre ref–N–Cα–Cβ = 0 (choix du repère)
    chi5 = phi + 60.0
    centre, a, b = _circle(ca, n, cb, HO_LENGTHS["CD_N"], HO_ANGLES_UP["CD_N_CA"])
    # Cδ : dièdre Cβ–Cα–N–Cδ = χ5 (Cδ–N–Cα–Cβ = Cβ–Cα–N–Cδ par symétrie du dièdre).
    cd = _add(
        centre, _add(_mul(a, math.cos(math.radians(chi5))), _mul(b, math.sin(math.radians(chi5))))
    )
    centre, a, b = _circle(ca, cb, n, HO_LENGTHS["CB_CG"], HO_ANGLES_UP["CA_CB_CG"])
    # |centre + a cos χ + b sin χ − Cδ|² = L² ⇔ A cos χ + B sin χ = D (|a| = |b|, a ⊥ b).
    p = _sub(centre, cd)
    big_a, big_b = 2.0 * _dot(p, a), 2.0 * _dot(p, b)
    big_d = HO_LENGTHS["CG_CD"] ** 2 - _dot(p, p) - _dot(a, a)
    radius = math.hypot(big_a, big_b)
    if abs(big_d) > radius:
        return []
    base, half = math.atan2(big_b, big_a), math.acos(big_d / radius)
    found = []
    for chi in (base + half, base - half):
        cg = _add(centre, _add(_mul(a, math.cos(chi)), _mul(b, math.sin(chi))))
        chi2 = dihedral(ca, cb, cg, cd)
        found.append(
            {
                "pucker": "UP" if chi2 > 0 else "DOWN",
                "chi1": round(dihedral(n, ca, cb, cg), 4),
                "chi2": round(chi2, 4),
                "chi3": round(dihedral(cb, cg, cd, n), 4),
                "chi4": round(dihedral(cg, cd, n, ca), 4),
                "chi5": round(dihedral(cd, n, ca, cb), 4),
                "cb_cg_cd": round(angle(cb, cg, cd), 4),
                "cg_cd_n": round(angle(cg, cd, n), 4),
                "cg_cd": round(math.dist(cg, cd), 6),
            }
        )
    return sorted(found, key=lambda s: str(s["pucker"]))


def closure_bounds(n_ca: float) -> list[float]:
    """Bornes exactes de la plage de fermeture (bissection à 1e-9°, depuis φ = −60°)."""

    def edge(inside: float, outside: float) -> float:
        for _ in range(80):
            mid = (inside + outside) / 2.0
            if ring_solutions(mid, n_ca):
                inside = mid
            else:
                outside = mid
        return round(inside, 4)

    return [edge(-60.0, -120.0), edge(-60.0, 0.0)]


def _intervals(values: list[float]) -> list[list[float]]:
    """Intervalles contigus (au pas STEP) d'une liste triée de φ."""
    out: list[list[float]] = []
    for v in values:
        if out and abs(v - out[-1][1] - STEP) < 1e-9:
            out[-1][1] = v
        else:
            out.append([v, v])
    return out


def curve(n_ca: float) -> dict[str, Any]:
    points: list[dict[str, Any]] = []
    phis = [-180.0 + STEP * i for i in range(int(360 / STEP) + 1)]
    closed = []
    for phi in phis:
        sols = ring_solutions(phi, n_ca)
        if sols:
            closed.append(phi)
            points.append({"phi": phi, "solutions": sols})
    by_pucker = {
        pucker: [
            (pt["phi"], s["chi1"])
            for pt in points
            for s in pt["solutions"]
            if s["pucker"] == pucker
        ]
        for pucker in ("UP", "DOWN")
    }
    planar = sorted(
        {pt["phi"] for pt in points for s in pt["solutions"] if abs(float(s["chi2"])) <= 10.0}
    )
    return {
        "n_ca": n_ca,
        "closure_range_grid": [min(closed), max(closed)] if closed else None,
        "closure_bounds_exact": closure_bounds(n_ca),
        "chi1_extremes": {
            p: {"min": min(c for _, c in v), "max": max(c for _, c in v)}
            for p, v in by_pucker.items()
        },
        "planar_by_ho_definition": _intervals(planar),
        "at_helix_phi": ring_solutions(HELIX_PHI, n_ca),
        "at_published_mean_phi": {
            pucker: {
                "phi": phi,
                "chi1_published": chi1,
                "solution": next(s for s in ring_solutions(phi, n_ca) if s["pucker"] == pucker),
            }
            for pucker, (phi, chi1) in PUBLISHED.items()
        },
        "extended_phi_180": ring_solutions(180.0, n_ca),
        "points": points,
    }


def svg(curves: dict[str, dict[str, Any]]) -> str:
    """Tracé au cadre de la figure 2A : φ ∈ [−120, 0], χ1 ∈ [−60, 60], grille de 30°."""
    w, h, x0, y0 = 600.0, 500.0, 60.0, 20.0
    pw, ph = w - x0 - 20.0, h - y0 - 50.0

    def xy(phi: float, chi: float) -> str:
        return f"{x0 + (phi + 120.0) / 120.0 * pw:.2f},{y0 + (60.0 - chi) / 120.0 * ph:.2f}"

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.0f}" height="{h:.0f}" '
        'font-family="sans-serif" font-size="12">',
        f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="none" stroke="black"/>',
    ]
    for k in range(5):
        x = x0 + k * pw / 4
        y = y0 + k * ph / 4
        out.append(f'<line x1="{x:.2f}" y1="{y0}" x2="{x:.2f}" y2="{y0 + ph}" stroke="#ccc"/>')
        out.append(f'<line x1="{x0}" y1="{y:.2f}" x2="{x0 + pw}" y2="{y:.2f}" stroke="#ccc"/>')
        out.append(f'<text x="{x - 12:.2f}" y="{y0 + ph + 16}">{-120 + 30 * k}</text>')
        out.append(f'<text x="{x0 - 30}" y="{y + 4:.2f}">{60 - 30 * k}</text>')
    styles = {
        ("ho_2005", "DOWN"): "stroke:#c00;stroke-width:2",
        ("ho_2005", "UP"): "stroke:#9b0;stroke-width:2",
        ("pepforge", "DOWN"): "stroke:#000;stroke-width:1;stroke-dasharray:4 3",
        ("pepforge", "UP"): "stroke:#000;stroke-width:1;stroke-dasharray:4 3",
    }
    for name, data in curves.items():
        for pucker in ("UP", "DOWN"):
            pts = [
                xy(pt["phi"], s["chi1"])
                for pt in data["points"]
                for s in pt["solutions"]
                if s["pucker"] == pucker and -120.0 <= pt["phi"] <= 0.0
            ]
            out.append(
                f'<polyline fill="none" style="{styles[(name, pucker)]}" points="{" ".join(pts)}"/>'
            )
    out.append(
        f'<text x="{x0}" y="{h - 8}">φ (°) ; χ1 (°). Rouge DOWN, vert UP : N–Cα 1,464 (Ho 2005) ; '
        "tirets : N–Cα 1,468 (EH 2012)</text>"
    )
    out.append("</svg>")
    return "\n".join(out) + "\n"


def main() -> int:
    curves = {name: curve(value) for name, value in N_CA.items()}
    result = {
        "summary": {
            "source": "Ho et al. 2005, Protein Sci. 14, 1011-1018 : tableaux 1 (p. 1013) et 2 "
            "(p. 1016), figure 2A (p. 1014)",
            "step_deg": STEP,
            **{
                name: {
                    "closure_range_grid": data["closure_range_grid"],
                    "closure_bounds_exact": data["closure_bounds_exact"],
                    "chi1_extremes": data["chi1_extremes"],
                    "planar_by_ho_definition": data["planar_by_ho_definition"],
                }
                for name, data in curves.items()
            },
        },
        "environment": {
            "python": platform.python_version(),
            "commit": git_output(ROOT, "rev-parse", "HEAD"),
        },
        "curves": curves,
    }
    OUTPUT.write_text(yaml.safe_dump(result, allow_unicode=True, sort_keys=False), encoding="utf-8")
    FIGURE.write_text(svg(curves), encoding="utf-8")
    print(yaml.safe_dump(result["summary"], allow_unicode=True, sort_keys=False))
    for name, data in curves.items():
        print(
            name, "φ = −62 :", [(s["pucker"], s["chi1"], s["chi2"]) for s in data["at_helix_phi"]]
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
