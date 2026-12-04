"""Lecture de l'écart entre la figure 2A de Ho et al. 2005 et validation/module05_pro_ring.py.

M5.2.2, décision Q5 de Firas (4 décembre 2026) : la sortie de numérisation et la
superposition sont versionnées (Firas, 9 h 51 UTC). La page 1014 du PDF (fourni par Firas,
non versionné) est rendue à 300 dpi par `pdftoppm -f 4 -l 4 -r 300 -png ho-2005.pdf`.

Cadre du panneau A mesuré sur l'image : x 708,5 px = φ −120°, x 1269 px = φ 0° (axe commun au
panneau C, graduations −120 à 0) ; y 308 px = χ1 60°, y 778 px = χ1 −60°. Rouge = DOWN,
vert-jaune = UP (légende du panneau C). Chaque pixel coloré est comparé au point le plus
proche de la courbe calculée du même pucker (jeu `ho_2005`, N–Cα 1,464).

Usage : python validation/module05_pro_figure2a.py PAGE_300DPI.png
Sorties : validation/results/module05_pro_figure2a.txt et module05_pro_figure2a.png
(superposition : points bleus = calcul). Dépendance : Pillow (hors pyproject : outil de
lecture ponctuel, version écrite dans la sortie).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import PIL
import yaml
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parent.parent
RING = ROOT / "validation" / "results" / "module05_pro_ring.yaml"
TEXT = ROOT / "validation" / "results" / "module05_pro_figure2a.txt"
OVERLAY = ROOT / "validation" / "results" / "module05_pro_figure2a.png"
X0, X1, Y0, Y1 = 708.5, 1269.0, 308.0, 778.0
CROP = (560, 280, 1320, 820)


def main(page: Path) -> int:
    image = Image.open(page).convert("RGB")
    pixels = image.load()
    assert pixels is not None

    def to_deg(x: float, y: float) -> tuple[float, float]:
        return -120 + (x - X0) / (X1 - X0) * 120, 60 - (y - Y0) / (Y1 - Y0) * 120

    found: dict[str, list[tuple[float, float]]] = {"DOWN": [], "UP": []}
    for y in range(int(Y0) + 3, int(Y1) - 3):
        for x in range(int(X0) + 3, int(X1) - 3):
            r, g, b = pixels[x, y]  # type: ignore[misc]
            if r > 150 and g < 90 and b < 90:
                found["DOWN"].append(to_deg(x, y))
            elif g > 150 and 120 < r < 230 and b < 90:
                found["UP"].append(to_deg(x, y))
    points = yaml.safe_load(RING.read_text(encoding="utf-8"))["curves"]["ho_2005"]["points"]
    model = {
        p: [(pt["phi"], s["chi1"]) for pt in points for s in pt["solutions"] if s["pucker"] == p]
        for p in ("UP", "DOWN")
    }
    lines = [
        f"Pillow {PIL.__version__} ; page {page.name} ; pixel = {120 / (X1 - X0):.3f}° en φ, "
        f"{120 / (Y1 - Y0):.3f}° en χ1"
    ]
    for pucker in ("DOWN", "UP"):
        gaps = sorted(
            min(math.hypot(f - m, c - n) for m, n in model[pucker]) for f, c in found[pucker]
        )
        phis = [f for f, _ in found[pucker]]
        chis = [c for _, c in found[pucker]]
        mphi = [m for m, _ in model[pucker]]
        mchi = [n for _, n in model[pucker]]
        lines.append(
            f"{pucker} : {len(gaps)} pixels ; écart au calcul (°) médiane "
            f"{gaps[len(gaps) // 2]:.2f}, 95e centile {gaps[int(0.95 * len(gaps))]:.2f}, max "
            f"{gaps[-1]:.2f} ; figure φ {min(phis):.1f} à {max(phis):.1f}, χ1 {min(chis):.1f} à "
            f"{max(chis):.1f} ; calcul (pas 0,5°) φ {min(mphi):.1f} à {max(mphi):.1f}, χ1 "
            f"{min(mchi):.1f} à {max(mchi):.1f}"
        )
    TEXT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    draw = ImageDraw.Draw(image)
    for pt in points:
        for s in pt["solutions"]:
            x = X0 + (pt["phi"] + 120) / 120 * (X1 - X0)
            y = Y0 + (60 - s["chi1"]) / 120 * (Y1 - Y0)
            draw.ellipse((x - 1.5, y - 1.5, x + 1.5, y + 1.5), fill=(0, 0, 255))
    image.crop(CROP).save(OVERLAY)
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1])))
