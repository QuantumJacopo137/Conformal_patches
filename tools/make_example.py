"""Build the example shown on the repository front page.

Writes docs/example/index.html (the interactive plot, served by GitHub Pages),
docs/example/patches.csv and docs/example/preview.png (static picture for the README).
Run: python tools/make_example.py
"""

import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon

from cga.params import Parameters
from cga.patches import circle_samples, patch_circle, place_patches, write_patches
from cga.plotting import patch_figure

OUT = Path(__file__).parent.parent / "docs" / "example"
BLUE, BLACK = "#2b38ff", "#000000"  # Hylleraas colours used in the plot

P = Parameters(
    area_covered=0.45,
    average_patch_size=0.08,
    distribution_width=0.03,
    seed=1,
)


def preview(placement, path, view=(0.45, -0.75, 0.5)):
    """Orthographic picture of the front hemisphere seen along `view`."""
    z = np.array(view, float) / np.linalg.norm(view)
    x = np.cross([0, 0, 1], z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    fig, ax = plt.subplots(figsize=(6, 6), dpi=150)
    ax.add_patch(Circle((0, 0), 1, fc="#e8ecf5", ec=BLACK, lw=0.8))
    height, radius = patch_circle(placement.sizes)
    for c, b, h, R in zip(placement.centres, placement.sizes, height, radius):
        ring = circle_samples(c * h, R, c, 80)
        depth = ring @ z
        if depth.max() <= 0:
            continue  # behind the sphere
        xy = np.stack([ring @ x, ring @ y], axis=1)
        hidden = depth < 0  # push the hidden part of the rim onto the horizon
        xy[hidden] /= np.linalg.norm(xy[hidden], axis=1, keepdims=True)
        ax.add_patch(Polygon(xy, fc=BLUE, ec=BLACK, lw=0.5))
    ax.set(xlim=(-1.02, 1.02), ylim=(-1.02, 1.02), aspect="equal")
    ax.axis("off")
    fig.savefig(path, bbox_inches="tight", transparent=False, facecolor="white")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    placement = place_patches(P, np.random.default_rng(P.seed))
    elapsed = time.perf_counter() - start
    write_patches(OUT / "patches.csv", placement, P.seed, P.area_covered)
    patch_figure(placement, P, elapsed).write_html(OUT / "index.html")
    preview(placement, OUT / "preview.png")
    print(placement.status, len(placement.sizes), "patches, covered", placement.covered)


if __name__ == "__main__":
    main()
