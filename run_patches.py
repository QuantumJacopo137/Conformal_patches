"""Run a patch calculation: python run_patches.py [input_parameter.txt]

Reads the parameters, places non-intersecting patches on the unit sphere, writes
the CSV table and the interactive HTML plot. See README.md and docs/manual.md.
"""

import sys
import time
from pathlib import Path

import numpy as np

from cga.params import read_parameters
from cga.patches import place_patches, write_patches
from cga.plotting import patch_figure

HERE = Path(__file__).parent


def main(path):
    try:
        p = read_parameters(path)
    except ValueError as err:
        sys.exit(f"error: {err}")
    start = time.perf_counter()
    placement = place_patches(p, np.random.default_rng(p.seed))
    time_elapsed = time.perf_counter() - start

    out = HERE / p.output_dir
    out.mkdir(exist_ok=True)
    write_patches(out / p.output_csv, placement, p.seed, p.area_covered)
    fig = patch_figure(placement, p, time_elapsed)
    fig.write_html(out / p.output_html)

    print(
        f"{placement.status}: {len(placement.sizes)} patches, "
        f"area covered {placement.covered:.4f} (requested {p.area_covered:g}), "
        f"{placement.attempts} candidates, {time_elapsed:.2f} s"
    )
    print(f"wrote {out / p.output_csv} and {out / p.output_html}")
    if p.open_plot:
        fig.show()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE / "input_parameter.txt")
