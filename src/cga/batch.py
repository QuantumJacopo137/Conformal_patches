"""Batch of calculations: scan settings, repeat each, save tables and a summary."""

import csv
import shutil
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

from cga.params import Parameters
from cga.patches import place_patches, write_patches

# Parameters stored per calculation in summary.csv (everything that affects a run).
SUMMARY_PARAMETERS = [
    f.name
    for f in fields(Parameters)
    if f.name not in {"seed", "output_dir", "output_csv", "output_html", "open_plot"}
]


def calculation_name(calc_id, p, repetition, id_width=4):
    """File stem that carries the calculation id and the main parameters.

    Example: id0007_area0.3_thr0.1_sym_size0.05_width0.01_lognormal_lf_buf0.003_rep2
    (`sym` = symmetric window, `exc` = excess only; `lf` = largest first, `rnd` = random).
    """
    mode = "exc" if p.only_excess_area else "sym"
    return (
        f"id{calc_id:0{id_width}d}_area{p.area_covered:g}_thr{p.threshold_area_covered:g}"
        f"_{mode}_size{p.average_patch_size:g}_width{p.distribution_width:g}"
        f"_{p.size_distribution}_{'lf' if p.placement_order == 'largest_first' else 'rnd'}"
        f"_buf{p.collision_buffer:g}_rep{repetition}"
    )


def run_batch(n_calculation, settings, folder, input_file=None, log=print):
    """Run n_calculation repetitions of every setting and write everything to `folder`.

    Repetition k of a setting uses seed + k. Each calculation writes a CSV named by
    `calculation_name`; `summary.csv` lists id, parameters, results and file name for
    all of them, and a copy of the batch input is stored as `batch_input.txt`. Nothing
    is plotted. Refuses to reuse an existing folder. Returns the summary rows.
    """
    folder = Path(folder)
    if folder.exists():
        raise FileExistsError(f"{folder} already exists; choose another batch_name")
    folder.mkdir(parents=True)
    total = len(settings) * n_calculation
    id_width = max(4, len(str(total)))
    rows, calc_id = [], 0
    for p in settings:
        for rep in range(n_calculation):
            calc_id += 1
            run = replace(p, seed=p.seed + rep)
            start = time.perf_counter()
            placement = place_patches(run, np.random.default_rng(run.seed))
            elapsed = time.perf_counter() - start
            name = calculation_name(calc_id, run, rep, id_width) + ".csv"
            write_patches(folder / name, placement, run.seed, run.area_covered)
            rows.append(
                {
                    "id": calc_id,
                    "repetition": rep,
                    "seed": run.seed,
                    **{k: getattr(run, k) for k in SUMMARY_PARAMETERS},
                    "n_patches": len(placement.sizes),
                    "area_covered_achieved": placement.covered,
                    "status": placement.status,
                    "candidates": placement.attempts,
                    "time_s": round(elapsed, 3),
                    "file": name,
                }
            )
            log(
                f"[{calc_id}/{total}] {name}: {placement.status}, "
                f"{len(placement.sizes)} patches, area {placement.covered:.4f}, "
                f"{elapsed:.2f} s"
            )
    with open(folder / "summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if input_file is not None:
        shutil.copy(input_file, folder / "batch_input.txt")
    return rows
