"""Compare size laws and placement orders by how often placement fails.

Usage: python tools/compare_size_laws.py [seeds]

For every combination of size law, placement order, coverage, mean size and relative
spread (cv = width / mean) it runs `seeds` calculations (default 3) and reports
  fail rate       share of runs that did not reach the coverage window within the
                  budget of 100000 tried positions (jammed or out of budget)
  rejection rate  share of tried positions that clashed, over the runs that succeeded
The mean and standard deviation are the same for all laws, so the comparison is fair.
Results are also written to output/compare_size_laws.csv.
"""

import csv
import sys
import warnings
from itertools import product
from pathlib import Path

import numpy as np

from cga.params import Parameters
from cga.patches import place_patches
from cga.sizes import DISTRIBUTIONS

ORDERS = ("largest_first", "random")
COVERAGES = (0.4, 0.55, 0.65)
MEANS = (0.1,)
CVS = (0.25, 0.6)
BUDGET = 100_000  # tried positions per run; hitting it counts as a failure


def run(job):
    kind, order, area, mean, cv, seed = job
    warnings.simplefilter("ignore")
    p = Parameters(
        area_covered=area,
        average_patch_size=mean,
        distribution_width=cv * mean,
        size_distribution=kind,
        placement_order=order,
        max_failed_draws=5_000,
        until_target=False,
        max_attempts=BUDGET,
    )
    pl = place_patches(p, np.random.default_rng(seed))
    return job, pl.status == "reached", 1 - len(pl.sizes) / max(pl.attempts, 1)


def main(seeds):
    jobs = list(product(DISTRIBUTIONS, ORDERS, COVERAGES, MEANS, CVS, range(seeds)))
    results = []
    for n, job in enumerate(jobs, 1):
        results.append(run(job))
        if n % 20 == 0:
            print(f"  {n}/{len(jobs)} runs done", flush=True)

    def summarize(select):
        rows = [(ok, rej) for job, ok, rej in results if select(job)]
        fail = 1 - np.mean([ok for ok, _ in rows])
        rej = [r for ok, r in rows if ok]
        return fail, (np.mean(rej) if rej else float("nan"))

    out = Path(__file__).parent.parent / "output"
    out.mkdir(exist_ok=True)
    table = []
    print(
        f"{len(jobs)} runs: {len(DISTRIBUTIONS)} laws x {len(ORDERS)} orders x "
        f"{len(COVERAGES)} coverages x {len(MEANS)} means x {len(CVS)} cv x {seeds} seeds"
    )
    header = (
        ["order", "law", "fail_all"]
        + [f"fail_A{a}" for a in COVERAGES]
        + [f"fail_cv{c}" for c in CVS]
        + ["rejection"]
    )
    print("\n" + "  ".join(f"{h:>13}" for h in header))
    for order, kind in product(ORDERS, DISTRIBUTIONS):
        sel = lambda j, k=kind, o=order: j[0] == k and j[1] == o
        fail_all, rejection = summarize(sel)
        by_area = [
            summarize(lambda j, s=sel, a=a: s(j) and j[2] == a)[0] for a in COVERAGES
        ]
        by_cv = [summarize(lambda j, s=sel, c=c: s(j) and j[4] == c)[0] for c in CVS]
        row = [order, kind, fail_all, *by_area, *by_cv, rejection]
        table.append(row)
        print(
            "  ".join(f"{v:>13}" if isinstance(v, str) else f"{v:>13.3f}" for v in row)
        )
    with open(out / "compare_size_laws.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(table)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
