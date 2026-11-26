"""Run a batch of calculations: python run_batch.py [batch_calculation.txt]

Scans the listed parameter values, repeats every setting N_calculation times and writes
the tables and a summary into output/<batch_name>/. Nothing is plotted.
See README.md and docs/manual.md.
"""

import sys
from pathlib import Path

from cga.batch import run_batch
from cga.params import read_batch

HERE = Path(__file__).parent


def main(path):
    try:
        n_calculation, batch_name, settings = read_batch(path)
        folder = HERE / settings[0].output_dir / batch_name
        print(
            f"{len(settings)} settings x {n_calculation} repetitions = "
            f"{len(settings) * n_calculation} calculations -> {folder}"
        )
        rows = run_batch(n_calculation, settings, folder, input_file=path)
    except (ValueError, FileExistsError) as err:
        sys.exit(f"error: {err}")
    print(f"done. summary: {folder / 'summary.csv'} ({len(rows)} calculations)")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE / "batch_calculation.txt")
