# CGA: random non-intersecting patches on the unit sphere

Places random circular patches on a unit sphere until a requested fraction of its area
is covered, with no two patches touching. Whether two patches clash is decided with 3D
conformal geometric algebra (CGA): each patch is a small sphere centred on the unit
sphere, and the sphere-sphere meet tells whether two of them intersect. The result is a
table of patches and an interactive 3D plot with the patches filled in. A second program
runs whole batches of calculations over scanned parameter values, without plotting.

## Example

[![264 patches covering 43% of the unit sphere](docs/example/preview.png)](https://quantumjacopo137.github.io/Conformal_patches/example/)

**[Open the interactive 3D plot](https://quantumjacopo137.github.io/Conformal_patches/example/)**
(rotate, zoom, hover a patch, opacity slider). The picture is a static preview of it:
264 non-touching patches covering 43% of the unit sphere, lognormal sizes with mean 0.08
and width 0.03, `area_covered = 0.45`, `seed = 1`. The table is in
[`docs/example/patches.csv`](docs/example/patches.csv); rebuild everything with
`python tools/make_example.py`.

## What is where

| Path | Contents |
|---|---|
| `input_parameter.txt` | All settings of a run, with a one-line reminder per parameter. Edit this. |
| `run_patches.py` | Single calculation with interactive plot: `python run_patches.py` |
| `batch_calculation.txt` | Settings of a batch: same parameters, any of them can be a list to scan, plus `N_calculation` repetitions. |
| `run_batch.py` | Batch of calculations, no plots: `python run_batch.py` |
| `src/cga/patches.py` | Geometry and algorithm: CGA clash test, patch placement, CSV output |
| `src/cga/params.py` | Reads and validates `input_parameter.txt` and `batch_calculation.txt` |
| `src/cga/sizes.py` | The patch size laws (lognormal, gamma, weibull, pareto, gaussian) |
| `tools/compare_size_laws.py` | Compares laws and placement orders by failure rate |
| `tools/make_example.py` | Rebuilds the example in `docs/example/` shown above |
| `src/cga/batch.py` | Runs a batch, names the result files, writes the summary |
| `src/cga/plotting.py` | Builds the interactive Plotly figure |
| `tests/` | pytest suite (includes a kingdon cross-check of the clash test) |
| `docs/manual.md` | Quick start and a full explanation of every parameter |
| `docs/cga_3d_foundations.md`, `docs/sphere_intersections_cga.md` | The CGA theory the code follows |
| `output/` | Results (created on first run): `patches.csv` and `patches.html` for a single run, `output/<batch_name>/` for a batch |
| `CLAUDE.md` | Conventions for working on the code with Claude Code |

## Install

```
conda env create -f environment.yml     # full environment, then: conda activate cga
pip install -e .
```

or, in any Python 3.11+ environment:

```
pip install -r requirements.txt
pip install -e .
```

Dependencies are listed in `requirements.txt` (run and test) and `environment.yml`
(conda, with extra tools for CGA experiments).

## Run

```
python run_patches.py                 # reads input_parameter.txt
python run_patches.py other_input.txt # or another parameter file
python run_batch.py                   # batch, reads batch_calculation.txt, no plot
python -m pytest                      # tests
```

## How it works, in short

1. Everything lives on the unit sphere (radius 1, area 4π).
2. Patch sizes come from a chosen law (lognormal by default) with mean `average_patch_size`
   and standard deviation `distribution_width`. All sizes are drawn first, until their total
   area reaches the target, then placed largest first at random points. Its small sphere cuts a cap of area π·b² on the sphere.
3. The candidate is rejected if its sphere meets a kept one (CGA test) or if it would
   push the covered area past the top of the accepted window. Otherwise it is kept.
4. The run stops once the covered area enters the window around `area_covered`.
5. A batch repeats this for every combination of the scanned values, `N_calculation` times
   each, and saves one table per calculation plus a `summary.csv`.

Theory and details: `docs/manual.md`, and the two guides in `docs/`.
