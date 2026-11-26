# Manual

## Quick start

1. Install (see `README.md`): `pip install -r requirements.txt && pip install -e .`
2. Edit `input_parameter.txt`, for example set `area_covered = 0.3`.
3. Run `python run_patches.py`. A second file can be given: `python run_patches.py my_input.txt`.
4. Results go to `output/`: `patches.csv` (table) and `patches.html` (interactive 3D plot,
   opened in the browser if `open_plot = True`). The console prints status, number of
   patches, area covered and time.

## Batch calculations (quick start)

1. Edit `batch_calculation.txt`: give a list for every parameter you want to scan, e.g.
   `area_covered = [0.1, 0.2, 0.3, 0.4, 0.5]`, and set `N_calculation`.
2. Run `python run_batch.py` (or `python run_batch.py other_batch.txt`).
3. Find the results in `output/<batch_name>/`. Nothing is plotted. See "Batch" below.

## Input file

`input_parameter.txt` is read like Python code: `name = value  # comment`. Booleans are
`True`/`False`, text is quoted, `1_000_000` is allowed, and `#` starts a comment. Only plain
values are accepted (nothing is executed). A missing parameter keeps its default, an unknown
name or a bad value stops the run with a message naming the line.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `area_covered` | 0.3 | Target covered fraction of the unit sphere area, in (0, 0.7]; above 0.7 the run is refused (square tiling limit almost reached). 0.3 means 30% of 4π. |
| `threshold_area_covered` | 0.1 | Relative width of the accepted window, in (0, 1]. See below. |
| `only_excess_area` | False | Chooses the shape of the window. See below. |
| `average_patch_size` | 0.05 | Mean radius b of the small spheres (the mean of the size law), in (0, √2). A patch of size b covers area π·b², a fraction b²/4 of the sphere. Keep it well below 1. |
| `distribution_width` | 0.01 | Standard deviation of the patch size, for every size law. 0 gives equal patches. |
| `size_distribution` | "lognormal" | Law of the patch sizes. Options, best first: `lognormal`, `gamma`, `weibull`, `pareto`, `gaussian`. See "Size distributions". |
| `placement_order` | "largest_first" | `largest_first`: all sizes are drawn first and placed from the largest down, so the placed sizes follow the law exactly. `random`: size and position are drawn together, faster but the placed sizes lean small. |
| `collision_buffer` | 0.003 | Extra room between patches. It is added to every small-sphere radius in the clash test only, so the small spheres of two patches stay more than 2 × `collision_buffer` apart. Areas, the window and the plot circles use the drawn sizes without it. 0 switches it off. |
| `until_target` | True | True: keep drawing until the window is reached. False: stop after `max_attempts` candidates. |
| `max_attempts` | 1000000 | Candidate cap, used only when `until_target = False`. |
| `max_failed_draws` | 50000 | Safety stop. This many rejected candidates in a row means the sphere is jammed. It applies in both modes. |
| `seed` | 0 | Random seed. The same seed and parameters give the same result. |
| `output_dir` | "output" | Results folder, relative to the project. |
| `output_csv` | "patches.csv" | Name of the patch table. |
| `output_html` | "patches.html" | Name of the plot. |
| `open_plot` | True | Open the plot in the browser when the run ends. Set False to generate plots without opening them, e.g. for a series of runs with different `seed` or `output_html`. |

### The accepted window

With A = `area_covered` and t = `threshold_area_covered`:

- `only_excess_area = True`: the total covered area must end in (A, A·(1 + t)).
- `only_excess_area = False`: it must end in (A·(1 − t/2), A·(1 + t/2)).

The run stops as soon as the total enters the window, and no patch is accepted that
would push the total above its upper edge, so it never overshoots. Because patches are
added one at a time, the final value is usually just above the lower edge.

The window must be wider than a typical patch, otherwise the last steps may never fit.
The program warns when the window is narrower than one average patch (fraction b²/4).
Widen `threshold_area_covered` or shrink `average_patch_size`.

## Size distributions

Every law is parametrised by the same two inputs: `average_patch_size` is its mean and
`distribution_width` its standard deviation. The program solves for each law's own shape
parameters from those two numbers, so you can change `size_distribution` without
re-tuning. The shape depends only on the relative spread cv = width / mean. Options in
order of recommendation:

| # | `size_distribution` | Shape | Use it when |
|---|---|---|---|
| 1 | `lognormal` | Positive, right-skewed, a tail of larger patches | Default. Sizes come from multiplicative growth or fragmentation, the most common empirical law for grains, droplets, islands and domains. |
| 2 | `gamma` | Positive, right-skewed, lighter tail than lognormal | Like lognormal but large patches should be rarer. |
| 3 | `weibull` | Positive, flexible, can be nearly symmetric at small cv | Fragmentation or failure statistics. Needs cv < 15. |
| 4 | `pareto` | Power-law tail: many small patches, rare very large ones | Scale-free systems. The tail is heavy, so keep the mean small enough that large patches still fit. |
| 5 | `gaussian` | Symmetric | Only for narrow distributions (cv below about 0.2). It can give non-positive sizes, which are redrawn, so for large cv the mean shifts up slightly. |

The side panel of the plot draws the chosen law (matching curve) over the histogram of the
placed sizes.

### Why `largest_first`

With `placement_order = "random"` each candidate is size and position together. Large
patches need more free room, so they are rejected more often as the sphere fills, and the
placed sizes drift below the distribution. For lognormal with mean 0.1 and width 0.05 the
placed mean was 0.081 at 30% coverage and 0.065 at 50%. With `largest_first` all sizes are
drawn first, until their areas sum into the window, then placed from the largest down.
Nothing is filtered by size, so the placed mean stays at 0.10 and the coverage is the sum of
the drawn areas. Large patches go in while there is room, small ones fill the gaps, and the
sphere also reaches higher coverage before jamming.

`largest_first` always starts from the whole size list, so a jam shows up as the first big
patch that cannot be placed. A `jammed` result then means that coverage is not reachable for
that size distribution, and a lower `area_covered` or `distribution_width` is the remedy.

## Which settings fail least (`tools/compare_size_laws.py`)

`python tools/compare_size_laws.py [seeds]` runs every law in both placement orders over a
grid of coverages (0.4, 0.55, 0.65) and relative spreads cv = width / mean (0.25, 0.6), with
mean 0.1 and the same mean and width for all laws. A run fails if it does not reach the
coverage window within 100000 tried positions. Results are saved to
`output/compare_size_laws.csv`. With 3 seeds (18 runs per row) it gave:

| order | law | runs failed | fail at A=0.65 | fail at cv=0.25 | fail at cv=0.6 |
|---|---|---|---|---|---|
| largest_first | gaussian | 1 of 18 | 17% | 11% | 0% |
| largest_first | lognormal | 2 of 18 | 33% | 22% | 0% |
| largest_first | gamma | 2 of 18 | 33% | 22% | 0% |
| largest_first | weibull | 2 of 18 | 33% | 22% | 0% |
| largest_first | pareto | 3 of 18 | 50% | 33% | 0% |
| random | gamma | 6 of 18 | 100% | 33% | 33% |
| random | weibull | 6 of 18 | 100% | 33% | 33% |
| random | gaussian | 6 of 18 | 100% | 33% | 33% |
| random | lognormal | 8 of 18 | 100% | 56% | 33% |
| random | pareto | 11 of 18 | 100% | 67% | 56% |

Reading it:

- **Order matters most.** `largest_first` fails in 1 to 3 runs of 18, `random` in 6 to 11. At
  coverage 0.65 random order failed every time.
- **Law matters little.** The laws within `largest_first` differ by one or two runs, which
  is within noise for 18 runs. `pareto` is the worst in both orders, as expected from its
  few very large patches. The Gaussian looks best because it has no large-size tail; it is
  also the least realistic law for sizes.
- **A wide spread packs better.** With cv = 0.6, `largest_first` never failed, even at 0.65.
  With narrow spreads (cv = 0.25) the patches are nearly equal and the sphere jams earlier, as
  for equal discs. For high coverage use a larger `distribution_width`.
- The rejection rate was 84% to 91% for all combinations among the runs that succeeded, so it
  does not separate them.

## What the program does

- **Patch.** A random point on the unit sphere plus a size b. The small sphere of radius b
  centred there cuts a circle on the unit sphere. The cap inside it has area exactly π·b².
- **Clash test (CGA).** Each small sphere is a dual vector s = F(c) − (b²/2)·n, with b
  replaced by b + `collision_buffer` in this test. For two
  spheres with radii a and b the inner product is g = s_A·s_B = (a² + b² − d²)/2, with d
  the distance between centres. They are separate when g < −a·b. Everything else
  (crossing, touching, one inside the other) counts as a clash. The square of the meet,
  (s_A∧s_B)² = g² − a²b², is negative for crossing spheres, but it is also positive when one
  sphere contains the other, so the sign of g is what is tested.
- **Buffer.** With the buffer β, a candidate is accepted only if d > (a + β) + (b + β), so
  the gap between the two small spheres exceeds 2β. Covered area is still summed from the
  drawn sizes, so a larger buffer fills the sphere less densely, not differently.
- **Conservative test.** Spheres are compared, not the circles themselves, so a few
  placements that would just fit are rejected. Accepted circles are guaranteed disjoint.
- **Loop, `largest_first`.** Draw sizes from the chosen law until the sum of π·b² / 4π enters
  the window (a size that would overshoot the top is dropped). Sort them from large to small.
  For each one draw random points until one passes the clash test, or stop as `jammed` after
  `max_failed_draws` clashing points in a row.
- **Loop, `random`.** Draw a size and a point together. Reject the candidate if it clashes or
  overshoots the window, then draw again. Accept it otherwise and add its area.

## Limits to expect

Random placement stops fitting new patches at roughly 60% coverage, whatever the
patch size. `area_covered` above 0.7 is refused ("square tiling limit almost
reached"). Between 0.6 and 0.7 the program warns, and the run usually ends as `jammed` after
`max_failed_draws` rejections, with whatever coverage was reached. A jammed run can take
tens of seconds. 

Run status printed at the end: `reached` (window hit), `jammed` (no room found for a patch),
`max_attempts` (cap hit with `until_target = False`) or `window_missed` (the drawn sizes cannot be
summed into the window, usually a window narrower than the smallest patches).

## Outputs

`output/patches.csv`: header comment lines (`R_big=1`, requested and achieved area, number
of patches, seed), then one row per patch:

```
index,theta,phi,r_patch
```

`theta` is the polar angle from +z in [0, π], `phi` the azimuth in (−π, π], both in radians,
`r_patch` the patch size b of that row. Position on the unit sphere:
(sinθ cosφ, sinθ sinφ, cosθ). Read it back with `cga.patches.read_patches`.

`output/patches.html`: interactive Plotly figure (rotate, zoom, hover), in the Hylleraas
Centre colours. Left: the unit sphere (sky blue, fully opaque at the start) with every patch
filled in blue and outlined in black. A slider under the view sets the sphere opacity, so
a value below 1 shows the far side through it. "Patches" in the legend hides or shows the
patches, "Patch centres" toggles the centre points, and hovering an outline shows the
patch index, angles, size and circle radius. Right: a "Run summary" table (patches, area
covered, requested area, window and mode, `average_patch_size`, `distribution_width`,
`collision_buffer`, candidates drawn, `Time_elapsed`, status) and the "Patch size
distribution" panel with the size law used and the sizes actually placed.

## Batch

`batch_calculation.txt` uses the same `name = value  # comment` format and the same
parameters as `input_parameter.txt`, with three differences:

- `N_calculation` (default 1): how many times every setting is repeated.
- `batch_name` (default "batch"): results go to `output/<batch_name>/`. The program refuses
  to use a folder that already exists, so nothing is overwritten. Choose a new name per batch.
- Any parameter may be a list or tuple of values to scan, such as `area_covered = [0.1, 0.2, 0.3]`.
  A single number is used as it is. Every combination of the listed values is run, so
  `area_covered` with 3 values and `average_patch_size` with 2 values gives 6 settings.
  With `N_calculation = 4` that is 24 calculations.

`seed` is the base seed and must be a single number: repetition k of every setting uses
`seed + k`, so repetitions differ and the batch can be reproduced. `output_dir` must be a single
value too. `output_csv`, `output_html` and `open_plot` are not available because a batch
does not plot and names its files itself. Bad values or unknown names stop the batch before
it starts, with the line number.

### Batch outputs

Everything is in `output/<batch_name>/`:

| File | Contents |
|---|---|
| `id0007_area0.3_thr0.1_sym_size0.05_width0.01_buf0.003_rep2.csv` | One table per calculation, same format as `patches.csv`. |
| `summary.csv` | One row per calculation: id, repetition, seed, all parameters, number of patches, area achieved, status, candidates drawn, time, file name. |
| `batch_input.txt` | Copy of the batch input that produced the folder. |

The file name reads: `id` = calculation number (counting through the scan, repetitions
innermost), `area` = `area_covered`, `thr` = `threshold_area_covered`, `sym` or `exc` = window
mode (`only_excess_area` False or True), `size` = `average_patch_size`, `width` =
`distribution_width`, `buf` = `collision_buffer`, `rep` = repetition number starting at 0.
Parameters not in the name (such as `until_target`) are in `summary.csv` and `batch_input.txt`.
