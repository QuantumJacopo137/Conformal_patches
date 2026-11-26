"""Readers for input_parameter.txt and batch_calculation.txt.

The file is parsed as Python assignments (`name = value  # comment`), so comments,
booleans, numbers and strings work exactly as in code. Only literals are accepted,
nothing is executed.
"""

import ast
from dataclasses import dataclass, fields
from itertools import product
from pathlib import Path

from cga.sizes import DISTRIBUTIONS, shape_parameters


@dataclass(frozen=True)
class Parameters:
    area_covered: float = 0.3  # target covered fraction of the unit sphere area
    threshold_area_covered: float = 0.1  # relative width of the accepted window
    only_excess_area: bool = False  # True: window (A, A(1+t)); False: A(1 -/+ t/2)
    average_patch_size: float = 0.05  # mean radius of the small spheres
    distribution_width: float = 0.01  # standard deviation of the patch size
    size_distribution: str = "lognormal"  # size law, see cga.sizes (best first)
    placement_order: str = "largest_first"  # or "random" (biased to small sizes)
    until_target: bool = True  # no attempt cap, run until the window is reached
    collision_buffer: float = 0.003  # extra radius in the clash test (gap = 2x)
    max_attempts: int = 1_000_000  # candidate cap, used if until_target is False
    max_failed_draws: int = 50_000  # rejected draws in a row that mean "jammed"
    seed: int = 0  # random seed
    output_dir: str = "output"  # folder for the results
    output_csv: str = "patches.csv"  # file name of the patch table
    output_html: str = "patches.html"  # file name of the interactive plot
    open_plot: bool = True  # open the plot in the browser

    def __post_init__(self):
        for f in fields(self):
            value = getattr(self, f.name)
            allowed = (int, float) if f.type is float else (f.type,)
            if type(value) not in allowed:  # exact type, so True is not a number
                raise ValueError(f"{f.name} must be {f.type.__name__}, got {value!r}")
        if self.area_covered > 0.7:
            raise ValueError(
                f"area_covered = {self.area_covered:g} refused: above 0.7 "
                "(square tiling limit almost reached)"
            )
        if not 0 < self.area_covered:
            raise ValueError("area_covered must be in (0, 0.7]")
        if not 0 < self.threshold_area_covered <= 1:
            raise ValueError("threshold_area_covered must be in (0, 1]")
        if not 0 < self.average_patch_size < 2**0.5:
            raise ValueError("average_patch_size must be in (0, sqrt(2))")
        if self.collision_buffer < 0:
            raise ValueError("collision_buffer must be >= 0")
        if self.distribution_width < 0:
            raise ValueError("distribution_width must be >= 0")
        if self.size_distribution not in DISTRIBUTIONS:
            raise ValueError(f"size_distribution must be one of {DISTRIBUTIONS}")
        if self.placement_order not in ("largest_first", "random"):
            raise ValueError("placement_order must be 'largest_first' or 'random'")
        if self.distribution_width > 0:  # surfaces unreachable shapes early
            shape_parameters(
                self.size_distribution, self.average_patch_size, self.distribution_width
            )
        if self.max_attempts < 1 or self.max_failed_draws < 1:
            raise ValueError("max_attempts and max_failed_draws must be >= 1")


def _read_assignments(path, allowed):
    """Parse `name = literal` lines into a dict; only names in `allowed` are accepted."""
    tree = ast.parse(Path(path).read_text(), filename=str(path))
    values = {}
    for node in tree.body:
        if not (
            isinstance(node, ast.Assign)
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
        ):
            raise ValueError(f"{path}:{node.lineno}: expected `name = value`")
        name = node.targets[0].id
        if name not in allowed:
            raise ValueError(f"{path}:{node.lineno}: unknown parameter '{name}'")
        values[name] = ast.literal_eval(node.value)
    return values


def read_parameters(path):
    """Parse `path` into a Parameters object. Missing names keep their defaults."""
    values = _read_assignments(path, {f.name for f in fields(Parameters)})
    return Parameters(**values)


# Parameters that make no sense in a batch (no plot, files are named automatically).
NOT_IN_BATCH = {"output_csv", "output_html", "open_plot"}


def read_batch(path):
    """Parse a batch file. Returns (N_calculation, batch_name, list of Parameters).

    Any Parameters name may be a single value or a list/tuple of values to scan. The
    settings are the Cartesian product of all listed values, in Parameters field order
    with the last parameter varying fastest. `seed` is the base seed: repetition k of
    every setting uses seed + k, so it must be a single number.
    """
    names = [f.name for f in fields(Parameters) if f.name not in NOT_IN_BATCH]
    raw = _read_assignments(path, set(names) | {"N_calculation", "batch_name"})
    n_calculation = raw.pop("N_calculation", 1)
    batch_name = raw.pop("batch_name", "batch")
    if type(n_calculation) is not int or n_calculation < 1:
        raise ValueError("N_calculation must be an integer >= 1")
    if type(batch_name) is not str or not batch_name.isidentifier():
        raise ValueError("batch_name must be a text of letters, digits and _")
    axes = {}
    for name in names:
        if name in raw:
            value = raw[name]
            axes[name] = list(value) if isinstance(value, (list, tuple)) else [value]
            if not axes[name]:
                raise ValueError(f"{name} is an empty list")
    for name in ("seed", "output_dir"):
        if len(axes.get(name, [0])) > 1:
            raise ValueError(f"{name} must be a single value in a batch")
    settings = [
        Parameters(**dict(zip(axes, combo))) for combo in product(*axes.values())
    ]
    return n_calculation, batch_name, settings
