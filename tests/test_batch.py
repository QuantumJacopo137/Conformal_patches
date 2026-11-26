"""Tests for the batch reader and runner, and for the filled-cap plot mesh."""

import csv

import numpy as np
import pytest

from cga.batch import calculation_name, run_batch
from cga.params import Parameters, read_batch
from cga.patches import patch_circle, place_patches, read_patches
from cga.plotting import cap_mesh, patch_figure


def write(tmp_path, text):
    f = tmp_path / "b.txt"
    f.write_text(text)
    return f


def test_batch_scan_is_cartesian_product_and_scalars_are_fixed(tmp_path):
    f = write(
        tmp_path,
        "N_calculation = 4\nbatch_name = 'scan'\narea_covered = [0.1, 0.2, 0.3]\n"
        "average_patch_size = (0.05, 0.08)\ndistribution_width = 0.01\n",
    )
    n, name, settings = read_batch(f)
    assert n == 4 and name == "scan" and len(settings) == 6
    assert {s.area_covered for s in settings} == {0.1, 0.2, 0.3}
    assert {s.average_patch_size for s in settings} == {0.05, 0.08}
    assert {s.distribution_width for s in settings} == {0.01}


@pytest.mark.parametrize(
    "bad",
    [
        "area_covered = []",
        "area_covered = [0.1, 0.9]",  # one value above the 0.7 limit
        "seed = [0, 1]",
        "open_plot = False",  # not available in a batch
        "N_calculation = 0",
        "batch_name = 'a/b'",
        "oops = 1",
    ],
)
def test_batch_input_errors(tmp_path, bad):
    with pytest.raises(ValueError):
        read_batch(write(tmp_path, bad))


def test_calculation_name_carries_id_and_main_parameters():
    p = Parameters(
        area_covered=0.3,
        threshold_area_covered=0.1,
        average_patch_size=0.05,
        distribution_width=0.01,
        collision_buffer=0.003,
    )
    assert (
        calculation_name(7, p, 2)
        == "id0007_area0.3_thr0.1_sym_size0.05_width0.01_lognormal_lf_buf0.003_rep2"
    )


def test_run_batch_writes_named_tables_and_summary_without_plots(tmp_path):
    input_file = write(tmp_path, "area_covered = [0.05, 0.1]\n")
    _, _, settings = read_batch(input_file)
    folder = tmp_path / "out" / "batch"
    rows = run_batch(2, settings, folder, input_file=input_file, log=lambda _: None)
    assert len(rows) == 4
    assert sorted(f.suffix for f in folder.iterdir()) == [".csv"] * 5 + [".txt"]
    assert not list(folder.glob("*.html"))
    with open(folder / "summary.csv") as f:
        summary = list(csv.DictReader(f))
    assert [r["id"] for r in summary] == ["1", "2", "3", "4"]
    assert [r["seed"] for r in summary] == ["0", "1", "0", "1"]  # seed + repetition
    meta, *_ = read_patches(folder / summary[3]["file"])
    assert meta["area_covered_requested"] == 0.1 and meta["seed"] == 1
    assert "area0.1_" in summary[3]["file"] and summary[3]["file"].startswith("id0004")
    # Same seed and setting give the same result as a single run.
    single = place_patches(settings[1], np.random.default_rng(0))
    assert int(summary[2]["n_patches"]) == len(single.sizes)
    with pytest.raises(FileExistsError):
        run_batch(1, settings, folder, log=lambda _: None)


def test_cap_mesh_fills_the_patch_circles():
    centres = np.array([[0.0, 0, 1], [1.0, 0, 0]])
    sizes = np.array([0.3, 0.1])
    rings, segments = 2, 16
    V, F = cap_mesh(centres, sizes, rings, segments, radius=1.0)
    assert F.max() < len(V) and np.allclose(np.linalg.norm(V, axis=1), 1)
    h, R = patch_circle(sizes)
    outer = V[1 + (rings - 1) * segments : 1 + rings * segments]  # patch 0 circle
    assert np.allclose(outer[:, 2], h[0]) and np.allclose(
        np.hypot(*outer[:, :2].T), R[0]
    )
    assert np.allclose(V[0], centres[0])  # apex at the patch centre


def test_figure_has_sphere_first_then_filled_patches():
    p = Parameters(area_covered=0.05, average_patch_size=0.1, distribution_width=0.02)
    fig = patch_figure(place_patches(p, np.random.default_rng(0)), p, 0.1)
    assert [t.type for t in fig.data[:4]] == [
        "surface",
        "mesh3d",
        "scatter3d",
        "scatter3d",
    ]
