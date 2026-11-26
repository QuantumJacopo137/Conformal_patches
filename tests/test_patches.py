"""Tests for cga.patches and cga.params: kingdon cross-check, hand values, invariants."""

import numpy as np
import pytest
from kingdon import Algebra

from cga.params import Parameters, read_parameters
from cga.patches import (
    cap_area_fraction,
    circle_samples,
    clashes,
    coverage_window,
    from_spherical,
    patch_circle,
    place_patches,
    read_patches,
    sample_sphere_points,
    sphere_duals,
    to_spherical,
    write_patches,
)

alg = Algebra(p=4, q=1)
e1, e2, e3, ep, em = (alg.blades[f"e{i}"] for i in range(1, 6))
n = ep + em
o = (em - ep) * 0.5


def F(x):
    return o + x[0] * e1 + x[1] * e2 + x[2] * e3 + 0.5 * (x @ x) * n


def kingdon_g(x, a, y, b):
    """g = sA . sB computed with kingdon multivectors."""
    return float(((F(x) - 0.5 * a**2 * n) | (F(y) - 0.5 * b**2 * n)).e)


def unit(v):
    return v / np.linalg.norm(v)


def test_clash_matches_kingdon_and_distance_rule():
    rng = np.random.default_rng(1)
    for _ in range(80):
        x, y = (unit(v) for v in rng.normal(size=(2, 3)))
        a, b = rng.uniform(0.05, 1.2, 2)
        d = np.linalg.norm(x - y)
        sA, sB = sphere_duals(x, a)[0], sphere_duals(y, b)
        g_np = (sA @ np.diag([1, 1, 1, 1, -1.0]) @ sB.T)[0]
        assert np.isclose(g_np, kingdon_g(x, a, y, b))
        assert np.isclose(g_np, (a**2 + b**2 - d**2) / 2)
        assert clashes(sA, a, sB, np.array([b]))[0] == (d <= a + b)


def test_clash_cases_separate_tangent_cross_contained_coincident():
    # Two unit-sphere points at chord distance d, radii a and b.
    a, b = 0.5, 0.2
    x = np.array([1.0, 0, 0])

    def point_at_chord(d):
        ang = 2 * np.arcsin(d / 2)
        return np.array([np.cos(ang), np.sin(ang), 0.0])

    for d, expected in [
        (0.9, False),
        (a + b, True),
        (0.5, True),
        (0.2, True),
        (0.0, True),
    ]:
        sA, sB = sphere_duals(x, a)[0], sphere_duals(point_at_chord(d), b)
        assert clashes(sA, a, sB, np.array([b]))[0] == expected, d
    # Contained: d < a - b. Squared meet is positive (like separation) but it must clash.
    sA, sB = sphere_duals(x, a)[0], sphere_duals(point_at_chord(0.1), b)
    g = (sA @ np.diag([1, 1, 1, 1, -1.0]) @ sB.T)[0]
    assert g**2 - (a * b) ** 2 > 0 and g > a * b


def test_cap_area_is_pi_b_squared():
    b = np.array([0.05, 0.3, 1.0, 1.3])
    h, R = patch_circle(b)
    assert np.allclose(2 * np.pi * (1 - h), np.pi * b**2)  # Archimedes
    assert np.allclose(cap_area_fraction(b), np.pi * b**2 / (4 * np.pi))
    assert np.isclose(R[0], 0.05 * np.sqrt(1 - 0.05**2 / 4))


@pytest.mark.parametrize("only_excess", [True, False])
def test_placement_lands_in_window_without_overshoot(only_excess):
    p = Parameters(
        area_covered=0.2,
        threshold_area_covered=0.2,
        only_excess_area=only_excess,
        average_patch_size=0.08,
        distribution_width=0.02,
    )
    pl = place_patches(p, np.random.default_rng(0))
    lo, hi = coverage_window(0.2, 0.2, only_excess)
    assert pl.status == "reached"
    assert lo <= pl.covered <= hi
    # All patches disjoint: centre distance > a_i + a_j.
    i, j = np.triu_indices(len(pl.sizes), 1)
    d = np.linalg.norm(pl.centres[i] - pl.centres[j], axis=1)
    assert np.all(d > pl.sizes[i] + pl.sizes[j] + 2 * p.collision_buffer)
    # Sizes follow the requested Gaussian.
    assert abs(pl.sizes.mean() - 0.08) < 0.006
    assert abs(pl.sizes.std() - 0.02) < 0.006


def test_same_seed_same_result():
    p = Parameters(area_covered=0.1, average_patch_size=0.1, distribution_width=0.02)
    a = place_patches(p, np.random.default_rng(7))
    b = place_patches(p, np.random.default_rng(7))
    assert np.array_equal(a.centres, b.centres) and np.array_equal(a.sizes, b.sizes)


def test_jammed_run_stops_and_reports():
    p = Parameters(
        area_covered=0.7,
        average_patch_size=0.3,
        distribution_width=0.0,
        max_failed_draws=300,
    )
    with pytest.warns(UserWarning):
        pl = place_patches(p, np.random.default_rng(0))
    assert pl.status == "jammed" and pl.covered < 0.7


def test_max_attempts_cap_when_not_until_target():
    p = Parameters(
        area_covered=0.5, average_patch_size=0.05, until_target=False, max_attempts=10
    )
    pl = place_patches(p, np.random.default_rng(0))
    assert pl.status == "max_attempts" and pl.attempts == 10


def test_circle_samples_lie_on_both_spheres():
    P = unit(np.array([1.0, 2, -2]))
    b = 0.3
    h, R = patch_circle(b)
    pts = circle_samples(h * P, R, P)
    assert np.allclose(np.linalg.norm(pts, axis=1), 1)
    assert np.allclose(np.linalg.norm(pts - P, axis=1), b)
    assert np.allclose((pts - h * P) @ P, 0)


def test_output_round_trip(tmp_path):
    p = Parameters(area_covered=0.05, average_patch_size=0.1, distribution_width=0.02)
    pl = place_patches(p, np.random.default_rng(3))
    write_patches(tmp_path / "a.csv", pl, seed=3, area_requested=0.05)
    meta, theta, phi, r = read_patches(tmp_path / "a.csv")
    assert meta["R_big"] == 1 and meta["n_patches"] == len(r) and meta["seed"] == 3
    assert np.isclose(meta["area_covered_achieved"], pl.covered)
    assert np.allclose(from_spherical(theta, phi), pl.centres)
    assert np.array_equal(r, pl.sizes)
    pts = sample_sphere_points(50, np.random.default_rng(0))
    assert np.allclose(from_spherical(*to_spherical(pts)), pts)


def test_parameter_file_parsing(tmp_path):
    f = tmp_path / "in.txt"
    f.write_text(
        "# comment\narea_covered = 0.25  # note\nuntil_target = False\n"
        'output_csv = "x.csv"\nmax_attempts = 1_000\n'
    )
    p = read_parameters(f)
    assert p.area_covered == 0.25 and p.until_target is False
    assert p.output_csv == "x.csv" and p.max_attempts == 1000
    assert p.threshold_area_covered == 0.1  # default
    for bad in [
        "area_covered = 0.71",
        "oops = 1",
        "until_target = 1",
        "area_covered = foo()",
    ]:
        f.write_text(bad)
        with pytest.raises(ValueError):
            read_parameters(f)


def test_area_above_limit_is_refused_with_message():
    with pytest.raises(ValueError, match="square tiling limit almost reached"):
        Parameters(area_covered=0.71)
    Parameters(area_covered=0.7)  # the limit itself is allowed


def test_collision_buffer_keeps_gap_and_area_uses_drawn_sizes():
    sizes = {}
    for buf in (0.0, 0.01):
        p = Parameters(
            area_covered=0.2,
            average_patch_size=0.08,
            distribution_width=0.02,
            collision_buffer=buf,
        )
        pl = place_patches(p, np.random.default_rng(4))
        i, j = np.triu_indices(len(pl.sizes), 1)
        d = np.linalg.norm(pl.centres[i] - pl.centres[j], axis=1)
        gap = d - pl.sizes[i] - pl.sizes[j]
        assert gap.min() > 2 * buf
        assert np.isclose(pl.covered, (pl.sizes**2).sum() / 4)  # no buffer in the area
        sizes[buf] = gap.min()
    assert sizes[0.01] > 0.02 > sizes[0.0]
