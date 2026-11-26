"""Tests for the size laws and for the two placement orders."""

import warnings

import numpy as np
import pytest

from cga.params import Parameters
from cga.patches import place_patches
from cga.sizes import DISTRIBUTIONS, draw_sizes, shape_parameters, size_pdf


@pytest.mark.parametrize("kind", DISTRIBUTIONS)
@pytest.mark.parametrize("mean, width", [(0.1, 0.05), (0.05, 0.01), (0.2, 0.01)])
def test_every_law_has_the_requested_mean_and_width(kind, mean, width):
    x = draw_sizes(kind, mean, width, np.random.default_rng(0), 300_000)
    assert np.isclose(x.mean(), mean, rtol=0.01)
    assert np.isclose(x.std(), width, rtol=0.03)


@pytest.mark.parametrize("kind", DISTRIBUTIONS)
def test_pdf_is_normalised_and_has_the_requested_mean(kind):
    mean, width = 0.1, 0.03
    x = np.linspace(1e-6, mean + 60 * width, 600_001)
    f = size_pdf(kind, mean, width, x)
    dx = x[1] - x[0]
    assert np.isclose(f.sum() * dx, 1, atol=2e-3)
    assert np.isclose((x * f).sum() * dx, mean, rtol=2e-3)


def test_zero_width_gives_equal_sizes_and_bad_input_is_rejected():
    assert np.all(draw_sizes("lognormal", 0.1, 0, np.random.default_rng(0), 5) == 0.1)
    with pytest.raises(ValueError):
        shape_parameters("cauchy", 0.1, 0.01)
    with pytest.raises(ValueError):
        Parameters(size_distribution="cauchy")
    with pytest.raises(ValueError):
        Parameters(placement_order="smallest_first")
    with pytest.raises(ValueError):  # weibull cannot reach this spread
        Parameters(
            size_distribution="weibull", average_patch_size=0.01, distribution_width=0.5
        )


def test_largest_first_places_exactly_the_drawn_sizes_in_descending_order():
    p = Parameters(
        area_covered=0.4,
        average_patch_size=0.1,
        distribution_width=0.05,
        placement_order="largest_first",
    )
    pl = place_patches(p, np.random.default_rng(0))
    assert pl.status == "reached"
    assert np.all(np.diff(pl.sizes) <= 0)
    # Same seed, same drawn list: the placed sizes are not filtered in any way.
    again = place_patches(p, np.random.default_rng(0))
    assert np.array_equal(pl.sizes, again.sizes)
    assert np.isclose(pl.sizes.mean(), 0.1, rtol=0.1)


def test_random_order_is_biased_to_small_sizes_and_largest_first_is_not():
    means = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for order in ("random", "largest_first"):
            p = Parameters(
                area_covered=0.55,
                average_patch_size=0.1,
                distribution_width=0.05,
                placement_order=order,
            )
            means[order] = place_patches(p, np.random.default_rng(1)).sizes.mean()
    assert means["random"] < 0.8 * 0.1
    assert abs(means["largest_first"] - 0.1) < 0.012


def test_every_law_runs_in_both_orders():
    for kind in DISTRIBUTIONS:
        for order in ("largest_first", "random"):
            p = Parameters(
                area_covered=0.1,
                average_patch_size=0.08,
                distribution_width=0.03,
                size_distribution=kind,
                placement_order=order,
            )
            pl = place_patches(p, np.random.default_rng(2))
            assert pl.status == "reached", (kind, order)
            lo, hi = 0.095, 0.105
            assert lo <= pl.covered <= hi, (kind, order, pl.covered)
