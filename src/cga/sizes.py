"""Patch size distributions, all parametrised by a mean and a standard deviation.

`average_patch_size` is the mean and `distribution_width` the standard deviation of
the patch size b for every law, so switching law needs no re-tuning. What changes is
the shape, which depends only on the coefficient of variation cv = width / mean.
Listed best first (see docs/manual.md for the reasoning):

    lognormal  positive, right-skewed; multiplicative growth and fragmentation
    gamma      positive, right-skewed, lighter tail than lognormal
    weibull    positive, flexible shape; fragmentation and failure statistics
    pareto     power-law tail: many small patches, rare very large ones
    gaussian   symmetric, only sensible for narrow distributions (cv below ~0.2)
"""

import math

import numpy as np

DISTRIBUTIONS = ("lognormal", "gamma", "weibull", "pareto", "gaussian")


def _weibull_shape(cv):
    """Shape k with Gamma(1 + 2/k) / Gamma(1 + 1/k)^2 - 1 = cv^2, by bisection.

    The left side decreases with k; k = 0.2 corresponds to cv of about 16.
    """

    def cv_squared(k):
        return math.exp(math.lgamma(1 + 2 / k) - 2 * math.lgamma(1 + 1 / k)) - 1

    if cv**2 >= cv_squared(0.2):
        raise ValueError("weibull needs distribution_width / average_patch_size < 15")
    low, high = 0.2, 1e5
    for _ in range(200):
        mid = 0.5 * (low + high)
        low, high = (mid, high) if cv_squared(mid) > cv**2 else (low, mid)
    return 0.5 * (low + high)


def shape_parameters(kind, mean, width):
    """The two natural parameters of `kind` that give this mean and standard deviation.

    lognormal (mu, sigma) of ln b; gamma (shape, scale); weibull (shape, scale);
    pareto (alpha, minimum size); gaussian (mean, width). Needs width > 0.
    """
    cv = width / mean
    if kind == "lognormal":
        sigma2 = math.log1p(cv**2)
        return math.log(mean) - sigma2 / 2, math.sqrt(sigma2)
    if kind == "gamma":
        return 1 / cv**2, mean * cv**2
    if kind == "weibull":
        k = _weibull_shape(cv)
        return k, mean / math.gamma(1 + 1 / k)
    if (
        kind == "pareto"
    ):  # cv^2 = 1 / (alpha (alpha - 2)), mean = alpha xm / (alpha - 1)
        alpha = 1 + math.sqrt(1 + 1 / cv**2)
        return alpha, mean * (alpha - 1) / alpha
    if kind == "gaussian":
        return mean, width
    raise ValueError(f"unknown size_distribution '{kind}', use one of {DISTRIBUTIONS}")


def draw_sizes(kind, mean, width, rng, n=None):
    """n sizes (one float if n is None) with the given mean and standard deviation.

    The draw is not limited to valid radii; the caller discards b outside (0, sqrt(2)).
    """
    if width == 0:
        return mean if n is None else np.full(n, float(mean))
    a, b = shape_parameters(kind, mean, width)
    if kind == "lognormal":
        return rng.lognormal(a, b, n)
    if kind == "gamma":
        return rng.gamma(a, b, n)
    if kind == "weibull":
        return b * rng.weibull(a, n)
    if kind == "pareto":
        return b * (1 + rng.pareto(a, n))
    return rng.normal(a, b, n)


def size_pdf(kind, mean, width, x):
    """Probability density of the chosen law at sizes x (zero where it is undefined)."""
    x = np.asarray(x, dtype=float)
    a, b = shape_parameters(kind, mean, width)
    pdf = np.zeros_like(x)
    if kind == "gaussian":
        return np.exp(-0.5 * ((x - a) / b) ** 2) / (b * math.sqrt(2 * math.pi))
    if kind == "pareto":
        inside = x >= b
        pdf[inside] = a * b**a / x[inside] ** (a + 1)
        return pdf
    inside = x > 0
    xi = x[inside]
    if kind == "lognormal":
        pdf[inside] = np.exp(-0.5 * ((np.log(xi) - a) / b) ** 2) / (
            xi * b * math.sqrt(2 * math.pi)
        )
    elif kind == "gamma":
        pdf[inside] = np.exp(
            (a - 1) * np.log(xi) - xi / b - math.lgamma(a) - a * math.log(b)
        )
    else:  # weibull
        pdf[inside] = (a / b) * (xi / b) ** (a - 1) * np.exp(-((xi / b) ** a))
    return pdf
