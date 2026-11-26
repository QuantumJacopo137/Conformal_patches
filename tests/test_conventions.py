"""Smoke tests pinning the conventions from docs/cga_3d_foundations.md."""

import numpy as np
from kingdon import Algebra

alg = Algebra(p=4, q=1)
e1, e2, e3, ep, em = (alg.blades[f"e{i}"] for i in range(1, 6))
n = ep + em
o = (em - ep) * 0.5


def sc(m):
    """Scalar part of a multivector as a float."""
    return float(m.e)


def F(x):
    x = np.asarray(x, float)
    return o + x[0] * e1 + x[1] * e2 + x[2] * e3 + 0.5 * (x @ x) * n


def test_null_basis():
    assert sc(o | n) == -1
    assert sc(n | n) == 0
    assert sc(o | o) == 0


def test_embedding_is_null_and_normalized():
    X = F([1, 2, 0])
    assert np.isclose(sc(X | X), 0)
    assert np.isclose(sc(X | n), -1)


def test_embedding_distance():
    x, y = np.array([1.0, 2, 0]), np.array([-1.0, 0.5, 3])
    assert np.isclose(sc(F(x) | F(y)), -0.5 * np.sum((x - y) ** 2))


def test_sphere_meet_square():
    # Worked example: c_A=0,a=3 ; c_B=4e1,b=2.  (sA^sB)^2 = g^2 - a^2 b^2
    a, b, d = 3.0, 2.0, 4.0
    sA = F([0, 0, 0]) - 0.5 * a**2 * n
    sB = F([4, 0, 0]) - 0.5 * b**2 * n
    M = sA ^ sB
    expected = ((d**2 - (a + b) ** 2) * (d**2 - (a - b) ** 2)) / 4
    assert np.isclose(sc(M * M), expected)
