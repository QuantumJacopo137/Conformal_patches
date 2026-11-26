"""Random non-overlapping circular patches on the unit sphere, decided with CGA.

A patch is a small sphere of radius b whose centre lies on the unit sphere. It cuts
a spherical cap of area exactly pi b^2 (Archimedes: 2 pi * cap height, with height
b^2/2), i.e. a fraction b^2/4 of the unit sphere area 4 pi. Two caps can touch only
if their small spheres meet, which the CGA dual test detects. See
docs/sphere_intersections_cga.md sections 1 and 3.
"""

import warnings
from dataclasses import dataclass

import numpy as np

from cga.sizes import draw_sizes

# Cl(4,1) metric on (e1, e2, e3, e+, e-).
METRIC = np.diag([1.0, 1.0, 1.0, 1.0, -1.0])
TANGENT_TOL = 1e-12  # absolute tolerance of the clash test, tangency counts as clash


def sample_sphere_points(n, rng):
    """n uniform points on the unit sphere: Gaussian samples divided by their norm."""
    x = rng.standard_normal((n, 3))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def sphere_duals(centres, r):
    """Dual spheres s = F(c) - r^2/2 n as coefficients on (e1,e2,e3,e+,e-).

    With n = e+ + e- and o = (e- - e+)/2 the e+ part is (|c|^2 - r^2 - 1)/2
    and the e- part is (|c|^2 - r^2 + 1)/2. `r` is a scalar or one radius per centre.
    """
    c = np.atleast_2d(centres)
    q = np.sum(c * c, axis=1) - np.asarray(r) ** 2
    return np.column_stack([c, (q - 1) / 2, (q + 1) / 2])


def cga_inner(X, Y):
    """Inner product of vector coefficients in Cl(4,1): X . diag(1,1,1,1,-1) . Y."""
    return X @ METRIC @ Y.T


def clashes(s_new, a, S_kept, r_kept):
    """Boolean mask of kept spheres (radii r_kept) that touch or meet the new one.

    For normalised duals g = sA . sB = (a^2 + b^2 - d^2)/2. The spheres are separate
    exactly when d > a + b, i.e. g < -a b. Everything else is a clash: a circle
    ((sA^sB)^2 < 0), tangency, and containment (g > a b), where the smaller cap would
    lie inside the larger one. The square (sA^sB)^2 = g^2 - a^2 b^2 alone cannot tell
    separation from containment, which is why g is used.
    """
    g = cga_inner(s_new, S_kept)
    return g + a * r_kept > -TANGENT_TOL


def patch_circle(b):
    """Plane offset h and radius R of the circle a small sphere (radius b) cuts on the
    unit sphere: h = 1 - b^2/2 and R = b sqrt(1 - b^2/4). Valid for 0 < b < sqrt(2)."""
    b = np.asarray(b, dtype=float)
    return 1 - b**2 / 2, b * np.sqrt(1 - b**2 / 4)


def cap_area_fraction(b):
    """Fraction of the unit sphere area covered by the cap of a patch of size b."""
    return np.asarray(b) ** 2 / 4


def coverage_window(area_covered, threshold, only_excess):
    """Accepted range (lo, hi) of the covered area fraction.

    only_excess: (A, A (1 + t)); otherwise (A (1 - t/2), A (1 + t/2)).
    """
    if only_excess:
        return area_covered, area_covered * (1 + threshold)
    return area_covered * (1 - 0.5 * threshold), area_covered * (1 + 0.5 * threshold)


@dataclass
class Placement:
    centres: np.ndarray  # (N, 3) points on the unit sphere
    sizes: np.ndarray  # (N,) small-sphere radii b
    attempts: int  # candidates drawn
    status: str  # "reached", "jammed", "max_attempts" or "window_missed"

    @property
    def covered(self):
        """Covered fraction of the unit sphere area."""
        return float(cap_area_fraction(self.sizes).sum())


PLACEMENT_ORDERS = ("largest_first", "random")
MAX_SIZE = np.sqrt(2)  # a small sphere of radius sqrt(2) cuts a hemisphere


def draw_valid_size(p, rng):
    """One size from the chosen law, redrawn until it is a valid radius 0 < b < sqrt(2)."""
    while True:
        b = draw_sizes(
            p.size_distribution, p.average_patch_size, p.distribution_width, rng
        )
        if 0 < b < MAX_SIZE:
            return float(b)


def draw_size_list(p, rng, lo, hi, block=256):
    """Sizes drawn one after the other until their cap areas sum into [lo, hi].

    A size that would push the total above `hi` is dropped, so the total never
    overshoots. Returns (sizes, status), status "window_missed" if `max_failed_draws`
    dropped sizes in a row show the window cannot be hit.
    """
    sizes, covered, failed = [], 0.0, 0
    while covered < lo:
        draws = draw_sizes(
            p.size_distribution, p.average_patch_size, p.distribution_width, rng, block
        )
        for b in draws:
            if not 0 < b < MAX_SIZE:
                continue
            area = float(cap_area_fraction(b))
            if covered + area > hi:
                failed += 1
                if failed >= p.max_failed_draws:
                    return np.array(sizes), "window_missed"
                continue
            failed = 0
            sizes.append(b)
            covered += area
            if covered >= lo:
                break
    return np.array(sizes), "reached"


def _place_largest_first(p, rng, lo, hi, block=256):
    """Draw all sizes first, then place them from the largest down.

    Nothing is filtered by size, so the placed sizes are exactly the drawn ones and
    follow the chosen distribution. Each patch gets random points, in blocks, until one
    clears every placed patch. `max_failed_draws` clashing points in a row for one patch
    mean the sphere is jammed for that size; `attempts` counts the points tried.
    """
    drawn, status = draw_size_list(p, rng, lo, hi)
    order = np.sort(drawn)[::-1]
    centres, duals = np.empty((len(order), 3)), np.empty((len(order), 5))
    count = attempts = 0
    buffer = p.collision_buffer
    for b in order:
        reach, failed, placed = b + buffer, 0, False
        while not placed:
            room = block if p.until_target else min(block, p.max_attempts - attempts)
            if room <= 0:
                status = "max_attempts"
                break
            points = sample_sphere_points(room, rng)
            candidates = sphere_duals(points, reach)
            clash = np.zeros(room, dtype=bool)
            if count:
                g = cga_inner(candidates, duals[:count])
                clash = (g + reach * (order[:count] + buffer) > -TANGENT_TOL).any(
                    axis=1
                )
            free = np.flatnonzero(~clash)
            if len(free):
                i = free[0]
                centres[count], duals[count] = points[i], candidates[i]
                count, attempts, placed = count + 1, attempts + i + 1, True
                continue
            attempts += room
            failed += room
            if failed >= p.max_failed_draws:
                status = "jammed"
                break
        if not placed:
            break
    return Placement(centres[:count].copy(), order[:count].copy(), attempts, status)


def _place_random_order(p, rng, lo, hi):
    """Draw size and point together; reject clashes and overshoot, then draw again.

    The accepted sizes lean small, because large patches need more free room and are
    rejected more often as the sphere fills.
    """
    if hi - lo < cap_area_fraction(p.average_patch_size):
        warnings.warn(
            "The coverage window is narrower than one average patch; the "
            "target may be hard to hit. Widen threshold_area_covered."
        )
    capacity = 256
    centres, sizes = np.empty((capacity, 3)), np.empty(capacity)
    duals = np.empty((capacity, 5))
    count, covered, failed, attempts, status = 0, 0.0, 0, 0, "reached"
    while covered < lo:
        if failed >= p.max_failed_draws:
            status = "jammed"
            break
        if not p.until_target and attempts >= p.max_attempts:
            status = "max_attempts"
            break
        attempts += 1
        b = draw_valid_size(p, rng)
        area = float(cap_area_fraction(b))
        c = sample_sphere_points(1, rng)
        reach = b + p.collision_buffer  # clash radius: the size plus the buffer
        s = sphere_duals(c, reach)[0]
        if covered + area > hi or (
            count
            and clashes(
                s, reach, duals[:count], sizes[:count] + p.collision_buffer
            ).any()
        ):
            failed += 1
            continue
        if count == capacity:  # double the storage
            capacity *= 2
            centres, sizes, duals = (
                np.concatenate([x, np.empty_like(x)]) for x in (centres, sizes, duals)
            )
        centres[count], sizes[count], duals[count] = c[0], b, s
        count += 1
        covered += area
        failed = 0
    return Placement(centres[:count].copy(), sizes[:count].copy(), attempts, status)


def place_patches(p, rng):
    """Place non-intersecting patches until the covered area enters the accepted window.

    Sizes follow `size_distribution` (mean `average_patch_size`, standard deviation
    `distribution_width`). Clashes are tested with every radius enlarged by
    `collision_buffer`, so the small spheres of two patches stay more than
    2 * collision_buffer apart; areas use the drawn sizes without the buffer. The total
    never overshoots the window.

    `placement_order` "largest_first" draws all sizes first and places the largest
    first, so the placed sizes follow the distribution exactly. "random" draws size and
    point together, which is faster but biases the placed sizes towards small values.

    Status: "reached" (window hit), "jammed" (`max_failed_draws` rejections in a row),
    "max_attempts" (cap hit with `until_target` off) or "window_missed" (sizes cannot
    be summed into the window). `p` is a cga.params.Parameters.
    """
    lo, hi = coverage_window(
        p.area_covered, p.threshold_area_covered, p.only_excess_area
    )
    if p.area_covered > 0.6:
        warnings.warn(
            "Random placement usually jams around 60% coverage; the run may stop early."
        )
    place = (
        _place_largest_first
        if p.placement_order == "largest_first"
        else _place_random_order
    )
    return place(p, rng, lo, hi)


def to_spherical(P):
    """Polar angle theta = arccos(z/R) in [0, pi] from +z, azimuth phi = atan2(y, x)."""
    P = np.atleast_2d(P)
    R = np.linalg.norm(P, axis=1)
    return np.arccos(np.clip(P[:, 2] / R, -1, 1)), np.arctan2(P[:, 1], P[:, 0])


def from_spherical(theta, phi):
    """Inverse of to_spherical on the unit sphere: (sin t cos p, sin t sin p, cos t)."""
    theta, phi = np.asarray(theta), np.asarray(phi)
    return np.column_stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)]
    )


def circle_samples(centre, radius, normal, count=64):
    """Points m + R (cos t p + sin t q) with p, q orthonormal and perpendicular to u.

    See docs/sphere_intersections_cga.md section 4.
    """
    axis = np.eye(3)[np.argmin(np.abs(normal))]
    p = np.cross(normal, axis)
    p /= np.linalg.norm(p)
    q = np.cross(normal, p)
    t = np.linspace(0, 2 * np.pi, count)
    return centre + radius * (np.cos(t)[:, None] * p + np.sin(t)[:, None] * q)


def write_patches(path, placement, seed, area_requested):
    """Write a CSV: comment lines with the run summary, then index,theta,phi,r_patch."""
    theta, phi = to_spherical(placement.centres)
    with open(path, "w") as f:
        f.write("# R_big=1\n")
        f.write(f"# area_covered_requested={area_requested:.17g}\n")
        f.write(f"# area_covered_achieved={placement.covered:.17g}\n")
        f.write(f"# n_patches={len(placement.sizes)}\n# seed={seed}\n")
        f.write("index,theta,phi,r_patch\n")
        f.writelines(
            f"{i},{t:.17g},{ph:.17g},{b:.17g}\n"
            for i, (t, ph, b) in enumerate(zip(theta, phi, placement.sizes))
        )


def read_patches(path):
    """Read a file from write_patches. Returns (meta dict, theta, phi, r_patch)."""
    with open(path) as f:
        comments = [line for line in f if line.startswith("#")]
    meta = {}
    for line in comments:
        key, value = line[1:].strip().split("=")
        meta[key.strip()] = float(value)
    data = np.loadtxt(path, delimiter=",", skiprows=len(comments) + 1, ndmin=2)
    return meta, data[:, 1], data[:, 2], data[:, 3]
