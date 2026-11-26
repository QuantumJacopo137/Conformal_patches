# Sphere intersections in 3D CGA
*From a yes-or-no test to the circle itself, with a worked inverse problem and Python plots.*

The spheres in this guide are **surfaces**. We write $A=(c_A,a)$ and $B=(c_B,b)$ for their centers and positive radii. The [foundations guide](cga_3d_foundations.md) explains the embedding, duality, and the meet. Here we use the convention $o\cdot n=-1$, where $n=e_\infty$ is conformal infinity.

## 1. Check whether two spheres intersect

Let $d=|c_B-c_A|$. A common point and the two centers form a triangle with side lengths $a,b,d$. A nondegenerate triangle can rotate around the line of centers, tracing the circle of intersection. When a triangle inequality becomes an equality, the three points lie on that line and the circle collapses to one point.

For a fast test, compute $d^2=(c_B-c_A)\cdot(c_B-c_A)$ once and use squared thresholds:

$$
\boxed{(a-b)^2\le d^2\le(a+b)^2.}
$$

| Case | Condition |
|---|---|
| Circle | $(a-b)^2<d^2<(a+b)^2$ |
| External tangency | $d=a+b$ |
| Internal tangency | $d=\lvert a-b\rvert>0$ |
| Separate | $d>a+b$ |
| Strict containment, with no shared surface points | $d<\lvert a-b\rvert$ |
| Coincident, with the entire sphere in common | $d=0$ and $a=b$ |

For $a=3$ and $b=2$, the thresholds in $d$ are $1$ and $5$. Taking $d=0.5,1,4,5,6$ gives containment, internal tangency, a circle, external tangency, and separation, respectively.

### The same test using the CGA duals

The normalized sphere duals are

$$
s_A=F(c_A)-\frac{a^2}{2}n,\qquad
s_B=F(c_B)-\frac{b^2}{2}n,\qquad
F(c)=o+c+\frac{|c|^2}{2}n.
$$

They satisfy $s_A\cdot n=s_B\cdot n=-1$. Using $F(c)^2=0$, $F(c)\cdot n=-1$, and $F(c_A)\cdot F(c_B)=-d^2/2$, we find

$$
s_A^2=a^2,\qquad s_B^2=b^2,\qquad
g=s_A\cdot s_B=\frac{a^2+b^2-d^2}{2}.
$$

The square of the dual meet bivector follows from the vector identity $(u\wedge v)^2=(u\cdot v)^2-u^2v^2$. Thus we can get its sign by computing a single cross inner product $g$ if $s_A^2$ and $s_B^2$ are cached:

$$
(s_A\wedge s_B)^2
=g^2-a^2b^2
=\frac{[d^2-(a+b)^2][d^2-(a-b)^2]}{4}.
$$

A negative square gives a circle, zero gives tangency for distinct spheres, and a positive square gives no real intersection. If the two spheres coincide the bivector itself is zero. If you already have the centers and radii, the squared-distance test is the direct way to classify ordinary pairs. Do the meet only when you need its blade. At extreme radius ratios the direct comparisons against $a+b$ and $|a-b|$ can lose the small radius in floating point. The gap form in the Python example avoids that particular cancellation.

## 2. Recover the plane, center, radius, and blade

Assume $d>0$. Use coordinates measured from $c_A$. Write $y=x-c_A$, $\Delta=c_B-c_A$, and $u=\Delta/d$. The two sphere equations are

$$
|y|^2=a^2,\qquad |y-\Delta|^2=b^2.
$$

### Step 1. Subtract and get a plane

Expand the second equation and substitute the first:

$$
a^2-2\Delta\cdot y+d^2=b^2
\quad\Longrightarrow\quad
u\cdot y=h,\qquad
h=\frac{d^2+a^2-b^2}{2d}.
$$

The quadratic terms cancel, leaving one ordinary plane equation with nonzero unit normal $u$. The scalar $h$ is the **signed** distance from $c_A$ to the plane along $u$. It can be negative or exceed $d$.

In CGA the same subtraction gives

$$
\begin{aligned}
s_B-s_A &=
\Delta+\frac{|c_B|^2-|c_A|^2+a^2-b^2}{2}n,\\
\pi&=\frac{s_B-s_A}{d}
=u+\bigl(u\cdot c_A+h\bigr)n.
\end{aligned}
$$

There is no $o$ component. The residual is $F(x)\cdot\pi=u\cdot(x-c_A)-h$. The plane is called **radical** because it is where the two sphere residuals agree. It can exist even if the spheres have no common points. Requiring both $\pi$ and $s_A$ to vanish on $F(x)$ is equivalent to satisfying both sphere equations.

### Step 2. Cut the sphere with the plane

The foot of the perpendicular from $c_A$ is the circle center $m=c_A+hu$. Every point of the plane has the form $x=m+v$ with $v\cdot u=0$. The first sphere equation becomes $h^2+|v|^2=a^2$. Therefore

$$
\boxed{m=c_A+hu,\qquad R^2=a^2-h^2.}
$$

For a real circle, $R=\sqrt{R^2}$. If $R^2=0$, $m$ is the point of contact. If $R^2<0$, the plane misses the surface.

CGA gives the same radius by removing the component of $s_A$ along the unit plane dual. Set $s_C=s_A-(s_A\cdot\pi)\pi$. Since $s_A\cdot\pi=-h$, this is $s_C=s_A+h\pi$. Its spatial component is $m$, its $o$ coefficient is still one, and its square is $a^2-h^2$. In other words $s_C=F(m)-R^2n/2$ and $s_C\cdot\pi=0$. It represents the sphere centered in the cut plane whose equator is the common circle.

### Step 3. Form the full meet when you need it

With the right dual convention $M^*=MI^{-1}$, the circle is encoded by

$$
\boxed{
C^*=s_A\wedge s_B=d\,s_C\wedge\pi,\qquad C=C^*I.
}
$$

To see the equality, write $s_B=s_A+d\pi$ and $s_A=s_C-h\pi$. Every term containing a repeated wedge factor vanishes. The scale $d$ does not change the locus. For readers working directly with the dual bivector, $(s_C\wedge\pi)^2=-s_C^2=-R^2$ because $s_C\cdot\pi=0$ and $\pi^2=1$. This gives a second radius formula:

$$
R^2=-\frac{(C^*)^2}{d^2}
=\frac{[(a+b)^2-d^2][d^2-(a-b)^2]}{4d^2}.
$$

If both input sphere duals are stored at arbitrary projective scales, normalize them by dividing each by $-s_i\cdot n$ before using this formula with their meet.

**Worked example.** Let $c_A=0$, $c_B=4e_1$, $a=3$, and $b=2$. Then $\pi=e_1+\tfrac{21}{8}n$, $m=\tfrac{21}{8}e_1$, and $R=\sqrt{135}/8$. In the null basis the full dual bivector is

$$
C^*=(o-\tfrac92n)\wedge(o+4e_1+6n)
=4o\wedge e_1+\tfrac{21}{2}o\wedge n+18e_1\wedge n.
$$

The direct blade follows by right multiplication by $I$. With $I=e_1e_2e_3e_+e_-=-e_1e_2e_3(o\wedge n)$, it is

$$
C=-\tfrac{21}{2}e_1\wedge e_2\wedge e_3
-4o\wedge e_2\wedge e_3-18n\wedge e_2\wedge e_3.
$$

Geometrically the circle lies in $x_1=21/8$. A simple plot samples $m+R(\cos\theta\,e_2+\sin\theta\,e_3)$.

## 3. Inverse problem. Choose a small sphere that gives the desired circle

**Assumption.** The center of the small sphere $B$ is on the surface of the large sphere $A$. This fixes $d=a$. If the center can move, $a$ and $R$ alone do not determine $b$.

1. Substituting $d=a$ into the plane location gives $h=a-b^2/(2a)$. In CGA, the same relation follows from $s_A\cdot s_B=b^2/2$ and $h=-s_A\cdot[(s_B-s_A)/a]$.
2. The target radius gives $h^2=a^2-R^2$. For the small sphere, choose the cut on the side of $A$ facing $c_B$, so $h=+\sqrt{a^2-R^2}$. The opposite-side cut would require $b\ge\sqrt{2}\,a$.
3. Solve $b^2=2a(a-h)$. Put $t=\sqrt{1-(R/a)^2}$. If $R$ is small, $1-t$ is the difference of two nearly equal numbers. Rationalize it using $1-t=(R/a)^2/(1+t)$.

The resulting formula for the small branch is

$$
\boxed{b=R\sqrt{\frac{2}{1+\sqrt{1-(R/a)^2}}}.}
$$

The diameter is $2b$. The center of the resulting circle is $m=c_A+h u$, and its plane is displaced from $c_B$ toward $c_A$ by $a-h=b^2/(2a)$. No blade needs to be constructed to obtain $b$.

- For $0<R<a$, the other mathematical branch is $b=a\sqrt{2(1+t)}$.
- If $B$ must be strictly smaller than $A$, the allowed range is $0<R<(\sqrt{3}/2)a$. Equality corresponds to $b=a$.
- For $R=a$ both branches meet at $b=\sqrt{2}\,a$. For $R>a$ no such cut of $A$ exists. The small branch tends to a radius-zero sphere as $R\to0$. At $R=0$ the other branch gives $b=2a$ and internal tangency.

**Example.** With $a=10$ and $R=1$, the small radius is $b\approx1.0012555$. In the neighborhood of $B$ the large sphere is nearly flat, so the cut is close to a great circle of $B$. A flat tangent plane through $c_B$ would give $b=R$ exactly.

## 4. Python tools and a runnable plot

**Recommended stack.** Use **Kingdon** for explicit Clifford algebra. Its code generation specializes operations to the active coefficients and supports optional JIT compilation. It also offers ganja.js visualization in notebooks. For a figure where you want clear labels, sphere opacity, axis scaling, and control over the sampled circle, use **NumPy and Plotly**. For high-volume sphere tests with center/radius input, benchmark the scalar formula in vectorized NumPy or compiled Numba before putting full multivectors in the loop. A generic algebra engine is useful once you need to combine or transform blades. Exact throughput depends on sparsity, batching, and whether compilation time is included. [Kingdon documentation](https://kingdon.readthedocs.io/en/stable/) · [Kingdon paper](https://arxiv.org/abs/2503.10451) · [Plotly 3D traces](https://plotly.com/python/figure-structure/#3d-polar-ternary-and-smith-trace-types-and-subplots)

The `clifford` package is another practical choice when you want ready-made 3D CGA extraction routines, such as `get_circle_in_euc` and `get_radius_from_sphere`. I would start with Kingdon for general multivector work and use the explicit formulas below when sphere intersections are the main operation. [Clifford 3D CGA utilities](https://clifford.readthedocs.io/en/latest/api/generated/clifford.tools.g3c.html)

### Inspect the multivectors in Kingdon

Install with `python -m pip install kingdon`. The sample fixes the same basis and dual orientation as the derivation. It uses explicit multiplication by $I$ to keep the scale and sign convention visible.

```python
from kingdon import Algebra

alg = Algebra(p=4, q=1)
e1, e2, e3, ep, em = (alg.blades[f"e{i}"] for i in range(1, 6))
n = ep + em
o = (em - ep) * 0.5
I = e1 * e2 * e3 * ep * em

s_a = o - 4.5 * n
s_b = o + 4 * e1 + 6 * n
circle_dual = s_a ^ s_b
circle_direct = circle_dual * I
print("Cross inner product:", s_a | s_b)
print("Dual bivector:", circle_dual)
print("Direct trivector:", circle_direct)
```

### Plot the surfaces and their common circle

Install with `python -m pip install numpy plotly`. Copy the following block into a script or notebook. It returns a classification and, if applicable, a center and radius. Change the two centers or radii at the bottom to explore tangency and separation. The code compares raw floating-point values. Rescale lengths when working near the limits of floating-point range. When inputs have measurement uncertainty, use a distance tolerance around the contact thresholds and report “near tangent” within that band.

```python
from math import hypot, sqrt
import numpy as np
import plotly.graph_objects as go


def small_sphere_radius(a, radius):
    """Radius of B when its center lies on A and 0 < b < a."""
    if not (0 < a < float("inf") and 0 < radius < sqrt(3) * 0.5 * a):
        raise ValueError("Require a > 0 and 0 < radius < sqrt(3)*a/2.")
    ratio = radius / a
    t = sqrt((1 - ratio) * (1 + ratio))
    return radius * sqrt(2 / (1 + t))


def sphere_meet(c_a, a, c_b, b):
    """Return (kind, center, radius, unit normal) for finite 3D input."""
    c_a, c_b = np.asarray(c_a, dtype=float), np.asarray(c_b, dtype=float)
    if (
        c_a.shape != (3,)
        or c_b.shape != (3,)
        or not np.all(np.isfinite([c_a, c_b]))
        or not (0 < a < float("inf") and 0 < b < float("inf"))
    ):
        raise ValueError("Use finite 3D centers and finite positive radii.")

    delta = c_b - c_a
    d = hypot(*delta)
    if d == 0:
        kind = "coincident" if a == b else "contained"
        return kind, None, None, None

    large, small = max(a, b), min(a, b)
    diff = large - small
    gap = d - large
    # These are (a+b)-d and d-|a-b|, grouped to retain small differences.
    outer = small - gap
    inner = small + gap if d >= 0.5 * large else d - diff
    if outer < 0:
        return "separate", None, None, None
    if inner < 0:
        return "contained", None, None, None

    # Measure the plane offset from the small sphere toward the large one.
    u = delta / d
    c_small, inward = (c_a, u) if a <= b else (c_b, -u)
    if d >= 0.5 * large:
        h_small = 0.5 * (gap * (1 + large / d) + small * (small / d))
    else:
        h_small = 0.5 * (d - (diff / d) * (large + small))
    center = c_small + h_small * inward

    if outer == 0 or inner == 0:
        return "tangent", center, 0.0, u

    # Factored R^2 from Section 2, taking square roots before multiplying.
    radius = (
        0.5
        * sqrt(outer)
        * sqrt(d + large + small)
        * sqrt(inner / d)
        * sqrt(1 + diff / d)
    )
    return "circle", center, radius, u


def circle_samples(center, radius, normal, count=240):
    # Pick the coordinate axis least aligned with the plane normal.
    axis = np.eye(3)[np.argmin(np.abs(normal))]
    p = np.cross(normal, axis)
    p /= np.linalg.norm(p)
    q = np.cross(normal, p)
    theta = np.linspace(0, 2 * np.pi, count)
    return center + radius * (np.cos(theta)[:, None] * p + np.sin(theta)[:, None] * q)


def sphere_surface(center, radius, color, name):
    azimuth, polar = np.meshgrid(
        np.linspace(0, 2 * np.pi, 72), np.linspace(0, np.pi, 40)
    )
    x = center[0] + radius * np.sin(polar) * np.cos(azimuth)
    y = center[1] + radius * np.sin(polar) * np.sin(azimuth)
    z = center[2] + radius * np.cos(polar)
    return go.Surface(
        x=x,
        y=y,
        z=z,
        name=name,
        showlegend=True,
        opacity=0.35,
        showscale=False,
        colorscale=[[0, color], [1, color]],
    )


c_a, a = np.array([0.0, 0.0, 0.0]), 3.0
c_b, b = np.array([4.0, 0.0, 0.0]), 2.0
kind, center, radius, normal = sphere_meet(c_a, a, c_b, b)
fig = go.Figure(
    [
        sphere_surface(c_a, a, "#3686c6", "Sphere A"),
        sphere_surface(c_b, b, "#e6863a", "Sphere B"),
    ]
)
if kind == "circle":
    points = circle_samples(center, radius, normal)
    for c, r in [(c_a, a), (c_b, b)]:
        np.testing.assert_allclose(np.linalg.norm(points - c, axis=1), r)
    fig.add_trace(
        go.Scatter3d(
            x=points[:, 0],
            y=points[:, 1],
            z=points[:, 2],
            mode="lines",
            line=dict(color="#19202b", width=8),
            name=f"Meet circle, R = {radius:.6g}",
        )
    )
if kind in {"circle", "tangent"}:
    fig.add_trace(
        go.Scatter3d(
            x=[center[0]],
            y=[center[1]],
            z=[center[2]],
            mode="markers",
            name="Circle center" if kind == "circle" else "Contact point",
        )
    )
fig.update_layout(title=f"Sphere meet — {kind}", scene_aspectmode="data")
fig.show()
```

Both examples use the same geometry but different representations. In the Kingdon example the meet is a blade you can rotate, translate, or combine with more constraints. For rendering, sample the circle from $(m,R,u)$, where $u$ is its plane normal. Keep the center, radius, and branch classification available as ordinary values for labels or hover information.
