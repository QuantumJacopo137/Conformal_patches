"""Interactive Plotly figure: unit sphere with patch circles, run summary, size histogram.

Patches are filled spherical caps with a thin outline.
Layout: the 3D view on the left; on the right a summary table (top) and the patch
size distribution (bottom). Colours are the Hylleraas Centre palette.
"""

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from cga.patches import (
    circle_samples,
    coverage_window,
    patch_circle,
    to_spherical,
)
from cga.sizes import size_pdf

# Hylleraas Centre colours (graphical profile: Hylleraas Blue, Sky Blue, Black).
BLUE, SKY_BLUE, BLACK = "#2b38ff", "#17d9ff", "#000000"
FONT = {"family": "Helvetica, Arial, sans-serif", "size": 13, "color": BLACK}


def patch_figure(placement, p, time_elapsed):
    """Build the figure for a finished run. `p` is a cga.params.Parameters."""
    centres, sizes = placement.centres, placement.sizes
    fig = make_subplots(
        rows=2,
        cols=2,
        column_widths=[0.66, 0.34],
        row_heights=[0.5, 0.5],
        specs=[
            [{"type": "scene", "rowspan": 2}, {"type": "table"}],
            [None, {"type": "xy"}],
        ],
        horizontal_spacing=0.04,
        vertical_spacing=0.12,
        subplot_titles=("", "Run summary", "Patch size distribution"),
    )
    sphere, fill, circles, centre_points = _sphere_traces(centres, sizes)
    for trace in (sphere, fill, circles, centre_points):
        fig.add_trace(trace, row=1, col=1)  # the sphere stays trace 0 for the slider
    fig.add_trace(_summary_table(placement, p, time_elapsed), row=1, col=2)
    _add_size_distribution(fig, sizes, p)

    pct = 100 * placement.covered
    fig.update_layout(
        title={
            "text": "Non-intersecting circular patches on the unit sphere"
            f"<br><sup>{len(sizes)} patches covering {pct:.2f}% of the sphere surface"
            f" (requested {100 * p.area_covered:g}%)</sup>",
            "x": 0.02,
        },
        font=FONT,
        paper_bgcolor="white",
        plot_bgcolor="white",
        scene={
            "aspectmode": "data",
            "xaxis": {"title": "x", "backgroundcolor": "white"},
            "yaxis": {"title": "y", "backgroundcolor": "white"},
            "zaxis": {"title": "z", "backgroundcolor": "white"},
        },
        legend={"orientation": "h", "x": 0.0, "y": 0.02, "yanchor": "bottom"},
        margin={"l": 30, "r": 30, "t": 90, "b": 30},
        sliders=[_opacity_slider()],
    )
    return fig


def cap_mesh(centres, sizes, rings=2, segments=16, radius=1.001):
    """Triangle mesh (vertices, faces) filling every patch cap on the sphere.

    A cap has angular radius alpha = 2 arcsin(b/2) around its centre u. Vertices are
    the apex u and `rings` circles u cos(psi) + sin(psi)(cos t p + sin t q) with psi up
    to alpha, so the outer ring is exactly the patch circle. All patches go into one
    mesh, drawn at `radius` just above the surface.
    """
    alpha = 2 * np.arcsin(np.asarray(sizes) / 2)
    t = np.linspace(0, 2 * np.pi, segments, endpoint=False)
    k, k_next = np.arange(segments), (np.arange(segments) + 1) % segments
    per_patch = 1 + rings * segments
    verts, faces = [], []
    for n, (u, a) in enumerate(zip(centres, alpha)):
        p = np.cross(u, np.eye(3)[np.argmin(np.abs(u))])
        p /= np.linalg.norm(p)
        q = np.cross(u, p)
        psi = a * np.arange(1, rings + 1) / rings
        ring_dirs = np.cos(t)[:, None] * p + np.sin(t)[:, None] * q
        verts.append(u[None])
        verts.append(
            (
                np.cos(psi)[:, None, None] * u + np.sin(psi)[:, None, None] * ring_dirs
            ).reshape(-1, 3)
        )
        base = n * per_patch
        faces.append(
            np.column_stack([np.full(segments, base), base + 1 + k, base + 1 + k_next])
        )
        for r in range(rings - 1):
            inner, outer = base + 1 + r * segments, base + 1 + (r + 1) * segments
            faces.append(np.column_stack([inner + k, outer + k, outer + k_next]))
            faces.append(np.column_stack([inner + k, outer + k_next, inner + k_next]))
    if not verts:
        return np.empty((0, 3)), np.empty((0, 3), dtype=int)
    return radius * np.vstack(verts), np.vstack(faces)


def _sphere_traces(centres, sizes):
    """Opaque unit sphere, filled patches, patch outlines, optional centre points."""
    theta, phi = to_spherical(centres)
    h, R = patch_circle(sizes)
    lines, info = [], []
    for i, (u, hi, Ri, b, t, f) in enumerate(zip(centres, h, R, sizes, theta, phi)):
        ring = 1.002 * circle_samples(hi * u, Ri, u, count=41)  # above the filled caps
        row = [i, t, f, b, Ri]  # hover numbers, shown through a template
        lines += [ring, np.full((1, 3), np.nan)]
        info += [np.tile(row, (len(ring), 1)), np.full((1, 5), np.nan)]
    xyz = np.vstack(lines) if lines else np.empty((0, 3))
    hover = np.vstack(info).astype(np.float32) if info else np.empty((0, 5))

    az, po = np.meshgrid(np.linspace(0, 2 * np.pi, 72), np.linspace(0, np.pi, 40))
    sphere = go.Surface(
        x=np.sin(po) * np.cos(az),
        y=np.sin(po) * np.sin(az),
        z=np.cos(po),
        opacity=1.0,
        showscale=False,
        colorscale=[[0, SKY_BLUE], [1, SKY_BLUE]],
        hoverinfo="skip",
        name="Unit sphere",
        showlegend=True,
    )
    V, F = cap_mesh(centres, sizes)
    fill = go.Mesh3d(
        x=V[:, 0],
        y=V[:, 1],
        z=V[:, 2],
        i=F[:, 0],
        j=F[:, 1],
        k=F[:, 2],
        color=BLUE,
        lighting={"ambient": 0.85, "diffuse": 0.4, "specular": 0.1},
        hoverinfo="skip",
        name=f"Patches (N={len(sizes)})",
        legendgroup="patches",
        showlegend=True,
    )
    circles = go.Scatter3d(
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        mode="lines",
        line={"color": BLACK, "width": 2},
        customdata=hover,
        hovertemplate=(
            "patch %{customdata[0]:.0f}<br>theta=%{customdata[1]:.4f}"
            "<br>phi=%{customdata[2]:.4f}<br>R_patch=%{customdata[3]:.4f}"
            "<br>circle R=%{customdata[4]:.4f}<extra></extra>"
        ),
        name="Patch outlines",
        legendgroup="patches",
        showlegend=False,
    )
    centre_points = go.Scatter3d(
        x=centres[:, 0],
        y=centres[:, 1],
        z=centres[:, 2],
        mode="markers",
        marker={"size": 2, "color": BLACK},
        visible="legendonly",
        hoverinfo="skip",
        name="Patch centres",
    )
    return sphere, fill, circles, centre_points


def _opacity_slider():
    """Slider that sets the sphere opacity (trace 0), starting at 1.00."""
    return {
        "active": 10,
        "steps": [
            {"label": f"{v:.2f}", "method": "restyle", "args": [{"opacity": [v]}, [0]]}
            for v in np.linspace(0, 1, 11)
        ],
        "currentvalue": {"prefix": "Sphere opacity: "},
        "x": 0.0,
        "len": 0.62,
        "pad": {"t": 30},
    }


def _summary_table(placement, p, time_elapsed):
    """Two-column table with the run results and the main settings."""
    lo, hi = coverage_window(
        p.area_covered, p.threshold_area_covered, p.only_excess_area
    )
    rows = [
        ("Amount of patches", f"{len(placement.sizes)}"),
        ("Area covered", f"{placement.covered:.4f}  ({100 * placement.covered:.2f}%)"),
        ("Requested", f"{p.area_covered:g}"),
        ("Accepted window", f"{lo:.4f} to {hi:.4f}"),
        ("Window mode", "excess only" if p.only_excess_area else "symmetric"),
        ("average_patch_size", f"{p.average_patch_size:g}"),
        ("distribution_width", f"{p.distribution_width:g}"),
        ("size_distribution", p.size_distribution),
        ("placement_order", p.placement_order),
        ("collision_buffer", f"{p.collision_buffer:g}"),
        ("Candidates drawn", f"{placement.attempts}"),
        ("Time_elapsed", f"{time_elapsed:.2f} s"),
        ("Status", placement.status),
    ]
    names, values = zip(*rows)
    return go.Table(
        columnwidth=[1.1, 1.3],
        header={
            "values": ["Quantity", "Value"],
            "fill_color": BLUE,
            "font": {"color": "white", "size": 13},
            "align": "left",
        },
        cells={
            "values": [names, values],
            "fill_color": [["white", "#eef9fc"] * 7],
            "line_color": SKY_BLUE,
            "font": {"color": BLACK, "size": 12},
            "align": "left",
            "height": 24,
        },
    )


def _add_size_distribution(fig, sizes, p):
    """Side panel: the size law that was drawn from and the sizes actually placed.

    The x axis is the patch size b in unit-sphere lengths, the same units as the
    sphere (radius 1). With placement_order "largest_first" the histogram follows the
    curve; with "random" it leans small because large patches are rejected more often.
    """
    mean, width = p.average_patch_size, p.distribution_width
    spread = width if width > 0 else 0.1 * mean
    x_max = max(mean + 5 * spread, 1.05 * float(np.max(sizes, initial=0)))
    x = np.linspace(max(mean - 4 * spread, 0), x_max, 400)
    fig.add_trace(
        go.Histogram(
            x=sizes,
            histnorm="probability density",
            marker={"color": SKY_BLUE, "line": {"color": BLUE, "width": 0.5}},
            opacity=0.8,
            name="Sizes placed",
        ),
        row=2,
        col=2,
    )
    if width > 0:
        fig.add_trace(
            go.Scatter(
                x=x,
                y=size_pdf(p.size_distribution, mean, width, x),
                mode="lines",
                line={"color": BLUE, "width": 3},
                name=f"{p.size_distribution} used",
            ),
            row=2,
            col=2,
        )
    else:
        fig.add_vline(x=mean, line={"color": BLUE, "width": 3}, row=2, col=2)
    fig.update_xaxes(
        title_text="patch size b (unit-sphere lengths)",
        showline=True,
        linecolor=BLACK,
        gridcolor="#e3e7ee",
        row=2,
        col=2,
    )
    fig.update_yaxes(
        title_text="probability density",
        showline=True,
        linecolor=BLACK,
        gridcolor="#e3e7ee",
        row=2,
        col=2,
    )
