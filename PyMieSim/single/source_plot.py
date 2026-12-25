"""Schematic illumination geometry for Plotly 3D source overlays."""

import numpy as np
from plotly import graph_objects as go
from .scatterer import BaseScatterer, CoreShell, Sphere
from .source import BaseSource, Gaussian


WAIST_RADIUS_FRACTION = 0.14
WAIST_AXIAL_FRACTION = 0.7


def equal_scale_scene(*, axes, eye):
    """Keep one scene unit the same length along each Cartesian axis.

    Parameters
    ----------
    axes : dict
        Plotly axis settings with explicit increasing ranges in scene units.
    eye : array_like
        Three camera coordinates in Plotly scene space.

    Returns
    -------
    dict
        Orthographic scene with box lengths proportional to the displayed spans.
    """
    # Plotly data mode measures trace extents, which can differ from the
    # fixed axis ranges when a field is directional or a source is offset.
    spans = np.array([np.ptp(axes[key + "axis"]["range"]) for key in "xyz"])
    scale = max(np.cbrt(np.prod(spans)), np.max(spans) / 1.35)
    return dict(
        **{
            key: dict(axis, showbackground=False, gridcolor="rgba(80,105,135,0.18)", zerolinecolor="rgba(80,105,135,0.32)")
            for key, axis in axes.items()
        },
        aspectmode="manual",
        aspectratio=dict(zip("xyz", spans / scale)),
        camera=dict(eye=dict(zip("xyz", eye)), projection=dict(type="orthographic")),
    )


def add_surface(*, figure, coordinates, color, opacity, name):
    """Add a constant-color surface from three equally shaped coordinate grids."""
    x, y, z = coordinates
    figure.add_surface(
        x=x,
        y=y,
        z=z,
        colorscale=[[0, color], [1, color]],
        opacity=opacity,
        showscale=False,
        name=name,
        hoverinfo="name",
    )


def add_vectors(*, figure, origins, vectors, color, name, opacity=1.0):
    """Draw arrows with tails and displacements supplied as three coordinate arrays."""
    starts = np.asarray(origins).reshape(3, -1)
    directions = np.asarray(vectors).reshape(3, -1)
    ends = starts + directions
    lines = np.stack((starts, ends, np.full_like(ends, np.nan)), axis=-1).reshape(3, -1)
    figure.add_scatter3d(
        x=lines[0],
        y=lines[1],
        z=lines[2],
        mode="lines",
        line=dict(color=color, width=4),
        name=name,
        opacity=opacity,
        hoverinfo="name",
    )
    figure.add_cone(
        x=ends[0],
        y=ends[1],
        z=ends[2],
        u=directions[0],
        v=directions[1],
        w=directions[2],
        colorscale=[[0, color], [1, color]],
        showscale=False,
        anchor="tip",
        sizemode="raw",
        sizeref=0.28,
        opacity=opacity,
        name=name,
        hoverinfo="name",
    )


def add_source_vectors(*, figure, source, origin_z, length, electric_length):
    """Return the unit transverse polarization used to draw the two source arrows."""
    field = np.real(source.polarization.jones_vector)
    norm = np.linalg.norm(field)
    ex, ey = field / norm if norm else (1.0, 0.0)
    for vector, color, name in [
        ((0, 0, length), "#bf403c", "Incident light"),
        ((ex * electric_length, ey * electric_length, 0), "#365fb0", "Polarization (E)"),
    ]:
        add_vectors(figure=figure, origins=(0, 0, origin_z), vectors=vector, color=color, name=name)
    return ex, ey


def add_source_geometry(*, ax: go.Figure, focused: bool, origin_z: float, length: float) -> None:
    """Draw the incident source in the dimensionless coordinates of the plot.

    Parameters
    ----------
    ax : go.Figure
        Target axis with propagation along +z.
    focused : bool
        Draw a beam envelope for focused illumination or parallel wavefronts
        for plane-wave illumination.
    origin_z, length : float
        Start and longitudinal extent of the schematic in plot coordinates.
    """
    color = "#207d91"
    if focused:
        axial = np.linspace(0, 1, 41)
        angle = np.linspace(0, 2 * np.pi, 33)
        radius = length * WAIST_RADIUS_FRACTION * np.hypot(1, (axial - WAIST_AXIAL_FRACTION) / 0.23)
        x = radius[:, None] * np.cos(angle)
        y = radius[:, None] * np.sin(angle)
        z = np.broadcast_to(origin_z + length * axial[:, None], x.shape)
        add_surface(figure=ax, coordinates=(x, y, z), color=color, opacity=0.25, name="Gaussian envelope")
    else:
        grid = length * np.linspace(-0.4, 0.4, 5)
        x, y = np.meshgrid(grid, grid)
        for fraction in (0.12, 0.5, 0.88):
            z = np.full_like(x, origin_z + fraction * length)
            add_surface(figure=ax, coordinates=(x, y, z), color=color, opacity=0.15, name="Wavefront")
            # Separate rows and columns with gaps so no diagonals connect adjacent lines.
            paths = []
            for coordinates in (x, y, z):
                lines = np.vstack((coordinates, coordinates.T))
                paths.append(np.pad(lines, ((0, 0), (0, 1)), constant_values=np.nan).ravel())
            ax.add_scatter3d(
                x=paths[0], y=paths[1], z=paths[2], mode="lines", name="Wavefront grid",
                line=dict(color=color, width=1.6), hoverinfo="skip", showlegend=False,
            )


def scatterer_center(*, scatterer: BaseScatterer, source: BaseSource, origin_z: float, length: float) -> np.ndarray:
    """Map the scatterer center into the source schematic's display coordinates.

    The sphere position specifies displacement from the waist in physical units.
    Use its drawn waist radius as the common length scale for x, y and z.
    A plane wave has no position parameter and uses an on-axis reference point.
    """
    center = np.array([0.0, 0.0, origin_z + length * WAIST_AXIAL_FRACTION])
    if isinstance(source, Gaussian) and isinstance(scatterer, (Sphere, CoreShell)):
        offset = (scatterer.position / source.waist).to("").magnitude
        center += length * WAIST_RADIUS_FRACTION * offset
    return center
