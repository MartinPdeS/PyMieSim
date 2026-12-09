"""Schematic illumination geometry for Matplotlib 3D source overlays."""

import numpy as np
from mpl_toolkits.mplot3d import Axes3D
from .scatterer import BaseScatterer
from .source import BaseSource, Gaussian


WAIST_RADIUS_FRACTION = 0.14
WAIST_AXIAL_FRACTION = 0.7


def add_source_geometry(*, ax: Axes3D, focused: bool, origin_z: float, length: float) -> None:
    """Draw the incident source in the dimensionless coordinates of the plot.

    Parameters
    ----------
    ax : Axes3D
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
        ax.plot_surface(x, y, z, color=color, alpha=0.13, linewidth=0, shade=False)
        ax.plot_wireframe(x, y, z, rstride=14, cstride=4, color=color, linewidth=0.65)
    else:
        grid = length * np.linspace(-0.4, 0.4, 5)
        x, y = np.meshgrid(grid, grid)
        for fraction in (0.12, 0.5, 0.88):
            z = np.full_like(x, origin_z + fraction * length)
            ax.plot_wireframe(x, y, z, color=color, linewidth=0.65)


def scatterer_center(*, scatterer: BaseScatterer, source: BaseSource, origin_z: float, length: float) -> np.ndarray:
    """Map the scatterer center into the source schematic's display coordinates.

    The sphere position specifies displacement from the waist in physical units.
    Use its drawn waist radius as the common length scale for x, y and z.
    A plane wave has no position parameter and uses an on-axis reference point.
    """
    center = np.array([0.0, 0.0, origin_z + length * WAIST_AXIAL_FRACTION])
    if isinstance(source, Gaussian):
        offset = (scatterer.position / source.waist).to("").magnitude
        center += length * WAIST_RADIUS_FRACTION * offset
    return center
