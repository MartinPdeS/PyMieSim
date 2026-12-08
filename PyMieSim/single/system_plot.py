"""Matplotlib geometry for the single-scatterer system plot."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.text import Annotation
from mpl_toolkits.mplot3d import proj3d
from .detector import CoherentMode, IntegratingSphere


class _SceneLabel(Annotation):
    """Keep a screen-space label attached to its 3D anchor during rotation."""

    def __init__(self, *, ax, point, text, offset):
        self.point = point
        super().__init__(
            text,
            xy=(0, 0),
            xytext=offset,
            textcoords="offset points",
            ha="left" if offset[0] > 0 else "right",
            va="center",
            fontsize=9,
            annotation_clip=False,
            clip_on=False,
            zorder=100,
            color="#193c43",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=2),
            arrowprops=dict(arrowstyle="-", color="#6d8788", lw=0.8),
        )
        ax.add_artist(self)
        self.set_clip_path(None)

    def draw(self, renderer):
        """Project the anchor using the current camera."""
        self.xy = proj3d.proj_transform(*self.point, self.axes.get_proj())[:2]
        super().draw(renderer)


def _ray_endpoints(*, sine, cosine, height, index_ratio):
    """Return interface radii and unit-sphere endpoints in detector-local coordinates."""
    crossing = height * sine / cosine
    transmitted_sine = np.clip(index_ratio * sine, 0, 1)
    transmitted_cosine = np.sqrt(1 - transmitted_sine**2)
    # Positive root of |crossing_point + distance * transmitted_direction|² = 1.
    projection = crossing * transmitted_sine + height * transmitted_cosine
    distance = np.sqrt(projection**2 + 1 - crossing**2 - height**2) - projection
    return crossing, crossing + distance * transmitted_sine, height + distance * transmitted_cosine


def _draw_directional_detector(*, ax, setup, scatterer_index, detector_index, show_cone, show_colorbar):
    """Draw the angular samples and collection geometry and return the detector basis."""
    detector = setup.detector
    mesh = detector.mesh
    base = mesh.base_cartesian
    x, y, z = (np.asarray(component.magnitude) for component in (base.x, base.y, base.z))
    angle = detector.max_angle.to("radian").magnitude
    # The native mesh tilts about x then y, and rolls around its first sampled ray.
    gamma, phi = mesh.gamma_offset.magnitude, mesh.phi_offset.magnitude
    cg, sg = np.cos(gamma), np.sin(gamma)
    cp, sp = np.cos(phi), np.sin(phi)
    # Rows are the detector-local x, y and z basis vectors in scene coordinates.
    basis = np.array([[cp, 0, -sp], [sp * sg, cg, cp * sg], [sp * cg, -sg, cp * cg]])
    roll = mesh.rotation.magnitude
    if roll:
        axis = np.array([x[0], y[0], z[0]]) @ basis
        # Rodrigues rotation of each basis vector about the native roll axis.
        basis = (np.cos(roll) * basis + np.sin(roll) * np.cross(axis, basis)
                 + (1 - np.cos(roll)) * np.outer(basis @ axis, axis))

    rim, rim_z = np.sin(angle), np.cos(angle)
    medium = getattr(setup.scatterer.medium, "name", f"n = {scatterer_index:.3f}")
    local_samples = np.column_stack((x, y, z))
    field_indices = slice(None)
    # The marginal ray must cross the plane inside the unit sphere.
    height = min(0.39, 0.5 * rim_z)
    grid = np.linspace(-1.5, 1.5, 13)
    grid_x, grid_y = np.meshgrid(grid, grid)
    plane = np.column_stack((grid_x.ravel(), grid_y.ravel(), np.full(grid_x.size, height))) @ basis
    ax.plot_surface(*plane.T.reshape(3, *grid_x.shape), color="#b4d7d4", alpha=.20,
                    edgecolor=(.38, .55, .55, .33), linewidth=.55, shade=False, label="Interface")
    _SceneLabel(ax=ax, point=[-1.25, .35, height] @ basis, text="Interface", offset=(-12, 16))

    if scatterer_index != detector_index:
        ratio = scatterer_index / detector_index
        sine = np.hypot(x, y)
        # Discrete annular meshes can straddle the grazing or critical angle.
        field_indices = (z > height) & (ratio * sine <= 1 + 8 * np.finfo(float).eps)
        _, radius, axial = _ray_endpoints(
            sine=sine[field_indices], cosine=z[field_indices], height=height, index_ratio=ratio
        )
        azimuth = np.arctan2(y[field_indices], x[field_indices])
        local_samples = np.column_stack((radius * np.cos(azimuth), radius * np.sin(azimuth), axial))
        crossing, rim, rim_z = _ray_endpoints(sine=np.sin(angle), cosine=np.cos(angle), height=height, index_ratio=ratio)
        segments = [(0., height, [0., crossing], "#25888c"), (height, rim_z, [crossing, rim], "#bd773b")]

        transmitted_angle = np.arcsin(np.clip(ratio * np.sin(angle), 0, 1))
        transmitted_medium = getattr(detector.medium, "name", f"n = {detector_index:.3f}")
        _SceneLabel(ax=ax, point=[(crossing + rim) / 2, 0, (height + rim_z) / 2] @ basis,
                    text=f"{transmitted_medium}  ·  {np.degrees(transmitted_angle):.1f}°", offset=(32, -2))
        medium_anchor = [-crossing / 2, 0, height / 2]
    else:
        segments = [(0., rim_z, [0., rim], "#25888c")]
        medium_anchor = [-rim / 2, 0, rim_z / 2]

    _SceneLabel(ax=ax, point=medium_anchor @ basis, text=f"{medium}  ·  {np.degrees(angle):.1f}°", offset=(-34, -2))
    samples = local_samples @ basis
    if isinstance(detector, CoherentMode):
        from PyMieSim.colormaps import blue_black_red

        field = np.real(detector.scalar_field)[field_indices]
        limit = np.max(np.abs(field), initial=0.0) or 1.0
        points = ax.scatter(
            *samples.T, c=field, cmap=blue_black_red, vmin=-limit, vmax=limit, s=12, depthshade=False
        )
        if show_colorbar:
            ax.figure.colorbar(points, ax=ax, label="Collecting field real part")
    else:
        ax.scatter(*samples.T, color="#273739", s=5, linewidths=0, depthshade=False)

    if show_cone:
        longitude = np.linspace(0, 2 * np.pi, 97)
        for lower, upper, radii, color in segments:
            r = np.array(radii)[:, None]
            rings = np.stack(
                np.broadcast_arrays(
                    r * np.cos(longitude), r * np.sin(longitude), np.array([lower, upper])[:, None]
                ),
                axis=-1,
            )
            surface = rings @ basis
            ax.plot_surface(
                *np.moveaxis(surface, -1, 0),
                color=color,
                alpha=0.10,
                shade=False,
                linewidth=0,
                rstride=1,
                cstride=1,
            )
            ax.plot(*surface[-1].T, color=color, lw=1.1)
            for side in [5, 53]:
                ax.plot(*surface[:, side].T, color=color, lw=1.8)

    if len(samples):
        _SceneLabel(ax=ax, point=samples[len(samples) // 2], text="Detector samples", offset=(30, 18))
    return basis


def plot_system(
    *,
    setup,
    scatterer_index,
    detector_index,
    electric_field,
    show_axes,
    show_colorbar,
    show_detector_cone,
    show_unit_sphere,
    figure_size,
):
    """Render the prepared setup using indices resolved at the source wavelength."""
    detector = setup.detector
    fig = plt.figure(figsize=(figure_size, figure_size))
    ax = fig.add_subplot(111, projection="3d")
    setup.source._add_to_ax(
        ax, show_axes=show_axes, origin_z=-0.72, propagation_length=0.60, electric_field_length=0.44,
        linewidth=2, propagation_color="#486472", electric_field_color="#6745a0",
    )
    setup.scatterer._add_to_ax(ax, show_axes=show_axes, show_unit_sphere=show_unit_sphere)
    basis = np.eye(3)
    if isinstance(detector, IntegratingSphere):
        detector._add_to_ax(ax, show_axes=show_axes, point_radial_offset=1., field_point_size=5.)
        coordinates = detector.mesh.cartesian
        anchor = [component.magnitude[0] for component in (coordinates.x, coordinates.y, coordinates.z)]
        _SceneLabel(ax=ax, point=anchor, text="Detector samples", offset=(30, 18))
    elif detector is not None:
        basis = _draw_directional_detector(
            ax=ax, setup=setup, scatterer_index=scatterer_index, detector_index=detector_index,
            show_cone=show_detector_cone is None or show_detector_cone, show_colorbar=show_colorbar,
        )
    _SceneLabel(ax=ax, point=(0, 0, 0), text=type(setup.scatterer).__name__, offset=(34, -4))
    _SceneLabel(ax=ax, point=(0, 0, -.40), text="Incident light", offset=(-35, -4))
    norm = np.hypot(*electric_field)
    ex, ey = np.asarray(electric_field) / norm if norm else (1.0, 0.0)
    _SceneLabel(ax=ax, point=(0.44 * ex, 0.44 * ey, -0.72), text="Polarization (E)", offset=(18, -8))

    # Look across the local interface even when the detector is tilted sideways.
    elevation, azimuth = np.deg2rad([15, -71])
    camera = [np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)] @ basis
    ax.view_init(
        elev=np.degrees(np.arcsin(np.clip(camera[2], -1, 1))), azim=np.degrees(np.arctan2(camera[1], camera[0]))
    )
    # Fit the same detector-local envelope with or without a visible interface.
    bounds = np.maximum(1.05, 1.5 * (np.abs(basis[0]) + np.abs(basis[1])) + .39 * np.abs(basis[2]) + .05)
    ax.set(xlim=(-bounds[0], bounds[0]), ylim=(-bounds[1], bounds[1]), zlim=(-bounds[2], bounds[2]))
    ax.set_box_aspect(bounds)

    fig.tight_layout()
    plt.show()
    return fig
