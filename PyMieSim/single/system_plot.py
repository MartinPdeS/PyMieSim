"""Plotly geometry for the single-scatterer system plot."""

import numpy as np
from PyMieSim._plot_style import COLORBAR_STYLE, LEGEND_STYLE, TRANSPARENT, StyledFigure
from PyMieSim.colormaps import blue_black_red
from .detector import CoherentMode, IntegratingSphere
from .source import Gaussian
from .source_plot import WAIST_AXIAL_FRACTION, add_source_geometry, add_source_vectors, add_surface, equal_scale_scene


def _label(*, ax, point, text, offset):
    """Attach an annotation to a scene coordinate during camera rotation."""
    ax.layout.scene.annotations += (
        dict(
            x=point[0],
            y=point[1],
            z=point[2],
            text=text,
            ax=offset[0] * 2,
            ay=-offset[1] * 2,
            arrowhead=0,
            bgcolor="rgba(255,255,255,.82)",
        ),
    )


def _scatterer(*, figure, particle, show_unit_sphere):
    """Render a schematic with dimensionless outer radius 0.1 and physical layer ratios."""
    angle = np.linspace(0, 2 * np.pi, 65)
    polar = np.linspace(0, np.pi, 33)[:, None]
    sphere = np.array(np.broadcast_arrays(np.sin(polar) * np.cos(angle), np.sin(polar) * np.sin(angle), np.cos(polar)))
    if show_unit_sphere:
        add_surface(figure=figure, coordinates=sphere, color="gray", opacity=0.12, name="Unit sphere")
    if type(particle).__name__ == "InfiniteCylinder":
        grid = np.broadcast_arrays(0.1 * np.cos(angle), np.array([[-1.0], [1.0]]), 0.1 * np.sin(angle))
        add_surface(figure=figure, coordinates=grid, color="#213847", opacity=1, name="Cylinder")
        return
    radii = [1.0]
    if hasattr(particle, "core_diameter"):
        radius = particle.core_diameter / 2
        radii = [radius]
        if hasattr(particle, "inner_shell_thickness"):
            radii.extend([radius + particle.inner_shell_thickness, particle.radius])
        else:
            radii.append(radius + particle.shell_thickness)
    for index, radius in enumerate(radii):
        if index and radius == radii[index - 1]:
            continue
        add_surface(
            figure=figure,
            coordinates=sphere * 0.1 * float(radius / radii[-1]),
            color=["#213847", "teal", "gray"][index],
            opacity=0.32 if index else 1,
            name=f"Layer {index + 1}",
        )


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
        basis = (
            np.cos(roll) * basis
            + np.sin(roll) * np.cross(axis, basis)
            + (1 - np.cos(roll)) * np.outer(basis @ axis, axis)
        )

    rim, rim_z = np.sin(angle), np.cos(angle)
    medium = getattr(setup.scatterer.medium, "name", f"n = {scatterer_index:.3f}")
    local_samples = np.column_stack((x, y, z))
    field_indices = slice(None)
    # The marginal ray must cross the plane inside the unit sphere.
    height = min(0.39, 0.5 * rim_z)
    grid = np.linspace(-1.5, 1.5, 13)
    grid_x, grid_y = np.meshgrid(grid, grid)
    plane = np.column_stack((grid_x.ravel(), grid_y.ravel(), np.full(grid_x.size, height))) @ basis
    add_surface(
        figure=ax, coordinates=plane.T.reshape(3, *grid_x.shape), color="#83babb", opacity=0.25, name="Interface"
    )
    _label(ax=ax, point=[-1.25, 0.35, height] @ basis, text="Interface", offset=(-12, 16))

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
        crossing, rim, rim_z = _ray_endpoints(
            sine=np.sin(angle), cosine=np.cos(angle), height=height, index_ratio=ratio
        )
        segments = [(0.0, height, [0.0, crossing], "#25888c"), (height, rim_z, [crossing, rim], "#bd773b")]

        transmitted_angle = np.arcsin(np.clip(ratio * np.sin(angle), 0, 1))
        transmitted_medium = getattr(detector.medium, "name", f"n = {detector_index:.3f}")
        _label(
            ax=ax,
            point=[(crossing + rim) / 2, 0, (height + rim_z) / 2] @ basis,
            text=f"{transmitted_medium}  ·  {np.degrees(transmitted_angle):.1f}°",
            offset=(32, -2),
        )
        medium_anchor = [-crossing / 2, 0, height / 2]
    else:
        segments = [(0.0, rim_z, [0.0, rim], "#25888c")]
        medium_anchor = [-rim / 2, 0, rim_z / 2]

    _label(ax=ax, point=medium_anchor @ basis, text=f"{medium}  ·  {np.degrees(angle):.1f}°", offset=(-34, -2))
    samples = local_samples @ basis
    if isinstance(detector, CoherentMode):
        field = np.real(detector.scalar_field)[field_indices]
        limit = np.max(np.abs(field), initial=0.0) or 1.0
        marker = dict(
            color=field,
            colorscale=blue_black_red,
            cmin=-limit,
            cmax=limit,
            size=3,
            showscale=show_colorbar,
            colorbar=dict(**COLORBAR_STYLE, title_text="Collecting field<br>real part"),
        )
    else:
        marker = dict(color="#273739", size=2)
    ax.add_scatter3d(
        x=samples[:, 0], y=samples[:, 1], z=samples[:, 2], mode="markers", marker=marker, name="Detector samples"
    )

    if show_cone:
        longitude = np.linspace(0, 2 * np.pi, 97)
        for lower, upper, radii, color in segments:
            r = np.array(radii)[:, None]
            rings = np.stack(
                np.broadcast_arrays(r * np.cos(longitude), r * np.sin(longitude), np.array([lower, upper])[:, None]),
                axis=-1,
            )
            surface = rings @ basis
            add_surface(
                figure=ax, coordinates=np.moveaxis(surface, -1, 0), color=color, opacity=0.12, name="Collection cone"
            )
            for path in (surface[-1], surface[:, 5], surface[:, 53]):
                ax.add_scatter3d(
                    x=path[:, 0], y=path[:, 1], z=path[:, 2], mode="lines", line_color=color, name="Cone outline"
                )

    if len(samples):
        _label(ax=ax, point=samples[len(samples) // 2], text="Detector samples", offset=(30, 18))
    return basis


def plot_system(
    *,
    setup,
    scatterer_index,
    detector_index,
    show,
    show_axes,
    show_colorbar,
    show_detector_cone,
    show_unit_sphere,
    figure_size,
):
    """Render the prepared setup using indices resolved at the source wavelength."""
    detector = setup.detector
    ax = StyledFigure()
    origin_z = -0.90
    vector_length = 0.78
    focused = isinstance(setup.source, Gaussian)
    # Place the beam waist at the system origin.
    add_source_geometry(ax=ax, focused=focused, origin_z=origin_z, length=-origin_z / WAIST_AXIAL_FRACTION if focused else vector_length)
    ex, ey = add_source_vectors(figure=ax, source=setup.source, origin_z=origin_z, length=vector_length, electric_length=0.44)
    _scatterer(figure=ax, particle=setup.scatterer, show_unit_sphere=show_unit_sphere)
    basis = np.eye(3)
    if isinstance(detector, IntegratingSphere):
        coordinates = detector.mesh.cartesian
        ax.add_scatter3d(
            x=coordinates.x.magnitude,
            y=coordinates.y.magnitude,
            z=coordinates.z.magnitude,
            mode="markers",
            marker_size=2,
            name="Detector samples",
        )
        anchor = [component.magnitude[0] for component in (coordinates.x, coordinates.y, coordinates.z)]
        _label(ax=ax, point=anchor, text="Detector samples", offset=(30, 18))
    elif detector is not None:
        basis = _draw_directional_detector(
            ax=ax,
            setup=setup,
            scatterer_index=scatterer_index,
            detector_index=detector_index,
            show_cone=show_detector_cone is None or show_detector_cone,
            show_colorbar=show_colorbar,
        )
    _label(ax=ax, point=(0, 0, 0), text=type(setup.scatterer).__name__, offset=(34, -4))
    _label(ax=ax, point=(0, 0, origin_z + vector_length / 2), text="Incident light", offset=(-48, -4))
    _label(ax=ax, point=(0.44 * ex, 0.44 * ey, origin_z), text="Polarization (E)", offset=(18, -8))

    # Look across the local interface even when the detector is tilted sideways.
    elevation, azimuth = np.deg2rad([27, -71])
    camera = [np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)] @ basis
    # Fit the same detector-local envelope with or without a visible interface.
    bounds = np.maximum(1.05, 1.5 * (np.abs(basis[0]) + np.abs(basis[1])) + 0.39 * np.abs(basis[2]) + 0.05)
    axes = {
        key + "axis": dict(visible=show_axes, title=key, range=[-bound, bound]) for key, bound in zip("xyz", bounds)
    }
    ax.update_layout(
        width=figure_size * 100,
        height=figure_size * 100,
        showlegend=False,
        legend=LEGEND_STYLE,
        paper_bgcolor=TRANSPARENT,
        margin=dict(l=0, r=12, t=0, b=0),
        scene=dict(**equal_scale_scene(axes=axes, eye=camera * 1.65), bgcolor=TRANSPARENT),
    )
    if show:
        ax.show()
    return ax
