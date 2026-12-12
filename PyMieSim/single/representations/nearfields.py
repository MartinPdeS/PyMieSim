#!/usr/bin/env python
# -*- coding: utf-8 -*-
from typing import Tuple, Optional, Sequence, Dict, List
import logging
import numpy
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from mpl_toolkits.axes_grid1 import make_axes_locatable
from PyMieSim.colormaps import blue_black_red

from PyMieSim.units import Length


LOGGER = logging.getLogger(__name__)


def _plot_coordinates(values: object) -> numpy.ndarray:
    """Return coordinate values as a plain floating-point array.

    Near-field coordinates are stored as Pint quantities so they can be passed
    to the field solver.  Matplotlib does not need (or consistently support)
    those units for a two-dimensional mesh, and converting them explicitly
    avoids Pint's ``UnitStrippedWarning`` during rendering.
    """
    magnitude = getattr(values, "magnitude", values)
    return numpy.asarray(magnitude, dtype=float)


def _normalize_vector(vector: numpy.ndarray, eps: float = 1e-15) -> numpy.ndarray:
    """
    Normalize a 3D vector.

    Parameters
    ----------
    vector
        Vector to normalize.
    eps
        Threshold below which the norm is considered zero.

    Returns
    -------
    numpy.ndarray
        Normalized vector.
    """
    norm = float(numpy.linalg.norm(vector))
    if norm < eps:
        raise ValueError("Vector norm too small to normalize")
    return vector / norm


def _make_plane_basis(plane_normal: Sequence[float]) -> Tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]:
    """
    Build an orthonormal basis for a plane.

    Parameters
    ----------
    plane_normal
        Normal vector of the plane in 3D.

    Returns
    -------
    Tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
        (n_hat, u_hat, v_hat) where u_hat and v_hat span the plane.
    """
    n_hat = _normalize_vector(numpy.array(plane_normal, dtype=float))

    if abs(n_hat[2]) < 0.9:
        candidate = numpy.array([0.0, 0.0, 1.0], dtype=float)
    else:
        candidate = numpy.array([1.0, 0.0, 0.0], dtype=float)

    u_hat = numpy.cross(n_hat, candidate)
    u_hat = _normalize_vector(u_hat)

    v_hat = numpy.cross(n_hat, u_hat)
    v_hat = _normalize_vector(v_hat)

    return n_hat, u_hat, v_hat


def _finalize_figure(
    figure: plt.Figure,
    *,
    tight_layout: bool = True,
    save_as: Optional[str] = None,
    show: bool = True,
    xscale: Optional[str] = None,
    yscale: Optional[str] = None,
    xlim: Optional[Tuple[float, float]] = None,
    ylim: Optional[Tuple[float, float]] = None,
) -> plt.Figure:
    """
    Apply common Matplotlib figure finalization options.

    Parameters
    ----------
    figure
        Figure returned by the plotting routine.
    tight_layout
        If True, call ``figure.tight_layout()`` before returning.
    save_as
        Optional output path used to save the figure.
    show
        If True, display the figure with ``plt.show()``.
    xscale
        Optional x-axis scale applied to every axes in the figure.
    yscale
        Optional y-axis scale applied to every axes in the figure.
    xlim
        Optional x-axis limits applied to every axes in the figure.
    ylim
        Optional y-axis limits applied to every axes in the figure.

    Returns
    -------
    plt.Figure
        Finalized figure.
    """
    for ax in figure.axes:
        if xscale is not None:
            ax.set_xscale(xscale)

        if yscale is not None:
            ax.set_yscale(yscale)

        if xlim is not None:
            ax.set_xlim(*xlim)

        if ylim is not None:
            ax.set_ylim(*ylim)

    if tight_layout:
        figure.tight_layout()

    if save_as is not None:
        figure.savefig(save_as, dpi=300)

    if show:
        plt.show()

    return figure


class NearFields:
    r"""
    Near field visualization for a scatterer.

    This class samples fields over an arbitrary plane defined by an origin and a normal.
    All coordinates are kept as unit aware objects because the C++ wrapper accepts units.

    Important concept
    -----------------
    The plot is parameterized by two in plane coordinates (u, v):

        \mathbf{r}(u, v) = \mathbf{r}_0 + u\,\hat{\mathbf{u}} + v\,\hat{\mathbf{v}}.

    The ranges u_range and v_range define the sampled extent in that plane.
    These replace the old idea of x_range and y_range, because the plane is not necessarily a z slice.

    Parameters
    ----------
    scatterer
        Object exposing compute_total_nearfields, compute_incident_nearfields, compute_scattered_nearfields.
    """

    def __init__(self, setup: object) -> None:
        """
        Initialize NearField object.

        Parameters
        ----------
        scatterer
            Object exposing compute_total_nearfields, compute_incident_nearfields, compute_scattered_nearfields.
        """
        self.setup = setup

        self.sampling: int = 200

        self.u = None
        self.v = None
        self.U = None
        self.V = None

        self.X = None
        self.Y = None
        self.Z = None

        self.plane_origin = None
        self.plane_normal = None
        self.plane_u_hat = None
        self.plane_v_hat = None

        self.u_range = None
        self.v_range = None

    def _default_uv_range(self, extent_scale: float) -> Tuple[Tuple[Length, Length], Tuple[Length, Length]]:
        """
        Define a default sampling extent in the plane.

        The default is symmetric about zero and based on the particle radius.
        extent_scale lets you zoom out.

        Parameters
        ----------
        extent_scale
            Multiplies the default half width.

        Returns
        -------
        Tuple[Tuple[Length, Length], Tuple[Length, Length]]
            (u_range, v_range)
        """
        diameter = getattr(self.setup.scatterer, "diameter", None)
        if diameter is None:
            diameter = getattr(self.setup.scatterer, "total_diameter", None)
        if diameter is None:
            raise ValueError("scatterer must expose diameter or total_diameter to infer a default plotting extent")

        radius = 0.5 * diameter
        half_width = extent_scale * radius

        u_range = (-half_width, half_width)
        v_range = (-half_width, half_width)

        return u_range, v_range

    def _setup_coordinates_plane(
        self,
        *,
        sampling: int,
        plane_origin: Optional[Sequence[Length]] = None,
        plane_normal: Optional[Sequence[float]] = None,
        u_range: Optional[Tuple[Length, Length]] = None,
        v_range: Optional[Tuple[Length, Length]] = None,
        extent_scale: float = 2.5,
    ) -> None:
        """
        Setup the coordinate grid for the sampling plane.

        Parameters
        ----------
        sampling
            Number of points along each in plane direction (u and v).
        plane_origin
            Origin of the sampling plane in 3D space. If None, defaults to (0, 0, z).
        plane_normal
            Normal vector of the sampling plane. If None, defaults to (0, 0, 1).
        u_range
            Range of plane coordinate u along u_hat. If None, inferred from scatterer diameter and extent_scale.
        v_range
            Range of plane coordinate v along v_hat. If None, inferred from scatterer diameter and extent_scale.
        extent_scale
            Scaling factor applied to the default extent derived from the scatterer radius.
        """
        self.sampling = sampling

        if u_range is None or v_range is None:
            inferred_u_range, inferred_v_range = self._default_uv_range(extent_scale=extent_scale)
            if u_range is None:
                u_range = inferred_u_range
            if v_range is None:
                v_range = inferred_v_range

        self.u_range = u_range
        self.v_range = v_range

        u_min, u_max = u_range
        v_min, v_max = v_range

        self.u = numpy.linspace(u_min, u_max, sampling)
        self.v = numpy.linspace(v_min, v_max, sampling)

        U, V = numpy.meshgrid(self.u, self.v, indexing="ij")
        self.U = U
        self.V = V

        if plane_origin is None:
            origin = (0.0, 0.0, 0.0)
        else:
            origin = (plane_origin[0], plane_origin[1], plane_origin[2])

        if plane_normal is None:
            normal = (0.0, 0.0, 1.0)
        else:
            normal = (float(plane_normal[0]), float(plane_normal[1]), float(plane_normal[2]))

        _, u_hat, v_hat = _make_plane_basis(normal)

        self.plane_origin = origin
        self.plane_normal = normal
        self.plane_u_hat = u_hat
        self.plane_v_hat = v_hat

        origin_x, origin_y, origin_z = origin

        self.X = origin_x + U * u_hat[0] + V * v_hat[0]
        self.Y = origin_y + U * u_hat[1] + V * v_hat[1]
        self.Z = origin_z + U * u_hat[2] + V * v_hat[2]

    def _compute_fields(self, field_components: List[str], *, type: str) -> Dict[str, numpy.ndarray]:
        """
        Compute near fields over the sampling plane.

        Parameters
        ----------
        field_components
            List of field components to compute, for example ``Ex``, ``Ey``, ``Ez``, ``|E|``.
        type
            Type of field to compute: total, incident, or scattered.

        Returns
        -------
        Dict[str, numpy.ndarray]
            Dictionary mapping component name to 2D array of values on the plane grid.
        """
        fields: Dict[str, numpy.ndarray] = {}

        x_flat = self.X.reshape(-1)
        y_flat = self.Y.reshape(-1)
        z_flat = self.Z.reshape(-1)

        kwargs = {
            "x": x_flat,
            "y": y_flat,
            "z": z_flat,
        }

        for component in field_components:
            LOGGER.debug("Computing %s near field component: %s", type, component)
            kwargs["field_type"] = component

            if type == "total":
                values = self.setup.get_total_nearfields(**kwargs)
            elif type == "incident":
                values = self.setup.get_incident_nearfields(**kwargs)
            elif type == "scattered":
                values = self.setup.get_scattered_nearfields(**kwargs)
            else:
                raise ValueError(f"Unknown field type: {type}")

            values = getattr(values, "magnitude", values)
            fields[component] = numpy.asarray(values).reshape(self.X.shape)

        return fields

    def compute(
        self,
        *field_components: str,
        type: str = "scattered",
        sampling: int = 200,
        plane_origin: Optional[Sequence[Length]] = None,
        plane_normal: Optional[Sequence[float]] = None,
        u_range: Optional[Tuple[Length, Length]] = None,
        v_range: Optional[Tuple[Length, Length]] = None,
        extent_scale: float = 2.5,
    ) -> Dict[str, numpy.ndarray]:
        """Compute near-field components on the configured sampling plane.

        Parameters
        ----------
        field_components : Sequence[str]
            Components and reductions to evaluate, such as ``"Ex:real"`` or
            ``"E:abs"``.
        type : str
            Field family to evaluate: ``"total"``, ``"incident"``, or
            ``"scattered"``.

        Returns
        -------
        dict[str, numpy.ndarray]
            Requested fields keyed by their component notation. Arrays are
            arranged on the configured ``(u, v)`` sampling grid.
        """
        if not field_components:
            raise ValueError("Provide at least one field component, for example |E|")

        self._setup_coordinates_plane(
            sampling=sampling,
            plane_origin=plane_origin,
            plane_normal=plane_normal,
            u_range=u_range,
            v_range=v_range,
            extent_scale=extent_scale,
        )
        requested_components, _ = self._parse_field_components(field_components)
        return self._compute_fields(list(dict.fromkeys(requested_components)), type=type)

    @staticmethod
    def _parse_field_components(field_components: Sequence[str]) -> Tuple[List[str], List[str]]:
        """
        Parse field components into their main component and part.

        Parameters
        ----------
        field_components
            Sequence of field components, for example ``Ex:real``, ``|E|:abs``.

        Returns
        -------
        Tuple[List[str], List[str]]
            Two lists: one with the main components and one with the parts.
        """
        components: List[str] = []
        parts: List[str] = []
        for item in field_components:
            if ":" in item:
                component, part = item.split(":")
            else:
                component, part = item, "real"
            components.append(component)
            parts.append(part)
        return components, parts

    def _add_scatterer_outline_on_plane(self, ax) -> None:
        """
        Draw the scatterer intersection with the current plane.

        Spheres and core/shell particles produce circles.  The infinite
        cylinder is treated as having its axis along ``y``: a tilted plane
        produces an ellipse, while a plane parallel to the axis produces an
        infinite strip.
        """
        if self.U is None or self.V is None:
            return

        scatterer = self.setup.scatterer
        core_diameter = getattr(scatterer, "core_diameter", None)
        shell_thickness = getattr(scatterer, "shell_thickness", None)
        inner_thickness = getattr(scatterer, "inner_shell_thickness", None)
        if core_diameter is not None and inner_thickness is not None:
            radii = []
            if inner_thickness.magnitude > 0:
                radii.append((0.5 * core_diameter, "#ffd166", "--", 1.5))
            if scatterer.outer_shell_thickness.magnitude > 0:
                radii.append((0.5 * core_diameter + inner_thickness, "#80ffdb", ":", 1.5))
            radii.append((scatterer.radius, "white", "-", 2.0))
        elif core_diameter is not None and shell_thickness is not None:
            radii = [
                (0.5 * core_diameter, "#ffd166", "--", 1.5),
                (0.5 * core_diameter + shell_thickness, "white", "-", 2.0),
            ]
        else:
            diameter = getattr(scatterer, "diameter", None)
            if diameter is None:
                diameter = getattr(scatterer, "total_diameter", None)
            if diameter is None:
                return
            radii = [(0.5 * diameter, "white", "-", 2.0)]

        if not radii:
            return

        origin_x, origin_y, origin_z = self.plane_origin
        coordinate_unit = getattr(self.u, "units", None)

        def coordinate_value(value: object) -> float:
            """Convert a coordinate to the plane's plotting unit."""
            if hasattr(value, "to") and coordinate_unit is not None:
                return float(value.to(coordinate_unit).magnitude)
            if hasattr(value, "magnitude"):
                return float(value.magnitude)
            return float(value)

        plane_origin = numpy.array(
            [coordinate_value(origin_x), coordinate_value(origin_y), coordinate_value(origin_z)],
            dtype=float,
        )

        n_hat = _normalize_vector(numpy.array(self.plane_normal, dtype=float))
        u_hat = numpy.array(self.plane_u_hat, dtype=float)
        v_hat = numpy.array(self.plane_v_hat, dtype=float)

        is_cylinder = scatterer.__class__.__name__ == "InfiniteCylinder"

        if is_cylinder:
            cylinder_axis = numpy.array([0.0, 1.0, 0.0])
            axis_normal_component = float(numpy.dot(cylinder_axis, n_hat))
            axis_in_plane = cylinder_axis - axis_normal_component * n_hat
            axis_in_plane_norm = float(numpy.linalg.norm(axis_in_plane))
            transverse_direction = numpy.cross(cylinder_axis, n_hat)
            transverse_norm = float(numpy.linalg.norm(transverse_direction))

            for radius, color, linestyle, linewidth in radii:
                radius = coordinate_value(radius)
                plane_offset = float(numpy.dot(plane_origin, n_hat))

                if abs(axis_normal_component) > 1e-12:
                    # The plane cuts the infinite cylinder in an ellipse.
                    center = (plane_offset / axis_normal_component) * cylinder_axis
                    relative = center - plane_origin
                    u0 = float(numpy.dot(relative, u_hat))
                    v0 = float(numpy.dot(relative, v_hat))

                    transverse_direction /= transverse_norm
                    axis_in_plane /= axis_in_plane_norm
                    transverse_angle = numpy.degrees(
                        numpy.arctan2(
                            numpy.dot(transverse_direction, v_hat),
                            numpy.dot(transverse_direction, u_hat),
                        )
                    )
                    ellipse = Ellipse(
                        (u0, v0),
                        2.0 * radius,
                        2.0 * radius / abs(axis_normal_component),
                        angle=transverse_angle,
                        fill=False,
                        color=color,
                        linestyle=linestyle,
                        linewidth=linewidth,
                    )
                    ax.add_patch(ellipse)
                elif transverse_norm > 1e-12:
                    # A parallel plane intersects the cylinder in a strip.
                    distance = abs(plane_offset)
                    if distance > radius:
                        continue
                    half_width = numpy.sqrt(max(radius * radius - distance * distance, 0.0))
                    base_point = plane_offset * n_hat
                    transverse_direction /= transverse_norm
                    relative = base_point - plane_origin
                    center_u = float(numpy.dot(relative, u_hat))
                    center_v = float(numpy.dot(relative, v_hat))
                    transverse_u = float(numpy.dot(transverse_direction, u_hat))
                    transverse_v = float(numpy.dot(transverse_direction, v_hat))
                    axis_u = float(numpy.dot(cylinder_axis, u_hat))
                    axis_v = float(numpy.dot(cylinder_axis, v_hat))
                    span = max(
                        abs(coordinate_value(self.u[0])),
                        abs(coordinate_value(self.u[-1])),
                        abs(coordinate_value(self.v[0])),
                        abs(coordinate_value(self.v[-1])),
                    ) * 2.0
                    for sign in (-1.0, 1.0):
                        offset_u = center_u + sign * half_width * transverse_u
                        offset_v = center_v + sign * half_width * transverse_v
                        line = ax.plot(
                            [offset_u - span * axis_u, offset_u + span * axis_u],
                            [offset_v - span * axis_v, offset_v + span * axis_v],
                            color=color,
                            linestyle=linestyle,
                            linewidth=linewidth,
                        )
                        line[0].set_clip_on(True)
            return

        sphere_center = numpy.array([0.0, 0.0, 0.0], dtype=float)
        signed_distance = float(numpy.dot((sphere_center - plane_origin), n_hat))
        abs_distance = abs(signed_distance)

        closest_point = sphere_center - signed_distance * n_hat
        relative = closest_point - plane_origin

        u0 = float(numpy.dot(relative, u_hat))
        v0 = float(numpy.dot(relative, v_hat))

        for radius, color, linestyle, linewidth in radii:
            radius = coordinate_value(radius)
            if abs_distance > radius:
                continue

            intersection_radius = numpy.sqrt(max(radius * radius - abs_distance * abs_distance, 0.0))
            circle = plt.Circle(
                (u0, v0),
                intersection_radius,
                fill=False,
                color=color,
                linestyle=linestyle,
                linewidth=linewidth,
            )
            ax.add_patch(circle)

    def plot(
        self,
        *field_components: str,
        type: str = "scattered",
        sampling: int = 200,
        plane_origin: Optional[Sequence[Length]] = None,
        plane_normal: Optional[Sequence[float]] = None,
        u_range: Optional[Tuple[Length, Length]] = None,
        v_range: Optional[Tuple[Length, Length]] = None,
        extent_scale: float = 2.5,
        colormap: str = blue_black_red,
        figure_size: tuple = (6, 6),
        tight_layout: bool = True,
        save_as: Optional[str] = None,
        show: bool = True,
        xscale: Optional[str] = None,
        yscale: Optional[str] = None,
        xlim: Optional[Tuple[float, float]] = None,
        ylim: Optional[Tuple[float, float]] = None,
        style=None,
    ):
        """
        Plot near fields over a specified plane.

        Parameters
        ----------
        field_components
            List of field components to plot, for example ``Ex:real``, ``|E|:abs``.
        type
            Type of field to compute: total, incident, or scattered.
        sampling
            Number of points along each in plane direction (u and v).
        plane_origin
            Origin of the sampling plane in 3D space. If None, defaults to (0, 0, z).
        plane_normal
            Normal vector of the sampling plane. If None, defaults to (0, 0, 1).
        u_range
            Range of plane coordinate u along u_hat. If None, inferred from scatterer diameter and extent_scale.
        v_range
            Range of plane coordinate v along v_hat. If None, inferred from scatterer diameter and extent_scale.
        extent_scale
            Scaling factor applied to the default extent derived from the scatterer radius.
        colormap
            Colormap to use for plotting.
        figure_size
            Size of the matplotlib figure.
        tight_layout
            If True, call ``figure.tight_layout()`` before returning.
        save_as
            Optional output path used to save the figure.
        show
            If True, display the figure with ``plt.show()``.
        xscale
            Optional x-axis scale applied to every subplot.
        yscale
            Optional y-axis scale applied to every subplot.
        xlim
            Optional x-axis limits applied to every subplot.
        ylim
            Optional y-axis limits applied to every subplot.
        style
            Matplotlib style applied while constructing the figure.

        Returns
        -------
        plt.Figure
            Figure containing the requested near-field plots.
        """
        if len(field_components) == 0:
            raise ValueError("Provide at least one field component, for example Ex:real or |E|:abs")

        self._setup_coordinates_plane(
            sampling=sampling,
            plane_origin=plane_origin,
            plane_normal=plane_normal,
            u_range=u_range,
            v_range=v_range,
            extent_scale=extent_scale,
        )

        requested_components, requested_parts = self._parse_field_components(field_components)

        # Compute each physical component only once, but keep duplicates in the request list
        unique_components = list(dict.fromkeys(requested_components))
        fields = self._compute_fields(unique_components, type=type)

        # The shared scientific style lists a number of editorial fonts that
        # are not installed on Linux CI runners.  Use Matplotlib's bundled
        # font explicitly so gallery generation is deterministic and quiet.
        with plt.style.context({} if style is None else style), plt.rc_context(
            {
                "font.family": "DejaVu Sans",
                "font.sans-serif": ["DejaVu Sans"],
                "font.cursive": ["DejaVu Sans"],
                "mathtext.rm": "DejaVu Sans",
                "mathtext.it": "DejaVu Sans:italic",
                "mathtext.bf": "DejaVu Sans:bold",
            }
        ):
            figure, axes = plt.subplots(
                figsize=(figure_size[0] * len(field_components), figure_size[1]),
                nrows=1,
                ncols=len(field_components),
                squeeze=False,
            )

            for requested_component, requested_part, ax in zip(requested_components, requested_parts, axes.flatten()):
                values = fields[requested_component]

                if requested_part == "real":
                    field_data = values.real.astype(float)
                elif requested_part == "imag":
                    field_data = values.imag.astype(float)
                elif requested_part == "abs":
                    field_data = numpy.abs(values).astype(float)
                else:
                    raise ValueError(f"Unknown field component part: {requested_part}")

                im = ax.pcolormesh(
                    _plot_coordinates(self.u),
                    _plot_coordinates(self.v),
                    field_data.T,
                    cmap=colormap,
                    shading="auto",
                )

                self._add_scatterer_outline_on_plane(ax)

                divider = make_axes_locatable(ax)
                cax = divider.append_axes("right", size="3%", pad=0.05)
                plt.colorbar(im, cax=cax)

                ax.set_aspect("equal")
                ax.set_xlabel("plane u")
                ax.set_ylabel("plane v")
                ax.set_title(f"{type} {requested_component} {requested_part}")
                ax.grid(visible=False, which="both", axis="both")

            return _finalize_figure(
                figure,
                tight_layout=tight_layout,
                save_as=save_as,
                show=show,
                xscale=xscale,
                yscale=yscale,
                xlim=xlim,
                ylim=ylim,
            )
