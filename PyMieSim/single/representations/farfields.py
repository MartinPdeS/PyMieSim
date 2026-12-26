#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyMieSim._plot_style import TRANSPARENT, StyledFigure
from ._plotting import (
    add_field_surface,
    finish_figure,
    AngularPlotMixin,
    ColorRange,
    resolve_colormap,
    signed_normalization,
    intensity_normalization,
)
from typing import Sequence
from plotly.subplots import make_subplots
from plotly import graph_objects as go
from ..source_plot import add_vectors
import numpy
from PyMieSim.colormaps import blue_black_red
from PyMieSim.units import ureg, Length


class FarFields(AngularPlotMixin):
    r"""
    Far-field scattering representation.

    This class computes and visualizes the complex far-field electric-field
    components returned by a single-scatterer setup.

    The far-field components are evaluated on a spherical angular mesh and are
    returned as the transverse components :math:`E_\phi` and :math:`E_\theta`.

    The default visualization is a single three-dimensional spherical plot. A
    single field is shown at a time to keep rendering responsive and to make the
    figure easier to interpret.
    """

    def __init__(
        self,
        setup: object,
        sampling: int = 200,
        distance: Length = 1.0 * ureg.meter,
        *,
        phi=None,
        theta=None,
    ) -> None:
        """Compute far-field components on a structured angular mesh.

        Parameters
        ----------
        setup : object
            Single-scatterer setup exposing ``get_farfields``.
        sampling : int, optional
            Number of angular samples along each mesh direction.
        distance : pint.Quantity, optional
            Observation distance at which the fields are evaluated.
        phi, theta : pint.Quantity, optional
            Paired elevation and azimuth angles. If omitted, use the mesh.

        Attributes
        ----------
        E_phi, E_theta : pint.Quantity
            Complex transverse far-field components.
        mesh : object
            Structured spherical mesh associated with the field arrays.
        """
        self.setup = setup
        self.sampling = sampling
        self.distance = distance

        self.phi = None
        self.theta = None
        if (phi is None) != (theta is None):
            raise ValueError("Provide both phi and theta for sampled directions.")
        if phi is None:
            self.E_phi, self.E_theta, self.mesh = self.setup.get_farfields(sampling=self.sampling, distance=self.distance)
        else:
            if not hasattr(phi, "to") or not hasattr(theta, "to"):
                raise TypeError("phi and theta must have angular units.")
            phi_values = numpy.atleast_1d(phi.to(ureg.radian).magnitude)
            theta_values = numpy.atleast_1d(theta.to(ureg.radian).magnitude)
            if phi_values.ndim != 1 or theta_values.ndim != 1 or phi_values.size == 0 or phi_values.shape != theta_values.shape:
                raise ValueError("phi and theta must be equally sized nonempty scalar or one-dimensional arrays.")
            self.phi = phi_values * ureg.radian
            self.theta = theta_values * ureg.radian
            self.E_phi, self.E_theta = self.setup.get_farfields(phi=self.phi, theta=self.theta, distance=self.distance)
            self.mesh = None

    @property
    def electric(self):
        """Complex electric components ``(E_phi, E_theta)`` in V/m."""
        return self.E_phi, self.E_theta

    @property
    def intensity(self):
        """Squared electric-field magnitude, in V²/m²; not irradiance."""
        return abs(self.E_phi)**2 + abs(self.E_theta)**2

    def plot_3d(self, **kwargs):
        """Draw the angular mesh or paired directions in three dimensions."""
        return self.plot(**kwargs)

    def plot(
        self,
        field: str = "total_intensity",
        unit_size: Sequence[float] = (5.0, 5.0),
        background_color: str = TRANSPARENT,
        colormap=None,
        opacity: float = 1.0,
        show_edges: bool = False,
        show_axis_label: bool = False,
        show_colorbar: bool = True,
        show_vector_field: bool = False,
        vector_count: int = 10,
        vector_radius: float = 1.1,
        vector_length: float = 0.08,
        vector_color: str = "black",
        scale: str = "log",
        percentile_clip: float | None = None,
        surface_linewidth: float = 0.0,
        surface_antialiased: bool = False,
        elevation: float = 25.0,
        azimuth: float = 35.0,
        *,
        show_grid: bool = False,
        show_source_vectors: bool = False,
        show_source_geometry: bool = True,
        show: bool = True,
    ):
        r"""
        Plot one far-field quantity on a three-dimensional spherical surface.

        Parameters
        ----------
        field : str, optional
            Quantity to plot. Supported values are:

            ``"total_intensity"``
                Total intensity, computed as ``|E_phi|^2 + |E_theta|^2``.

            ``"phi_intensity"``
                Phi component intensity, computed as ``|E_phi|^2``.

            ``"theta_intensity"``
                Theta component intensity, computed as ``|E_theta|^2``.

            ``"phi_real"``
                Real part of :math:`E_\phi`.

            ``"phi_imag"``
                Imaginary part of :math:`E_\phi`.

            ``"theta_real"``
                Real part of :math:`E_\theta`.

            ``"theta_imag"``
                Imaginary part of :math:`E_\theta`.

            ``"phi_phase"``
                Phase of :math:`E_\phi`.

            ``"theta_phase"``
                Phase of :math:`E_\theta`.

            ``"phase_difference"``
                Wrapped phase difference ``arg(E_theta) - arg(E_phi)``.
        unit_size : Sequence[float], optional
            Figure size in hundreds of pixels, given as ``(width, height)``.
        background_color : str, optional
            Figure and scene background color. Defaults to transparent.
        colormap : str or list, optional
            Colormap used for the selected field. If ``None``,
            ``PyMieSim.colormaps.blue_black_red`` is used.
        opacity : float, optional
            Surface opacity.
        show_edges : bool, optional
            If ``True``, draw surface mesh edges.
        show_axis_label : bool, optional
            Show Cartesian labels, ticks and panes. The frame is hidden by default.
        show_colorbar : bool, optional
            If ``True``, add a colorbar.
        show_vector_field : bool, optional
            If ``True``, overlay sparse local basis vectors. Phi fields receive
            phi vectors, theta fields receive theta vectors, and total fields do
            not receive a vector overlay.
        vector_count : int, optional
            Number of angular samples per direction used for vector overlays.
        vector_radius : float, optional
            Radius at which direction vectors are drawn.
        vector_length : float, optional
            Display length of direction vectors.
        vector_color : str, optional
            Color of the direction vectors.
        scale : str, optional
            Scaling for intensity fields. Supported values are ``"linear"`` and
            ``"log"``. Ignored for signed and phase fields.
        percentile_clip : float, optional
            If provided, upper color limits are clipped to this percentile.
        surface_linewidth : float, optional
            Line width used for surface edges.
        surface_antialiased : bool, optional
            Retained for compatibility. WebGL controls antialiasing.
        elevation : float, optional
            Plotly 3D view elevation angle in degrees.
        azimuth : float, optional
            Plotly 3D view azimuth angle in degrees.
        show_grid : bool, optional
            Show Cartesian grid lines with ticks and panes. Defaults to False.
        show_source_vectors : bool, optional
            Even with geometry hidden, draw the propagation direction (+z, red) and the source's
            transverse electric-field direction (blue). For circular
            polarization the electric arrow shows one phase of the cycle.
        show_source_geometry : bool, optional
            By default, include the source arrows and a schematic below the surface.
            Gaussian uses a focused envelope. PlaneWave and GaussianPlaneWave
            use parallel wavefronts. An orange point marks the scatterer center.
            Gaussian offsets are scaled to the drawn beam waist.

        show : bool
            Display the returned figure.

        Returns
        -------
        plotly.graph_objects.Figure
            Plotly figure containing the spherical far-field plot.
        """
        field = field.lower().strip()
        if self.mesh is None:
            field_values, field_label, field_type, _ = self._get_field_data(field)
            if scale not in ("linear", "log"):
                raise ValueError("scale must be 'linear' or 'log'.")
            color = field_values
            if field_type == "intensity" and scale == "log":
                color = numpy.log10(numpy.maximum(field_values, numpy.finfo(float).tiny))
                field_label = "log10(" + field_label + ")"
            phi = self.phi.m_as("radian")
            theta = self.theta.m_as("radian")
            figure = StyledFigure(go.Scatter3d(
                x=numpy.cos(phi) * numpy.cos(theta), y=numpy.cos(phi) * numpy.sin(theta), z=numpy.sin(phi),
                mode="markers", marker=dict(size=5, color=color, colorscale="Viridis", showscale=show_colorbar, colorbar=dict(title=field_label)),
                customdata=field_values, hovertemplate="value=%{customdata:.5g}<extra></extra>",
            ))
            figure.update_layout(width=100 * unit_size[0], height=100 * unit_size[1], scene=dict(aspectmode="data"))
            return finish_figure(figure=figure, show=show)

        cartesian = self.mesh.spherical_mesh.to_cartesian()

        x_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.x, "meter"))
        y_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.y, "meter"))
        z_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.z, "meter"))

        field_values, field_label, field_type, field_basis = self._get_field_data(field)

        figure = StyledFigure()
        figure.update_layout(width=100 * unit_size[0], height=100 * unit_size[1])
        ax = figure

        self._plot_field_surface(
            ax=ax,
            x_coordinates=x_coordinates,
            y_coordinates=y_coordinates,
            z_coordinates=z_coordinates,
            field=field_values,
            label=field_label,
            field_type=field_type,
            colormap=colormap,
            opacity=opacity,
            show_edges=show_edges,
            show_colorbar=show_colorbar,
            scale=scale,
            percentile_clip=percentile_clip,
            surface_linewidth=surface_linewidth,
            surface_antialiased=surface_antialiased,
        )

        if show_vector_field:
            if field_basis == "phi":
                self.add_phi_vector_to_3d_plot(
                    ax=ax,
                    n_points=vector_count,
                    radius=vector_radius,
                    length=vector_length,
                    color=vector_color,
                    opacity=1.0,
                )

            if field_basis == "theta":
                self.add_theta_vector_to_3d_plot(
                    ax=ax,
                    n_points=vector_count,
                    radius=vector_radius,
                    length=vector_length,
                    color=vector_color,
                    opacity=1.0,
                )

        self._format_3d_axis(
            ax=ax,
            background_color=background_color,
            show_axis_label=show_axis_label,
            show_grid=show_grid,
            show_source_vectors=show_source_vectors,
            show_source_geometry=show_source_geometry,
            elevation=elevation,
            azimuth=azimuth,
        )

        return finish_figure(figure=figure, show=show)

    def plot_heatmap(
        self,
        kind: str = "intensity",
        unit_size: Sequence[float] = (4.2, 3.6),
        colormap=None,
        background_color: str = "white",
        show_colorbar: bool = True,
        scale: str = "log",
        percentile_clip: float | None = None,
        interpolation: str = "nearest",
        *,
        show: bool = True,
    ):
        r"""
        Plot far-field quantities as two-dimensional angular heatmaps.

        Parameters
        ----------
        kind : str, optional
            Plot type. Supported values are ``"intensity"``, ``"complex"``,
            and ``"phase"``.
        unit_size : Sequence[float], optional
            Size of each panel in hundreds of pixels, given as ``(width, height)``.
        colormap : str or list, optional
            Colormap used for the plotted values. If ``None``,
            ``PyMieSim.colormaps.blue_black_red`` is used.
        background_color : str, optional
            Figure background color.
        show_colorbar : bool, optional
            If ``True``, add one colorbar to each panel.
        scale : str, optional
            Scaling for intensity plots. Supported values are ``"linear"`` and
            ``"log"``. Ignored for ``"complex"`` and ``"phase"``.
        percentile_clip : float, optional
            If provided, upper color limits are clipped to this percentile of
            the finite plotted values.
        interpolation : str, optional
            Use "nearest" or "none" for sampled values. Other modes enable Plotly smoothing.

        show : bool
            Display the returned figure.

        Returns
        -------
        plotly.graph_objects.Figure
            Plotly figure containing the far-field heatmaps.
        """
        if self.mesh is None:
            raise ValueError("A heatmap requires structured sampling; use plot() for paired angles.")
        kind = kind.lower().strip()

        if kind == "intensity":
            return self._plot_intensity_heatmaps(
                unit_size=unit_size,
                colormap=colormap,
                background_color=background_color,
                show_colorbar=show_colorbar,
                scale=scale,
                percentile_clip=percentile_clip,
                interpolation=interpolation,
                show=show,
            )

        if kind == "complex":
            return self._plot_complex_heatmaps(
                unit_size=unit_size,
                colormap=colormap,
                background_color=background_color,
                show_colorbar=show_colorbar,
                percentile_clip=percentile_clip,
                interpolation=interpolation,
                show=show,
            )

        if kind == "phase":
            return self._plot_phase_heatmaps(
                unit_size=unit_size,
                colormap=colormap,
                background_color=background_color,
                show_colorbar=show_colorbar,
                interpolation=interpolation,
                show=show,
            )

        raise ValueError("Unknown far-field heatmap kind. Expected one of: 'intensity', 'complex', or 'phase'.")

    def add_theta_vector_to_3d_plot(
        self,
        ax,
        n_points: int = 10,
        opacity: float = 1.0,
        radius: float = 1.0,
        length: float = 0.08,
        color: str = "black",
    ) -> None:
        r"""
        Add sparse unit vectors in the local :math:` \theta ` direction.

        This reproduces the previous PyVista call

        ``transform_vectors_sph_to_cart(theta=theta, phi=phi, r=radius, u=1, v=0, w=0)``

        where ``theta`` is the azimuthal angle in degrees and ``phi`` is the
        polar angle in degrees.
        """
        theta_mesh, phi_mesh = self._make_pyvista_style_angle_mesh(n_points)

        x_coordinates, y_coordinates, z_coordinates = self._spherical_to_cartesian(
            theta=theta_mesh,
            phi=phi_mesh,
            radius=radius,
        )

        theta_x = numpy.cos(phi_mesh) * numpy.cos(theta_mesh)
        theta_y = numpy.cos(phi_mesh) * numpy.sin(theta_mesh)
        theta_z = -numpy.sin(phi_mesh)

        add_vectors(
            figure=ax,
            origins=(x_coordinates, y_coordinates, z_coordinates),
            vectors=length * numpy.array([theta_x, theta_y, theta_z]),
            color=color,
            opacity=opacity,
            name="theta basis",
        )

    def add_phi_vector_to_3d_plot(
        self,
        ax,
        n_points: int = 10,
        opacity: float = 1.0,
        radius: float = 1.0,
        length: float = 0.08,
        color: str = "black",
    ) -> None:
        r"""
        Add sparse unit vectors in the local :math:` \phi ` direction.

        This reproduces the previous PyVista call

        ``transform_vectors_sph_to_cart(theta=theta, phi=phi, r=radius, u=0, v=1, w=0)``

        where ``theta`` is the azimuthal angle in degrees and ``phi`` is the
        polar angle in degrees.
        """
        theta_mesh, phi_mesh = self._make_pyvista_style_angle_mesh(n_points)

        x_coordinates, y_coordinates, z_coordinates = self._spherical_to_cartesian(
            theta=theta_mesh,
            phi=phi_mesh,
            radius=radius,
        )

        phi_x = -numpy.sin(theta_mesh)
        phi_y = numpy.cos(theta_mesh)
        phi_z = numpy.zeros_like(theta_mesh)

        add_vectors(
            figure=ax,
            origins=(x_coordinates, y_coordinates, z_coordinates),
            vectors=length * numpy.array([phi_x, phi_y, phi_z]),
            color=color,
            opacity=opacity,
            name="phi basis",
        )

    def _plot_field_surface(
        self,
        ax,
        x_coordinates: numpy.ndarray,
        y_coordinates: numpy.ndarray,
        z_coordinates: numpy.ndarray,
        field: numpy.ndarray,
        label: str,
        field_type: str,
        colormap,
        opacity: float,
        show_edges: bool,
        show_colorbar: bool,
        scale: str,
        percentile_clip: float | None,
        surface_linewidth: float,
        surface_antialiased: bool,
    ) -> None:
        """
        Plot one scalar field on the far-field spherical mesh.
        """
        field = numpy.asarray(field, dtype=float)

        colormap_object = self._resolve_colormap(
            colormap=colormap,
            field_type=field_type,
        )

        normalization = self._get_normalization(
            field=field,
            field_type=field_type,
            scale=scale,
            percentile_clip=percentile_clip,
        )

        add_field_surface(
            figure=ax,
            coordinates=(x_coordinates, y_coordinates, z_coordinates),
            normalization=normalization,
            colormap=colormap_object,
            opacity=opacity,
            show_edges=show_edges,
            linewidth=surface_linewidth,
            field=field,
            label=label,
            edge_color="black",
            show_colorbar=show_colorbar,
        )

    def _plot_intensity_heatmaps(
        self,
        unit_size: Sequence[float],
        colormap,
        background_color: str,
        show_colorbar: bool,
        scale: str,
        percentile_clip: float | None,
        interpolation: str,
        show: bool,
    ):
        """
        Plot intensity-like quantities on angular heatmaps.
        """
        e_phi = self._complex_field_array(self.E_phi)
        e_theta = self._complex_field_array(self.E_theta)

        phi_intensity = numpy.abs(e_phi) ** 2
        theta_intensity = numpy.abs(e_theta) ** 2
        total_intensity = phi_intensity + theta_intensity

        fields = [
            phi_intensity,
            theta_intensity,
            total_intensity,
        ]

        labels = [
            "|E<sub>φ</sub>|²",
            "|E<sub>θ</sub>|²",
            "|E<sub>φ</sub>|² + |E<sub>θ</sub>|²",
        ]

        return self._plot_heatmap_grid(
            fields=fields,
            labels=labels,
            field_type="intensity",
            unit_size=unit_size,
            colormap=colormap if colormap is not None else blue_black_red,
            background_color=background_color,
            show_colorbar=show_colorbar,
            scale=scale,
            percentile_clip=percentile_clip,
            interpolation=interpolation,
            show=show,
        )

    def _plot_complex_heatmaps(
        self,
        unit_size: Sequence[float],
        colormap,
        background_color: str,
        show_colorbar: bool,
        percentile_clip: float | None,
        interpolation: str,
        show: bool,
    ):
        """
        Plot real and imaginary far-field components on angular heatmaps.
        """
        e_phi = self._complex_field_array(self.E_phi)
        e_theta = self._complex_field_array(self.E_theta)

        fields = [
            e_phi.real,
            e_phi.imag,
            e_theta.real,
            e_theta.imag,
        ]

        labels = [
            "Re(E<sub>φ</sub>)",
            "Im(E<sub>φ</sub>)",
            "Re(E<sub>θ</sub>)",
            "Im(E<sub>θ</sub>)",
        ]

        return self._plot_heatmap_grid(
            fields=fields,
            labels=labels,
            field_type="signed",
            unit_size=unit_size,
            colormap=colormap if colormap is not None else blue_black_red,
            background_color=background_color,
            show_colorbar=show_colorbar,
            scale="linear",
            percentile_clip=percentile_clip,
            interpolation=interpolation,
            show=show,
        )

    def _plot_phase_heatmaps(
        self,
        unit_size: Sequence[float],
        colormap,
        background_color: str,
        show_colorbar: bool,
        interpolation: str,
        show: bool,
    ):
        """
        Plot far-field phases on angular heatmaps.
        """
        e_phi = self._complex_field_array(self.E_phi)
        e_theta = self._complex_field_array(self.E_theta)

        phi_phase = numpy.angle(e_phi)
        theta_phase = numpy.angle(e_theta)
        phase_difference = self._wrap_phase(theta_phase - phi_phase)

        fields = [
            phi_phase,
            theta_phase,
            phase_difference,
        ]

        labels = [
            "arg(E<sub>φ</sub>)",
            "arg(E<sub>θ</sub>)",
            "arg(E<sub>θ</sub>) - arg(E<sub>φ</sub>)",
        ]

        return self._plot_heatmap_grid(
            fields=fields,
            labels=labels,
            field_type="phase",
            unit_size=unit_size,
            colormap=colormap if colormap is not None else blue_black_red,
            background_color=background_color,
            show_colorbar=show_colorbar,
            scale="linear",
            percentile_clip=None,
            interpolation=interpolation,
            show=show,
        )

    def _plot_heatmap_grid(
        self,
        fields: list[numpy.ndarray],
        labels: list[str],
        field_type: str,
        unit_size: Sequence[float],
        colormap,
        background_color: str,
        show_colorbar: bool,
        scale: str,
        percentile_clip: float | None,
        interpolation: str,
        show: bool,
    ):
        """
        Plot a list of fields as angular heatmaps.
        """
        count = len(fields)
        figure = make_subplots(rows=1, cols=count, subplot_titles=labels, horizontal_spacing=0.35 / count)
        figure.update_layout(
            width=100 * unit_size[0] * count,
            height=100 * unit_size[1],
            paper_bgcolor=background_color,
            plot_bgcolor=background_color,
        )
        mesh = self.mesh.spherical_mesh
        azimuth = mesh.theta.m_as("degree")[0, :]
        elevation = mesh.phi.m_as("degree")[:, 0]
        for column, field in enumerate(fields, 1):
            # The 3D surfaces use transposed Cartesian grids. Heatmap rows follow native elevation.
            field = field.T
            normalization = self._get_normalization(field, field_type, scale, percentile_clip)
            values, lower, upper, ticks = normalization.encode(field=field)
            domain = figure.get_subplot(1, column).xaxis.domain
            figure.add_heatmap(
                x=azimuth,
                y=elevation,
                z=values,
                customdata=field,
                zmin=lower,
                zmax=upper,
                colorscale=resolve_colormap(colormap),
                showscale=show_colorbar,
                colorbar=dict(**ticks, x=domain[1], thickness=12),
                zsmooth=False if interpolation in ("nearest", "none") else "best",
                hovertemplate="θ %{x}°, φ %{y}°<br>%{customdata:.5g}<extra></extra>",
                row=1,
                col=column,
            )
        figure.update_xaxes(title="Azimuth θ (degrees)")
        figure.update_yaxes(title="Elevation φ (degrees)", row=1, col=1)
        return finish_figure(figure=figure, show=show)

    def _get_field_data(
        self,
        field: str,
    ) -> tuple[numpy.ndarray, str, str, str | None]:
        """
        Return data, label, field type, and basis family for one named field.
        """
        e_phi = self._complex_field_array(self.E_phi)
        e_theta = self._complex_field_array(self.E_theta)

        phi_intensity = numpy.abs(e_phi) ** 2
        theta_intensity = numpy.abs(e_theta) ** 2
        total_intensity = phi_intensity + theta_intensity

        field_map = {
            "total_intensity": (
                total_intensity,
                "|E<sub>φ</sub>|² + |E<sub>θ</sub>|²",
                "intensity",
                None,
            ),
            "phi_intensity": (
                phi_intensity,
                "|E<sub>φ</sub>|²",
                "intensity",
                "phi",
            ),
            "theta_intensity": (
                theta_intensity,
                "|E<sub>θ</sub>|²",
                "intensity",
                "theta",
            ),
            "phi_real": (
                e_phi.real,
                "Re(E<sub>φ</sub>)",
                "signed",
                "phi",
            ),
            "phi_imag": (
                e_phi.imag,
                "Im(E<sub>φ</sub>)",
                "signed",
                "phi",
            ),
            "theta_real": (
                e_theta.real,
                "Re(E<sub>θ</sub>)",
                "signed",
                "theta",
            ),
            "theta_imag": (
                e_theta.imag,
                "Im(E<sub>θ</sub>)",
                "signed",
                "theta",
            ),
            "phi_phase": (
                numpy.angle(e_phi),
                "arg(E<sub>φ</sub>)",
                "phase",
                "phi",
            ),
            "theta_phase": (
                numpy.angle(e_theta),
                "arg(E<sub>θ</sub>)",
                "phase",
                "theta",
            ),
            "phase_difference": (
                self._wrap_phase(numpy.angle(e_theta) - numpy.angle(e_phi)),
                "arg(E<sub>θ</sub>) - arg(E<sub>φ</sub>)",
                "phase",
                None,
            ),
        }

        if field not in field_map:
            raise ValueError(f"Unknown far-field field. Expected one of: {', '.join(field_map)}.")

        return field_map[field]

    def _get_normalization(self, field: numpy.ndarray, field_type: str, scale: str, percentile_clip: float | None):
        if not numpy.isfinite(field).any():
            return ColorRange(vmin=0.0, vmax=1.0)
        if field_type == "phase":
            return ColorRange(vmin=-numpy.pi, vmax=numpy.pi)
        if field_type == "signed":
            return signed_normalization(field, percentile_clip)
        if field_type == "intensity":
            return intensity_normalization(field, scale, percentile_clip)
        finite = field[numpy.isfinite(field)]
        return ColorRange(vmin=numpy.min(finite), vmax=numpy.max(finite))

    def _resolve_colormap(self, colormap, field_type: str):
        return resolve_colormap(blue_black_red if colormap is None else colormap)

    def _make_pyvista_style_angle_mesh(
        self,
        n_points: int,
    ) -> tuple[numpy.ndarray, numpy.ndarray]:
        """
        Build the same angular sampling convention used by the previous PyVista
        vector overlay.

        PyVista calls used:

        ``theta = numpy.linspace(0, 360, n_points)``
        ``phi = numpy.linspace(180, 0, n_points)``

        The arrays returned here are in radians.
        """
        theta_degrees = numpy.linspace(0.0, 360.0, n_points)
        phi_degrees = numpy.linspace(180.0, 0.0, n_points)

        theta_radians = numpy.deg2rad(theta_degrees)
        phi_radians = numpy.deg2rad(phi_degrees)

        return numpy.meshgrid(
            theta_radians,
            phi_radians,
            indexing="ij",
        )

    def _spherical_to_cartesian(
        self,
        theta: numpy.ndarray,
        phi: numpy.ndarray,
        radius: float,
    ) -> tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]:
        """
        Convert PyVista-style spherical coordinates to Cartesian coordinates.

        ``theta`` is azimuthal and ``phi`` is polar.
        """
        x_coordinates = radius * numpy.sin(phi) * numpy.cos(theta)
        y_coordinates = radius * numpy.sin(phi) * numpy.sin(theta)
        z_coordinates = radius * numpy.cos(phi)

        return x_coordinates, y_coordinates, z_coordinates

    def _complex_field_array(
        self,
        value,
    ) -> numpy.ndarray:
        """
        Convert a complex Pint quantity or array-like object to a square array.

        The transpose reproduces the scalar ordering used by the previous
        PyVista implementation, where fields were attached to the
        ``StructuredGrid`` as ``field.flatten(order="F")``.
        """
        array = self._quantity_to_magnitude_array(value)
        if getattr(self, "mesh", object()) is None:
            return array
        if getattr(getattr(self, "setup", None), "centers", None) is not None:
            return self._as_square_array(array)
        return self._as_square_array(array).T

    def _wrap_phase(
        self,
        phase: numpy.ndarray,
    ) -> numpy.ndarray:
        """
        Wrap a phase-difference array to the interval ``[-pi, pi]``.

        ``numpy.angle`` already returns individual phases in this interval. This
        helper is used only for phase differences, where direct subtraction can
        otherwise create artificial jumps near the branch cut.
        """
        return (phase + numpy.pi) % (2.0 * numpy.pi) - numpy.pi
