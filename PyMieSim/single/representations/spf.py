#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyMieSim._plot_style import TRANSPARENT, StyledFigure
from ._plotting import add_field_surface, finish_figure, AngularPlotMixin, resolve_colormap, intensity_normalization
from typing import Sequence
import numpy
from PyMieSim.units import ureg
from PyMieSim.utils import spherical_to_cartesian
from PyMieSim.mesh import FullMesh  # noqa: F401 - Necessary for loading the class, even if not directly used in this file


class SPF(AngularPlotMixin):
    r"""
    Scattering phase function representation.

    The scattering phase function describes how the scattered intensity varies
    as a function of the scattering direction around the particle.

    The SPF is sampled on the backend spherical mesh and can be rendered either
    as a normalized radial surface or as an intensity map on a unit sphere.

    Parameters
    ----------
    setup : object
        Single scatterer setup object exposing ``get_spf``.
    sampling : int, optional
        Number of angular samples used in each spherical mesh direction.

    Attributes
    ----------
    setup : object
        Simulation setup used to compute the scattering phase function.
    sampling : int
        Angular sampling used for the structured SPF mesh.
    SPF : numpy.ndarray
        Scattering phase function sampled on the spherical mesh.
    mesh : object
        Full spherical mesh returned by the backend.
    """

    def __init__(
        self,
        setup,
        sampling: int = 200,
    ) -> None:
        """Compute the phase function on a structured angular mesh.

        Parameters
        ----------
        setup : object
            Single-scatterer setup exposing ``get_spf``.
        sampling : int, optional
            Number of angular samples along each mesh direction.
        """
        self.setup = setup
        self.sampling = sampling

        self.SPF, self.mesh = self.setup.get_spf(
            sampling=self.sampling,
            distance=1.0 * ureg.meter,
        )

    def plot(
        self,
        unit_size: Sequence[float] = (5.0, 5.0),
        background_color: str = TRANSPARENT,
        show_edges: bool = False,
        edge_color: str = "black",
        colormap="viridis",
        opacity: float = 1.0,
        set_surface: bool = True,
        show_axis_label: bool = False,
        scale: str = "linear",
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
        Plot the scattering phase function on a Plotly 3D surface.

        Parameters
        ----------
        unit_size : Sequence[float], optional
            Figure size in hundreds of pixels, given as ``(width, height)``.
        background_color : str, optional
            Figure and scene background color. Defaults to transparent.
        show_edges : bool, optional
            If ``True``, draw surface mesh edges. Edges are also drawn
            automatically when ``surface_linewidth`` is greater than zero.
        edge_color : str, optional
            Color used for surface mesh edges.
        colormap : str or list, optional
            Colormap used for the SPF intensity values.
        opacity : float, optional
            Surface opacity.
        set_surface : bool, optional
            If ``True``, the surface radius is proportional to the normalized
            SPF intensity. If ``False``, the SPF intensity is drawn on a unit sphere.
        show_axis_label : bool, optional
            Show Cartesian labels, ticks and panes. The frame is hidden by default.
        scale : str, optional
            Color scaling. Supported values are ``"linear"`` and ``"log"``.
        percentile_clip : float, optional
            If provided, the upper color limit is clipped to this percentile of
            the finite positive values.
        surface_linewidth : float, optional
            Line width used for surface edges. Values greater than zero enable
            mesh edges even if ``show_edges`` is ``False``.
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
            Plotly figure containing the SPF visualization.
        """
        figure = StyledFigure()
        figure.update_layout(width=100 * unit_size[0], height=100 * unit_size[1])
        ax = figure

        self._add_to_3d_ax(
            ax=ax,
            set_surface=set_surface,
            show_edges=show_edges,
            edge_color=edge_color,
            colormap=colormap,
            opacity=opacity,
            scale=scale,
            percentile_clip=percentile_clip,
            surface_linewidth=surface_linewidth,
            surface_antialiased=surface_antialiased,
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

    def _add_to_3d_ax(
        self,
        ax,
        set_surface: bool = True,
        show_edges: bool = False,
        edge_color: str = "black",
        colormap="viridis",
        opacity: float = 1.0,
        scale: str = "linear",
        percentile_clip: float | None = None,
        surface_linewidth: float = 0.0,
        surface_antialiased: bool = False,
    ) -> None:
        r"""
        Add the SPF surface to a Plotly 3D axis.

        The surface geometry follows the scattering phase function if
        ``set_surface`` is ``True``. In all cases, the surface colors are linked
        to the SPF intensity itself.
        """
        intensity = self._spf_array()

        if set_surface:
            maximum_intensity = numpy.nanmax(intensity)

            if not numpy.isfinite(maximum_intensity) or maximum_intensity <= 0.0:
                radius = numpy.ones_like(intensity)
            else:
                radius = intensity / maximum_intensity
        else:
            radius = numpy.ones_like(intensity)

        x_coordinates, y_coordinates, z_coordinates = spherical_to_cartesian(
            r=radius,
            phi=self.mesh.spherical_mesh.phi.to("radian").magnitude,
            theta=self.mesh.spherical_mesh.theta.to("radian").magnitude,
        )

        x_coordinates = self._as_square_array(x_coordinates)
        y_coordinates = self._as_square_array(y_coordinates)
        z_coordinates = self._as_square_array(z_coordinates)

        intensity = self._as_square_array(intensity)

        colormap_object = self._resolve_colormap(colormap)

        normalization = self._get_normalization(
            intensity=intensity,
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
            field=intensity,
            label="Scattering phase function",
            edge_color=edge_color,
            show_colorbar=True,
        )

    def _get_normalization(self, intensity: numpy.ndarray, scale: str, percentile_clip: float | None):
        return intensity_normalization(intensity, scale, percentile_clip, include_zeros=True)

    def _resolve_colormap(self, colormap):
        return resolve_colormap(colormap)

    def _spf_array(
        self,
    ) -> numpy.ndarray:
        """
        Return the SPF as a square NumPy array.
        """
        return self._as_square_array(
            self._quantity_to_magnitude_array(self.SPF)
        )
