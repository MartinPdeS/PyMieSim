#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyMieSim._plot_style import TRANSPARENT, StyledFigure
from ._plotting import add_field_surface, finish_figure, AngularPlotMixin, resolve_colormap, signed_normalization
from typing import Sequence
import numpy
from plotly import graph_objects as go
from PyMieSim.colormaps import blue_black_red
from PyMieSim.units import ureg
from PyMieSim.mesh import FullMesh  # noqa: F401 - Necessary for loading the class, even if not directly used in this file


class Stokes(AngularPlotMixin):
    r"""
    Stokes parameter representation.

    The Stokes parameters describe the polarization state of the scattered light.

    .. math::

        I &= |E_{\phi}|^2 + |E_{\theta}|^2 \\
        Q &= |E_{\phi}|^2 - |E_{\theta}|^2 \\
        U &= 2 \operatorname{Re}\{E_{\phi} E_{\theta}^*\} \\
        V &= -2 \operatorname{Im}\{E_{\phi} E_{\theta}^*\}

    Parameters
    ----------
    setup : object
        Single-scatterer setup object exposing ``get_stokes``.
    sampling : int, optional
        Number of angular samples used in each spherical mesh direction.
    distance : pint.Quantity, optional
        Observation distance at which the Stokes parameters are evaluated.

    Attributes
    ----------
    setup : object
        Simulation setup used to compute the Stokes parameters.
    sampling : int
        Angular sampling used for the structured Stokes mesh.
    distance : pint.Quantity
        Observation distance.
    I : pint.Quantity
        Scattered intensity divided by the sampled peak.
    Q : pint.Quantity
        Local linear polarization contrast between the elevation and azimuth axes.
    U : pint.Quantity
        Linear polarization contrast between the +45 and -45 degree axes.
    V : pint.Quantity
        Circular polarization contrast.
    mesh : object
        Full spherical mesh returned by the backend.
    """

    def __init__(
        self,
        setup: object,
        sampling: int = 200,
        distance: ureg.Quantity = 1.0 * ureg.meter,
        *,
        phi=None,
        theta=None,
    ) -> None:
        """Compute the Stokes parameters on a structured angular mesh.

        Parameters
        ----------
        setup : object
            Single-scatterer setup exposing ``get_stokes``.
        sampling : int, optional
            Number of angular samples along each mesh direction.
        distance : pint.Quantity, optional
            Observation distance at which the fields are evaluated.
        """
        self.setup = setup
        self.sampling = sampling
        self.distance = distance

        self.phi = None
        self.theta = None
        if (phi is None) != (theta is None):
            raise ValueError("Provide both phi and theta for sampled directions.")
        if phi is None:
            self.I, self.Q, self.U, self.V, self.mesh = self.setup.get_stokes(sampling=self.sampling, distance=self.distance)
        else:
            if not hasattr(phi, "to") or not hasattr(theta, "to"):
                raise TypeError("phi and theta must have angular units.")
            phi_values = numpy.atleast_1d(phi.to(ureg.radian).magnitude)
            theta_values = numpy.atleast_1d(theta.to(ureg.radian).magnitude)
            if phi_values.ndim != 1 or theta_values.ndim != 1 or phi_values.size == 0 or phi_values.shape != theta_values.shape:
                raise ValueError("phi and theta must be equally sized nonempty scalar or one-dimensional arrays.")
            self.phi = phi_values * ureg.radian
            self.theta = theta_values * ureg.radian
            self.I, self.Q, self.U, self.V = self.setup.get_stokes(phi=self.phi, theta=self.theta, distance=self.distance)
            self.mesh = None

    @property
    def values(self):
        """Stokes components in ``(I, Q, U, V)`` order."""
        return self.I, self.Q, self.U, self.V

    def plot(
        self,
        field: str = "I",
        unit_size: Sequence[float] = (5.0, 5.0),
        background_color: str = TRANSPARENT,
        show_edges: bool = False,
        edge_color: str = "black",
        colormap=blue_black_red,
        opacity: float = 1.0,
        show_axis_label: bool = False,
        show_colorbar: bool = True,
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
        Plot one Stokes parameter on a Plotly 3D spherical surface.

        Examples
        --------
        .. code-block:: python

            stokes.plot("I")
            stokes.plot("Q")
            stokes.plot("U")
            stokes.plot("V")

        Parameters
        ----------
        field : str, optional
            Stokes parameter to plot. Supported values are ``"I"``, ``"Q"``,
            ``"U"``, and ``"V"``.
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
            Colormap used for the Stokes parameter values.
        opacity : float, optional
            Surface opacity.
        show_axis_label : bool, optional
            Show Cartesian labels, ticks and panes. The frame is hidden by default.
        show_colorbar : bool, optional
            If ``True``, add a colorbar.
        percentile_clip : float, optional
            If provided, symmetric color limits are clipped to this percentile
            of the finite absolute values.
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
            Plotly figure containing the selected Stokes parameter.
        """
        field_values, field_label = self._get_field_data(field)
        if self.mesh is None:
            phi = self.phi.m_as("radian")
            theta = self.theta.m_as("radian")
            figure = StyledFigure(go.Scatter3d(
                x=numpy.cos(phi) * numpy.cos(theta), y=numpy.cos(phi) * numpy.sin(theta), z=numpy.sin(phi),
                mode="markers", marker=dict(size=5, color=field_values, colorscale="RdBu", showscale=show_colorbar, colorbar=dict(title=field_label)),
                customdata=field_values, hovertemplate="value=%{customdata:.5g}<extra></extra>",
            ))
            figure.update_layout(width=100 * unit_size[0], height=100 * unit_size[1], scene=dict(aspectmode="data"))
            return finish_figure(figure=figure, show=show)

        cartesian = self.mesh.spherical_mesh.to_cartesian()

        x_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.x, "meter"))
        y_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.y, "meter"))
        z_coordinates = self._as_square_array(self._quantity_to_magnitude_array(cartesian.z, "meter"))

        figure = StyledFigure()
        figure.update_layout(width=100 * unit_size[0], height=100 * unit_size[1])
        ax = figure

        self._add_to_3d_ax(
            ax=ax,
            x_coordinates=x_coordinates,
            y_coordinates=y_coordinates,
            z_coordinates=z_coordinates,
            field=field_values,
            field_label=field_label,
            show_edges=show_edges,
            edge_color=edge_color,
            colormap=colormap,
            opacity=opacity,
            show_colorbar=show_colorbar,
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
        x_coordinates: numpy.ndarray,
        y_coordinates: numpy.ndarray,
        z_coordinates: numpy.ndarray,
        field: numpy.ndarray,
        field_label: str,
        show_edges: bool = False,
        edge_color: str = "black",
        colormap=blue_black_red,
        opacity: float = 1.0,
        show_colorbar: bool = True,
        percentile_clip: float | None = None,
        surface_linewidth: float = 0.0,
        surface_antialiased: bool = False,
    ) -> None:
        r"""
        Add one Stokes field to a Plotly 3D axis.

        The scalar ordering follows the previous PyVista implementation, where
        each field was attached to the ``StructuredGrid`` as
        ``field.flatten(order="F")``.
        """
        colormap_object = self._resolve_colormap(colormap)

        normalization = self._get_normalization(
            field=field,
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
            label=field_label,
            edge_color=edge_color,
            show_colorbar=show_colorbar,
        )

    def _get_field_data(
        self,
        field: str,
    ) -> tuple[numpy.ndarray, str]:
        """
        Return the selected Stokes parameter and its display label.
        """
        field_key = field.upper().strip()

        field_map = {
            "I": self.I,
            "Q": self.Q,
            "U": self.U,
            "V": self.V,
        }

        if field_key not in field_map:
            raise ValueError(
                "Unknown Stokes field. Expected one of: 'I', 'Q', 'U', or 'V'."
            )

        return self._stokes_array(field_map[field_key]), field_key

    def _get_normalization(self, field: numpy.ndarray, percentile_clip: float | None):
        return signed_normalization(field, percentile_clip)

    def _resolve_colormap(self, colormap):
        return resolve_colormap(colormap)

    def _stokes_array(
        self,
        value,
    ) -> numpy.ndarray:
        """
        Return a Stokes parameter as a square NumPy array.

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
