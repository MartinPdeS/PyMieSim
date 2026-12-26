"""Common array conversion and rendering helpers for angular representations."""

import numpy
from dataclasses import dataclass
from PyMieSim._plot_style import COLORBAR_STYLE, LEGEND_STYLE
from ..source import Gaussian
from ..source_plot import add_source_geometry, add_source_vectors, equal_scale_scene, scatterer_center


def resolve_colormap(colormap):
    """Translate common legacy names to Plotly colorscales."""
    if isinstance(colormap, str):
        return {"gray": "Greys_r", "seismic": "RdBu_r", "coolwarm": "RdBu_r", "bwr": "RdBu_r"}.get(colormap, colormap)
    return colormap


@dataclass(frozen=True)
class ColorRange:
    """Color limits in physical units, before any logarithmic transformation."""

    vmin: float
    vmax: float
    logarithmic: bool = False

    def encode(self, *, field):
        """Return color values, limits and labeled colorbar ticks in display coordinates."""
        if not self.logarithmic:
            return field, self.vmin, self.vmax, {}
        lower, upper = numpy.log10([self.vmin, self.vmax])
        ticks = numpy.linspace(lower, upper, 5)
        return (
            numpy.log10(numpy.maximum(field, self.vmin)),
            lower,
            upper,
            dict(tickvals=ticks, ticktext=[f"{10**value:.3g}" for value in ticks]),
        )


def add_field_surface(
    *,
    figure,
    coordinates,
    field,
    label,
    normalization,
    colormap,
    opacity,
    show_colorbar,
    show_edges,
    linewidth,
    edge_color,
):
    """Color a structured mesh while retaining unscaled samples for hover readout."""
    values, lower, upper, ticks = normalization.encode(field=field)
    x, y, z = coordinates
    figure.add_surface(
        x=x,
        y=y,
        z=z,
        surfacecolor=values,
        customdata=field,
        colorscale=colormap,
        cmin=lower,
        cmax=upper,
        opacity=opacity,
        showscale=show_colorbar,
        colorbar=dict(**COLORBAR_STYLE, **ticks),
        lighting=dict(ambient=1, diffuse=0, specular=0, fresnel=0),
        name=label,
        hovertemplate="%{customdata:.5g}<extra>%{fullData.name}</extra>",
    )
    if show_edges or linewidth > 0:
        paths = []
        for grid in coordinates:
            paths.append(
                numpy.concatenate(
                    [numpy.pad(view, ((0, 0), (0, 1)), constant_values=numpy.nan).ravel() for view in (grid, grid.T)]
                )
            )
        figure.add_scatter3d(
            x=paths[0],
            y=paths[1],
            z=paths[2],
            mode="lines",
            line=dict(color=edge_color, width=linewidth or 1),
            hoverinfo="skip",
            name="Mesh",
        )


def finish_figure(*, figure, show, save_as=None, style=None, tight_layout=False):
    """Apply a Plotly template and optionally export HTML or a Kaleido image."""
    if style is not None:
        figure.update_layout(template=style)
    if tight_layout:
        figure.update_layout(margin=dict(t=65, l=45, r=45, b=45))
    if save_as:
        if str(save_as).lower().endswith((".html", ".htm")):
            figure.write_html(save_as)
        else:
            figure.write_image(save_as)
    if show:
        figure.show()
    return figure


def signed_normalization(field: numpy.ndarray, percentile_clip: float | None) -> ColorRange:
    """Use symmetric limits, including for zero or non-finite fields."""
    finite = numpy.abs(field[numpy.isfinite(field)])
    maximum = (
        1.0
        if finite.size == 0
        else (numpy.max(finite) if percentile_clip is None else numpy.percentile(finite, percentile_clip))
    )
    if not numpy.isfinite(maximum) or maximum <= 0:
        maximum = 1.0
    return ColorRange(vmin=-maximum, vmax=maximum)


def intensity_normalization(
    field: numpy.ndarray,
    scale: str,
    percentile_clip: float | None,
    *,
    include_zeros: bool = False,
) -> ColorRange:
    """Normalize intensity, retaining the SPF convention of including zeros in clipping."""
    finite = field[numpy.isfinite(field)]
    values = finite[finite >= 0] if include_zeros else finite[finite > 0]
    if values.size == 0:
        return ColorRange(vmin=0, vmax=1)
    upper = numpy.max(values) if percentile_clip is None else numpy.percentile(values, percentile_clip)
    if not numpy.isfinite(upper) or upper <= 0:
        upper = 1.0
    if scale == "linear":
        return ColorRange(vmin=0, vmax=upper)
    if scale == "log":
        positive = values[values > 0]
        if positive.size == 0:
            return ColorRange(vmin=0, vmax=upper)
        lower = max(numpy.max(positive) * 1e-6, numpy.min(positive))
        if lower >= upper:
            lower = upper * 1e-6
        return ColorRange(vmin=lower, vmax=upper, logarithmic=True)
    raise ValueError("Invalid intensity scale. Expected 'linear' or 'log'.")


class AngularPlotMixin:
    """Rendering operations shared by representations sampled on a square mesh."""

    sampling: int

    def _format_3d_axis(
        self,
        ax,
        background_color: str,
        show_axis_label: bool,
        elevation: float,
        azimuth: float,
        *,
        show_grid: bool = False,
        show_source_geometry: bool = False,
        show_source_vectors: bool = False,
    ) -> None:
        """
        Apply common formatting to one 3D axis.
        """
        if getattr(getattr(self, "setup", None), "centers", None) is not None:
            show_source_geometry = show_source_vectors = False
        lower, upper = numpy.full(3, -1.15), numpy.full(3, 1.15)
        origin_z, length = (-2.25, 1.1) if show_source_geometry else (-1.05, 0.55)
        if show_source_vectors or show_source_geometry:
            add_source_vectors(
                figure=ax, source=self.setup.source, origin_z=origin_z, length=length, electric_length=0.45
            )
        if show_source_geometry:
            add_source_geometry(
                ax=ax, focused=isinstance(self.setup.source, Gaussian), origin_z=origin_z, length=length
            )
            center = scatterer_center(
                scatterer=self.setup.scatterer, source=self.setup.source, origin_z=origin_z, length=length
            )
            ax.add_scatter3d(
                x=[center[0]],
                y=[center[1]],
                z=[center[2]],
                mode="markers",
                marker=dict(color="darkorange", size=5),
                name="Scatterer center",
            )
            lower = numpy.minimum([-1.15, -1.15, -2.4], center - 0.12)
            upper = numpy.maximum(upper, center + 0.12)
        altitude, bearing = numpy.deg2rad([elevation, azimuth])
        eye = 1.65 * numpy.array(
            [numpy.cos(altitude) * numpy.cos(bearing), numpy.cos(altitude) * numpy.sin(bearing), numpy.sin(altitude)]
        )
        axes = {
            key + "axis": dict(
                visible=show_axis_label or show_grid,
                title=key if show_axis_label else "",
                showticklabels=show_axis_label,
                showgrid=show_grid,
                range=[low, high],
            )
            for key, low, high in zip("xyz", lower, upper)
        }
        ax.update_layout(
            showlegend=False,
            legend=LEGEND_STYLE,
            paper_bgcolor=background_color,
            margin=dict(l=0, r=12, b=0, t=0),
            scene=dict(**equal_scale_scene(axes=axes, eye=eye), bgcolor=background_color),
        )

    def _quantity_to_magnitude_array(
        self,
        value,
        unit: str | None = None,
    ) -> numpy.ndarray:
        """
        Convert a Pint quantity or array-like object to a NumPy array.
        """
        if hasattr(value, "to") and unit is not None:
            return numpy.asarray(value.to(unit).magnitude)

        if hasattr(value, "magnitude"):
            return numpy.asarray(value.magnitude)

        return numpy.asarray(value)

    def _as_square_array(
        self,
        value: numpy.ndarray,
    ) -> numpy.ndarray:
        """
        Return a two-dimensional square array compatible with angular plotting.

        The backend may return structured quantities either as ``(N, N)`` arrays
        or as flattened arrays with ``N * N`` values. Flattened values are
        reshaped using Fortran ordering to match the previous PyVista flattening
        convention.
        """
        array = numpy.asarray(value)

        if array.ndim == 2:
            return array

        flat_array = array.ravel()
        expected_size = self.sampling * self.sampling

        if flat_array.size != expected_size:
            raise ValueError(
                "Cannot reshape array to the structured angular mesh. "
                f"Expected {expected_size} values from sampling={self.sampling}, "
                f"but received {flat_array.size}."
            )

        return flat_array.reshape(
            (self.sampling, self.sampling),
            order="F",
        )
