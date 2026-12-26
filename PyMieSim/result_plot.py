"""Plot labeled parameter sweeps without changing the source arrays."""

from html import escape
import numpy as np
from pint import Unit
from plotly import graph_objects as go
from plotly.colors import sample_colorscale
from ._plot_style import LEGEND_STYLE, TRANSPARENT, StyledFigure, _LEGEND_SCRIPT


# The native source and detector mappings use different spellings for NA.
_PARAMETERS = {
    "source:wavelength": ("Source wavelength", "λ<sub>src</sub>"),
    "source:polarization": ("Source polarization", "θ<sub>src</sub>"),
    "source:NA": ("Source numerical aperture", "NA<sub>src</sub>"),
    "detector:NA": ("Detector numerical aperture", "NA<sub>det</sub>"),
    "detector:cache_NA": ("Detector obscuration NA", "NA<sub>det, cache</sub>"),
    "detector:polarization_filter": ("Detector polarization filter", "θ<sub>filter</sub>"),
    "detector:phi_offset": ("Detector φ offset", "φ<sub>det</sub>"),
    "detector:gamma_offset": ("Detector γ offset", "γ<sub>det</sub>"),
    "detector:rotation": ("Detector rotation", "Rotation<sub>det</sub>"),
    "scatterer:x": ("Scatterer x position", "x<sub>sca</sub>"),
    "scatterer:y": ("Scatterer y position", "y<sub>sca</sub>"),
    "scatterer:z": ("Scatterer z position", "z<sub>sca</sub>"),
    "scatterer:diameter": ("Scatterer diameter", "d<sub>sca</sub>"),
    "scatterer:core_diameter": ("Core diameter", "d<sub>core</sub>"),
    "scatterer:shell_thickness": ("Shell thickness", "t<sub>shell</sub>"),
    "scatterer:material": ("Scatterer material", "n<sub>sca</sub>"),
    "scatterer:medium": ("Surrounding medium", "n<sub>med</sub>"),
    "detector:medium": ("Detector medium", "n<sub>det</sub>"),
    "coupling": ("Coupled power", "Coupled power"),
}
_PARAMETERS["source:numerical_aperture"] = _PARAMETERS["source:NA"]
_PARAMETERS["detector:numerical_aperture"] = _PARAMETERS["detector:NA"]
_PARAMETERS["detector:cache_numerical_aperture"] = _PARAMETERS["detector:cache_NA"]


def _labels(*, name):
    """Return descriptive and compact parameter names, retaining the component."""
    fallback = name.replace(":", " ").replace("_", " ")
    if ":" in name:
        fallback = fallback[:1].upper() + fallback[1:]
    return _PARAMETERS.get(name, (fallback, fallback))


def _display_scale(*, name, values, unit, previous=None):
    """Choose one scale for an entire coordinate or measure.

    Parameters
    ----------
    name : str
        Native parameter or measure name.
    values : numpy.ndarray
        Values in stored units, before scaling.
    unit : pint.Unit or None
        Stored unit, when supplied by the experiment.
    previous : str, optional
        Display unit already in use for an overlaid sweep.

    Returns
    -------
    float, str
        Multiplier for numeric values and the corresponding unit symbol.
    """
    if not isinstance(unit, Unit):
        # Linear polarization angles arrive as bare radians from the native
        # polarization set. Circular states and Jones vectors are categorical.
        polarization = name in ("source:polarization", "detector:polarization_filter")
        if unit is None and polarization and values.dtype.kind in "iuf":
            return 180 / np.pi, "°"
        return 1, str(unit or "")
    symbol = f"{unit:~P}"
    target = previous
    if symbol == "rad":
        target = "degree"
    elif symbol == "m":
        target = "nm" if name in ("source:wavelength", "scatterer:x", "scatterer:y", "scatterer:z") else "µm"
    if target is None and symbol == "W":
        peak = np.max(np.abs(values), initial=0, where=np.isfinite(values))
        if peak:
            target = (float(peak) * unit).to_compact().units
    if target is None:
        return 1, symbol
    converted = (1 * unit).to(target)
    return converted.magnitude, f"{converted.units:~P}"


def _axis_title(*, name, symbol):
    """Append the displayed unit to the descriptive axis name."""
    title, _ = _labels(name=name)
    return f"{title} ({symbol})" if symbol else title


def plot_result(*, result, x, y, ax, cmap, std, alpha, legend, show):
    """Return a Plotly figure with one trace per remaining parameter combination.

    Parameters
    ----------
    result : LabeledArray
        Values and coordinate arrays in their stored units.
    x, y : str or None
        Parameter dimension and computed measure.
    ax : plotly.graph_objects.Figure or None
        Existing figure to extend.
    cmap : str
        Plotly colorscale for the series.
    std : str or None
        Dimension reduced to a mean and one sample standard deviation.
    alpha : float
        Band opacity from zero to one.
    legend, show : bool
        Display the legend and open the figure, respectively.
    """
    dims = list(result.dims)
    values = result.values
    coords = result.coords
    y = result.name if y is None else y
    if y is None or (y != result.name and y not in result.attrs.get("measures", ())):
        raise ValueError("y must name a computed measure")
    if dims[:1] == ["measure"]:
        dims.pop(0)
        values = values[list(coords["measure"]).index(y)]
    if not dims:
        raise ValueError("plot requires at least one parameter dimension")
    x = dims[0] if x is None else x
    if x not in dims:
        aliases = {"NA": "numerical_aperture", "cache_NA": "cache_numerical_aperture"}
        requested = aliases.get(x, x)
        matches = [dimension for dimension in dims if aliases.get(dimension.rsplit(":", 1)[-1], dimension.rsplit(":", 1)[-1]) == requested]
        if len(matches) == 1:
            x = matches[0]
        elif len(matches) > 1:
            raise ValueError(f"ambiguous dimension {x!r}; use a qualified dimension name")
    for name in (x, std):
        if name is not None and name not in dims:
            raise ValueError(f"unknown dimension: {name}")
    spread = None
    if std is not None:
        if std == x:
            raise ValueError("std must name a parameter different from x")
        axis = dims.index(std)
        dims.remove(std)
        spread = values.std(axis=axis, ddof=int(values.shape[axis] > 1))
        values = values.mean(axis=axis)
    axis = dims.index(x)
    dims.remove(x)
    values = np.moveaxis(values, axis, -1)
    if spread is not None:
        spread = np.moveaxis(spread, axis, -1)
    figure = StyledFigure() if ax is None else ax
    if not isinstance(figure, go.Figure):
        raise TypeError("ax must be a Plotly Figure")
    coordinate_units = result.attrs.get("coordinate_units", {})
    measure_unit = result.attrs.get("units", {}).get(y)
    horizontal = np.asarray(coords[x])
    x_scale, x_symbol = _display_scale(name=x, values=horizontal, unit=coordinate_units.get(x))
    # Reuse the initial power unit when overlaying results of different orders.
    previous = None
    if y == "coupling":
        for trace in figure.data:
            if isinstance(trace.meta, dict) and trace.meta.get("power_unit"):
                previous = trace.meta["power_unit"]
                break
    y_scale, y_symbol = _display_scale(name=y, values=values, unit=measure_unit, previous=previous)
    if x_scale != 1:
        horizontal = horizontal * x_scale
    x_title = _axis_title(name=x, symbol=x_symbol)
    y_title = _axis_title(name=y, symbol=y_symbol)
    if np.iscomplexobj(horizontal):
        # Optical indices use complex storage even for lossless media. Keep
        # absorbing indices as distinct categories so extinction is visible.
        horizontal = horizontal.astype(str) if np.any(horizontal.imag) else horizontal.real

    count = int(np.prod(values.shape[:-1]))
    colors = sample_colorscale(cmap, np.linspace(0.1, 0.85, count).tolist())
    parameters = []
    for dimension in dims:
        coordinates = np.asarray(coords[dimension])
        scale, symbol = _display_scale(name=dimension, values=coordinates, unit=coordinate_units.get(dimension))
        title, short = _labels(name=dimension)
        parameters.append((title, short, coordinates, scale, symbol))

    for index, color in zip(np.ndindex(values.shape[:-1]), colors):
        labels = []
        details = []
        for (title, short, coordinates, scale, symbol), position in zip(parameters, index):
            coordinate = coordinates[position]
            if isinstance(coordinate, np.number):
                value = coordinate * scale
                if np.iscomplexobj(value) and value.imag == 0:
                    value = value.real
                display = f"{value:.5g}"
            else:
                display = escape(str(coordinate))
            if symbol:
                display += symbol if symbol == "°" else f" {symbol}"
            labels.append(f"{short}={display}")
            details.append(f"{title}: {display}")
        name = " · ".join(labels) if labels else y
        series = values[index] * y_scale
        hover = [f"{x_title}: %{{x:.5g}}", f"{y_title}: %{{y:.5g}}", *details]
        figure.add_scatter(
            x=horizontal,
            y=series,
            mode="lines" if series.size > 1 else "markers",
            name=name,
            legendgroup=name,
            line_color=color,
            hovertemplate="<br>".join(hover) + "<extra></extra>",
            meta={"power_unit": y_symbol} if y == "coupling" else None,
        )
        if spread is not None:
            deviation = spread[index] * y_scale
            figure.add_scatter(
                x=np.r_[horizontal, horizontal[::-1]],
                y=np.r_[series - deviation, (series + deviation)[::-1]],
                mode="lines",
                line_width=0,
                fill="toself",
                opacity=alpha,
                fillcolor=color,
                name=f"{name} ± 1 SD",
                legendgroup=name,
                showlegend=False,
                hoverinfo="skip",
            )

    figure.update_layout(
        xaxis_title=x_title, yaxis_title=y_title, showlegend=legend,
        paper_bgcolor=TRANSPARENT, plot_bgcolor=TRANSPARENT,
    )
    for axis in (figure.layout.xaxis, figure.layout.yaxis):
        axis.update(gridcolor="rgba(80,105,135,0.14)", zerolinecolor="rgba(80,105,135,0.32)")
    if legend:
        entries = [trace for trace in figure.data if trace.showlegend is not False]
        # Limit the space used above the data when a sweep has many combinations.
        horizontal_legend = len(entries) <= 5 and sum(len(trace.name or "") for trace in entries) <= 200
        figure.update_layout(legend=dict(
            orientation="h" if horizontal_legend else "v",
            x=0.5 if horizontal_legend else 1.02,
            xanchor="center" if horizontal_legend else "left",
            y=1.04 if horizontal_legend else 1,
            yanchor="bottom" if horizontal_legend else "top",
            tracegroupgap=0,
            **LEGEND_STYLE,
        ))
    if show:
        if isinstance(figure, StyledFigure):
            figure.show()
        else:
            figure.show(post_script=_LEGEND_SCRIPT)
    return figure
