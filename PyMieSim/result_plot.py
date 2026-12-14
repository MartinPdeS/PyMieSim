"""Plot labeled parameter sweeps without changing the source arrays."""

import numpy as np
from plotly import graph_objects as go
from plotly.colors import sample_colorscale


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
    figure = go.Figure() if ax is None else ax
    if not isinstance(figure, go.Figure):
        raise TypeError("ax must be a Plotly Figure")
    horizontal = np.asarray(coords[x])
    if np.iscomplexobj(horizontal):
        # Optical indices use complex storage even for lossless media. Keep
        # absorbing indices as distinct categories so extinction is visible.
        horizontal = horizontal.astype(str) if np.any(horizontal.imag) else horizontal.real

    count = int(np.prod(values.shape[:-1]))
    colors = sample_colorscale(cmap, np.linspace(0.1, 0.85, count).tolist())
    for index, color in zip(np.ndindex(values.shape[:-1]), colors):
        labels = [y.replace("_", " ")]
        for dimension, position in zip(dims, index):
            coordinate = coords[dimension][position]
            display = f"{coordinate:.4g}" if isinstance(coordinate, (float, int, np.number)) else str(coordinate)
            labels.append(f"{dimension.replace('_', ' ')}={display}")
        name = " | ".join(labels)
        series = values[index]
        figure.add_scatter(
            x=horizontal,
            y=series,
            mode="lines" if series.size > 1 else "markers",
            name=name,
            legendgroup=name,
            line_color=color,
        )
        if spread is not None:
            deviation = spread[index]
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

    def axis_title(*, name, units):
        """Include physical units when the labeled array supplies them."""
        unit = units.get(name)
        suffix = f"{unit:~P}" if hasattr(unit, "dimensionality") else str(unit or "")
        return name.replace("_", " ") + (f" ({suffix})" if suffix else "")

    figure.update_layout(
        xaxis_title=axis_title(name=x, units=result.attrs.get("coordinate_units", {})),
        yaxis_title=axis_title(name=y, units=result.attrs.get("units", {})),
        showlegend=legend,
    )
    if show:
        figure.show()
    return figure
