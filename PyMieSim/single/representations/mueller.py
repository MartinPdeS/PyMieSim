"""Scattering-plane Mueller matrices for concentric spheres."""

from typing import Literal, Mapping, Protocol
from plotly.subplots import make_subplots
from ._plotting import finish_figure
import numpy as np
from plotly.graph_objects import Figure
from numpy.typing import ArrayLike, NDArray
from pint import Quantity
from PyMieSim.units import ureg, validate_quantity

Normalization = Literal["mie", "differential_cross_section", "phase_function", "relative"]
_UNITS = {
    "mie": ureg.dimensionless,
    "differential_cross_section": ureg.meter**2 / ureg.steradian,
    "phase_function": ureg.steradian**-1,
    "relative": ureg.dimensionless,
}


class _MuellerSetup(Protocol):
    """Native single-particle or Cartesian scattering setup."""

    def _get_mueller(self, angles: NDArray, normalization: str) -> NDArray: ...


class MuellerMatrix:
    r"""Angular polarization response for a sphere in the scattering-plane basis.

    Parameters
    ----------
    setup
        Native setup supplied by the simulation or experiment.
    angles
        Scalar or one-dimensional angle quantity from 0 to 180 degrees.
    sampling
        Number of equally spaced directions including both endpoints. Defaults
        to 181 when angles are omitted.
    normalization
        Mie amplitudes squared, differential cross section in m²/sr, phase
        function in 1/sr, or relative elements divided by local M11.
        Undefined normalizations yield NaN.
    coordinates
        Ordered Cartesian sweep axes, excluding detectors.

    Attributes
    ----------
    M11, M12, M33, M34 : pint.Quantity
        Distinct elements with shape ``(*sweep_shape, n_angles)``.
    dims : tuple of str
        Dimensions of the individual elements, ending with scattering_angle.
    coords : dict
        Coordinates for each named dimension. Singleton sweep axes are omitted.

    Notes
    -----
    Stokes order is (I, Q, U, V), with parallel first and
    :math:`V=-2\operatorname{Im}(E_\parallel E_\perp^*)`. The response
    excludes incident intensity and propagation to an observation distance.
    """

    def __init__(
        self, *, setup: _MuellerSetup, angles: Quantity | None = None, sampling: int | None = None,
        normalization: Normalization = "mie", coordinates: Mapping[str, ArrayLike | Quantity] | None = None,
    ) -> None:
        if normalization not in _UNITS:
            raise ValueError(f"Unknown normalization {normalization!r}. Choose from {tuple(_UNITS)}.")
        if angles is None:
            sampling = 181 if sampling is None else sampling
            if not isinstance(sampling, (int, np.integer)) or sampling < 2:
                raise ValueError("sampling must be an integer of at least two.")
            angles = np.linspace(0, 180, sampling) * ureg.degree
        elif sampling is not None:
            raise ValueError("Specify angles or sampling, not both.")

        validate_quantity(angles, unit="radian", registry=ureg, name="angles")
        values = np.asarray(angles.magnitude)
        if values.ndim > 1 or not values.size or np.iscomplexobj(values):
            raise ValueError("angles must be a nonempty scalar or one-dimensional real quantity.")
        self.angles = ureg.Quantity(np.atleast_1d(values).astype(float), angles.units)
        radians = self.angles.m_as("radian")
        if values.dtype.kind == "f" and values.dtype.itemsize < 8:
            # The closest representable float32 to pi lies just above it.
            endpoint = np.asarray((np.pi * ureg.radian).m_as(angles.units), dtype=values.dtype)
            radians = np.where(values == endpoint, np.pi, radians)
        self.normalization = normalization
        self.units = _UNITS[normalization]
        self.coords = {name: axis for name, axis in (coordinates or {}).items() if np.size(axis) > 1}
        self.coords["scattering_angle"] = self.angles
        self.dims = tuple(self.coords)
        data = setup._get_mueller(radians, normalization)
        dimensions = tuple(np.size(axis) for axis in self.coords.values())
        self._values = data.reshape(*dimensions, 4)
        self.M11, self.M12, self.M33, self.M34 = (
            ureg.Quantity(self._values[..., index], self.units) for index in range(4)
        )

    @property
    def shape(self) -> tuple[int, ...]:
        """Full matrix shape, including angle, output and input Stokes axes."""
        return (*self._values.shape[:-1], 4, 4)

    @property
    def matrix(self) -> Quantity:
        """Expand the four stored elements to shape ``(*sweep_shape, n_angles, 4, 4)``."""
        intensity, contrast, real, imaginary = np.moveaxis(self._values, -1, 0)
        data = np.zeros(self.shape)
        data[..., 0, 0] = data[..., 1, 1] = intensity
        data[..., 0, 1] = data[..., 1, 0] = contrast
        data[..., 2, 2] = data[..., 3, 3] = real
        data[..., 2, 3] = imaginary
        data[..., 3, 2] = -imaginary
        data[np.isnan(intensity)] = np.nan
        return ureg.Quantity(data, self.units)

    def apply(self, *, stokes: ArrayLike | Quantity) -> Quantity:
        """Transform incident light in the local scattering-plane basis.

        Parameters
        ----------
        stokes
            One real vector of shape (4,) in I, Q, U, V order. The polarization
            magnitude must not exceed I. All components share the same units.

        Returns
        -------
        pint.Quantity
            Shape ``(*sweep_shape, n_angles, 4)`` in input units times matrix
            units. No propagation factor or output normalization is applied.
        """
        vector = np.asarray(getattr(stokes, "magnitude", stokes))
        if vector.shape != (4,) or vector.dtype.kind not in "iuf" or not np.isfinite(vector).all():
            raise ValueError("stokes must contain four finite real components (I, Q, U, V).")
        intensity, linear, diagonal, circular = vector.astype(float)
        if intensity < 0 or np.hypot.reduce(vector[1:].astype(float)) > intensity * (1 + 1e-14):
            raise ValueError("Stokes intensity must be nonnegative and at least the polarization magnitude.")
        total, contrast, real, imaginary = np.moveaxis(self._values, -1, 0)
        output = np.stack((
            total * intensity + contrast * linear,
            contrast * intensity + total * linear,
            real * diagonal + imaginary * circular,
            real * circular - imaginary * diagonal,
        ), axis=-1)
        return ureg.Quantity(output, self.units * getattr(stokes, "units", ureg.dimensionless))

    def plot(self, *, normalized: bool = False, show: bool = True) -> Figure:
        """Plot M11, M12, M33 and M34 for one particle.

        Parameters
        ----------
        normalized
            Divide the last three curves by M11 while retaining the intensity curve.
        show
            Display the figure immediately.

        Returns
        -------
        plotly.graph_objects.Figure
            Four angular traces in degrees.
        """
        if self._values.ndim != 2:
            raise ValueError("Select a single configuration before plotting.")
        figure = make_subplots(rows=2, cols=2, shared_xaxes=True, x_title="Scattering angle (degrees)")
        for index, name in enumerate(("M11", "M12", "M33", "M34")):
            values = self._values[:, index]
            label = name if self.units == ureg.dimensionless else f"{name} ({self.units:~P})"
            if normalized and index:
                intensity = self._values[:, 0]
                values = np.divide(values, intensity, out=np.full_like(values, np.nan), where=intensity != 0)
                label = f"{name} / M11"
            row, column = divmod(index, 2)
            figure.add_scatter(
                x=self.angles.m_as("degree"),
                y=values,
                mode="markers" if values.size == 1 else "lines",
                name=label,
                line_color="#006f81",
                row=row + 1,
                col=column + 1,
            )
            figure.update_yaxes(title=label, row=row + 1, col=column + 1)
        figure.update_layout(showlegend=False, height=600)
        return finish_figure(figure=figure, show=show)

    def plot_matrix(self, *, show: bool = True) -> Figure:
        """Plot all sixteen angular responses for one configuration.

        Parameters
        ----------
        show
            Display the figure immediately.

        Returns
        -------
        plotly.graph_objects.Figure
            Matrix with output Stokes components in rows and inputs in columns.
        """
        if self._values.ndim != 2:
            raise ValueError("Select a single configuration before plotting the full matrix.")
        labels = [f"M{row + 1}{column + 1}" for row, column in np.ndindex(4, 4)]
        figure = make_subplots(
            rows=4,
            cols=4,
            shared_xaxes=True,
            shared_yaxes="all",
            x_title="Scattering angle (degrees)",
            y_title=f"Mueller elements ({self.units:~P})",
            subplot_titles=labels,
        )
        data = self.matrix.magnitude
        for row, column in np.ndindex(4, 4):
            figure.add_scatter(
                x=self.angles.m_as("degree"),
                y=data[:, row, column],
                mode="markers" if self.angles.size == 1 else "lines",
                name=labels[4 * row + column],
                line_color="#006f81",
                row=row + 1,
                col=column + 1,
            )
        figure.update_layout(showlegend=False, height=800)
        return finish_figure(figure=figure, show=show)
