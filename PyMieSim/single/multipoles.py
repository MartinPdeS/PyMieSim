"""Plane-wave multipole decomposition for isotropic spherical particles."""

from dataclasses import dataclass
import numpy as np
import plotly.graph_objects as go
from pint import Quantity
from numpy.typing import NDArray
from PyMieSim.units import ureg


@dataclass(frozen=True)
class Multipoles:
    """Electric and magnetic Mie modes for a plane-wave illuminated sphere.

    Parameters
    ----------
    orders : ndarray
        Multipole orders, starting at one.
    electric : ndarray
        Complex electric coefficients ``a_n`` in PyMieSim's convention.
    magnetic : ndarray
        Complex magnetic coefficients ``b_n`` in PyMieSim's convention.
    size_parameter : float
        Outer radius multiplied by the host-medium wavenumber.
    geometric_cross_section : Quantity
        Projected outer area, in square metres.

    Notes
    -----
    Integrated scattering, extinction and absorption efficiencies are additive
    across the modes. Angular intensities are not: sum complex amplitudes
    before taking their squared magnitude. The result is a snapshot and does
    not change when the simulation is modified.
    """

    orders: NDArray
    electric: NDArray
    magnetic: NDArray
    size_parameter: float
    geometric_cross_section: Quantity

    @property
    def electric_scattering(self) -> NDArray:
        """Dimensionless electric contribution to scattering efficiency."""
        return 2 * (2 * self.orders + 1) * np.abs(self.electric)**2 / self.size_parameter**2

    @property
    def magnetic_scattering(self) -> NDArray:
        """Dimensionless magnetic contribution to scattering efficiency."""
        return 2 * (2 * self.orders + 1) * np.abs(self.magnetic)**2 / self.size_parameter**2

    @property
    def electric_extinction(self) -> NDArray:
        """Dimensionless electric contribution to extinction efficiency."""
        return 2 * (2 * self.orders + 1) * self.electric.real / self.size_parameter**2

    @property
    def magnetic_extinction(self) -> NDArray:
        """Dimensionless magnetic contribution to extinction efficiency."""
        return 2 * (2 * self.orders + 1) * self.magnetic.real / self.size_parameter**2

    @property
    def electric_absorption(self) -> NDArray:
        """Dimensionless electric contribution to absorption efficiency."""
        return self.electric_extinction - self.electric_scattering

    @property
    def magnetic_absorption(self) -> NDArray:
        """Dimensionless magnetic contribution to absorption efficiency."""
        return self.magnetic_extinction - self.magnetic_scattering

    def angular_amplitudes(self, *, angles: Quantity) -> tuple[NDArray, NDArray]:
        """Compute each order's complex perpendicular and parallel amplitudes.

        Parameters
        ----------
        angles : Quantity
            Scalar or one-dimensional scattering angles in angular units, from
            zero (forward) to pi (backward).

        Returns
        -------
        tuple of ndarray
            Dimensionless S1 and S2 contributions, each shaped
            ``(number of orders, number of angles)``. Sum along axis zero before
            calculating an intensity; different orders interfere.
        """
        if not isinstance(angles, Quantity):
            raise TypeError("angles must have angular units.")
        values = np.asarray(angles.to(ureg.radian).magnitude)
        if values.ndim > 1 or values.size == 0 or np.iscomplexobj(values):
            raise ValueError("angles must be a nonempty scalar or one-dimensional real quantity.")
        values = np.atleast_1d(values).astype(float)
        if not np.all(np.isfinite(values)) or np.any(values < 0) or np.any(values > np.pi + 1e-14):
            raise ValueError("scattering angles must be finite and between 0 and pi.")
        mu = np.cos(values)
        previous = np.zeros_like(mu)
        current = np.ones_like(mu)
        s1 = np.empty((len(self.orders), len(values)), dtype=complex)
        s2 = np.empty_like(s1)
        for index, order in enumerate(self.orders):
            tau = order * mu * current - (order + 1) * previous
            factor = (2 * order + 1) / (order * (order + 1))
            s1[index] = factor * (self.electric[index] * current + self.magnetic[index] * tau)
            s2[index] = factor * (self.electric[index] * tau + self.magnetic[index] * current)
            previous, current = current, ((2 * order + 1) * mu * current - (order + 1) * previous) / order
        return s1, s2

    def plot_contributions(self, *, show=True):
        """Plot additive electric and magnetic scattering efficiencies by order."""
        figure=go.Figure()
        for name,values in (("Electric",self.electric_scattering),("Magnetic",self.magnetic_scattering)):
            figure.add_bar(x=self.orders,y=values,name=name)
        figure.update_layout(template="plotly_white",barmode="stack",xaxis_title="Order",yaxis_title="Scattering efficiency")
        if show:
            figure.show()
        return figure


@dataclass(frozen=True, kw_only=True)
class MultipoleSpectrum:
    """Complex plane-wave Mie coefficients on an increasing wavelength grid.

    Parameters
    ----------
    wavelengths : Quantity
        Increasing vacuum wavelengths with length units.
    electric, magnetic : ndarray
        Dimensionless amplitudes, shape (wavelengths, orders).
    """

    wavelengths: Quantity
    electric: NDArray
    magnetic: NDArray

    def __post_init__(self):
        grid = np.asarray(self.wavelengths.m_as("m"))
        if grid.ndim != 1 or grid.size < 3 or np.iscomplexobj(grid) or not np.isfinite(grid).all() or grid[0] <= 0 or np.any(np.diff(grid) <= 0):
            raise ValueError("Provide at least three increasing positive wavelengths.")
        if self.electric.ndim != 2 or self.electric.shape != self.magnetic.shape or self.electric.shape[0] != grid.size or not self.electric.shape[1]:
            raise ValueError("Coefficient arrays must have matching (wavelengths, orders) shapes.")

    @property
    def kerker_mismatch(self):
        """Return relative dipole mismatch for first and opposite-phase conditions."""
        a, b = self.electric[:, 0], self.magnetic[:, 0]
        scale = abs(a) + abs(b)
        return tuple(np.divide(abs(term), scale, out=np.full_like(scale, np.nan), where=scale > 0) for term in (a - b, a + b))

    @property
    def backscatter_interference(self):
        """Return coherent minus incoherent backscatter intensity in Mie amplitude units."""
        orders = np.arange(1, self.electric.shape[1] + 1)
        terms = (-1.0) ** orders * (2 * orders + 1) * (self.electric - self.magnetic) / 2
        return abs(terms.sum(axis=1)) ** 2 - (abs(terms) ** 2).sum(axis=1)

    def _mode(self, *, family, order):
        """Select a single complex coefficient across all wavelengths."""
        if family not in ("electric", "magnetic") or not isinstance(order, int) or not 1 <= order <= self.electric.shape[1]:
            raise ValueError("Select electric or magnetic and an available positive integer order.")
        return getattr(self, family)[:, order - 1]

    def resonances(self, *, family="electric", order=1):
        """Find sampled local peaks of squared amplitude and interpolate half-height widths.

        Returns
        -------
        list of dict
            Wavelength, linewidth and approximate Q for isolated narrow peaks.
            Width and Q are None when either half-height crossing is unresolved.
        """
        power = abs(self._mode(family=family, order=order)) ** 2
        grid = self.wavelengths.magnitude
        peaks = np.flatnonzero((power[1:-1] > power[:-2]) & (power[1:-1] > power[2:])) + 1
        results = []
        for i in peaks:
            half = power[i] / 2
            threshold = half * (1 + 8 * np.finfo(float).eps)
            left = right = i
            while left > 0 and power[left] > threshold and power[left - 1] < power[left]:
                left -= 1
            while right < len(power) - 1 and power[right] > threshold and power[right + 1] < power[right]:
                right += 1
            width = quality = None
            if power[left] <= threshold and power[right] <= threshold:
                lower = np.interp(half, power[left : left + 2], grid[left : left + 2])
                upper = np.interp(half, power[right - 1 : right + 1][::-1], grid[right - 1 : right + 1][::-1])
                width = (upper - lower) * self.wavelengths.units
                quality = float(grid[i] / (upper - lower))
            results.append(dict(wavelength=self.wavelengths[i], linewidth=width, quality_factor=quality))
        return results

    def anapole_candidates(self, *, order=1):
        """Return sampled electric-mode minima for further internal-field checks."""
        power = abs(self._mode(family="electric", order=order)) ** 2
        indices = np.flatnonzero((power[1:-1] < power[:-2]) & (power[1:-1] < power[2:])) + 1
        return self.wavelengths[indices]

    def _plot(self, *, kind, orders, show):
        """Render a wavelength trace or a parametric complex trajectory."""
        figure = go.Figure()
        grid = self.wavelengths.m_as("nm")
        for order in orders:
            for family, symbol in (("electric", "a"), ("magnetic", "b")):
                mode = self._mode(family=family, order=order)
                x = mode.real if kind == "argand" else grid
                y = mode.imag if kind == "argand" else np.unwrap(np.angle(mode)) if kind == "phase" else abs(mode) ** 2
                figure.add_scatter(
                    x=x,
                    y=y,
                    name=f"{symbol}{order}",
                    mode="lines+markers" if kind == "argand" else "lines",
                    marker_size=4,
                    customdata=grid,
                    hovertemplate="%{customdata:.4g} nm<br>%{x:.5g}, %{y:.5g}",
                )
        figure.update_layout(
            template="plotly_white",
            xaxis_title="Real" if kind == "argand" else "Vacuum wavelength (nm)",
            yaxis_title={"argand": "Imaginary", "phase": "Unwrapped phase (rad)", "spectrum": "Squared coefficient magnitude"}[kind],
        )
        if kind == "argand":
            figure.update_yaxes(scaleanchor="x")
        if show:
            figure.show()
        return figure

    def plot_spectrum(self, *, orders=(1,), show=True):
        """Plot squared modal amplitudes versus wavelength."""
        return self._plot(kind="spectrum", orders=orders, show=show)

    def plot_phase(self, *, orders=(1,), show=True):
        """Plot unwrapped modal phases in radians versus wavelength."""
        return self._plot(kind="phase", orders=orders, show=show)

    def plot_argand(self, *, orders=(1,), show=True):
        """Trace complex coefficients in the Argand plane."""
        return self._plot(kind="argand", orders=orders, show=show)
