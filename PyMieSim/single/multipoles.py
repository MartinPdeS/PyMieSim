"""Plane-wave multipole decomposition for isotropic spherical particles."""

from dataclasses import dataclass
import numpy as np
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
