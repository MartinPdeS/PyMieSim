"""Number-based joint distributions of spherical particle properties."""

from collections.abc import Mapping
import numpy as np
from pint import Quantity
from numpy.typing import ArrayLike, NDArray
from .distributions import ParticleSizeDistribution


class JointParticleDistribution:
    """Joint particle-number distribution over diameter and particle properties.

    Parameters
    ----------
    diameters : pint.Quantity
        Diameter nodes with length units, or core diameter nodes for coated
        particles. The first weight axis follows this order.
    properties : mapping of str to array-like
        Ordered mapping from particle property names, such as ``material`` or
        ``shell_thickness``, to the corresponding experiment axis values.
        Values must have matching units where the experiment axis carries units.
        The order of these entries determines the remaining weight axes. For
        material objects, use the same instances as in the experiment; their
        names alone do not uniquely identify their optical properties.
    number_weights : array-like
        Finite, nonnegative number weights with shape ``(n_diameters, *n_properties)``.
        At least one entry must be positive. Weights are normalized internally.

    Notes
    -----
    This distribution describes particle counts, not scattered intensity,
    volume, mass, or correlations between particle positions. Calculations use
    independent scattering. The marginal size distribution is derived directly
    from the joint weights.
    """

    def __init__(self, *, diameters: Quantity, properties: Mapping[str, object], number_weights: ArrayLike):
        if not isinstance(properties, Mapping) or not properties:
            raise ValueError("properties must be a nonempty ordered mapping of particle axes")
        if any(not isinstance(name, str) or not name or ':' in name or name in ('diameter', 'core_diameter', 'medium') for name in properties):
            raise ValueError("property names must be particle axis names such as 'material', without 'scatterer:'")
        self._properties = {}
        for name, values in properties.items():
            if isinstance(values, Quantity):
                copied = values.copy()
                if np.ndim(copied.magnitude) != 1 or not np.size(copied.magnitude):
                    raise ValueError(f"property {name!r} must be a nonempty one-dimensional axis")
            else:
                copied = np.array(values, copy=True)
                if copied.ndim != 1 or not copied.size:
                    raise ValueError(f"property {name!r} must be a nonempty one-dimensional axis")
            self._properties[name] = copied
        raw = np.asarray(number_weights)
        if np.iscomplexobj(raw):
            raise ValueError("number_weights must be real and nonnegative")
        try:
            weights = np.asarray(raw, dtype=float)
        except (TypeError, ValueError) as error:
            raise ValueError("number_weights must be numeric") from error
        shape = (np.size(getattr(diameters, 'magnitude', diameters)), *(np.size(getattr(value, 'magnitude', value)) for value in self._properties.values()))
        if weights.shape != shape or not np.all(np.isfinite(weights)) or np.any(weights < 0) or not np.any(weights > 0):
            raise ValueError(f"number_weights must be finite nonnegative weights with shape {shape} and positive sum")
        weights = weights / np.max(weights)
        self._number_fractions = weights / np.sum(weights)
        marginal = self._number_fractions.sum(axis=tuple(range(1, weights.ndim)))
        self._size_distribution = ParticleSizeDistribution(diameters=diameters, number_weights=marginal)

    @property
    def diameters(self) -> Quantity:
        """Diameter nodes as a length quantity."""
        return self._size_distribution.diameters

    @property
    def size_distribution(self) -> ParticleSizeDistribution:
        """Number-weighted marginal over diameter."""
        return self._size_distribution

    @property
    def properties(self) -> dict[str, object]:
        """Copy of the ordered particle-property axes."""
        return {name: values.copy() for name, values in self._properties.items()}

    @property
    def number_fractions(self) -> NDArray:
        """Copy of normalized joint number fractions, with diameter first."""
        return self._number_fractions.copy()
