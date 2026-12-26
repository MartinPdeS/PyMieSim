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


class ParticlePopulation:
    """Independent-scattering population of homogeneous spherical particles.

    Parameters
    ----------
    diameter : ParticleSizeDistribution or JointParticleDistribution
        Number-weighted diameter distribution. A joint distribution may also
        include a ``material`` axis, correlated with diameter.
    material : complex or material model, optional
        Common particle material. Omit when the joint distribution defines
        its own material axis.
    medium : float or medium model
        Shared surrounding medium.

    Notes
    -----
    Particles scatter independently. This model does not include particle
    positions, interparticle coupling or coherent cross-particle interference.
    """

    def __init__(self, *, diameter: ParticleSizeDistribution | JointParticleDistribution, medium, material=None):
        if not isinstance(diameter, (ParticleSizeDistribution, JointParticleDistribution)):
            raise TypeError("diameter must be a particle size or joint distribution.")
        properties = diameter.properties if isinstance(diameter, JointParticleDistribution) else {}
        if set(properties) - {"material"}:
            raise ValueError("Homogeneous sphere populations only support a joint material axis.")
        if "material" in properties and material is not None:
            raise ValueError("Specify material either on the population or in the joint distribution, not both.")
        if "material" not in properties and material is None:
            raise ValueError("Provide a common material or a joint material axis.")
        self.diameter = diameter
        self.material = material
        self.medium = medium

    def average(self, *measures, source, efficiency_weighting: str = "area", g_weighting: str = "scattering"):
        """Compute population-averaged measures using independent scattering.

        Parameters
        ----------
        *measures : str or Measure
            Names of supported cross sections, efficiencies or asymmetry.
        source : PlaneWave or GaussianPlaneWave
            Illumination; ``Sweep`` axes are allowed. Focused-beam population
            measures are not yet available through this interface.
        efficiency_weighting : {"area", "number"}
            Divide mean cross section by mean area, or average efficiencies.
        g_weighting : {"scattering", "number"}
            Weight asymmetry by scattering cross section or particle number.

        Returns
        -------
        LabeledArray
            Averaged measures with units and independent-scattering metadata.
        """
        from .single.api import Simulation
        from .sweep import Sphere, Sweep
        if g_weighting not in ("scattering", "number"):
            raise ValueError("Population averaging without a detector requires scattering or number weighting.")
        material = self.material
        if isinstance(self.diameter, JointParticleDistribution) and "material" in self.diameter.properties:
            material = Sweep(self.diameter.properties["material"])
        diameters = Sweep(self.diameter.diameters)
        particle = Sphere(diameter=diameters, material=material, medium=self.medium)
        simulation = Simulation(source=source, scatterer=particle)
        return simulation._experiment.average_size_distribution(
            self.diameter, *measures, efficiency_weighting=efficiency_weighting, g_weighting=g_weighting,
        )
