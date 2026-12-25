"""Convergence diagnostics for independently sampled particle populations."""

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from numpy.typing import NDArray
from PyMieSim.distributions import ParticleSizeDistribution
from PyMieSim.measures import MeasureLike
from PyMieSim.experiment.setup import Experiment


@dataclass(frozen=True)
class PopulationConvergence:
    """Population quadrature results at increasing resolutions.

    Attributes
    ----------
    sample_counts : tuple[int, ...]
        Number of diameter nodes at each level.
    estimates : tuple[numpy.ndarray, ...]
        Population estimates in the native measure unit, in sample order.
    max_absolute_changes : tuple[float, ...]
        Maximum absolute elementwise change between adjacent levels in that unit.
    converged : bool
        Whether each of the last two adjacent comparisons satisfies the
        requested elementwise absolute-plus-relative tolerance. This is an
        empirical check, not a bound on error or a proof of physical accuracy.
    unit : str
        Unit of the returned measure.
    """

    sample_counts: tuple[int, ...]
    estimates: tuple[NDArray, ...]
    max_absolute_changes: tuple[float, ...]
    converged: bool
    unit: str


def population_convergence(
    *, experiments: Sequence[Experiment], distributions: Sequence[ParticleSizeDistribution],
    measure: MeasureLike, rtol: float, atol: float = 0.0,
) -> PopulationConvergence:
    """Compare a measure across at least three explicitly refined populations.

    Parameters
    ----------
    experiments : sequence of Experiment
        Independently configured experiments for the same physical problem.
        Their diameter axes must match the corresponding distributions.
    distributions : sequence of ParticleSizeDistribution
        Successively refined quadratures of the same size distribution.
    measure : MeasureLike
        One supported population measure.
    rtol, atol : float
        Nonnegative relative and absolute tolerances. ``atol`` uses the native
        output unit (m² for cross sections, W for coupling, dimensionless for Q
        and g). All output cells must satisfy ``|new-old| <= atol+rtol*|new|``.

    Returns
    -------
    PopulationConvergence
        Estimates, consecutive maximum differences, and empirical status.

    Notes
    -----
    The caller must keep the physical distribution, source, detector, and other
    parameters fixed. Agreement between levels can miss unresolved resonances.
    """
    if len(experiments) != len(distributions) or len(experiments) < 3:
        raise ValueError("Provide at least three paired experiments and distributions")
    if not np.isfinite(rtol) or not np.isfinite(atol) or rtol < 0 or atol < 0:
        raise ValueError("rtol and atol must be finite and nonnegative")
    counts = tuple(len(distribution.number_fractions) for distribution in distributions)
    if any(second <= first for first, second in zip(counts, counts[1:])):
        raise ValueError("Distribution node counts must increase strictly")
    results = [experiment.average_size_distribution(distribution, measure, drop_unique_level=False)
               for experiment, distribution in zip(experiments, distributions)]
    first = results[0]
    for result in results[1:]:
        if result.dims != first.dims or result.attrs['units'] != first.attrs['units']:
            raise ValueError("All levels must have matching output axes and units")
        if any(not np.array_equal(result.coords[name], first.coords[name]) for name in first.dims):
            raise ValueError("All non-population coordinates must match across levels")
    values = tuple(np.asarray(result.as_numpy()).copy() for result in results)
    if any(not np.all(np.isfinite(value)) for value in values):
        raise ValueError("All population estimates must be finite")
    differences = tuple(np.abs(current - previous) for previous, current in zip(values, values[1:]))
    converged = all(np.all(change <= atol + rtol * np.abs(current))
                    for change, current in zip(differences[-2:], values[-2:]))
    return PopulationConvergence(counts, values, tuple(float(np.max(value)) for value in differences), bool(converged),
                                 str(next(iter(first.attrs['units'].values()))))
