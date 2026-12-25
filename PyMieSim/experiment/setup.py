#!/usr/bin/env python
# -*- coding: utf-8 -*-

from typing import List, Dict, Iterable, Iterator, Callable, overload, cast
from dataclasses import dataclass
from concurrent.futures import CancelledError
from pint import Quantity, Unit
import numpy as np

from PyMieSim.units import ureg
from PyMieSim.single.representations.mueller import MuellerMatrix, Normalization
from PyMieSim.experiment.scatterer_set import CoreShellSet, InfiniteCylinderSet, SphereSet
from PyMieSim.experiment.source_set import GaussianSet
from PyMieSim.experiment._setup import Setup as SETUP
from PyMieSim.labeled_array import LabeledArray
from PyMieSim.distributions import ParticleSizeDistribution
from PyMieSim.population import JointParticleDistribution
from PyMieSim.results import SimulationResult, SimulationResults, _axis_summary
from PyMieSim.measures import MeasureLike, Measure, validate_measures



@dataclass(frozen=True)
class SweepChunk:
    """A contiguous row-major segment of a Cartesian sweep.

    Attributes
    ----------
    start, stop : int
        Half-open offsets in the flattened parameter grid.
    grid_shape : tuple of int
        Full parameter grid shape, before flattening.
    measures : tuple of str
        Names in the same order as the first axis of ``values``.
    values : numpy.ndarray
        Values with shape ``(number of measures, stop - start)``, in each
        measure's standard PyMieSim units. Individual chunks own their data.
    """

    start: int
    stop: int
    grid_shape: tuple[int, ...]
    measures: tuple[str, ...]
    values: np.ndarray


class Experiment(SETUP):
    """
    High level orchestration class for PyMieSim experiments.

    This class coordinates the interaction between the source,
    scatterer and detector sets and exposes a simple interface
    for computing simulation measures.

    Structured experiment results are returned as the native C++
    :class:`~PyMieSim.labeled_array.LabeledArray`, preserving parameter
    dimensions, coordinates, and units. Convert explicitly with
    ``result.as_numpy()`` or ``result.as_dataframe()`` when needed.
    """

    # ------------------------------------------------------------------
    # Sequential execution
    # ------------------------------------------------------------------

    @property
    def available_measures(self) -> tuple[str, ...]:
        """Measures supported by the configured scatterer and detector sets."""

        if isinstance(self.source_set, GaussianSet):
            return ("coupling",) if self.detector_set is not None else ()
        available = list(self.scatterer_set.available_measure_list)
        if self.detector_set is None and "coupling" in available:
            available.remove("coupling")
        return tuple(available)

    def preview(self) -> str:
        """Describe the configured sweep axes and count without evaluating any measures.

        Cartesian sets describe the grid evaluated by run(). Sequential sets
        describe index-paired rows evaluated by get_sequential().
        """
        paired = self.source_set.is_sequential
        self._prepare_sweep(sequential=paired)
        count = self.total_iterations
        mode = "Paired (get_sequential)" if paired else "Cartesian (run)"
        lines = [f"{mode} — {count} configuration{'s' if count != 1 else ''}"]
        values, units = self._separate_units_and_values(self._collect_parameter_mappings())
        for name, coordinates in values.items():
            axis = np.asarray(coordinates)
            if axis.size > 1 and (not paired or not np.all(axis == axis[0])):
                lines.append(_axis_summary(name=name, axis=axis, unit=units.get(name)))
        return "\n".join(lines)

    def mueller_matrix(
        self, *, angles: Quantity | None = None, sampling: int | None = None, normalization: Normalization = "mie",
    ) -> MuellerMatrix:
        """Compute scattering-plane Mueller matrices for spherical particles.

        Parameters
        ----------
        angles
            Scalar or vector of scattering angles with angular units, from 0 to 180 degrees.
        sampling
            Uniform sample count including both endpoints. Defaults to 181 if angles are omitted.
        normalization
            One of "mie", "differential_cross_section", "phase_function" or "relative".

        Returns
        -------
        MuellerMatrix
            Cartesian source and particle axes followed by (n_angles, 4, 4).
            Singleton sweep axes and detector settings are omitted.
        """
        coordinates = {**self.source_set.get_mapping(), **self.scatterer_set.get_mapping()}
        return MuellerMatrix(setup=self, angles=angles, sampling=sampling, normalization=normalization, coordinates=coordinates)

    def get_sequential(self, measure: MeasureLike) -> np.ndarray:
        """
        Compute one value per paired source, scatterer, and optional detector row.

        Parameters
        ----------
        measure
            Name of the measure to compute.

        Returns
        -------
        numpy.ndarray
            One-dimensional array in configuration order.

        Raises
        ------
        ValueError
            If any component is Cartesian or the paired components have different row counts.

        Notes
        -----
        If multiple rows fail during computation, the exception from the lowest
        row index is raised after all workers finish.
        """
        name = validate_measures((measure,), self.available_measures, experiment=True)[0]
        return getattr(self, f"get_{name}_sequential")()

    # ------------------------------------------------------------------
    # Main public interface
    # ------------------------------------------------------------------

    @overload
    def run(self, measure: MeasureLike, /, *, drop_unique_level: bool = True, max_chunk_bytes: int = 64 * 1024 * 1024, progress: Callable[[int, int], None] | None = None, cancel: Callable[[], bool] | None = None) -> SimulationResult: ...

    @overload
    def run(self, first: MeasureLike, second: MeasureLike, /, *measures: MeasureLike, drop_unique_level: bool = True, max_chunk_bytes: int = 64 * 1024 * 1024, progress: Callable[[int, int], None] | None = None, cancel: Callable[[], bool] | None = None) -> SimulationResults: ...

    def run(self, *measures: MeasureLike, drop_unique_level: bool = True, max_chunk_bytes: int = 64 * 1024 * 1024, progress: Callable[[int, int], None] | None = None, cancel: Callable[[], bool] | None = None) -> SimulationResult | SimulationResults:
        """Compute named measures over the parameter grid.

        Singleton axes are removed by default; pass ``drop_unique_level=False``
        to retain every configured parameter axis. Large sweeps are evaluated
        in chunks of at most ``max_chunk_bytes`` of numeric output. The final
        result remains in memory; use :meth:`iter_chunks` to stream it instead.
        ``progress(completed, total)`` and ``cancel()`` run between chunks;
        cancellation raises :class:`concurrent.futures.CancelledError`.
        """
        names = validate_measures(measures, self.available_measures, experiment=True)
        labeled = self._build_labeled_array(names, drop_unique_level, max_chunk_bytes=max_chunk_bytes, progress=progress, cancel=cancel)
        if len(names) == 1:
            return SimulationResult.from_labeled_array(labeled)
        results = {}
        for index, name in enumerate(names):
            selected = labeled.isel({"measure": index})
            attrs = {
                **selected.attrs,
                "measures": (name,),
                "units": {name: selected.attrs["units"][name]},
            }
            data = LabeledArray(selected.as_numpy(), list(selected.dims), dict(selected.coords), attrs, name)
            results[name] = SimulationResult.from_labeled_array(data)
        return SimulationResults(results)

    def iter_chunks(
        self, *measures: MeasureLike, chunk_size: int = 65536,
        progress: Callable[[int, int], None] | None = None,
        cancel: Callable[[], bool] | None = None,
    ) -> Iterator[SweepChunk]:
        """Stream a Cartesian sweep in row-major order.

        Parameters
        ----------
        *measures : MeasureLike
            Measures to compute. Units are the same as in :meth:`run`.
        chunk_size : int
            Maximum number of grid configurations in a chunk.
        progress : callable, optional
            Called as ``progress(completed, total)`` after each chunk.
        cancel : callable, optional
            Called before each chunk; a true value raises ``CancelledError``.
            A calculation already in progress is allowed to finish.

        Yields
        ------
        SweepChunk
            Flat offsets, full grid shape, measure names and numeric values.
            Consumers can save or reduce each chunk without retaining the grid.
        """
        names = validate_measures(measures, self.available_measures, experiment=True)
        if isinstance(chunk_size, bool) or not isinstance(chunk_size, int) or chunk_size < 1:
            raise ValueError("chunk_size must be a positive integer.")
        self._prepare_sweep(sequential=False)
        total = self.total_iterations
        shape = tuple(self.array_shape)
        for start in range(0, total, chunk_size):
            if cancel is not None and cancel():
                raise CancelledError("Experiment cancelled between chunks.")
            stop = min(start + chunk_size, total)
            values = self._get_measures_chunk(names, start, stop)
            if progress is not None:
                progress(stop, total)
            yield SweepChunk(start, stop, shape, tuple(names), values)

    def average_size_distribution(
        self, distribution: ParticleSizeDistribution | JointParticleDistribution, *measures: MeasureLike,
        drop_unique_level: bool = True,
        efficiency_weighting: str = "area", g_weighting: str = "scattering",
    ) -> LabeledArray:
        """Average spherical particle sizes in the non-interacting approximation only.

        Parameters
        ----------
        distribution
            Number-based distribution with nodes matching the sphere diameter or
            coated-sphere core diameter axis, in the same order. A
            JointParticleDistribution also reduces its specified property axes.
        measures
            Cross sections (Csca, Cext, Cabs, Cback, Cforward, Cpr), corresponding
            efficiencies, g, or coupling. Amplitudes and ratios are unsupported.
        drop_unique_level
            Remove remaining parameter axes containing only one value.
        efficiency_weighting
            "area" (default) divides mean cross section by mean projected area;
            "number" returns the number-weighted mean single-particle efficiency.
        g_weighting
            "scattering" (default), "number", or "detector". The detector-weighted
            value uses individual coupled powers and is not bulk anisotropy.

        Notes
        -----
        This uses the non-interacting (independent-scattering) approximation:
        particles respond in isolation to the prescribed illumination. It
        excludes interparticle electromagnetic coupling, multiple scattering,
        positional correlations, and interference between different particles.
        For a better approximation when particle correlations matter, refer to
        PackLab's correlation-based dependent-scattering calculations:
        https://martinpdes.github.io/PackLab/docs/latest/scattering.html.
        PackLab is not a general solver for full electromagnetic multiple scattering.

        Cross sections and detector powers are number averages per particle,
        assuming the same illumination for each particle. Efficiencies are
        mean cross section divided by mean projected area; g is weighted by
        scattering cross section. These are not predictions of a dense or
        multiply scattering sample, nor sums of coherent particle fields.
        """
        from .distributions import average_size_distribution

        return average_size_distribution(
            self, distribution, measures, drop_unique_level,
            efficiency_weighting=efficiency_weighting, g_weighting=g_weighting,
        )

    def _build_labeled_array(self, measures: List[str], drop_unique_level: bool, *, max_chunk_bytes: int = 64 * 1024 * 1024, progress: Callable[[int, int], None] | None = None, cancel: Callable[[], bool] | None = None) -> LabeledArray:
        """Build a native labeled array while preserving the experiment grid."""
        self._prepare_sweep(sequential=False)
        mappings = self._collect_parameter_mappings()
        values, coordinate_units = self._separate_units_and_values(mappings)
        parameter_names = list(values)
        parameter_axes = [np.asarray(values[name]) for name in parameter_names]

        if len(parameter_axes) != len(self.array_shape):
            raise ValueError(
                f"Mismatch between number of parameter axes ({len(parameter_axes)}) "
                f"and setup shape dimensions ({len(self.array_shape)})."
            )

        for name, coordinate, size in zip(parameter_names, parameter_axes, self.array_shape):
            if coordinate.size != size:
                raise ValueError(
                    f"Parameter '{name}' has length {coordinate.size} "
                    f"but corresponding setup axis has size {size}."
                )

        if isinstance(max_chunk_bytes, bool) or not isinstance(max_chunk_bytes, int) or max_chunk_bytes < 8 * len(measures):
            raise ValueError("max_chunk_bytes must hold at least one value per measure.")
        chunk_size = max_chunk_bytes // (8 * len(measures))
        if self.total_iterations <= chunk_size and progress is None and cancel is None:
            data = self._get_measures(measures)
        else:
            data = np.empty((len(measures), self.total_iterations), dtype=float)
            for chunk in self.iter_chunks(*measures, chunk_size=chunk_size, progress=progress, cancel=cancel):
                data[:, chunk.start:chunk.stop] = chunk.values
            shape = tuple(self.array_shape)
            data = data.reshape((len(measures), *shape) if len(measures) > 1 else shape)

        dims = list(parameter_names)
        coords = {
            name: coordinate
            for name, coordinate in zip(parameter_names, parameter_axes)
        }
        attrs = {
            "units": {measure: self._determine_unit(measure) for measure in measures},
            "coordinate_units": coordinate_units,
            "measures": tuple(measures),
        }

        if isinstance(self.scatterer_set, (SphereSet, CoreShellSet)):
            positions = self.scatterer_set.position
            if positions is not None:
                attrs["positions"] = positions
                attrs["position_dimension"] = next(name for name in parameter_names if name in {
                    "scatterer:x", "scatterer:y", "scatterer:z", "scatterer:position",
                })

        if len(measures) > 1:
            dims.insert(0, "measure")
            coords["measure"] = np.asarray(measures, dtype=object)

        if drop_unique_level:
            axes_to_drop = [
                axis for axis, coordinate in enumerate(parameter_axes)
                if coordinate.size == 1
            ]
            for axis in reversed(axes_to_drop):
                data = np.take(data, 0, axis=axis + (1 if len(measures) > 1 else 0))
                dims.pop(axis + (1 if len(measures) > 1 else 0))
                coords.pop(parameter_names[axis])

        result_name = measures[0] if len(measures) == 1 else None
        return LabeledArray(data, dims, coords, attrs, result_name)

    # ------------------------------------------------------------------
    # Measure computation
    # ------------------------------------------------------------------

    def _collect_parameter_mappings(self) -> Dict[str, object]:
        """
        Collect parameter mappings from source, scatterer and detector.

        Returns
        -------
        dict
            A dictionary containing parameter names as keys and their corresponding values as lists.
        """

        mappings = {}

        mappings.update(self.source_set.get_mapping())
        mappings.update(self.scatterer_set.get_mapping())

        if self.detector_set is not None:
            mappings.update(self.detector_set.get_mapping())

        return mappings

    def _separate_units_and_values(self, mappings: Dict[str, object]) -> tuple[dict[str, Iterable], dict[str, Unit]]:
        """
        Extract numeric values and units from parameter mappings.

        This function normalizes parameter coordinates for the labeled result,
        including non-numeric simulation objects such as materials.

        Returns
        -------
        Tuple[Dict[str, object], Dict[str, pint.Unit]]
        """

        units: dict[str, Unit] = {}
        values: dict[str, Iterable] = {}

        for key, param_values in mappings.items():

            # ----------------------------------------------------------
            # Pint quantities
            # ----------------------------------------------------------
            if isinstance(param_values, Quantity):
                units[key] = cast(Unit, param_values.units)
                values[key] = np.atleast_1d(param_values.magnitude)
                continue

            # ----------------------------------------------------------
            # Standard iterable parameters
            # ----------------------------------------------------------
            if isinstance(param_values, (list, tuple, np.ndarray)):
                values[key] = list(param_values)
                continue

            # ----------------------------------------------------------
            # Scalar fallback
            # ----------------------------------------------------------
            values[key] = [param_values]

        return values, units

    def _determine_unit(self, measure: str) -> Unit:
        """Resolve physical units from the shared measure metadata."""
        try:
            kind = Measure(measure).unit_kind
        except ValueError:
            # Native multipole coefficients (a1, b1, ...) are dimensionless.
            kind = "dimensionless"
        if kind == "area" and isinstance(self.scatterer_set, InfiniteCylinderSet):
            return ureg.meter
        return {"area": ureg.meter ** 2, "power": ureg.watt, "dimensionless": ureg.dimensionless}[kind]
