"""Python-facing API for single-scatterer simulations."""

from typing import Any, Callable, Sequence
from concurrent.futures import CancelledError
import numpy as np
from pint import Quantity
from plotly.graph_objects import Figure
from .scatterer import BaseScatterer, Sphere, CoreShell, ThreeLayerSphere, InfiniteCylinder
from .source import BaseSource, Gaussian, PlaneWave, GaussianPlaneWave
from .detector import BaseDetector, Photodiode as NativePhotodiode, CoherentMode as NativeCoherentMode
from ..measures import MeasureLike, validate_measures
from ..labeled_array import LabeledArray
from ..sweep import Sweep, _SweptConfiguration
from ..fields import ElectromagneticFields, FieldConvergence
from ..beam_shape import BeamShapeCoefficients
from ..illumination import PlaneWaveSuperposition
from ..cluster import SphereCluster
from ..spherical import MultilayerSphere, SphericalSolution
from .setup import Setup
from .multipoles import Multipoles, MultipoleSpectrum
from .representations import FarFields, Stokes, SPF, S1S2, NearFields, Footprint
from PyMieSim.units import ureg
from PyMieSim.single.representations.mueller import MuellerMatrix, Normalization



class Simulation:
    """Run a single-scatterer PyMieSim simulation.

    Parameters
    ----------
    scatterer, source, detector
        Configured simulation components. Parameters wrapped in ``Sweep`` form
        a Cartesian product by default.
    debug_mode : bool
        Enable native diagnostics for scalar configurations.
    max_order : int, optional
        Explicit truncation for the generalized spherical solver.
    paired : bool
        Pair sweep values row by row, broadcasting length-one sweeps. Paired
        results use a ``sample`` axis and retain inputs in
        ``result.attrs["paired_coordinates"]``.
    """

    def __init__(self, scatterer: BaseScatterer | SphereCluster | MultilayerSphere, source: BaseSource | PlaneWaveSuperposition | BeamShapeCoefficients, detector: BaseDetector | None = None, debug_mode: bool = False, *, paired: bool = False, max_order: int | None = None) -> None:
        if not isinstance(paired, bool):
            raise TypeError("paired must be a boolean.")
        self._paired = paired
        self._paired_coordinates: dict[str, Any] = {}
        self._paired_size = 0
        self._experiment = None
        self._field_source = source
        self._field_scatterer = scatterer
        self._sweep_axes = set()
        self._order = max_order
        self._solution: SphericalSolution | None = None
        if isinstance(source, (PlaneWaveSuperposition, BeamShapeCoefficients)) or isinstance(scatterer, (SphereCluster, MultilayerSphere)) or max_order is not None:
            if detector is not None or debug_mode or paired or not isinstance(scatterer, (Sphere, CoreShell, ThreeLayerSphere, MultilayerSphere, SphereCluster)) or isinstance(source, _SweptConfiguration):
                raise ValueError("Generalized spherical calculations require a scalar source and spherical geometry without a detector.")
            if max_order is None:
                self._order = getattr(scatterer, "_parameters", {}).get("max_order") or None
            self._setup = None
            return
        if paired or isinstance(scatterer, _SweptConfiguration) or isinstance(source, _SweptConfiguration) or isinstance(detector, _SweptConfiguration):
            from PyMieSim.experiment.setup import Experiment
            from PyMieSim.experiment.scatterer_set import SphereSet, CoreShellSet, InfiniteCylinderSet, ThreeLayerSphereSet
            from PyMieSim.experiment.source_set import PlaneWaveSet, GaussianSet, GaussianPlaneWaveSet
            from PyMieSim.experiment.detector_set import PhotodiodeSet, CoherentModeSet
            if debug_mode:
                raise ValueError("debug_mode is not yet supported for sweep simulations.")
            particle_types = {"sphere": SphereSet, "core_shell": CoreShellSet, "cylinder": InfiniteCylinderSet, "three_layer": ThreeLayerSphereSet}
            source_types = {"plane_wave": PlaneWaveSet, "gaussian": GaussianSet, "gaussian_plane_wave": GaussianPlaneWaveSet}
            if isinstance(scatterer, _SweptConfiguration):
                particle_kind, particle = scatterer.kind, dict(scatterer.parameters)
            elif hasattr(scatterer, "_parameters"):
                particle = dict(scatterer._parameters)
                particle_kind = next((name for native, name in ((Sphere, "sphere"), (CoreShell, "core_shell"), (InfiniteCylinder, "cylinder"), (ThreeLayerSphere, "three_layer")) if isinstance(scatterer, native)), "")
            elif isinstance(scatterer, Sphere):
                particle_kind = "sphere"
                particle = dict(diameter=scatterer.diameter, material=scatterer.material, medium=scatterer.medium, max_order=0, position=scatterer.position)
            else:
                raise ValueError("Construct the scatterer from the top-level PyMieSim API to use sweeps.")
            if isinstance(source, _SweptConfiguration):
                source_kind, beam = source.kind, dict(source.parameters)
            elif hasattr(source, "_parameters"):
                beam = dict(source._parameters)
                source_kind = next((name for native, name in ((PlaneWave, "plane_wave"), (Gaussian, "gaussian"), (GaussianPlaneWave, "gaussian_plane_wave")) if isinstance(source, native)), "")
            elif isinstance(source, PlaneWave):
                source_kind = "plane_wave"
                beam = dict(wavelength=source.wavelength, polarization=source.polarization, amplitude=source.amplitude)
            else:
                raise ValueError("Construct the source from the top-level PyMieSim API to use sweeps.")
            if particle_kind not in particle_types or source_kind not in source_types:
                raise ValueError("Unsupported source or scatterer for Sweep.")
            if particle.pop("max_order", 0) != 0:
                raise ValueError("A custom max_order is not yet supported for sweeps.")
            position = particle.pop("position", None)
            if isinstance(position, Sweep):
                raise ValueError("Use PositionSet to specify a path of Cartesian positions.")
            from PyMieSim.experiment.positions import PositionSet, _position_axis
            self._sweep_axes = {f"scatterer:{key}" for key, value in particle.items() if isinstance(value, Sweep)}
            self._sweep_axes.update(f"source:{key}" for key, value in beam.items() if isinstance(value, Sweep))
            if isinstance(position, PositionSet):
                self._sweep_axes.update(_position_axis(position.coordinates))
                if paired:
                    self._paired_coordinates["scatterer:position"] = position.coordinates
            if paired:
                self._paired_coordinates.update({f"scatterer:{key}": value.values for key, value in particle.items() if isinstance(value, Sweep)})
                self._paired_coordinates.update({f"source:{key}": value.values for key, value in beam.items() if isinstance(value, Sweep)})
            particle = {key: value.values if isinstance(value, Sweep) else value for key, value in particle.items()}
            beam = {key: value.values if isinstance(value, Sweep) else value for key, value in beam.items()}
            if position is not None:
                particle["position"] = position
            detector_set = None
            if detector is not None:
                if isinstance(detector, _SweptConfiguration):
                    detector_kind, detector_parameters = detector.kind, dict(detector.parameters)
                elif hasattr(detector, "_parameters"):
                    detector_parameters = dict(detector._parameters)
                    detector_kind = "photodiode" if isinstance(detector, NativePhotodiode) else "coherent_mode" if isinstance(detector, NativeCoherentMode) else ""
                    if not np.all(np.asarray(detector.angular_weights) == 1):
                        raise ValueError("Sweep simulations do not yet support custom detector angular weights.")
                else:
                    raise ValueError("Construct a Photodiode or CoherentMode from the top-level PyMieSim API to use detector sweeps.")
                detector_types = {"photodiode": PhotodiodeSet, "coherent_mode": CoherentModeSet}
                if any(isinstance(detector_parameters.get(key), Sweep) for key in ("mean_coupling", "optics")):
                    raise ValueError("Sweep is not supported for detector optics or mean_coupling.")
                if detector_kind not in detector_types:
                    raise ValueError("Unsupported detector for Sweep.")
                axis_names = {"numerical_aperture": "NA", "cache_numerical_aperture": "cache_NA"}
                self._sweep_axes.update(f"detector:{axis_names.get(key, key)}" for key, value in detector_parameters.items() if isinstance(value, Sweep))
                if paired:
                    self._paired_coordinates.update({f"detector:{axis_names.get(key, key)}": value.values for key, value in detector_parameters.items() if isinstance(value, Sweep)})
                detector_parameters = {key: value.values if isinstance(value, Sweep) else value for key, value in detector_parameters.items()}
                if detector_parameters["medium"] is None:
                    detector_parameters["medium"] = 1.0
                if not paired:
                    detector_set = detector_types[detector_kind](**detector_parameters)
            if paired:
                sizes = [len(value) for value in self._paired_coordinates.values()]
                self._paired_size = max(sizes, default=1)
                if any(size not in (1, self._paired_size) for size in sizes):
                    raise ValueError("Paired sweep lengths must be equal or one for broadcasting.")
                for name, values in self._paired_coordinates.items():
                    if len(values) == 1 and self._paired_size != 1:
                        if isinstance(values, Quantity):
                            self._paired_coordinates[name] = np.repeat(values.magnitude, self._paired_size, axis=0) * values.units
                        else:
                            self._paired_coordinates[name] = np.repeat(values, self._paired_size, axis=0)
                source_set = source_types[source_kind].build_sequential(target_size=self._paired_size, **beam)
                particle_set = particle_types[particle_kind].build_sequential(target_size=self._paired_size, **particle)
                if detector is not None:
                    detector_set = detector_types[detector_kind].build_sequential(target_size=self._paired_size, **detector_parameters)
            else:
                source_set = source_types[source_kind](**beam)
                particle_set = particle_types[particle_kind](**particle)
            self._experiment = Experiment(source_set=source_set, scatterer_set=particle_set, detector_set=detector_set)
            self._setup = None
        else:
            self._setup = Setup(scatterer=scatterer, source=source, detector=detector, debug_mode=debug_mode)

    @property
    def available_measures(self) -> tuple[str, ...]:
        """Measures supported by this simulation configuration."""

        if self._experiment is not None:
            return self._experiment.available_measures
        powers: tuple[str, ...] = ("Psca", "Pabs", "Pext")
        if self._setup is None:
            if isinstance(self._field_source, (PlaneWave, GaussianPlaneWave)):
                powers += ("Csca", "Cabs", "Cext")
                if not isinstance(self._field_scatterer, SphereCluster):
                    powers += ("Qsca", "Qabs", "Qext")
            return powers
        setup = self._single_setup()
        names = tuple(getattr(setup.scatterer, "property_names", ()))
        if isinstance(setup.source, Gaussian):
            names = tuple(name for name in names if name in {"size_parameter", "cross_section", "g_with_farfields"})
        if setup.detector is not None and "coupling" not in names:
            names += ("coupling",)
        if isinstance(self._field_scatterer, (Sphere, CoreShell, ThreeLayerSphere)):
            names += powers
        return names

    def _spherical_solution(self) -> SphericalSolution:
        """Reuse the local coefficients for the current scalar configuration."""
        if self._experiment is not None:
            raise ValueError("A single configuration is required.")
        if self._solution is None:
            self._solution = SphericalSolution(source=self._field_source, scatterer=self._field_scatterer, order=self._order)
        return self._solution

    def layer_absorption(self) -> Quantity:
        """Return absorbed power per concentric layer in watts, core first."""
        return self._spherical_solution().layer_absorption()

    def convergence(self, *measures: MeasureLike, tolerance: float = 1e-8, max_order: int | None = None) -> dict:
        """Refine the spherical order and return the diagnostic history for scalar measures."""
        result = self.run(*(measures or ("Psca",)), tolerance=tolerance, max_order=max_order)
        return result.attrs["diagnostics"]

    def run(
        self,
        *measures: MeasureLike,
        tolerance: float | None = None,
        max_order: int | None = None,
        max_chunk_bytes: int = 64 * 1024 * 1024,
        progress: Callable[[int, int], None] | None = None,
        cancel: Callable[[], bool] | None = None,
    ) -> LabeledArray:
        """Compute named measures as a unit-aware labeled array.

        Multiple measures occupy a named ``measure`` axis. Sweep parameters
        use Cartesian dimensions by default. With ``paired=True`` each sample
        pairs one value per sweep. Paired computations check cancellation and report
        progress between bounded output chunks. A single calculation has no sweep axes.

        Parameters
        ----------
        *measures : str or Measure
            Requested names from available_measures.
        tolerance : float, optional
            Require two successive changes below this fraction of the larger
            of the requested magnitude and extinction in the same units.
            Applies to scalar spherical scattering, extinction and absorption.
        max_order : int, optional
            Last order allowed during adaptive refinement.
        max_chunk_bytes : int
            Maximum output bytes per native sweep chunk, excluding the final array.
        progress, cancel : callable, optional
            Progress receives completed and maximum work. Cancellation is polled
            between chunks or refinement levels.

        Returns
        -------
        LabeledArray
            Check diagnostics["converged"] after an adaptive run. A failed
            refinement returns the final estimate and its diagnostic history.
        """
        names = validate_measures(measures, self.available_measures, experiment=self._experiment is not None)
        if max_order is not None and tolerance is None:
            raise ValueError("Specify tolerance for adaptive runs or set max_order on Simulation.")
        if tolerance is not None and self._experiment is not None:
            raise ValueError("Adaptive multipole refinement requires a scalar configuration.")
        if self._experiment is not None and self._paired:
            if isinstance(max_chunk_bytes, bool) or not isinstance(max_chunk_bytes, int) or max_chunk_bytes < 8 * len(names):
                raise ValueError("max_chunk_bytes must hold at least one value per measure.")
            chunk_size = max_chunk_bytes // (8 * len(names))
            values = np.empty((len(names), self._paired_size))
            for start in range(0, self._paired_size, chunk_size):
                if cancel is not None and cancel():
                    raise CancelledError("Paired simulation cancelled between chunks.")
                stop = min(start + chunk_size, self._paired_size)
                values[:, start:stop] = self._experiment._get_measures_chunk(names, start, stop)
                if progress is not None:
                    progress(stop, self._paired_size)
            coordinate_units = {name: values.units for name, values in self._paired_coordinates.items() if isinstance(values, Quantity)}
            if "scatterer:position" in coordinate_units:
                coordinate_units.update({f"scatterer:{axis}": coordinate_units["scatterer:position"] for axis in "xyz"})
            attrs = {
                "units": {name: self._experiment._determine_unit(name) for name in names},
                "coordinate_units": coordinate_units,
                "measures": tuple(names),
                "paired_coordinates": self._paired_coordinates,
            }
            if len(names) == 1:
                return LabeledArray(np.asarray(values[0]), ["sample"], {"sample": np.arange(self._paired_size)}, attrs, names[0])
            return LabeledArray(np.asarray(values), ["measure", "sample"], {"measure": np.array(names), "sample": np.arange(self._paired_size)}, attrs, None)
        if self._experiment is not None:
            result = self._experiment._build_labeled_array(names, drop_unique_level=False, max_chunk_bytes=max_chunk_bytes, progress=progress, cancel=cancel)
            singleton_axes: dict[str, int | slice] = {
                name: 0 for name in result.dims if name != "measure" and name not in self._sweep_axes and len(result.coords[name]) == 1
            }
            return result.isel(singleton_axes) if singleton_axes else result
        if cancel is not None and cancel():
            raise CancelledError("Simulation cancelled before evaluation.")
        diagnostics = None
        if tolerance is not None:
            if not isinstance(tolerance, (float, int, np.floating)) or isinstance(tolerance, bool) or not np.isfinite(tolerance) or not 0 < tolerance < 1:
                raise ValueError("tolerance must be between zero and one.")
            solution = self._spherical_solution()
            if any(name not in solution.measures for name in names):
                raise ValueError("Refinement supports spherical scattering, extinction and absorption powers, areas and efficiencies.")
            ceiling = 15 if len(solution.centers) > 1 else 50
            if len(solution.centers) > 1:
                ceiling = min(ceiling, int(np.sqrt(1 + 1024 / len(solution.centers)) - 1))
            limit = max_order if max_order is not None else ceiling
            minimum = max(1, getattr(self._field_source, "max_order", 1), getattr(self._field_source, "_minimum_multipole_order", 1))
            if not isinstance(limit, int) or not minimum + 2 <= limit <= ceiling:
                raise ValueError("max_order must allow at least three refinement levels within solver limits.")
            start = max(minimum, min(solution.order - (4 if len(solution.centers) > 1 else 12), limit - 2))
            history = []
            previous = None
            converged = False
            for order in range(start, limit + 1):
                if cancel is not None and cancel():
                    raise CancelledError("Cancelled between multipole orders.")
                current = solution if order == solution.order else SphericalSolution(source=self._field_source, scatterer=self._field_scatterer, order=order)
                quantities = [current.measures[name] for name in names]
                measure_values = np.array([q.magnitude for q in quantities])
                if previous is not None:
                    # Use extinction as a scale for vanishing absorption.
                    reference = np.array([abs(current.measures[name[0] + "ext"].magnitude) for name in names])
                    change = np.max(abs(measure_values - previous) / np.maximum(np.maximum(abs(measure_values), reference), np.finfo(float).tiny))
                    history.append((order, float(change)))
                    converged = len(history) >= 2 and max(history[-1][1], history[-2][1]) <= tolerance
                previous = measure_values
                if progress is not None:
                    progress(order - start + 1, limit - start + 1)
                if converged:
                    break
            diagnostics = dict(
                converged=converged,
                multipole_order=order,
                relative_change=history[-1][1],
                history=tuple(history),
                linear_residual=current.residual,
                energy_balance_residual=current.energy_balance(),
            )
        elif self._setup is None or any(name.startswith("P") for name in names):
            solution = self._spherical_solution()
            quantities = []
            for name in names:
                if self._setup is not None and not name.startswith("P"):
                    quantities.append(self._setup.get(name))
                elif name in solution.measures:
                    quantities.append(solution.measures[name])
                else:
                    raise ValueError("Cross sections require a nonzero incident irradiance.")
            diagnostics = dict(multipole_order=solution.order, linear_residual=solution.residual)
        else:
            quantities = [self._single_setup().get(name) for name in names]
        if progress is not None and tolerance is None:
            progress(1, 1)
        units = {name: quantity.units for name, quantity in zip(names, quantities)}
        attrs = {"units": units, "coordinate_units": {}, "measures": tuple(names)}
        if diagnostics is not None:
            attrs["diagnostics"] = diagnostics
        if len(names) == 1:
            return LabeledArray(np.asarray(quantities[0].magnitude), [], {}, attrs, names[0])
        return LabeledArray(np.asarray([quantity.magnitude for quantity in quantities]), ["measure"], {"measure": np.array(names)}, attrs, None)

    def _single_setup(self) -> Setup:
        """Return the scalar setup or explain the current sweep limitation."""
        if self._setup is None and self._experiment is None:
            raise ValueError("This representation is unavailable for generalized spherical solutions. Use fields, farfields, stokes or spf.")
        if self._setup is None:
            raise ValueError("This representation requires a single configuration; select scalar parameter values first.")
        return self._setup

    def multipoles(self, *, wavelengths: Quantity | None = None, max_order: int = 4) -> Multipoles | MultipoleSpectrum:
        """Decompose plane-wave scattering by spherical multipole order.

        Parameters
        ----------
        wavelengths : Quantity, optional
            Increasing vacuum wavelengths for a spectrum of a scalar particle.
        max_order : int
            Number of orders retained in a spectrum.

        Returns
        -------
        Multipoles or MultipoleSpectrum
            Complex coefficients and additive efficiency contributions for
            a homogeneous, core-shell or three-layer sphere. For angular
            intensities, sum complex amplitudes before squaring.

        Raises
        ------
        ValueError
            If illumination is focused or the scatterer is not spherical.
        """
        if wavelengths is not None:
            if not isinstance(self._field_source, (PlaneWave, GaussianPlaneWave)) or self._experiment is not None or isinstance(self._field_scatterer, SphereCluster):
                raise ValueError("Spectra require a scalar plane wave and a single spherical particle.")
            grid = np.asarray(wavelengths.m_as("m"))
            if grid.ndim != 1 or grid.size < 3 or np.iscomplexobj(grid) or not np.isfinite(grid).all() or grid[0] <= 0 or np.any(np.diff(grid) <= 0):
                raise ValueError("Provide at least three increasing positive wavelengths.")
            electric_modes, magnetic_modes = [], []
            for wavelength in wavelengths:
                wave = PlaneWave(wavelength=wavelength, polarization=self._field_source.polarization, amplitude=1 * ureg.V / ureg.m)
                solution = SphericalSolution(source=wave, scatterer=self._field_scatterer, order=max_order)
                modes = solution.multipoles()
                electric_modes.append(modes.electric)
                magnetic_modes.append(modes.magnetic)
            return MultipoleSpectrum(wavelengths=wavelengths.copy(), electric=np.asarray(electric_modes), magnetic=np.asarray(magnetic_modes))
        if self._setup is None and self._experiment is None:
            return self._spherical_solution().multipoles()
        setup = self._single_setup()
        if not isinstance(setup.source, (PlaneWave, GaussianPlaneWave)) or not isinstance(setup.scatterer, (Sphere, CoreShell, ThreeLayerSphere)):
            raise ValueError("Multipole efficiencies require a plane wave and a spherical particle.")
        electric = np.array(setup.scatterer.an, dtype=complex, copy=True)
        magnetic = np.array(setup.scatterer.bn, dtype=complex, copy=True)
        return Multipoles(
            orders=np.arange(1, electric.size + 1),
            electric=electric,
            magnetic=magnetic,
            size_parameter=float(setup.get("size_parameter").magnitude),
            geometric_cross_section=setup.get("cross_section"),
        )

    def farfields(self, *, sampling: int | None = None, phi: Quantity | None = None, theta: Quantity | None = None, distance: Quantity = 1.0 * ureg.meter) -> FarFields:
        """Compute far fields on a mesh or at paired angular directions.

        Parameters
        ----------
        sampling : int, optional
            Number of mesh samples along each angular dimension. Defaults to
            200 when no sampled angles are supplied.
        phi, theta : Quantity, optional
            Paired elevation and azimuth angles in angular units. Provide both;
            each is a scalar or one-dimensional array of equal length.
        distance : Quantity
            Observation distance. Complex electric fields are in V/m.

        Returns
        -------
        FarFields
            Components and squared field magnitude with Plotly visualization.
        """
        if sampling is not None and (phi is not None or theta is not None):
            raise ValueError("Provide sampling or paired angles, not both.")
        return FarFields(setup=self._setup or self._spherical_solution(), sampling=200 if sampling is None else sampling, distance=distance, phi=phi, theta=theta)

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
            Full shape (n_angles, 4, 4) with Stokes order I, Q, U, V.
        """
        if self._experiment is not None:
            return self._experiment.mueller_matrix(angles=angles, sampling=sampling, normalization=normalization)
        return MuellerMatrix(setup=self._single_setup(), angles=angles, sampling=sampling, normalization=normalization)

    def stokes(self, *, sampling: int | None = None, phi: Quantity | None = None, theta: Quantity | None = None, distance: Quantity = 1.0 * ureg.meter) -> Stokes:
        """Compute Stokes parameters on a mesh or at paired angular directions."""
        if sampling is not None and (phi is not None or theta is not None):
            raise ValueError("Provide sampling or paired angles, not both.")
        return Stokes(setup=self._setup or self._spherical_solution(), sampling=200 if sampling is None else sampling, distance=distance, phi=phi, theta=theta)

    def spf(self, *, sampling: int = 200) -> SPF:
        """Compute the scattering phase function on an angular mesh."""
        return SPF(setup=self._setup or self._spherical_solution(), sampling=sampling)

    def s1s2(self, *, sampling: int | None = None, angles: Quantity | None = None) -> S1S2:
        """Compute angular scattering amplitudes on a grid or at selected angles."""
        if sampling is not None and angles is not None:
            raise ValueError("Provide sampling or angles, not both.")
        return S1S2(setup=self._single_setup(), sampling=200 if sampling is None else sampling, angles=angles)

    def fields(self, *, positions: Quantity, kind: str = "total", polar_samples: int = 16, azimuth_samples: int = 32) -> ElectromagneticFields:
        """Compute coherent electric and magnetic near-field phasors.

        Parameters
        ----------
        positions : Quantity
            Cartesian observation coordinates, shape ``(..., 3)``. Coordinates
            and the particle position are relative to the source origin.
        kind : str
            ``total``, ``incident``, or ``scattered``. Scattered fields are
            available outside the particle only.
        polar_samples, azimuth_samples : int
            Angular quadrature resolution for a focused Gaussian or beam-shape
            coefficients. Increase both and compare complex results to assess
            convergence for each calculation.

        Returns
        -------
        ElectromagneticFields
            Complex peak E (V/m) and H (A/m), with an interactive Plotly plot.

        Notes
        -----
        Supports plane waves, focused Gaussians, beam-shape coefficients and
        finite plane-wave superpositions on spherical particles, concentric layers
        and finite sphere clusters in a lossless nonmagnetic host.
        Gaussian and beam-shape fields are quadrature approximations; no
        automatic convergence guarantee is provided. For displaced multipoles,
        test both angular resolution and particle max_order. Material interfaces
        require one-sided limits.
        """
        if self._experiment is not None:
            raise ValueError("Field calculations require a single particle configuration.")
        from PyMieSim.polarization import PolarizationState
        scatterer = self._field_scatterer
        source = self._field_source
        if self._setup is None or isinstance(scatterer, ThreeLayerSphere):
            if (polar_samples,azimuth_samples)==(32,64) or not isinstance(source,(Gaussian,BeamShapeCoefficients)):
                return self._spherical_solution().fields(positions=positions,kind=kind)
            solution = SphericalSolution(source=source,scatterer=scatterer,order=self._order,polar_samples=polar_samples,azimuth_samples=azimuth_samples)
            return solution.fields(positions=positions,kind=kind)
        if not isinstance(scatterer, (Sphere, CoreShell)):
            raise ValueError("Electromagnetic fields currently require a sphere or core-shell sphere.")
        if not isinstance(positions, Quantity):
            raise TypeError("positions must have length units.")
        coordinates = np.asarray(positions.m_as("meter"))
        if coordinates.ndim < 1 or coordinates.shape[-1] != 3 or np.iscomplexobj(coordinates) or not np.all(np.isfinite(coordinates)):
            raise ValueError("positions must be finite real coordinates with shape (..., 3).")
        if kind not in {"total", "incident", "scattered"}:
            raise ValueError("kind must be 'total', 'incident', or 'scattered'.")
        center = np.asarray(scatterer.position.m_as("meter"), dtype=float)
        outer_radius = (scatterer.diameter / 2 if isinstance(scatterer, Sphere) else scatterer.core_diameter / 2 + scatterer.shell_thickness).m_as("meter")
        boundaries: tuple[tuple[Any, Any], ...] = ((center, outer_radius),)
        if isinstance(scatterer, CoreShell):
            boundaries += ((center, scatterer.core_diameter.m_as("meter") / 2),)
        if kind == "scattered" and np.any(np.linalg.norm(coordinates - center, axis=-1) <= outer_radius * (1 + 1e-12)):
            raise ValueError("Scattered fields are defined only outside the particle; use total or incident inside.")
        medium_index = float(scatterer.medium.get_refractive_index(source.wavelength))
        incident_multipole_order = source.max_order if isinstance(source, BeamShapeCoefficients) else getattr(source, "_minimum_multipole_order", 0)
        if isinstance(source, BeamShapeCoefficients):
            source = source.to_plane_wave_superposition(polar_samples=polar_samples, azimuth_samples=azimuth_samples)
        elif isinstance(source, Gaussian):
            source = PlaneWaveSuperposition.from_gaussian(source=source, medium_index=medium_index, polar_samples=polar_samples, azimuth_samples=azimuth_samples)
        elif isinstance(source, (PlaneWave, GaussianPlaneWave)):
            amplitude = source.amplitude.m_as("volt/meter")
            if isinstance(source, GaussianPlaneWave):
                amplitude /= np.sqrt(medium_index)
            jones = np.asarray(source.polarization.jones_vector, dtype=complex)
            source = PlaneWaveSuperposition(wavelength=source.wavelength, directions=[[0, 0, 1]], electric_fields=np.array([[jones[0], jones[1], 0]]) * amplitude * ureg.volt / ureg.meter)
        if not isinstance(source, PlaneWaveSuperposition):
            raise ValueError("Unsupported source for electromagnetic fields.")
        if hasattr(source, "_gaussian_medium_index") and not np.isclose(medium_index, source._gaussian_medium_index, rtol=0, atol=1e-14):
            raise ValueError("The Gaussian spectrum's host index must match the particle's host.")
        if kind == "incident":
            incident = source.incident_fields(positions=positions, medium_index=medium_index)
            return ElectromagneticFields(positions, incident.electric, incident.magnetic, kind, boundaries)
        max_order = getattr(scatterer, "_parameters", {}).get("max_order", scatterer.max_order)
        if max_order and max_order < incident_multipole_order:
            raise ValueError("scatterer max_order must be at least the highest incident multipole order.")
        if isinstance(scatterer, Sphere):
            particle_parameters = dict(diameter=scatterer.diameter, material=scatterer.material, medium=scatterer.medium, max_order=max_order)
            particle_class = Sphere
        else:
            particle_parameters = dict(core_diameter=scatterer.core_diameter, shell_thickness=scatterer.shell_thickness, core_material=scatterer.core_material, shell_material=scatterer.shell_material, medium=scatterer.medium, max_order=max_order)
            particle_class = CoreShell
        setups = []
        for angle in (0, 90):
            wave = PlaneWave(wavelength=source.wavelength, polarization=PolarizationState(angle=angle * ureg.degree), amplitude=1 * ureg.volt / ureg.meter)
            particle = particle_class(**particle_parameters)
            setup = Setup(scatterer=particle, source=wave)
            required_order = max(max_order, incident_multipole_order)
            if required_order and (max_order or particle.max_order < required_order):
                particle.init(wave, max(required_order, particle.max_order) if not max_order else required_order)
            setups.append(setup)
        flat = coordinates.reshape(-1, 3)
        electric = np.zeros_like(flat, dtype=complex)
        magnetic = np.zeros_like(flat, dtype=complex)
        wavenumber = 2 * np.pi * medium_index / source.wavelength.m_as("meter")
        for direction, amplitude in zip(source.directions, source.electric_fields.m_as("volt/meter")):
            reference = np.array([1., 0., 0.]) if abs(direction[0]) < 0.9 else np.array([0., 1., 0.])
            first = reference - direction * np.dot(reference, direction)
            first /= np.linalg.norm(first)
            second = np.cross(direction, first)
            basis = np.column_stack((first, second, direction))
            local = (flat - center) @ basis
            weights = (amplitude @ basis[:, :2]) * np.exp(1j * wavenumber * np.dot(direction, center))
            for setup, weight in zip(setups, weights):
                if abs(weight) == 0:
                    continue
                args = (local[:, 0] * ureg.meter, local[:, 1] * ureg.meter, local[:, 2] * ureg.meter)
                electric_local, magnetic_local = setup.get_electromagnetic_nearfields(*args, kind)
                electric_local = electric_local.m_as("volt/meter")
                magnetic_local = magnetic_local.m_as("ampere/meter")
                electric += weight * (electric_local @ basis.T)
                magnetic += weight * (magnetic_local @ basis.T)
        return ElectromagneticFields(positions, electric.reshape(coordinates.shape) * ureg.volt / ureg.meter, magnetic.reshape(coordinates.shape) * ureg.ampere / ureg.meter, kind, boundaries)

    def field_convergence(self, *, positions: Quantity, resolutions: Sequence[tuple[int, int]] = ((4, 8), (8, 16), (16, 32)), kind: str = "total") -> FieldConvergence:
        """Compare structured fields at successive angular resolutions.

        Parameters
        ----------
        positions : Quantity
            Cartesian lengths with shape ``(..., 3)``.
        resolutions : sequence of pairs
            At least two ``(polar_samples, azimuth_samples)`` pairs. Each
            component must strictly increase and be an integer of at least two.
        kind : str
            ``total``, ``incident``, or ``scattered``; scattered points must
            lie outside the particle.

        Returns
        -------
        FieldConvergence
            Computed fields and successive relative complex E and H changes.
            These differences do not guarantee an absolute error bound.
        """
        if not isinstance(self._field_source, (Gaussian, BeamShapeCoefficients)):
            raise ValueError("Angular convergence requires a focused Gaussian or beam-shape coefficient source.")
        pairs = tuple(tuple(pair) for pair in resolutions)
        if len(pairs) < 2 or any(len(pair) != 2 or any(isinstance(n, bool) or not isinstance(n, int) or n < 2 for n in pair) for pair in pairs):
            raise ValueError("resolutions must contain at least two pairs of integers greater than one.")
        if any(any(current <= previous for current, previous in zip(later, earlier)) for earlier, later in zip(pairs, pairs[1:])):
            raise ValueError("Both angular sample counts must strictly increase.")
        fields = tuple(self.fields(positions=positions, kind=kind, polar_samples=polar, azimuth_samples=azimuth) for polar, azimuth in pairs)
        changes = []
        for name in ("electric", "magnetic"):
            values = [np.asarray(getattr(result, name).magnitude) for result in fields]
            ratios = []
            for previous, current in zip(values, values[1:]):
                delta = np.linalg.norm(current - previous)
                norm = np.linalg.norm(current)
                ratios.append(delta / norm if norm else (0.0 if delta == 0 else np.inf))
            changes.append(np.asarray(ratios))
        return FieldConvergence(resolutions=pairs, fields=fields, electric_relative_change=changes[0], magnetic_relative_change=changes[1])

    def nearfields(self) -> NearFields:
        """Create a near-field representation for the configured scatterer."""
        return NearFields(setup=self._single_setup())

    def footprint(self, *, sampling: int = 200, padding_factor: int = 20) -> Footprint:
        """Compute the detector-plane footprint for a configured detector."""
        return Footprint(setup=self._single_setup(), sampling=sampling, padding_factor=padding_factor)

    def plot_system(
        self,
        show_axes: bool = False,
        show_colorbar: bool = False,
        show_detector_cone: bool | None = None,
        show_unit_sphere: bool = True,
        figure_size: float = 7.0,
        *,
        show: bool = True,
    ) -> Figure:
        """Plot the configured system as a rotatable Plotly figure.

        Directional detectors show a finite interface perpendicular to their axis.
        Rays cross it in a straight line for matched indices and refract for
        different indices. Interface placement and component sizes are schematic.
        The system plot centers the particle in the beam even when its actual
        simulation position is displaced; use the configured position for analysis.

        Parameters
        ----------
        show_axes : bool
            Show Cartesian axes.
        show_colorbar : bool
            Show the collecting-field colorbar for coherent detectors. Defaults to False.
        show_detector_cone : bool or None
            Draw the collection cone. Shown by default for directional detectors.
        show_unit_sphere : bool
            Draw the semi-transparent angular reference surface.
        figure_size : float
            Width and height of the figure in hundreds of pixels.
        show : bool
            Display the returned figure.

        Returns
        -------
        Figure
            The displayed system figure.
        """

        if isinstance(self._field_scatterer,SphereCluster):
            return self._field_scatterer.plot(show=show)
        if self._setup is None and self._experiment is None:
            return self._spherical_solution().plot_system(show=show)
        return self._single_setup().plot_system(
            show_axes=show_axes,
            show_colorbar=show_colorbar,
            show_detector_cone=show_detector_cone,
            show_unit_sphere=show_unit_sphere,
            figure_size=figure_size,
            show=show,
        )

    def __repr__(self) -> str:
        if self._experiment is not None:
            return f"<Simulation sweep={self._experiment.preview()!r}>"
        return f"<Simulation setup={self._setup!r}>"


__all__ = ["Simulation"]
