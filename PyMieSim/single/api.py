"""Python-facing API for single-scatterer simulations."""

from typing import Callable, cast, overload
import numpy as np
from pint import Quantity
from plotly.graph_objects import Figure
from .scatterer import BaseScatterer, Sphere, CoreShell, ThreeLayerSphere
from .source import BaseSource, Gaussian, PlaneWave, GaussianPlaneWave
from .detector import BaseDetector
from ..mesh import FullMesh
from ..measures import MeasureLike, validate_measures
from ..results import SimulationResult, SimulationResults
from .setup import Setup
from .multipoles import Multipoles
from .representations import FarFields, Stokes, SPF, S1S2, NearFields, Footprint
from PyMieSim.units import ureg
from PyMieSim.single.representations.mueller import MuellerMatrix, Normalization



class Simulation:
    """Run a single-scatterer PyMieSim simulation.

    The underlying setup is kept private so the public API remains small.
    """

    def __init__(self, scatterer: BaseScatterer, source: BaseSource, detector: BaseDetector | None = None, debug_mode: bool = False) -> None:
        self._setup = Setup(
            scatterer=scatterer,
            source=source,
            detector=detector,
            debug_mode=debug_mode,
        )

    @property
    def available_measures(self) -> tuple[str, ...]:
        """Measures supported by this simulation configuration."""

        names = tuple(getattr(self._setup.scatterer, "property_names", ()))
        if isinstance(self._setup.source, Gaussian):
            names = tuple(name for name in names if name in {"size_parameter", "cross_section", "g_with_farfields"})
        if self._setup.detector is not None and "coupling" not in names:
            names += ("coupling",)
        return names

    @overload
    def run(self, measure: MeasureLike, /) -> SimulationResult: ...

    @overload
    def run(self, first: MeasureLike, second: MeasureLike, /, *measures: MeasureLike) -> SimulationResults: ...

    def run(self, *measures: MeasureLike) -> SimulationResult | SimulationResults:
        """Compute one or more named measures as unit-aware results."""
        names = validate_measures(measures, self.available_measures)
        results = {name: SimulationResult(name, self._setup.get(name)) for name in names}
        return next(iter(results.values())) if len(results) == 1 else SimulationResults(results)

    def multipoles(self) -> Multipoles:
        """Decompose plane-wave scattering by spherical multipole order.

        Returns
        -------
        Multipoles
            Complex coefficients and additive efficiency contributions for
            a homogeneous, core-shell or three-layer sphere. For angular
            intensities, sum complex amplitudes before squaring.

        Raises
        ------
        ValueError
            If illumination is focused or the scatterer is not spherical.
        """
        if not isinstance(self._setup.source, (PlaneWave, GaussianPlaneWave)) or not isinstance(
            self._setup.scatterer, (Sphere, CoreShell, ThreeLayerSphere)
        ):
            raise ValueError("Multipole efficiencies require a plane wave and a spherical particle.")
        electric = np.array(self._setup.scatterer.an, dtype=complex, copy=True)
        magnetic = np.array(self._setup.scatterer.bn, dtype=complex, copy=True)
        return Multipoles(
            orders=np.arange(1, electric.size + 1), electric=electric, magnetic=magnetic,
            size_parameter=float(self._setup.get("size_parameter").magnitude),
            geometric_cross_section=self._setup.get("cross_section"),
        )

    def farfields(self, *, sampling: int = 200, distance: Quantity = 1.0 * ureg.meter) -> FarFields:
        """Compute the angular far-field representation at the given distance."""
        return FarFields(setup=self._setup, sampling=sampling, distance=distance)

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
        return MuellerMatrix(setup=self._setup, angles=angles, sampling=sampling, normalization=normalization)

    def stokes(self, *, sampling: int = 200, distance: Quantity = 1.0 * ureg.meter) -> Stokes:
        """Compute Stokes parameters on a spherical angular mesh."""
        return Stokes(setup=self._setup, sampling=sampling, distance=distance)

    def spf(self, *, sampling: int = 200) -> SPF:
        """Compute the scattering phase function on an angular mesh."""
        return SPF(setup=self._setup, sampling=sampling)

    def s1s2(self, *, sampling: int = 200) -> S1S2:
        """Compute the angular scattering amplitude representation."""
        return S1S2(setup=self._setup, sampling=sampling)

    def nearfields(self) -> NearFields:
        """Create a near-field representation for the configured scatterer."""
        return NearFields(setup=self._setup)

    def footprint(self, *, sampling: int = 200, padding_factor: int = 20) -> Footprint:
        """Compute the detector-plane footprint for a configured detector."""
        return Footprint(setup=self._setup, sampling=sampling, padding_factor=padding_factor)

    @overload
    def get_farfields(self, sampling: int, distance: Quantity) -> tuple[Quantity, Quantity, FullMesh]: ...

    @overload
    def get_farfields(self, phi: Quantity, theta: Quantity, distance: Quantity) -> tuple[Quantity, Quantity]: ...

    def get_farfields(self, *args: object, **options: object) -> tuple[Quantity, Quantity] | tuple[Quantity, Quantity, FullMesh]:
        """Compute structured or angle-sampled far fields."""

        return cast(Callable[..., tuple[Quantity, Quantity] | tuple[Quantity, Quantity, FullMesh]], self._setup.get_farfields)(*args, **options)

    def get_s1s2(self, angles: Quantity) -> tuple[Quantity, Quantity]:
        """Compute the complex angular scattering amplitudes ``S1`` and ``S2``."""

        return self._setup.get_s1s2(angles=angles)

    @overload
    def get_stokes(self, sampling: int, distance: Quantity) -> tuple[Quantity, Quantity, Quantity, Quantity, FullMesh]: ...

    @overload
    def get_stokes(self, phi: Quantity, theta: Quantity, distance: Quantity) -> tuple[Quantity, Quantity, Quantity, Quantity]: ...

    def get_stokes(self, *args: object, **options: object) -> tuple[Quantity, Quantity, Quantity, Quantity] | tuple[Quantity, Quantity, Quantity, Quantity, FullMesh]:
        """Compute the Stokes parameters at selected angles and distance."""

        return cast(Callable[..., tuple[Quantity, Quantity, Quantity, Quantity] | tuple[Quantity, Quantity, Quantity, Quantity, FullMesh]], self._setup.get_stokes)(*args, **options)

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

        return self._setup.plot_system(
            show_axes=show_axes,
            show_colorbar=show_colorbar,
            show_detector_cone=show_detector_cone,
            show_unit_sphere=show_unit_sphere,
            figure_size=figure_size,
            show=show,
        )

    def __repr__(self) -> str:
        return f"<Simulation setup={self._setup!r}>"


__all__ = ["Simulation"]
