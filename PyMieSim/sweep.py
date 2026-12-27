"""Explicit Cartesian sweep axes and deferred spherical configurations."""

from dataclasses import dataclass
import numpy as np
from pint import Quantity
from PyMieSim.single.scatterer import Sphere as NativeSphere, CoreShell as NativeCoreShell, InfiniteCylinder as NativeInfiniteCylinder, ThreeLayerSphere as NativeThreeLayerSphere
from PyMieSim.single.source import PlaneWave as NativePlaneWave, Gaussian as NativeGaussian, GaussianPlaneWave as NativeGaussianPlaneWave
from PyMieSim.single.detector import Photodiode as NativePhotodiode, CoherentMode as NativeCoherentMode
from PyMieSim.experiment.positions import PositionSet


class Sweep:
    """A nonempty one-dimensional Cartesian parameter axis.

    Parameters
    ----------
    values : array_like or Quantity
        Values to evaluate independently, in their supplied order. Dimensional
        values retain their units. Separate sweep axes form a Cartesian product.
    """

    def __init__(self, values):
        data = np.asarray(values.magnitude if isinstance(values, Quantity) else values)
        if data.ndim != 1 or data.size == 0:
            hint = " Try values.squeeze()." if data.size and data.squeeze().ndim == 1 else ""
            raise ValueError(f"Sweep values must be nonempty and one-dimensional. Received shape {data.shape}.{hint}")
        self.values = values.copy() if hasattr(values, "copy") else list(values)

    def __repr__(self) -> str:
        """Summarize the endpoints without printing the entire sweep."""
        values = self.values
        data = np.asarray(values.magnitude if isinstance(values, Quantity) else values)
        if data.dtype.kind in "iuf" and data.size:
            units = f" {values.units:~}" if isinstance(values, Quantity) else ""
            endpoints = f"{data[0]:g} … {data[-1]:g}" if data.size > 1 else f"{data[0]:g}"
            return f"Sweep({endpoints}{units}, {data.size} sample{'s' if data.size != 1 else ''})"
        return f"Sweep({data.size} samples, dtype={data.dtype})"


def _validate_lengths(**lengths) -> None:
    """Suggest explicit sweep axes for array-valued lengths."""
    for name, value in lengths.items():
        if isinstance(value, Quantity) and value.ndim:
            hint = f" For multiple values, use Sweep({name})." if value.ndim == 1 and value.size else " Provide a scalar or a nonempty 1D Sweep."
            raise ValueError(f"Expected a scalar {name}, received shape {value.shape}.{hint}")


@dataclass(frozen=True)
class _SweptConfiguration:
    """Parameters of a configuration that cannot be a scalar native object."""

    kind: str
    parameters: dict

    def __getattr__(self, name: str):
        parameters = object.__getattribute__(self, "parameters")
        if name in parameters:
            return parameters[name]
        raise AttributeError(name)

    def __repr__(self) -> str:
        names = {"sphere": "Sphere", "core_shell": "CoreShell", "three_layer": "ThreeLayerSphere", "cylinder": "InfiniteCylinder", "plane_wave": "PlaneWave", "gaussian": "Gaussian", "gaussian_plane_wave": "GaussianPlaneWave", "photodiode": "Photodiode", "coherent_mode": "CoherentMode"}
        arguments = []
        for name, value in self.parameters.items():
            if value is None:
                continue
            display = "auto" if name == "max_order" and value == 0 else repr(value)
            arguments.append(f"{name}={display}")
        return f"{names.get(self.kind, self.kind)}(" + ", ".join(arguments) + ")"


class Sphere(NativeSphere):
    """Homogeneous spherical scatterer with optional sweep axes.

    Parameters
    ----------
    diameter : Quantity or Sweep
        Sphere diameter, with length units.
    material : complex, material model or Sweep
        Particle refractive index or dispersive material.
    medium : float, medium model or Sweep
        Real host refractive index or dispersive host.
    max_order : int
        Multipole truncation; zero chooses automatically. Custom orders are
        currently available only for scalar configurations.
    position : Quantity, optional
        Sphere center, shape ``(3,)``, or a PositionSet for a scan. Displacement
        requires focused Gaussian illumination or a plane-wave superposition for
        field calculations.
    """

    def __new__(cls, diameter, material, medium, max_order=0, *, position=None):
        _validate_lengths(diameter=diameter)
        parameters = dict(diameter=diameter, material=material, medium=medium, max_order=max_order, position=position)
        if isinstance(position, PositionSet) or any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="sphere", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, diameter, material, medium, max_order=0, *, position=None):
        super().__init__(diameter=diameter, material=material, medium=medium, max_order=max_order, position=position)
        self._parameters = dict(diameter=diameter, material=material, medium=medium, max_order=max_order, position=position)


class PlaneWave(NativePlaneWave):
    """Monochromatic plane wave with optional Cartesian sweep axes.

    Parameters
    ----------
    wavelength : Quantity or Sweep
        Vacuum wavelength, with length units.
    polarization : Quantity, PolarizationState or Sweep
        Transverse polarization in the source basis.
    amplitude : Quantity or Sweep
        Peak electric-field magnitude, in V/m.
    """

    def __new__(cls, wavelength, polarization, amplitude):
        _validate_lengths(wavelength=wavelength)
        parameters = dict(wavelength=wavelength, polarization=polarization, amplitude=amplitude)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="plane_wave", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, wavelength, polarization, amplitude):
        super().__init__(wavelength=wavelength, polarization=polarization, amplitude=amplitude)
        self._parameters = dict(wavelength=wavelength, polarization=polarization, amplitude=amplitude)


class Gaussian(NativeGaussian):
    """Focused Gaussian source with optional Cartesian sweep axes.

    Parameters
    ----------
    wavelength : Quantity or Sweep
        Vacuum wavelength, with length units.
    polarization : Quantity, PolarizationState or Sweep
        Polarization at the beam waist.
    waist : Quantity or Sweep
        Gaussian waist parameter, with length units.
    optical_power : Quantity or Sweep
        Incident optical power, in watts.
    """

    def __new__(cls, wavelength, polarization, waist, optical_power):
        _validate_lengths(wavelength=wavelength, waist=waist)
        parameters = dict(wavelength=wavelength, polarization=polarization, waist=waist, optical_power=optical_power)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="gaussian", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, wavelength, polarization, waist, optical_power):
        super().__init__(wavelength=wavelength, polarization=polarization, waist=waist, optical_power=optical_power)
        self._parameters = dict(wavelength=wavelength, polarization=polarization, waist=waist, optical_power=optical_power)


class GaussianPlaneWave(NativeGaussianPlaneWave):
    """Gaussian-irradiance plane-wave source with optional sweep axes.

    Parameters
    ----------
    wavelength : Quantity or Sweep
        Vacuum wavelength, with length units.
    polarization : Quantity, PolarizationState or Sweep
        Transverse polarization.
    numerical_aperture : float or Sweep
        Numerical aperture used to define the Gaussian peak irradiance.
    optical_power : Quantity or Sweep
        Incident optical power, in watts.
    """

    def __new__(cls, wavelength, polarization, numerical_aperture, optical_power):
        _validate_lengths(wavelength=wavelength)
        parameters = dict(wavelength=wavelength, polarization=polarization, numerical_aperture=numerical_aperture, optical_power=optical_power)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="gaussian_plane_wave", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, wavelength, polarization, numerical_aperture, optical_power):
        super().__init__(wavelength=wavelength, polarization=polarization, numerical_aperture=numerical_aperture, optical_power=optical_power)
        self._parameters = dict(wavelength=wavelength, polarization=polarization, numerical_aperture=numerical_aperture, optical_power=optical_power)


class CoreShell(NativeCoreShell):
    """Concentric core-shell sphere with optional Cartesian sweep axes.

    Parameters
    ----------
    core_diameter, shell_thickness : Quantity or Sweep
        Core diameter and radial shell thickness, with length units.
    core_material, shell_material : complex, material model or Sweep
        Core and shell refractive indices or material models.
    medium : float, medium model or Sweep
        Host refractive index or medium model.
    max_order : int
        Multipole truncation; zero chooses automatically.
    position : Quantity, optional
        Cartesian center with shape ``(3,)``, or a PositionSet for a scan.
        Requires focused Gaussian illumination or a plane-wave superposition
        for field calculations.
    """

    def __new__(cls, core_diameter, shell_thickness, core_material, shell_material, medium, max_order=0, *, position=None):
        _validate_lengths(core_diameter=core_diameter, shell_thickness=shell_thickness)
        parameters = dict(core_diameter=core_diameter, shell_thickness=shell_thickness, core_material=core_material, shell_material=shell_material, medium=medium, max_order=max_order, position=position)
        if isinstance(position, PositionSet) or any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="core_shell", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, core_diameter, shell_thickness, core_material, shell_material, medium, max_order=0, *, position=None):
        super().__init__(core_diameter=core_diameter, shell_thickness=shell_thickness, core_material=core_material, shell_material=shell_material, medium=medium, max_order=max_order, position=position)
        self._parameters = dict(core_diameter=core_diameter, shell_thickness=shell_thickness, core_material=core_material, shell_material=shell_material, medium=medium, max_order=max_order, position=position)


class InfiniteCylinder(NativeInfiniteCylinder):
    """Infinite cylinder with optional Cartesian sweep axes.

    Parameters
    ----------
    diameter : Quantity or Sweep
        Cylinder diameter, with length units.
    material : complex, material model or Sweep
        Cylinder refractive index or material model.
    medium : float, medium model or Sweep
        Host refractive index or medium model.
    max_order : int
        Multipole truncation; zero chooses automatically.
    """

    def __new__(cls, diameter, material, medium, max_order=0):
        _validate_lengths(diameter=diameter)
        parameters = dict(diameter=diameter, material=material, medium=medium, max_order=max_order)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="cylinder", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, diameter, material, medium, max_order=0):
        super().__init__(diameter=diameter, material=material, medium=medium, max_order=max_order)
        self._parameters = dict(diameter=diameter, material=material, medium=medium, max_order=max_order)


class ThreeLayerSphere(NativeThreeLayerSphere):
    """Three-layer concentric sphere with optional Cartesian sweep axes.

    Parameters
    ----------
    core_diameter, inner_shell_thickness, outer_shell_thickness : Quantity or Sweep
        Core diameter and radial shell thicknesses, with length units.
    core_material, inner_shell_material, outer_shell_material : complex, material model or Sweep
        Indices or material models of each concentric layer.
    medium : float, medium model or Sweep
        Host refractive index or medium model.
    max_order : int
        Multipole truncation; zero chooses automatically.
    """

    def __new__(cls, core_diameter, inner_shell_thickness, outer_shell_thickness, core_material, inner_shell_material, outer_shell_material, medium, max_order=0):
        _validate_lengths(core_diameter=core_diameter, inner_shell_thickness=inner_shell_thickness, outer_shell_thickness=outer_shell_thickness)
        parameters = dict(core_diameter=core_diameter, inner_shell_thickness=inner_shell_thickness, outer_shell_thickness=outer_shell_thickness, core_material=core_material, inner_shell_material=inner_shell_material, outer_shell_material=outer_shell_material, medium=medium, max_order=max_order)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="three_layer", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, core_diameter, inner_shell_thickness, outer_shell_thickness, core_material, inner_shell_material, outer_shell_material, medium, max_order=0):
        super().__init__(core_diameter=core_diameter, inner_shell_thickness=inner_shell_thickness, outer_shell_thickness=outer_shell_thickness, core_material=core_material, inner_shell_material=inner_shell_material, outer_shell_material=outer_shell_material, medium=medium, max_order=max_order)
        self._parameters = dict(core_diameter=core_diameter, inner_shell_thickness=inner_shell_thickness, outer_shell_thickness=outer_shell_thickness, core_material=core_material, inner_shell_material=inner_shell_material, outer_shell_material=outer_shell_material, medium=medium, max_order=max_order)


class Photodiode(NativePhotodiode):
    """Photodiode detector with optional Cartesian sweep axes.

    Parameters
    ----------
    numerical_aperture : float or Sweep
        Collection numerical aperture.
    phi_offset, gamma_offset : Quantity or Sweep
        Detector orientation angles.
    medium : float or medium model, optional
        Surrounding medium, defaulting to index one.
    polarization_filter : Quantity or PolarizationState, optional
        Transmitted polarization; absent by default.
    cache_numerical_aperture : float or Sweep
        Central obscuration numerical aperture.
    sampling : int or Sweep
        Angular sample count per detector.
    optics : sequence, optional
        Uniform polarization elements applied in order.
    """

    def __new__(cls, numerical_aperture, phi_offset, gamma_offset, medium=None, polarization_filter=None, cache_numerical_aperture=0., sampling=200, optics=None):
        parameters = dict(numerical_aperture=numerical_aperture, phi_offset=phi_offset, gamma_offset=gamma_offset, medium=medium, polarization_filter=polarization_filter, cache_numerical_aperture=cache_numerical_aperture, sampling=sampling, optics=optics)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="photodiode", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, numerical_aperture, phi_offset, gamma_offset, medium=None, polarization_filter=None, cache_numerical_aperture=0., sampling=200, optics=None):
        parameters = dict(numerical_aperture=numerical_aperture, phi_offset=phi_offset, gamma_offset=gamma_offset, medium=medium, polarization_filter=polarization_filter, cache_numerical_aperture=cache_numerical_aperture, sampling=sampling, optics=optics)
        super().__init__(**parameters)
        self._parameters = parameters


class CoherentMode(NativeCoherentMode):
    """Coherent-mode detector with optional Cartesian sweep axes.

    Parameters
    ----------
    mode_number : str or Sweep
        Optical mode identifier, such as ``LP01``.
    numerical_aperture : float or Sweep
        Collection numerical aperture.
    phi_offset, gamma_offset, rotation : Quantity or Sweep
        Detector orientation and mode-rotation angles.
    medium : float or medium model, optional
        Surrounding medium, defaulting to index one.
    cache_numerical_aperture : float or Sweep
        Central obscuration numerical aperture.
    polarization_filter : Quantity or PolarizationState, optional
        Transmitted polarization; absent by default.
    mean_coupling : bool
        Compute mean rather than coherent summed coupling.
    sampling : int or Sweep
        Angular sample count per detector.
    """

    def __new__(cls, mode_number, numerical_aperture, phi_offset, gamma_offset, rotation, medium=None, cache_numerical_aperture=0., polarization_filter=None, mean_coupling=False, sampling=200):
        parameters = dict(mode_number=mode_number, numerical_aperture=numerical_aperture, phi_offset=phi_offset, gamma_offset=gamma_offset, rotation=rotation, medium=medium, cache_numerical_aperture=cache_numerical_aperture, polarization_filter=polarization_filter, mean_coupling=mean_coupling, sampling=sampling)
        if any(isinstance(value, Sweep) for value in parameters.values()):
            return _SweptConfiguration(kind="coherent_mode", parameters=parameters)
        return super().__new__(cls)

    def __init__(self, mode_number, numerical_aperture, phi_offset, gamma_offset, rotation, medium=None, cache_numerical_aperture=0., polarization_filter=None, mean_coupling=False, sampling=200):
        parameters = dict(mode_number=mode_number, numerical_aperture=numerical_aperture, phi_offset=phi_offset, gamma_offset=gamma_offset, rotation=rotation, medium=medium, cache_numerical_aperture=cache_numerical_aperture, polarization_filter=polarization_filter, mean_coupling=mean_coupling, sampling=sampling)
        native_parameters = dict(parameters)
        if polarization_filter is None:
            native_parameters.pop("polarization_filter")
        super().__init__(**native_parameters)
        self._parameters = parameters
