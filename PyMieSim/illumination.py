"""Coherent electromagnetic plane-wave superpositions in a uniform medium."""

from dataclasses import dataclass
import numpy as np
from pint import Quantity
from PyMieSim.units import ureg
from PyMieSim.single.source import Gaussian


VACUUM_LIGHT_SPEED = 299792458.0
VACUUM_PERMEABILITY = 1.2566370614e-6


@dataclass(frozen=True)
class IncidentFields:
    """Complex peak electromagnetic phasors in Cartesian coordinates.

    Parameters
    ----------
    electric : Quantity
        Electric field in V/m, with shape ``(..., 3)``.
    magnetic : Quantity
        Magnetic field strength in A/m, with shape ``(..., 3)``.

    Notes
    -----
    The physical field is the real part of each phasor times
    ``exp(-i omega t)``. These are incident fields only.
    """

    electric: Quantity
    magnetic: Quantity


class PlaneWaveSuperposition:
    """A coherent sum of monochromatic plane waves in a lossless host.

    Parameters
    ----------
    wavelength : Quantity
        Positive vacuum wavelength.
    directions : array_like
        Real unit propagation vectors with shape ``(number of waves, 3)``.
    electric_fields : Quantity
        Complex Cartesian peak electric-field vectors in V/m at the origin,
        shape ``(number of waves, 3)``. Each vector must be transverse to its
        propagation direction. Relative complex phases determine interference.

    Notes
    -----
    Uses the time convention ``exp(-i omega t)`` and spatial phase
    ``exp(+i k dot r)``. The caller specifies absolute peak amplitudes;
    there is no implicit power normalization. The host is nonmagnetic and has
    a real, positive refractive index. It can evaluate the incident field directly or illuminate a sphere in
    ``Simulation.fields``.
    """

    def __init__(self, *, wavelength: Quantity, directions, electric_fields: Quantity):
        if not isinstance(wavelength, Quantity):
            raise TypeError("wavelength must have length units.")
        wavelength_value = np.asarray(wavelength.to(ureg.meter).magnitude)
        if wavelength_value.ndim != 0 or np.iscomplexobj(wavelength_value) or not np.isfinite(wavelength_value) or wavelength_value <= 0:
            raise ValueError("wavelength must be a positive finite real scalar.")
        directions = np.asarray(directions)
        if directions.ndim != 2 or directions.shape[1] != 3 or directions.shape[0] == 0 or np.iscomplexobj(directions):
            raise ValueError("directions must be a nonempty real array of shape (number of waves, 3).")
        directions = np.asarray(directions, dtype=float)
        if not np.all(np.isfinite(directions)) or not np.allclose(np.linalg.norm(directions, axis=1), 1, rtol=0, atol=1e-12):
            raise ValueError("directions must be finite unit vectors.")
        if not isinstance(electric_fields, Quantity):
            raise TypeError("electric_fields must have electric-field units.")
        amplitudes = np.asarray(electric_fields.to(ureg.volt / ureg.meter).magnitude, dtype=complex)
        if amplitudes.shape != directions.shape or not np.all(np.isfinite(amplitudes)):
            raise ValueError("electric_fields must be finite and match the directions shape.")
        norms = np.linalg.norm(amplitudes, axis=1)
        longitudinal = np.abs(np.sum(directions * amplitudes, axis=1))
        if np.any(longitudinal > 1e-12 * norms):
            raise ValueError("electric_fields must be transverse to their propagation directions.")
        self.wavelength = float(wavelength_value) * ureg.meter
        self.directions = directions.copy()
        self.electric_fields = amplitudes.copy() * ureg.volt / ureg.meter

    @classmethod
    def standing_wave(cls, *, wavelength: Quantity, amplitude: Quantity, phase: Quantity = 0 * ureg.rad):
        """Return two x-polarized counterpropagating waves along z.

        Parameters
        ----------
        wavelength : Quantity
            Vacuum wavelength.
        amplitude : Quantity
            Peak electric field per travelling wave in V/m.
        phase : Quantity
            Phase of the backward wave at the origin in radians.
        """
        vectors = np.array([[1.0, 0.0, 0.0], [np.exp(1j * phase.m_as("rad")), 0.0, 0.0]])
        return cls(wavelength=wavelength, directions=[[0, 0, 1], [0, 0, -1]], electric_fields=vectors * amplitude)

    @classmethod
    def bessel(cls, *, wavelength: Quantity, amplitude: Quantity, cone_angle: Quantity, charge: int = 0, samples: int = 64):
        """Discretize an azimuthally polarized cone with a helical phase.

        Parameters
        ----------
        wavelength : Quantity
            Vacuum wavelength.
        amplitude : Quantity
            Field scale in V/m, divided equally among directions.
        cone_angle : Quantity
            Forward cone half-angle strictly between zero and 90 degrees.
        charge : int
            Winding number in the azimuthal polarization basis.
        samples : int
            Uniform azimuthal samples. Refine for large observation radii.
        """
        angle = cone_angle.m_as("rad")
        if not 0 < angle < np.pi / 2 or not isinstance(charge, int) or not isinstance(samples, int) or samples < 2 * abs(charge) + 3:
            raise ValueError("Invalid forward cone, charge or azimuthal sample count.")
        phi = 2 * np.pi * np.arange(samples) / samples
        directions = np.column_stack((np.sin(angle) * np.cos(phi), np.sin(angle) * np.sin(phi), np.full(samples, np.cos(angle))))
        vectors=np.column_stack((-np.sin(phi),np.cos(phi),np.zeros(samples)))
        return cls(wavelength=wavelength,directions=directions,electric_fields=vectors*np.exp(1j*charge*phi[:,None])*amplitude/samples)

    @classmethod
    def from_gaussian(cls, *, source, medium_index: float = 1.0, polar_samples: int = 32, azimuth_samples: int = 64):
        """Discretize the existing focused Gaussian angular spectrum.

        Parameters
        ----------
        source : Gaussian
            Focused Gaussian source, centered at the origin and propagating
            along +z. Its optical power sets the peak-field normalization.
        medium_index : float
            Positive real refractive index of the nonmagnetic host. Use the
            same value when evaluating the returned superposition.
        polar_samples, azimuth_samples : int
            Angular quadrature resolutions. Increase both and compare fields
            at the positions of interest to assess numerical convergence.

        Returns
        -------
        PlaneWaveSuperposition
            A finite quadrature approximation to the source's forward,
            propagating angular spectrum.
        """
        if not isinstance(source, Gaussian):
            raise TypeError("source must be a focused Gaussian.")
        if isinstance(medium_index, (bool, complex)) or not np.isscalar(medium_index) or not np.isfinite(medium_index) or medium_index <= 0:
            raise ValueError("medium_index must be a positive finite real scalar.")
        if any(isinstance(value, bool) or not isinstance(value, int) or value < 2 for value in (polar_samples, azimuth_samples)):
            raise ValueError("polar_samples and azimuth_samples must be integers of at least two.")
        k = 2 * np.pi * medium_index / source.wavelength.m_as("meter")
        scale = (k * source.waist.m_as("meter"))**2 / 2
        upper = min(scale, 80.0)
        cone = 2 * np.arcsin(np.sqrt(upper / (2 * scale)))
        nodes, weights = np.polynomial.legendre.leggauss(polar_samples)
        alpha = (nodes + 1) * cone / 2
        polar_weights = weights * cone / 2 * scale * np.sin(alpha)
        spectrum = np.cos(alpha) * np.exp(-((k * source.waist.m_as("meter") * np.sin(alpha))**2) / 4)
        normalization = np.sqrt(2 * np.sum(polar_weights * spectrum**2))
        phi = 2 * np.pi * np.arange(azimuth_samples) / azimuth_samples
        ca, sa = np.cos(alpha)[:, None], np.sin(alpha)[:, None]
        cp, sp = np.cos(phi)[None, :], np.sin(phi)[None, :]
        directions = np.stack(np.broadcast_arrays(sa * cp, sa * sp, ca), axis=-1)
        jones = np.asarray(source.polarization.jones_vector, dtype=complex)
        radial = jones[0] * cp + jones[1] * sp
        tangential = -jones[0] * sp + jones[1] * cp
        transported = np.stack(np.broadcast_arrays(ca * radial * cp - tangential * sp, ca * radial * sp + tangential * cp, -sa * radial), axis=-1)
        weights = (polar_weights * spectrum / normalization)[:, None, None] / azimuth_samples
        fields = transported * weights * source.amplitude.m_as("volt/meter") / np.sqrt(medium_index)
        result = cls(wavelength=source.wavelength, directions=directions.reshape(-1, 3), electric_fields=fields.reshape(-1, 3) * ureg.volt / ureg.meter)
        result._gaussian_medium_index = float(medium_index)
        return result

    def incident_fields(self, *, positions: Quantity, medium_index: float = 1.0) -> IncidentFields:
        """Evaluate the incident electric and magnetic field phasors.

        Parameters
        ----------
        positions : Quantity
            Cartesian positions with length units and shape ``(..., 3)``.
        medium_index : float
            Real, positive, dimensionless host refractive index.

        Returns
        -------
        IncidentFields
            Complex peak fields in V/m and A/m at each position. The fields
            include coherent interference and do not include a particle.
        """
        if not isinstance(positions, Quantity):
            raise TypeError("positions must have length units.")
        coordinates = np.asarray(positions.to(ureg.meter).magnitude)
        if coordinates.ndim < 1 or coordinates.shape[-1] != 3 or np.iscomplexobj(coordinates) or not np.all(np.isfinite(coordinates)):
            raise ValueError("positions must be finite real coordinates with shape (..., 3).")
        index = np.asarray(medium_index)
        if index.ndim != 0 or np.iscomplexobj(index) or not np.isfinite(index) or index <= 0:
            raise ValueError("medium_index must be a positive finite real scalar.")
        if hasattr(self, "_gaussian_medium_index") and not np.isclose(float(index), self._gaussian_medium_index, rtol=0, atol=1e-14):
            raise ValueError("medium_index must match the Gaussian spectrum's host index.")
        amplitudes = self.electric_fields.magnitude
        wavenumber = 2 * np.pi * float(index) / self.wavelength.m_as("meter")
        flat = coordinates.reshape(-1, 3)
        electric = np.empty((len(flat), 3), dtype=complex)
        magnetic = np.empty_like(electric)
        magnetic_amplitudes = np.cross(self.directions, amplitudes) * (float(index) / (VACUUM_PERMEABILITY * VACUUM_LIGHT_SPEED))
        batch_size = max(1, 1_000_000 // len(self.directions))
        for start in range(0, len(flat), batch_size):
            stop = min(start + batch_size, len(flat))
            phase = np.exp(1j * wavenumber * (flat[start:stop] @ self.directions.T))
            electric[start:stop] = phase @ amplitudes
            magnetic[start:stop] = phase @ magnetic_amplitudes
        return IncidentFields(electric=electric.reshape(coordinates.shape) * ureg.volt / ureg.meter, magnetic=magnetic.reshape(coordinates.shape) * ureg.ampere / ureg.meter)
