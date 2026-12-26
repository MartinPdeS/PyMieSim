"""Regular electromagnetic multipoles defined by their angular spectrum."""

from math import lgamma
import numpy as np
from pint import Quantity
from PyMieSim.illumination import PlaneWaveSuperposition
from PyMieSim.units import ureg


def _transverse_harmonics(*, order: int, azimuthal_order: int, directions: np.ndarray, scalar: bool = False) -> tuple:
    """Evaluate the normalized electric and magnetic tangent harmonics."""
    cosine = directions[..., 2]
    sine = np.hypot(directions[..., 0], directions[..., 1])
    azimuth = np.arctan2(directions[..., 1], directions[..., 0])
    cos_phi, sin_phi = np.cos(azimuth), np.sin(azimuth)
    theta_hat = np.stack((cosine * cos_phi, cosine * sin_phi, -sine), axis=-1)
    phi_hat = np.stack((-sin_phi, cos_phi, np.zeros_like(sine)), axis=-1)
    m = azimuthal_order
    absolute_m = abs(m)
    associated = np.ones_like(cosine)
    for index in range(1, absolute_m + 1):
        associated *= -(2 * index - 1) * sine
    previous = np.zeros_like(cosine)
    if order > absolute_m:
        previous, associated = associated, cosine * (2 * absolute_m + 1) * associated
        for degree in range(absolute_m + 2, order + 1):
            previous, associated = associated, ((2 * degree - 1) * cosine * associated - (degree + absolute_m - 1) * previous) / (degree - absolute_m)
    normalization = np.exp(0.5 * (np.log((2 * order + 1) / (4 * np.pi)) + lgamma(order - absolute_m + 1) - lgamma(order + absolute_m + 1)))
    phase = np.exp(1j * absolute_m * azimuth)
    safe_sine = np.where(sine > 1e-12, sine, 1.0)
    harmonic_over_sine = normalization * associated * phase / safe_sine
    derivative = normalization * (order * cosine * associated - (order + absolute_m) * previous) * phase / safe_sine
    pole = sine <= 1e-12
    if absolute_m == 1:
        derivative_at_pole = np.where(cosine >= 0, order * (order + 1) / 2, (-1)**(order + 1) * order * (order + 1) / 2)
        harmonic_over_sine = np.where(pole, -normalization * derivative_at_pole * phase, harmonic_over_sine)
        derivative = np.where(pole, -normalization * cosine * derivative_at_pole * phase, derivative)
    if m < 0:
        harmonic_over_sine = (-1)**absolute_m * np.conj(harmonic_over_sine)
        derivative = (-1)**absolute_m * np.conj(derivative)
    tangent = (derivative[..., None] * theta_hat + (1j * m * harmonic_over_sine)[..., None] * phi_hat) / np.sqrt(order * (order + 1))
    if scalar:
        harmonic = normalization * associated * phase
        if m < 0:
            harmonic = (-1)**absolute_m * np.conj(harmonic)
        return tangent, np.cross(directions, tangent), harmonic
    return tangent, np.cross(directions, tangent)


class BeamShapeCoefficients:
    r"""Electric and magnetic regular multipole amplitudes for one wavelength.

    Parameters
    ----------
    wavelength : Quantity
        Vacuum wavelength, with length units.
    electric, magnetic : mapping of (int, int) to complex
        Dimensionless coefficients indexed by ``(n, m)``, where ``n >= 1``
        and ``-n <= m <= n``. Missing entries are zero. Coefficients multiply
        ``amplitude``; electric and magnetic label the parity of the electric
        field multipoles, not separate E and H fields.
    amplitude : Quantity
        Common peak electric-field scale in V/m.

    Notes
    -----
    Coefficients use the following explicitly normalized convention, which can
    differ by factors of :math:`i`, signs, or :math:`n(n+1)` from GLMT sources.
    Let :math:`Y_{nm}` be orthonormal complex spherical harmonics with the
    Condon--Shortley phase, and let :math:`T_{nm}=\nabla_\Omega Y_{nm}/
    \sqrt{n(n+1)}`. With propagation direction :math:`\hat{s}`, define
    :math:`P_{nm}=\hat{s}\times T_{nm}`. The regular incident E field is

    .. math::

       E(\mathbf r)=E_0\sum_{nm}\frac{1}{4\pi i^n}
       \int [g^E_{nm}T_{nm}(\hat{s})+g^M_{nm}P_{nm}(\hat{s})]
       e^{ik\hat{s}\cdot\mathbf r}\,d\Omega.

    The integral uses the entire sphere of propagating directions, and
    :math:`k=2\pi n_{host}/\lambda_0`. The physical field is
    :math:`\operatorname{Re}(E e^{-i\omega t})`. The H field follows from
    Maxwell's equations in a lossless, nonmagnetic host. These are regular
    multipoles about the origin; they are not outgoing/scattered coefficients.
    """

    def __init__(self, *, wavelength: Quantity, electric: dict[tuple[int, int], complex], magnetic: dict[tuple[int, int], complex], amplitude: Quantity) -> None:
        if not isinstance(wavelength, Quantity) or not isinstance(amplitude, Quantity):
            raise TypeError("wavelength and amplitude must have units.")
        wavelength_value = np.asarray(wavelength.m_as("meter"))
        amplitude_value = np.asarray(amplitude.m_as("volt/meter"))
        if wavelength_value.ndim != 0 or np.iscomplexobj(wavelength_value) or not np.isfinite(wavelength_value) or wavelength_value <= 0:
            raise ValueError("wavelength must be a positive finite real scalar.")
        if amplitude_value.ndim != 0 or np.iscomplexobj(amplitude_value) or not np.isfinite(amplitude_value) or amplitude_value <= 0:
            raise ValueError("amplitude must be a positive finite real scalar.")
        if not isinstance(electric, dict) or not isinstance(magnetic, dict):
            raise TypeError("electric and magnetic must be coefficient mappings.")
        for mapping in (electric, magnetic):
            for key, coefficient in mapping.items():
                if not isinstance(key, tuple) or len(key) != 2 or any(isinstance(v, bool) or not isinstance(v, int) for v in key):
                    raise ValueError("Each coefficient key must be an integer (n, m) pair.")
                n, m = key
                if n < 1 or n > 50 or abs(m) > n:
                    raise ValueError("Coefficient orders require 1 <= n <= 50 and |m| <= n.")
                if not np.isscalar(coefficient) or not np.isfinite(coefficient):
                    raise ValueError("Coefficients must be finite complex scalars.")
        self._gaussian_medium_index: float | None = None
        self.wavelength = wavelength.to("meter")
        self.amplitude = amplitude.to("volt/meter")
        self.electric = {key: complex(value) for key, value in electric.items()}
        self.magnetic = {key: complex(value) for key, value in magnetic.items()}
        self.max_order = max((key[0] for key in (*electric, *magnetic)), default=1)

    @classmethod
    def from_plane_wave_superposition(cls, *, source: PlaneWaveSuperposition, max_order: int, amplitude: Quantity = 1 * ureg.volt / ureg.meter) -> "BeamShapeCoefficients":
        """Project a finite plane-wave spectrum onto regular multipoles.

        Parameters
        ----------
        source : PlaneWaveSuperposition
            Coherent plane waves with complex E amplitudes in V/m at the origin.
        max_order : int
            Highest multipole order, between 1 and 50.
        amplitude : Quantity
            Positive electric-field scale used to make coefficients dimensionless.

        Returns
        -------
        BeamShapeCoefficients
            Truncated regular expansion. Increase ``max_order`` and compare the
            physical fields over the region of interest; a finite plane-wave
            angular delta requires infinitely many multipoles for exact recovery.
        """
        if not isinstance(source, PlaneWaveSuperposition):
            raise TypeError("source must be a PlaneWaveSuperposition.")
        if isinstance(max_order, bool) or not isinstance(max_order, int) or not 1 <= max_order <= 50:
            raise ValueError("max_order must be an integer between 1 and 50.")
        if not isinstance(amplitude, Quantity):
            raise TypeError("amplitude must have electric-field units.")
        scale = np.asarray(amplitude.m_as("volt/meter"))
        if scale.ndim != 0 or np.iscomplexobj(scale) or not np.isfinite(scale) or scale <= 0:
            raise ValueError("amplitude must be a positive finite real scalar.")
        electric, magnetic = {}, {}
        field = source.electric_fields.m_as("volt/meter")
        for n in range(1, max_order + 1):
            for m in range(-n, n + 1):
                tangent, transverse = _transverse_harmonics(order=n, azimuthal_order=m, directions=source.directions)
                factor = 4 * np.pi * 1j**n / float(scale)
                electric[(n, m)] = factor * np.sum(np.conj(tangent) * field)
                magnetic[(n, m)] = factor * np.sum(np.conj(transverse) * field)
        result = cls(wavelength=source.wavelength, electric=electric, magnetic=magnetic, amplitude=amplitude)
        if hasattr(source, "_gaussian_medium_index"):
            result._gaussian_medium_index = float(getattr(source, "_gaussian_medium_index"))
        return result

    def to_plane_wave_superposition(self, *, polar_samples: int | None = None, azimuth_samples: int | None = None) -> PlaneWaveSuperposition:
        """Discretize the angular integrals into coherent plane waves.

        Parameters
        ----------
        polar_samples, azimuth_samples : int, optional
            Gauss--Legendre polar and uniform azimuthal resolutions. Defaults
            are ``max(16, 2*n_max + 1)`` and ``max(32, 4*n_max + 2)``.
            Increase both and compare complex fields at relevant positions;
            high order and large distances require finer quadrature.

        Returns
        -------
        PlaneWaveSuperposition
            Finite propagating angular spectrum, usable with
            ``Simulation.fields`` for spheres and core-shell spheres.
        """
        nmax = self.max_order
        polar_samples = max(16, 2 * nmax + 1) if polar_samples is None else polar_samples
        azimuth_samples = max(32, 4 * nmax + 2) if azimuth_samples is None else azimuth_samples
        if isinstance(polar_samples, bool) or not isinstance(polar_samples, int) or polar_samples < nmax + 1:
            raise ValueError("polar_samples must be an integer at least n_max + 1.")
        if isinstance(azimuth_samples, bool) or not isinstance(azimuth_samples, int) or azimuth_samples < 2 * nmax + 1:
            raise ValueError("azimuth_samples must be an integer at least 2*n_max + 1.")
        cosine, weights = np.polynomial.legendre.leggauss(polar_samples)
        sine = np.sqrt(1 - cosine**2)
        phi = 2 * np.pi * np.arange(azimuth_samples) / azimuth_samples
        cos_phi, sin_phi = np.cos(phi)[None, :], np.sin(phi)[None, :]
        mu, sin_theta = cosine[:, None], sine[:, None]
        directions = np.stack(np.broadcast_arrays(sin_theta * cos_phi, sin_theta * sin_phi, mu), axis=-1)
        spectrum = np.zeros(directions.shape, dtype=complex)
        for n, m in self.electric.keys() | self.magnetic.keys():
            tangent, transverse = _transverse_harmonics(order=n, azimuthal_order=m, directions=directions)
            spectrum += (self.electric.get((n, m), 0) * tangent + self.magnetic.get((n, m), 0) * transverse) / (4 * np.pi * 1j**n)
        spectrum *= weights[:, None, None] * (2 * np.pi / azimuth_samples) * self.amplitude.m_as("volt/meter")
        result = PlaneWaveSuperposition(wavelength=self.wavelength, directions=directions.reshape(-1, 3), electric_fields=spectrum.reshape(-1, 3) * ureg.volt / ureg.meter)
        setattr(result, "_minimum_multipole_order", self.max_order)
        if self._gaussian_medium_index is not None:
            setattr(result, "_gaussian_medium_index", self._gaussian_medium_index)
        return result
