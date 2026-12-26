"""Validate regular electric and magnetic beam multipoles."""

if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from scipy.special import sph_harm_y
from PyMieSim import BeamShapeCoefficients, PlaneWaveSuperposition, Simulation, Sphere, ureg


def test_first_multipoles_have_analytic_fields_at_origin():
    """The signed dipole E and H fields agree with analytic angular integrals."""
    norm = (2 / 3) * np.sqrt(3 / (8 * np.pi))
    for electric, magnetic in (({(1, 0): 1}, {}), ({}, {(1, 0): 1})):
        coefficients = BeamShapeCoefficients(wavelength=620 * ureg.nm, electric=electric, magnetic=magnetic, amplitude=1 * ureg.V / ureg.m)
        beam = coefficients.to_plane_wave_superposition(polar_samples=8, azimuth_samples=16)
        fields = beam.incident_fields(positions=[0, 0, 0] * ureg.nm, medium_index=1.33)
        impedance_inverse = 1.33 / (1.2566370614e-6 * 299792458)
        expected_e = np.array([0, 0, -1j * norm]) if electric else np.zeros(3)
        expected_h = np.zeros(3) if electric else np.array([0, 0, 1j * norm * impedance_inverse])
        np.testing.assert_allclose(fields.electric.m_as('V/m'), expected_e, atol=1e-14)
        np.testing.assert_allclose(fields.magnetic.m_as('A/m'), expected_h, atol=1e-16)


def test_general_coefficients_match_independent_spherical_harmonic_quadrature():
    """SciPy harmonics and an independent quadrature reproduce complex E and H."""
    electric = {(1, 1): .3 + .2j, (3, -2): .4 - .1j}
    magnetic = {(2, -1): -.2j, (3, 0): .5}
    wavelength, index = 620 * ureg.nm, 1.33
    coefficients = BeamShapeCoefficients(wavelength=wavelength, electric=electric, magnetic=magnetic, amplitude=2 * ureg.V / ureg.m)
    beam = coefficients.to_plane_wave_superposition(polar_samples=22, azimuth_samples=45)
    position = np.array([45., -37., 60.]) * ureg.nm
    actual = beam.incident_fields(positions=position, medium_index=index)
    mu, weights = np.polynomial.legendre.leggauss(40)
    phi = 2 * np.pi * np.arange(81) / 81
    theta = np.arccos(mu)[:, None]
    azimuth = phi[None, :]
    sine, cosine = np.sin(theta), np.cos(theta)
    direction = np.stack(np.broadcast_arrays(sine * np.cos(azimuth), sine * np.sin(azimuth), cosine), axis=-1)
    theta_hat = np.stack(np.broadcast_arrays(cosine * np.cos(azimuth), cosine * np.sin(azimuth), -sine), axis=-1)
    phi_hat = np.stack(np.broadcast_arrays(-np.sin(azimuth), np.cos(azimuth), np.zeros_like(theta)), axis=-1)
    spectrum = np.zeros(direction.shape, dtype=complex)
    for n, m in electric.keys() | magnetic.keys():
        harmonic, derivative = sph_harm_y(n, m, theta, azimuth, diff_n=1)
        tangent = (derivative[..., 0, None] * theta_hat + (derivative[..., 1] / sine)[..., None] * phi_hat) / np.sqrt(n * (n + 1))
        spectrum += (electric.get((n, m), 0) * tangent + magnetic.get((n, m), 0) * np.cross(direction, tangent)) / (4 * np.pi * 1j**n)
    phase = np.exp(1j * (2 * np.pi * index / wavelength.m_as('meter')) * (direction @ position.m_as('meter')))
    weighted = spectrum * phase[..., None] * weights[:, None, None] * (2 * np.pi / len(phi)) * 2
    expected_e = np.sum(weighted, axis=(0, 1))
    expected_h = np.sum(np.cross(direction, weighted), axis=(0, 1)) * index / (1.2566370614e-6 * 299792458)
    np.testing.assert_allclose(actual.electric.m_as('V/m'), expected_e, rtol=2e-11, atol=1e-13)
    np.testing.assert_allclose(actual.magnetic.m_as('A/m'), expected_h, rtol=2e-11, atol=1e-15)


def test_multipole_plane_wave_limit_through_particle_scattering():
    """A plane wave's finite multipole expansion converges through a displaced sphere."""
    theta, azimuth = 0.6, 0.4
    direction = np.array([np.sin(theta) * np.cos(azimuth), np.sin(theta) * np.sin(azimuth), np.cos(theta)])
    theta_hat = np.array([np.cos(theta) * np.cos(azimuth), np.cos(theta) * np.sin(azimuth), -np.sin(theta)])
    phi_hat = np.array([-np.sin(azimuth), np.cos(azimuth), 0])
    amplitude = .6 * theta_hat + .8j * phi_hat
    direct_beam = PlaneWaveSuperposition(wavelength=620 * ureg.nm, directions=[direction], electric_fields=[amplitude] * ureg.V / ureg.m)
    particle = Sphere(diameter=250 * ureg.nm, material=1.5 + .01j, medium=1.33, position=[40, -20, 35] * ureg.nm)
    points = np.array([[60, -10, 40], [130, 30, 50]]) * ureg.nm
    expected = Simulation(scatterer=particle, source=direct_beam).fields(positions=points)
    errors = []
    for max_order in (2, 4, 6):
        electric, magnetic = {}, {}
        for n in range(1, max_order + 1):
            for m in range(-n, n + 1):
                harmonic, derivative = sph_harm_y(n, m, theta, azimuth, diff_n=1)
                tangent = (derivative[0] * theta_hat + derivative[1] / np.sin(theta) * phi_hat) / np.sqrt(n * (n + 1))
                transverse = np.cross(direction, tangent)
                electric[(n, m)] = 4 * np.pi * 1j**n * np.vdot(tangent, amplitude)
                magnetic[(n, m)] = 4 * np.pi * 1j**n * np.vdot(transverse, amplitude)
        coefficients = BeamShapeCoefficients(wavelength=620 * ureg.nm, electric=electric, magnetic=magnetic, amplitude=1 * ureg.V / ureg.m)
        beam = coefficients.to_plane_wave_superposition(polar_samples=max_order + 3, azimuth_samples=2 * max_order + 5)
        actual = Simulation(scatterer=particle, source=coefficients).fields(positions=points, polar_samples=max_order + 3, azimuth_samples=2 * max_order + 5)
        errors.append(np.linalg.norm(actual.electric.magnitude - expected.electric.magnitude) / np.linalg.norm(expected.electric.magnitude))
    assert errors[1] < errors[0] and errors[2] < errors[1]
    assert errors[2] < 2e-3


def test_invalid_orders_and_quadrature_are_rejected():
    """Invalid orders and aliased angular integration fail explicitly."""
    with pytest.raises(ValueError):
        BeamShapeCoefficients(wavelength=620 * ureg.nm, electric={(1, 2): 1}, magnetic={}, amplitude=1 * ureg.V / ureg.m)
    coefficients = BeamShapeCoefficients(wavelength=620 * ureg.nm, electric={(2, 0): 1}, magnetic={}, amplitude=1 * ureg.V / ureg.m)
    with pytest.raises(ValueError):
        coefficients.to_plane_wave_superposition(polar_samples=2, azimuth_samples=5)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1., max_order=1)
    with pytest.raises(ValueError, match="max_order"):
        Simulation(source=coefficients, scatterer=particle).fields(positions=[[10, 0, 0]] * ureg.nm)
    converted = coefficients.to_plane_wave_superposition()
    with pytest.raises(ValueError, match="max_order"):
        Simulation(source=converted, scatterer=particle).fields(positions=[[10, 0, 0]] * ureg.nm)


@pytest.mark.parametrize('direction', [[0, 0, 1], [0, 0, -1], [0.6, 0, 0.8]])
def test_plane_wave_projection_recovers_incident_fields(direction):
    """Increasing multipole order reconstructs a plane wave, including at the poles."""
    direction = np.asarray(direction, dtype=float)
    polarization = np.cross(direction, [0, 1, 0])
    spectrum = PlaneWaveSuperposition(wavelength=620 * ureg.nm, directions=[direction], electric_fields=[polarization] * ureg.V / ureg.m)
    positions = np.array([[0, 0, 0], [30, -40, 50], [70, 10, -60]]) * ureg.nm
    reference = spectrum.incident_fields(positions=positions, medium_index=1.33)
    errors = []
    for order in (2, 4, 8):
        coefficients = BeamShapeCoefficients.from_plane_wave_superposition(source=spectrum, max_order=order)
        reconstructed = coefficients.to_plane_wave_superposition()
        actual = reconstructed.incident_fields(positions=positions, medium_index=1.33)
        errors.append(np.linalg.norm(actual.electric.magnitude - reference.electric.magnitude) / np.linalg.norm(reference.electric.magnitude))
    assert errors[2] < errors[1] < errors[0]
    assert errors[2] < 2e-6


def test_gaussian_projection_converges_and_preserves_host():
    """A projected focused Gaussian approaches its incident E and H fields."""
    from PyMieSim import Gaussian, LeftCircular
    gaussian = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=1 * ureg.mW, polarization=LeftCircular())
    spectrum = PlaneWaveSuperposition.from_gaussian(source=gaussian, medium_index=1.33, polar_samples=12, azimuth_samples=24)
    positions = np.array([[20, -30, 40], [100, 50, -70]]) * ureg.nm
    reference = spectrum.incident_fields(positions=positions, medium_index=1.33)
    errors_e, errors_h = [], []
    for order in (2, 4, 8):
        coefficients = BeamShapeCoefficients.from_plane_wave_superposition(source=spectrum, max_order=order)
        reconstructed = coefficients.to_plane_wave_superposition()
        actual = reconstructed.incident_fields(positions=positions, medium_index=1.33)
        errors_e.append(np.linalg.norm(actual.electric.magnitude - reference.electric.magnitude) / np.linalg.norm(reference.electric.magnitude))
        errors_h.append(np.linalg.norm(actual.magnetic.magnitude - reference.magnetic.magnitude) / np.linalg.norm(reference.magnetic.magnitude))
    assert errors_e[2] < errors_e[1] < errors_e[0] and errors_e[2] < 1e-5
    assert errors_h[2] < errors_h[1] < errors_h[0] and errors_h[2] < 1e-5
    with pytest.raises(ValueError, match='host index'):
        reconstructed.incident_fields(positions=positions, medium_index=1.0)


def test_standing_wave_projection_retains_coherent_interference():
    """Opposite plane waves retain their electric and magnetic standing-wave phases."""
    directions = [[0, 0, 1], [0, 0, -1]]
    amplitudes = np.array([[1, 0, 0], [1, 0, 0]]) * ureg.V / ureg.m
    spectrum = PlaneWaveSuperposition(wavelength=620 * ureg.nm, directions=directions, electric_fields=amplitudes)
    coefficients = BeamShapeCoefficients.from_plane_wave_superposition(source=spectrum, max_order=8)
    reconstructed = coefficients.to_plane_wave_superposition()
    positions = np.array([[0, 0, 0], [20, 10, 70], [-30, 20, -40]]) * ureg.nm
    reference = spectrum.incident_fields(positions=positions, medium_index=1.33)
    actual = reconstructed.incident_fields(positions=positions, medium_index=1.33)
    np.testing.assert_allclose(actual.electric.m_as('V/m'), reference.electric.m_as('V/m'), atol=1e-6)
    np.testing.assert_allclose(actual.magnetic.m_as('A/m'), reference.magnetic.m_as('A/m'), atol=1e-8)


def test_vortex_multipole_has_expected_azimuthal_phase_winding():
    """An m=1 regular multipole's longitudinal component winds once per turn."""
    coefficients = BeamShapeCoefficients(wavelength=620 * ureg.nm, electric={(2, 1): 1}, magnetic={}, amplitude=1 * ureg.V / ureg.m)
    beam = coefficients.to_plane_wave_superposition(polar_samples=16, azimuth_samples=40)
    angles = np.arange(4) * np.pi / 2
    positions = np.stack((100 * np.cos(angles), 100 * np.sin(angles), np.full(4, 70)), axis=-1) * ureg.nm
    electric_z = beam.incident_fields(positions=positions, medium_index=1.33).electric.m_as('V/m')[:, 2]
    assert abs(electric_z[0]) > 1e-5
    np.testing.assert_allclose(electric_z / electric_z[0], np.exp(1j * angles), rtol=2e-10, atol=2e-10)
