"""Verify coherent incident E and H fields and focused-beam quadrature."""

import numpy as np
import pytest
from scipy.constants import c, mu_0
from scipy.special import j1
from PyMieSim import Gaussian, PlaneWaveSuperposition, ureg
from PyMieSim.validation_data.gaussian_beams._models import probe_field_linecut


def test_plane_wave_and_standing_wave():
    """Check complex phase, impedance and standing-wave nodes analytically."""
    source = PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=[[0, 0, 1], [0, 0, -1]],
                                   electric_fields=np.array([[2, 0, 0], [2, 0, 0]]) * ureg.V / ureg.m)
    positions = np.array([[0, 0, 0], [0, 0, 150], [0, 0, 75]]) * ureg.nm
    fields = source.incident_fields(positions=positions)
    np.testing.assert_allclose(fields.electric.m_as('V/m')[:, 0], [4, 0, 2 * np.sqrt(2)], atol=1e-14)
    np.testing.assert_allclose(fields.magnetic.m_as('A/m')[:, 1], [0, 4j / (mu_0 * c), 2j * np.sqrt(2) / (mu_0 * c)], atol=1e-14)
    assert fields.electric.check('[mass] * [length] / [time] ** 3 / [current]')


def test_arbitrary_complex_polarization_in_host():
    """Check a complex oblique field and its handed magnetic field in a host."""
    direction = np.array([3, 0, 4]) / 5
    electric = np.array([4, 5j, -3]) / 5
    source = PlaneWaveSuperposition(wavelength=500 * ureg.nm, directions=[direction], electric_fields=[electric] * ureg.V / ureg.m)
    point = np.array([40, 60, 110]) * ureg.nm
    fields = source.incident_fields(positions=point, medium_index=1.33)
    phase = np.exp(1j * 2 * np.pi * 1.33 * (direction @ point.magnitude) / 500)
    np.testing.assert_allclose(fields.electric.m_as('V/m'), phase * electric)
    np.testing.assert_allclose(fields.magnetic.m_as('A/m'), phase * np.cross(direction, electric) * 1.33 / (mu_0 * c))


def test_invalid_longitudinal_field():
    """Reject plane waves that do not solve the transverse Maxwell condition."""
    with pytest.raises(ValueError, match='transverse'):
        PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=[[0, 0, 1]], electric_fields=[[1, 0, 1]] * ureg.V / ureg.m)


def test_focused_gaussian_quadrature_against_rayleigh_probe():
    """Compare three angular resolutions to an independent dipole probe result."""
    beam = Gaussian(wavelength=633 * ureg.nm, waist=247.07 * ureg.nm, optical_power=1 * ureg.mW, polarization=0 * ureg.degree)
    offsets = np.array([0, 150, 300, 450])
    points = np.column_stack((offsets, np.zeros_like(offsets), np.zeros_like(offsets))) * ureg.nm
    results = []
    for polar, azimuth in [(12, 24), (24, 48), (48, 96)]:
        spectrum = PlaneWaveSuperposition.from_gaussian(source=beam, polar_samples=polar, azimuth_samples=azimuth)
        field = spectrum.incident_fields(positions=points).electric.m_as('V/m')
        results.append(abs(field[:, [0, 2]].T)**2 / abs(field[0, 0])**2)
    np.testing.assert_allclose(results[1], results[2], atol=2e-6)
    np.testing.assert_allclose(results[0], results[2], atol=2e-5)
    reference = probe_field_linecut(offsets_nm=offsets, waist_nm=247.07)
    np.testing.assert_allclose(results[2], reference, atol=6e-4, rtol=2e-3)
    assert results[2][1, 1] > 0.01


@pytest.mark.parametrize('samples', [16, 32, 64])
def test_azimuthally_polarized_bessel_cone(samples):
    """Recover an analytical Bessel profile from a discrete cone of plane waves."""
    azimuth = 2 * np.pi * np.arange(samples) / samples
    angle = np.deg2rad(25)
    directions = np.column_stack((np.sin(angle) * np.cos(azimuth), np.sin(angle) * np.sin(azimuth), np.full(samples, np.cos(angle))))
    polarization = np.column_stack((-np.sin(azimuth), np.cos(azimuth), np.zeros(samples))) / samples
    source = PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=directions, electric_fields=polarization * ureg.V / ureg.m)
    positions = np.array([[0, 0, 0], [200, 0, 0], [500, 0, 0]]) * ureg.nm
    electric = source.incident_fields(positions=positions).electric.m_as('V/m')
    expected = 1j * j1(2 * np.pi * np.sin(angle) * positions.magnitude[:, 0] / 600)
    np.testing.assert_allclose(electric[:, 1], expected, atol=1e-12)
    np.testing.assert_allclose(electric[:, [0, 2]], 0, atol=1e-14)
