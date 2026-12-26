"""Validate Gaussian GLMT against rotated plane waves and radiated power."""

if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from PyMieSim import CoherentMode, Gaussian, IntegratingSphere, LeftCircular, PlaneWave, Simulation, Sphere, ureg


def plane_wave_integral(
    *, sphere, wavelength, waist, power, medium_index, elevation, azimuth, distance,
    position_nm=(0, 0, 0), polar_samples=40, azimuth_samples=64,
):
    """Sum rotated complex Mie fields on the incident hemisphere in Cartesian coordinates."""
    plane = Simulation(
        scatterer=sphere,
        source=PlaneWave(
            wavelength=wavelength,
            polarization=0 * ureg.degree,
            amplitude=1 * ureg.volt / ureg.meter,
        ),
    )
    nodes, weights = np.polynomial.legendre.leggauss(polar_samples)
    mu = (1 + nodes[:, None]) / 2
    beta = 2 * np.pi * np.arange(azimuth_samples) / azimuth_samples
    radial = np.sqrt(1 - mu**2)
    rays = np.stack(np.broadcast_arrays(radial * np.cos(beta), radial * np.sin(beta), mu), axis=-1)
    # Rotate the incident circular Jones vector by Rz(beta) Ry(alpha) Rz(-beta).
    meridian = np.stack(np.broadcast_arrays(mu * np.cos(beta), mu * np.sin(beta), -radial), axis=-1)
    tangent = np.stack((-np.sin(beta), np.cos(beta), np.zeros_like(beta)), axis=-1)
    electric = np.exp(1j * beta)[:, None] * (meridian + 1j * tangent) / np.sqrt(2)
    direction = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    perpendicular = np.cross(rays, direction)
    perpendicular /= np.linalg.norm(perpendicular, axis=-1, keepdims=True)
    incoming_parallel = np.cross(perpendicular, rays)
    outgoing_parallel = np.cross(perpendicular, direction)
    angles = np.arccos(np.clip(rays @ direction, -1, 1))
    s1, s2 = (component.magnitude.reshape(angles.shape) for component in plane.s1s2(angles=angles.ravel() * ureg.radian).amplitudes)
    scattered = (s2 * np.sum(electric * incoming_parallel, axis=-1))[..., None] * outgoing_parallel
    scattered += (s1 * np.sum(electric * perpendicular, axis=-1))[..., None] * perpendicular

    k = 2 * np.pi * medium_index / wavelength.m_as("meter")
    spectrum = mu * np.exp(-((k * waist.m_as("meter") * radial) ** 2) / 4)
    solid_angle = weights[:, None] * np.pi / azimuth_samples
    impedance = 1 / (medium_index * 299792458 * 8.854187817e-12)
    # Parseval axial flux for an electric field spectrum per unit solid angle.
    incident_flux = (2 * np.pi / k) ** 2 / (2 * impedance) * np.sum(solid_angle * spectrum**2) * azimuth_samples
    kr = k * distance.m_as("meter")
    phase = (rays - direction) @ (k * np.asarray(position_nm) * 1e-9)
    field = np.sum((solid_angle * spectrum * np.exp(1j * phase))[..., None] * scattered, axis=(0, 1))
    field *= np.sqrt(power.m_as("watt") / incident_flux) * np.exp(1j * kr) / (1j * kr)
    polar = [np.sin(elevation) * np.cos(azimuth), np.sin(elevation) * np.sin(azimuth), -np.cos(elevation)]
    minus_azimuth = [np.sin(azimuth), -np.cos(azimuth), 0]
    return np.array([field @ polar, field @ minus_azimuth])


@pytest.mark.parametrize("waist_nm", [160, 650])
def test_complex_farfields_match_angular_spectrum(waist_nm):
    """Compare absolute fields for circular polarization and a nonvacuum host."""
    wavelength = 620 * ureg.nanometer
    waist = waist_nm * ureg.nanometer
    power = 2 * ureg.milliwatt
    distance = 51 * ureg.micrometer
    sphere = Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33)
    source = Gaussian(wavelength=wavelength, waist=waist, optical_power=power, polarization=LeftCircular())
    simulation = Simulation(source=source, scatterer=sphere)
    elevation, azimuth = 0.26, 0.67
    actual = simulation.farfields(phi=[elevation] * ureg.radian, theta=[azimuth] * ureg.radian, distance=distance).electric
    expected = plane_wave_integral(sphere=sphere, wavelength=wavelength, waist=waist, power=power, medium_index=1.33, elevation=elevation, azimuth=azimuth, distance=distance)
    np.testing.assert_allclose([field.m_as("volt/meter")[0] for field in actual], expected, rtol=2e-10)


@pytest.mark.parametrize("position_nm", [(0, 0, -450), (190, -270, 460), (2300, -1200, -4700)])
def test_displaced_fields_match_angular_spectrum(position_nm):
    """Compare complex fields at displaced positions to independent hemisphere quadrature."""
    wavelength = 620 * ureg.nanometer
    waist = 160 * ureg.nanometer
    power = 2 * ureg.milliwatt
    distance = 51 * ureg.micrometer
    geometry = dict(diameter=830 * ureg.nanometer, material=1.62, medium=1.33)
    sphere = Sphere(**geometry, position=position_nm * ureg.nanometer)
    source = Gaussian(
        wavelength=wavelength, waist=waist, optical_power=power, polarization=LeftCircular(),
    )
    simulation = Simulation(source=source, scatterer=sphere)
    elevations, azimuths = [0.26, -0.51, np.pi / 2], [0.67, -1.0, 2.0]
    actual = simulation.farfields(
        phi=elevations * ureg.radian, theta=azimuths * ureg.radian, distance=distance,
    ).electric
    expected = [
        plane_wave_integral(
            sphere=Sphere(**geometry), wavelength=wavelength, waist=waist, power=power, medium_index=1.33,
            elevation=elevation, azimuth=azimuth, distance=distance, position_nm=position_nm,
            polar_samples=96, azimuth_samples=160,
        )
        for elevation, azimuth in zip(elevations, azimuths)
    ]
    np.testing.assert_allclose([field.m_as("volt/meter") for field in actual], np.transpose(expected), rtol=2e-8)


def test_displaced_detector_power_matches_farfield_flux():
    """Check that the detector integrates the displaced field on its angular mesh."""
    source = Gaussian(
        wavelength=620 * ureg.nanometer, waist=310 * ureg.nanometer, optical_power=2 * ureg.milliwatt,
        polarization=LeftCircular(),
    )
    simulation = Simulation(
        source=source,
        scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33, position=[140, -250, 300] * ureg.nanometer),
        detector=IntegratingSphere(sampling=7200),
    )
    distance = 1 * ureg.meter
    field_phi, field_theta = simulation.farfields(sampling=9, distance=distance).electric
    direction_phi, direction_theta = simulation.farfields(
        phi=[-45, 0, 67.5] * ureg.degree, theta=[-135, 90, 45] * ureg.degree, distance=distance,
    ).electric
    for grid, samples in ((field_phi, direction_phi), (field_theta, direction_theta)):
        np.testing.assert_allclose(grid.m_as("volt/meter")[[2, 4, 7], [1, 6, 5]], samples.m_as("volt/meter"))

    nodes, weights = np.polynomial.legendre.leggauss(16)
    azimuths = np.arange(24) * (2 * np.pi / 24)
    fields = simulation.farfields(
        phi=np.repeat(np.arcsin(nodes), azimuths.size) * ureg.radian,
        theta=np.tile(azimuths, nodes.size) * ureg.radian, distance=distance,
    ).electric
    intensity = sum(abs(field.m_as("volt/meter")) ** 2 for field in fields).reshape(nodes.size, azimuths.size)
    azimuthal_mean = intensity.mean(axis=1)
    expected = 1.33 * 299792458 * 8.854187817e-12 * np.pi * np.dot(weights, azimuthal_mean)
    np.testing.assert_allclose(simulation.run("coupling").quantity.m_as("watt"), expected, rtol=2e-3)
    expected_moment = np.dot(weights * nodes, azimuthal_mean) / np.dot(weights, azimuthal_mean)
    np.testing.assert_allclose(simulation.run("g_with_farfields").quantity.magnitude, expected_moment, rtol=1e-8)


def test_lateral_displacement_changes_coherent_mode_overlap():
    """Translation across a wide beam adds phase tilt at nearly unchanged intensity."""
    detector_parameters = dict(
        mode_number="LP01", numerical_aperture=0.3, phi_offset=0 * ureg.degree,
        gamma_offset=0 * ureg.degree, rotation=0 * ureg.degree, medium=1.33, sampling=512,
    )
    powers = []
    for mean_coupling in (False, True):
        collected = []
        for offset in (0, 5):
            source = Gaussian(
                wavelength=620 * ureg.nanometer, waist=80 * ureg.micrometer, optical_power=2 * ureg.milliwatt,
                polarization=LeftCircular(),
            )
            simulation = Simulation(
                source=source,
                scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33, position=[offset, 0, 0] * ureg.micrometer),
                detector=CoherentMode(**detector_parameters, mean_coupling=mean_coupling),
            )
            collected.append(simulation.run("coupling").quantity.m_as("watt"))
        powers.append(collected[1] / collected[0])

    coherent_ratio, intensity_ratio = powers
    assert coherent_ratio < 0.25
    assert intensity_ratio == pytest.approx(1, abs=0.02)


def test_focused_detector_power_matches_farfield_flux():
    """Integrate intensity independently of the detector mesh and its solid-angle weights."""
    simulation = Simulation(
        source=Gaussian(wavelength=620 * ureg.nanometer, waist=310 * ureg.nanometer, optical_power=2 * ureg.milliwatt, polarization=LeftCircular()),
        scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33),
        detector=IntegratingSphere(sampling=16000),
    )
    nodes, weights = np.polynomial.legendre.leggauss(40)
    fields = simulation.farfields(phi=np.arcsin(nodes) * ureg.radian, theta=np.zeros_like(nodes) * ureg.radian, distance=1 * ureg.meter).electric
    intensity = sum(abs(field.m_as("volt/meter")) ** 2 for field in fields) * (1.33 * 299792458 * 8.854187817e-12 / 2)
    expected = 2 * np.pi * np.dot(intensity, weights)
    np.testing.assert_allclose(simulation.run("coupling").quantity.m_as("watt"), expected, rtol=2e-3)
    assert "Qsca" not in simulation.available_measures


def test_wide_waist_recovers_plane_wave():
    """Both complex components approach plane-wave scattering at equal reference irradiance."""
    wavelength = 620 * ureg.nanometer
    common = dict(wavelength=wavelength, polarization=31 * ureg.degree)
    focused = Gaussian(**common, waist=100 * ureg.micrometer, optical_power=2 * ureg.milliwatt)
    plane = PlaneWave(**common, amplitude=focused.amplitude / np.sqrt(1.33))
    directions = dict(phi=[-15, 54] * ureg.degree, theta=[7, 85] * ureg.degree, distance=1 * ureg.millimeter)
    fields = []
    for source in (focused, plane):
        sphere = Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33)
        result = Simulation(scatterer=sphere, source=source).farfields(**directions).electric
        fields.append([component.m_as("volt/meter") for component in result])
    np.testing.assert_allclose(*fields, rtol=5e-5, atol=0)
