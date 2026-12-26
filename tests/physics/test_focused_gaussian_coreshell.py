"""Centered focused-beam coated-sphere fields and detector power."""

if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from scipy.special import spherical_jn, spherical_yn
from plotly.graph_objects import Figure
from PyMieSim import CoherentMode, CoreShell, Gaussian, IntegratingSphere, LeftCircular, Photodiode, PlaneWave, Simulation, Sphere, ThreeLayerSphere, ureg


@pytest.mark.parametrize("waist_nm, core_material, shell_material, position_nm, medium", [
    (200, 1.61 + 0.03j, 1.42 + 0.01j, (0, 0, 0), 1.33),
    (450, 1.48, 1.70, (0, 0, 0), 1.33),
    (200, 1.61 + 0.03j, 1.42 + 0.01j, (190, -270, 460), 1.33),
    (450, 1.48, 1.70, (0, 0, -450), 1.33),
    (200, 1.61 + 0.03j, 1.42 + 0.01j, (190, -270, 460), 1.0),
])
def test_coated_focused_field_against_independent_plane_wave_quadrature(waist_nm, core_material, shell_material, position_nm, medium):
    """Compare complex fields to SciPy coated-sphere coefficients and incident-ray integration.

    The coated coefficients use the Aden–Kerker equations as summarized in
    Bohren and Huffman, chapter 8; the incident angular spectrum is
    independently integrated in Cartesian coordinates.
    The cases cover absorbing and nonabsorbing coatings in vacuum and a host medium,
    circular polarization, an asymmetric observation direction, and SI fields.
    """
    wavelength = 620 * ureg.nanometer
    waist = waist_nm * ureg.nanometer
    power = 2 * ureg.milliwatt
    distance = 51 * ureg.micrometer
    core_index = core_material / medium
    shell_index = shell_material / medium
    x = 2 * np.pi * medium * 190 / 620
    outer_x = 2 * np.pi * medium * 310 / 620
    orders = np.arange(1, 13)
    u, v, w = core_index * x, shell_index * x, shell_index * outer_x
    # Riccati-Bessel functions and derivatives, evaluated independently of
    # PyMieSim's downward-recurrence coated-sphere solver.
    psi_u = u * spherical_jn(orders, u)
    dpsi_u = spherical_jn(orders, u) + u * spherical_jn(orders, u, derivative=True)
    psi_v = v * spherical_jn(orders, v)
    dpsi_v = spherical_jn(orders, v) + v * spherical_jn(orders, v, derivative=True)
    chi_v = -v * spherical_yn(orders, v)
    dchi_v = -spherical_yn(orders, v) - v * spherical_yn(orders, v, derivative=True)
    psi_w = w * spherical_jn(orders, w)
    dpsi_w = spherical_jn(orders, w) + w * spherical_jn(orders, w, derivative=True)
    chi_w = -w * spherical_yn(orders, w)
    dchi_w = -spherical_yn(orders, w) - w * spherical_yn(orders, w, derivative=True)
    psi_outer = outer_x * spherical_jn(orders, outer_x)
    dpsi_outer = spherical_jn(orders, outer_x) + outer_x * spherical_jn(orders, outer_x, derivative=True)
    chi_outer = -outer_x * spherical_yn(orders, outer_x)
    dchi_outer = -spherical_yn(orders, outer_x) - outer_x * spherical_yn(orders, outer_x, derivative=True)
    inner_a = (shell_index * psi_v * dpsi_u - core_index * dpsi_v * psi_u) / (shell_index * chi_v * dpsi_u - core_index * dchi_v * psi_u)
    inner_b = (shell_index * dpsi_v * psi_u - core_index * psi_v * dpsi_u) / (shell_index * dchi_v * psi_u - core_index * chi_v * dpsi_u)
    xi_outer = psi_outer - 1j * chi_outer
    dxi_outer = dpsi_outer - 1j * dchi_outer
    a = (psi_outer * (dpsi_w - inner_a * dchi_w) - shell_index * dpsi_outer * (psi_w - inner_a * chi_w)) / (xi_outer * (dpsi_w - inner_a * dchi_w) - shell_index * dxi_outer * (psi_w - inner_a * chi_w))
    b = (shell_index * psi_outer * (dpsi_w - inner_b * dchi_w) - dpsi_outer * (psi_w - inner_b * chi_w)) / (shell_index * xi_outer * (dpsi_w - inner_b * dchi_w) - dxi_outer * (psi_w - inner_b * chi_w))
    elevation, azimuth = 0.26, 0.67
    direction = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    polar_basis = np.array([np.sin(elevation) * np.cos(azimuth), np.sin(elevation) * np.sin(azimuth), -np.cos(elevation)])
    azimuth_basis = np.array([np.sin(azimuth), -np.cos(azimuth), 0])
    k = 2 * np.pi * medium / wavelength.m_as("meter")
    reference_fields = []
    for polar_samples in (24, 48, 96):
        azimuth_samples = 96
        nodes, weights = np.polynomial.legendre.leggauss(polar_samples)
        mu = (1 + nodes[:, None]) / 2
        beta = 2 * np.pi * np.arange(azimuth_samples) / azimuth_samples
        radial = np.sqrt(1 - mu**2)
        rays = np.stack(np.broadcast_arrays(radial * np.cos(beta), radial * np.sin(beta), mu), axis=-1)
        meridian = np.stack(np.broadcast_arrays(mu * np.cos(beta), mu * np.sin(beta), -radial), axis=-1)
        tangent = np.stack((-np.sin(beta), np.cos(beta), np.zeros_like(beta)), axis=-1)
        electric = np.exp(1j * beta)[:, None] * (meridian + 1j * tangent) / np.sqrt(2)
        perpendicular = np.cross(rays, direction)
        perpendicular /= np.linalg.norm(perpendicular, axis=-1, keepdims=True)
        incoming_parallel = np.cross(perpendicular, rays)
        outgoing_parallel = np.cross(perpendicular, direction)
        cosine = np.clip(rays @ direction, -1, 1)
        previous = np.zeros_like(cosine)
        current = np.ones_like(cosine)
        s1 = np.zeros_like(cosine, dtype=complex)
        s2 = np.zeros_like(cosine, dtype=complex)
        for index, order in enumerate(orders):
            tau = order * cosine * current - (order + 1) * previous
            factor = (2 * order + 1) / (order * (order + 1))
            s1 += factor * (a[index] * current + b[index] * tau)
            s2 += factor * (a[index] * tau + b[index] * current)
            previous, current = current, ((2 * order + 1) * cosine * current - (order + 1) * previous) / order
        scattered = (s2 * np.sum(electric * incoming_parallel, axis=-1))[..., None] * outgoing_parallel
        scattered += (s1 * np.sum(electric * perpendicular, axis=-1))[..., None] * perpendicular
        spectrum = mu * np.exp(-((k * waist.m_as("meter") * radial) ** 2) / 4)
        solid_angle = weights[:, None] * np.pi / azimuth_samples
        impedance = 1 / (medium * 299792458 * 8.854187817e-12)
        incident_flux = (2 * np.pi / k) ** 2 / (2 * impedance) * np.sum(solid_angle * spectrum**2) * azimuth_samples
        phase = (rays - direction) @ (k * np.asarray(position_nm) * 1e-9)
        field = np.sum((solid_angle * spectrum * np.exp(1j * phase))[..., None] * scattered, axis=(0, 1))
        kr = k * distance.m_as("meter")
        field *= np.sqrt(power.m_as("watt") / incident_flux) * np.exp(1j * kr) / (1j * kr)
        reference_fields.append(np.array([field @ polar_basis, field @ azimuth_basis]))
    np.testing.assert_allclose(reference_fields[-2], reference_fields[-1], rtol=2e-10, atol=1e-14)
    np.testing.assert_allclose(reference_fields[-3], reference_fields[-2], rtol=2e-8, atol=1e-14)
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=core_material, shell_material=shell_material, medium=medium,
                         position=np.asarray(position_nm) * ureg.nanometer)
    source = Gaussian(wavelength=wavelength, waist=waist, optical_power=power, polarization=LeftCircular())
    fields = Simulation(source=source, scatterer=particle).farfields(phi=[elevation] * ureg.radian,
                                                                         theta=[azimuth] * ureg.radian, distance=distance).electric
    np.testing.assert_allclose([field.m_as("volt/meter")[0] for field in fields], reference_fields[-1], rtol=2e-8, atol=1e-14)
    if not any(position_nm):
        plane = PlaneWave(wavelength=wavelength, polarization=LeftCircular(), amplitude=source.amplitude / np.sqrt(medium))
        plane_fields = Simulation(source=plane, scatterer=particle).farfields(phi=[elevation] * ureg.radian,
                                                                                  theta=[azimuth] * ureg.radian, distance=distance).electric
        assert np.linalg.norm([field.m_as("volt/meter")[0] for field in fields] - np.array([field.m_as("volt/meter")[0] for field in plane_fields])) > 0.01 * np.linalg.norm(reference_fields[-1])


@pytest.mark.parametrize("shell_thickness, shell_index, sphere_diameter, sphere_index", [
    (0, 1.4, 380, 1.61),
    (120, 1.61, 620, 1.61),
    (120, 1.33, 380, 1.61),
])
def test_focused_coated_sphere_limits(shell_thickness, shell_index, sphere_diameter, sphere_index):
    """Zero, equal-index, and host-matched coatings reproduce homogeneous fields."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=31 * ureg.degree)
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=shell_thickness * ureg.nanometer,
                         core_material=1.61, shell_material=shell_index, medium=1.33)
    sphere = Sphere(diameter=sphere_diameter * ureg.nanometer, material=sphere_index, medium=1.33)
    angles = dict(phi=[-15, 54] * ureg.degree, theta=[7, 85] * ureg.degree, distance=1 * ureg.millimeter)
    coated_fields = Simulation(source=source, scatterer=particle).farfields(**angles).electric
    sphere_fields = Simulation(source=source, scatterer=sphere).farfields(**angles).electric
    np.testing.assert_allclose([field.m_as("volt/meter") for field in coated_fields],
                               [field.m_as("volt/meter") for field in sphere_fields], rtol=2e-10, atol=1e-14)


def test_coated_focused_wide_beam_recovers_plane_wave():
    """A broad beam approaches plane-wave fields at equal medium amplitude."""
    common = dict(wavelength=620 * ureg.nanometer, polarization=31 * ureg.degree)
    focused = Gaussian(**common, waist=100 * ureg.micrometer, optical_power=2 * ureg.milliwatt)
    plane = PlaneWave(**common, amplitude=focused.amplitude / np.sqrt(1.33))
    angles = dict(phi=[-15, 54] * ureg.degree, theta=[7, 85] * ureg.degree, distance=1 * ureg.millimeter)
    fields = []
    for source in (focused, plane):
        particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                             core_material=1.61 + 0.03j, shell_material=1.42 + 0.01j, medium=1.33)
        fields.append([value.m_as("volt/meter") for value in Simulation(source=source, scatterer=particle).farfields(**angles).electric])
    np.testing.assert_allclose(fields[0], fields[1], rtol=5e-5, atol=1e-14)


def test_focused_coated_detector_power_matches_farfield_flux():
    """Integrating-sphere power agrees with a separate solid-angle field integral."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=LeftCircular())
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=1.61 + 0.03j, shell_material=1.42 + 0.01j, medium=1.33)
    simulation = Simulation(source=source, scatterer=particle, detector=IntegratingSphere(sampling=7200))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    azimuths = np.arange(24) * (2 * np.pi / 24)
    fields = simulation.farfields(phi=np.repeat(np.arcsin(nodes), azimuths.size) * ureg.radian,
                                      theta=np.tile(azimuths, nodes.size) * ureg.radian, distance=1 * ureg.meter).electric
    intensity = sum(abs(field.m_as("volt/meter")) ** 2 for field in fields).reshape(nodes.size, azimuths.size)
    expected = 1.33 * 299792458 * 8.854187817e-12 * np.pi * np.dot(weights, intensity.mean(axis=1))
    assert expected > 0
    np.testing.assert_allclose(simulation.run("coupling").quantity.m_as("watt"), expected, rtol=2e-3)


@pytest.mark.parametrize("field_type", ["incident", "scattered", "total"])
def test_focused_coated_source_rejects_plane_wave_measures_and_nearfields(field_type):
    """The new far-field route does not expose plane-wave or near-field results."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=0 * ureg.degree)
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=1.61, shell_material=1.42, medium=1.33)
    simulation = Simulation(source=source, scatterer=particle)
    assert "Qsca" not in simulation.available_measures
    with pytest.raises(ValueError, match="Qsca"):
        simulation.run("Qsca")
    with pytest.raises(ValueError, match="Gaussian"):
        simulation.nearfields().compute("Ex", type=field_type, sampling=3)


@pytest.mark.parametrize("detector_type", ["photodiode", "coherent"])
def test_focused_coated_wide_beam_detector_limit(detector_type):
    """Finite-aperture and coherent detector powers approach their plane-wave values."""
    common = dict(wavelength=620 * ureg.nanometer, polarization=31 * ureg.degree)
    focused = Gaussian(**common, waist=100 * ureg.micrometer, optical_power=2 * ureg.milliwatt)
    plane = PlaneWave(**common, amplitude=focused.amplitude / np.sqrt(1.33))
    values = []
    for source in (focused, plane):
        particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                             core_material=1.61 + 0.03j, shell_material=1.42 + 0.01j, medium=1.33)
        geometry = dict(numerical_aperture=0.25, phi_offset=15 * ureg.degree,
                        gamma_offset=20 * ureg.degree, medium=1.33, sampling=512)
        detector = Photodiode(**geometry) if detector_type == "photodiode" else CoherentMode(
            **geometry, mode_number="LP01", rotation=0 * ureg.degree, mean_coupling=False,
        )
        values.append(Simulation(source=source, scatterer=particle, detector=detector).run("coupling").quantity.m_as("watt"))
    assert values[1] > 0
    np.testing.assert_allclose(values[0], values[1], rtol=1e-4, atol=0)


def test_focused_coated_field_visualizations():
    """The centered coated particle works with the existing angular plots."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=0 * ureg.degree)
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=1.61, shell_material=1.42, medium=1.33)
    simulation = Simulation(source=source, scatterer=particle)
    assert isinstance(simulation.spf(sampling=9).plot(show=False), Figure)
    assert isinstance(simulation.farfields(sampling=9).plot(show=False), Figure)
    assert isinstance(simulation.plot_system(show=False), Figure)


def test_focused_three_layer_particle_remains_unsupported():
    """Both simulation and direct detector paths reject three-layer particles."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=0 * ureg.degree)
    particle = ThreeLayerSphere(core_diameter=200 * ureg.nanometer, inner_shell_thickness=25 * ureg.nanometer,
                                outer_shell_thickness=45 * ureg.nanometer, core_material=1.61,
                                inner_shell_material=2.03, outer_shell_material=1.42, medium=1.33)
    with pytest.raises(ValueError, match="CoreShell"):
        Simulation(source=source, scatterer=particle)
    plane = PlaneWave(wavelength=620 * ureg.nanometer, polarization=0 * ureg.degree, amplitude=1 * ureg.volt / ureg.meter)
    detector = Photodiode(numerical_aperture=0.25, phi_offset=15 * ureg.degree,
                          gamma_offset=20 * ureg.degree, medium=1.33, sampling=64)
    Simulation(source=plane, scatterer=particle, detector=detector)
    with pytest.raises(ValueError, match="CoreShell"):
        detector.get_coupling(scatterer=particle, source=source)


def test_displaced_coreshell_zero_shell_matches_displaced_sphere():
    """The zero-shell limit preserves both components and detector power off axis."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=LeftCircular())
    position = [170, -230, 380] * ureg.nanometer
    core_shell = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=0 * ureg.nanometer,
                           core_material=1.61, shell_material=1.42, medium=1.33, position=position)
    sphere = Sphere(diameter=380 * ureg.nanometer, material=1.61, medium=1.33, position=position)
    detector = Photodiode(numerical_aperture=0.25, phi_offset=15 * ureg.degree,
                          gamma_offset=20 * ureg.degree, medium=1.33, sampling=128)
    coated = Simulation(source=source, scatterer=core_shell, detector=detector)
    bare = Simulation(source=source, scatterer=sphere, detector=detector)
    directions = dict(phi=[-15, 54] * ureg.degree, theta=[7, 85] * ureg.degree, distance=1 * ureg.millimeter)
    coated_fields = coated.farfields(**directions).electric
    bare_fields = bare.farfields(**directions).electric
    np.testing.assert_allclose([field.m_as("volt/meter") for field in coated_fields],
                               [field.m_as("volt/meter") for field in bare_fields], rtol=3e-10, atol=1e-14)
    np.testing.assert_allclose(coated.run("coupling").quantity.m_as("watt"), bare.run("coupling").quantity.m_as("watt"), rtol=3e-10)


def test_displaced_coreshell_farfield_phase_and_visualization():
    """The outgoing field gains the host propagation phase and the plots render."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=31 * ureg.degree)
    position = [170, -230, 380] * ureg.nanometer
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=1.61, shell_material=1.42, medium=1.33, position=position)
    simulation = Simulation(source=source, scatterer=particle)
    first_distance = 51 * ureg.micrometer
    second_distance = first_distance + 620 / (4 * 1.33) * ureg.nanometer
    first = simulation.farfields(phi=[0.26] * ureg.radian, theta=[0.67] * ureg.radian, distance=first_distance).electric
    second = simulation.farfields(phi=[0.26] * ureg.radian, theta=[0.67] * ureg.radian, distance=second_distance).electric
    for first_component, second_component in zip(first, second):
        ratio = (second_component / first_component).to("").magnitude[0]
        expected = 1j * (first_distance / second_distance).to("").magnitude
        np.testing.assert_allclose(ratio, expected, rtol=2e-12, atol=0)
    np.testing.assert_allclose(particle.position.m_as("nanometer"), position.m_as("nanometer"), atol=0)
    assert isinstance(simulation.spf(sampling=9).plot(show=False), Figure)
    assert isinstance(simulation.plot_system(show=False), Figure)


@pytest.mark.parametrize("position", [[0, 0], [1, 2, np.inf], [1, 2, 1j]])
def test_coreshell_rejects_invalid_single_position(position):
    """Require a finite, real, three-dimensional position with length units."""
    with pytest.raises(ValueError):
        CoreShell(core_diameter=200 * ureg.nanometer, shell_thickness=40 * ureg.nanometer,
                  core_material=1.5, shell_material=1.4, medium=1.0, position=np.asarray(position) * ureg.nanometer)


def test_displaced_coreshell_full_sphere_detector_matches_field_flux():
    """Integrate displaced far-field irradiance over an independent solid-angle grid."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=LeftCircular())
    particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                         core_material=1.61 + 0.03j, shell_material=1.42 + 0.01j,
                         medium=1.33, position=[140, -250, 300] * ureg.nanometer)
    simulation = Simulation(source=source, scatterer=particle, detector=IntegratingSphere(sampling=7200))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    azimuths = np.arange(24) * (2 * np.pi / 24)
    fields = simulation.farfields(phi=np.repeat(np.arcsin(nodes), azimuths.size) * ureg.radian,
                                      theta=np.tile(azimuths, nodes.size) * ureg.radian, distance=1 * ureg.meter).electric
    intensity = sum(abs(field.m_as("volt/meter")) ** 2 for field in fields).reshape(nodes.size, azimuths.size)
    expected = 1.33 * 299792458 * 8.854187817e-12 * np.pi * np.dot(weights, intensity.mean(axis=1))
    assert expected > 0
    np.testing.assert_allclose(simulation.run("coupling").quantity.m_as("watt"), expected, rtol=2e-3)


def test_coreshell_displacement_equivalent_length_units():
    """Equivalent position units give identical displaced complex fields."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=31 * ureg.degree)
    results = []
    for position in ([170, -230, 380] * ureg.nanometer, [0.17, -0.23, 0.38] * ureg.micrometer):
        particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                             core_material=1.61, shell_material=1.42, medium=1.33, position=position)
        fields = Simulation(source=source, scatterer=particle).farfields(phi=[0.26] * ureg.radian,
                              theta=[0.67] * ureg.radian, distance=51 * ureg.micrometer).electric
        results.append([field.m_as("volt/meter")[0] for field in fields])
    np.testing.assert_allclose(results[0], results[1], rtol=2e-13, atol=1e-14)


def test_displaced_coreshell_field_is_continuous_at_waist():
    """The centered multipole path and near-zero displacement path agree."""
    source = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                      optical_power=2 * ureg.milliwatt, polarization=LeftCircular())
    fields = []
    for position in ([0, 0, 0], [1e-6, -2e-6, 3e-6]):
        particle = CoreShell(core_diameter=380 * ureg.nanometer, shell_thickness=120 * ureg.nanometer,
                             core_material=1.61, shell_material=1.42, medium=1.33,
                             position=np.asarray(position) * ureg.nanometer)
        values = Simulation(source=source, scatterer=particle).farfields(phi=[0.26] * ureg.radian,
                                 theta=[0.67] * ureg.radian, distance=51 * ureg.micrometer).electric
        fields.append([value.m_as("volt/meter")[0] for value in values])
    np.testing.assert_allclose(fields[0], fields[1], rtol=2e-7, atol=1e-14)
