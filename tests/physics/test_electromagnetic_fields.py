"""Validate spherical electromagnetic fields and coherent illumination."""

if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from PyMieSim import CoreShell, Gaussian, LeftCircular, PlaneWaveSuperposition, Simulation, Sphere, ureg
from PyMieSim.polarization import PolarizationState
from PyMieSim.single.setup import Setup
from PyMieSim.single.source import PlaneWave


@pytest.mark.parametrize("coated", [False, True])
@pytest.mark.parametrize("radius,inside,outside", [(100., 1.5, 2.), (200., 2., 1.)])
def test_interface_tangential_e_and_h(coated, radius, inside, outside):
    """Tangential E and H converge at both dielectric interfaces."""
    if not coated and radius == 100:
        pytest.skip("Homogeneous spheres have no internal interface.")
    particle = (CoreShell(core_diameter=200 * ureg.nm, shell_thickness=100 * ureg.nm, core_material=1.5, shell_material=2., medium=1.) if coated else Sphere(diameter=400 * ureg.nm, material=2., medium=1.))
    wave = PlaneWave(wavelength=600 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    setup = Setup(scatterer=particle, source=wave)
    normal = np.array([1., 2., 3.]) / np.sqrt(14)
    residuals = []
    for offset in (1e-2, 1e-4, 1e-6):
        points = (radius + np.array([-offset, offset]))[:, None] * normal * ureg.nm
        e = np.column_stack([setup.get_total_nearfields(*points.T, part).m_as("V/m") for part in ("Ex", "Ey", "Ez")])
        h = np.column_stack([setup.get_total_nearfields(*points.T, part).m_as("A/m") for part in ("Hx", "Hy", "Hz")])
        residuals.append(max(np.linalg.norm(np.cross(normal, e[0] - e[1])), np.linalg.norm(np.cross(normal, h[0] - h[1])) * 376.730313668))
    assert residuals[1] < residuals[0] * 0.03
    assert residuals[-1] < 1e-6


@pytest.mark.parametrize("coated", [False, True])
def test_magnetic_field_obeys_maxwell_curl(coated):
    """Independently differentiate E at points in every material region."""
    particle = (CoreShell(core_diameter=200 * ureg.nm, shell_thickness=100 * ureg.nm, core_material=1.5 + 0.02j, shell_material=2., medium=1.33) if coated else Sphere(diameter=400 * ureg.nm, material=1.5 + 0.02j, medium=1.33))
    wave = PlaneWave(wavelength=600 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    setup = Setup(scatterer=particle, source=wave)
    points = np.array([[35., 20., 25.], [120., 30., 10.], [270., -30., 40.]])
    h = np.column_stack([setup.get_total_nearfields(*(points * ureg.nm).T, part).m_as("A/m") for part in ("Hx", "Hy", "Hz")])
    errors = []
    for step in (0.2, 0.1, 0.05):
        derivatives = []
        for axis in range(3):
            offset = np.eye(3)[axis] * step
            plus, minus = ((points + offset) * ureg.nm, (points - offset) * ureg.nm)
            derivatives.append(np.column_stack([(setup.get_total_nearfields(*plus.T, part).m_as("V/m") - setup.get_total_nearfields(*minus.T, part).m_as("V/m")) / (2 * step * 1e-9) for part in ("Ex", "Ey", "Ez")]))
        curl = np.column_stack((derivatives[1][:, 2] - derivatives[2][:, 1], derivatives[2][:, 0] - derivatives[0][:, 2], derivatives[0][:, 1] - derivatives[1][:, 0]))
        expected = curl / (1j * (2 * np.pi * 299792458 / 600e-9) * 1.2566370614e-6)
        errors.append(np.linalg.norm(expected - h) / np.linalg.norm(h))
    assert errors[1] < errors[0] * 0.3
    assert errors[-1] < 1e-6


@pytest.mark.parametrize("coated", [False, True])
def test_superposition_matches_plane_wave_and_translation(coated):
    """A displaced particle sees the translated plane-wave phase exactly."""
    params = dict(core_diameter=200 * ureg.nm, shell_thickness=100 * ureg.nm, core_material=1.5, shell_material=2., medium=1.33) if coated else dict(diameter=400 * ureg.nm, material=1.5, medium=1.33)
    particle_type = CoreShell if coated else Sphere
    center = np.array([140., -70., 200.]) * ureg.nm
    particle = particle_type(**params, position=center)
    source = PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=[[0, 0, 1]], electric_fields=np.array([[0.6, 0.8j, 0]]) * ureg.V / ureg.m)
    points = np.array([[30., 20., 25.], [120., 20., 30.], [350., 30., 10.]]) * ureg.nm
    result = Simulation(scatterer=particle, source=source).fields(positions=points + center)
    native_wave = PlaneWave(wavelength=600 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    setup = Setup(scatterer=particle_type(**params), source=native_wave)
    phase = np.exp(1j * 2 * np.pi * 1.33 * 200 / 600)
    for actual, components, units in ((result.electric, ("Ex", "Ey", "Ez"), "V/m"), (result.magnetic, ("Hx", "Hy", "Hz"), "A/m")):
        expected = np.column_stack([setup.get_total_nearfields(*points.T, part).m_as(units) for part in components]) * phase
        np.testing.assert_allclose(actual.m_as(units), expected, atol=1e-12, rtol=2e-10)


def test_no_contrast_recovers_oblique_incident_and_plot():
    """In a matched medium the particle leaves an oblique wave unchanged."""
    direction = np.array([0.6, 0., 0.8])
    source = PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=[direction], electric_fields=np.array([[0.8, 0., -0.6]]) * ureg.V / ureg.m)
    particle = Sphere(diameter=400 * ureg.nm, material=1.33, medium=1.33, position=[40, 30, -50] * ureg.nm)
    x, z = np.meshgrid(np.linspace(-300, 300, 5), np.linspace(-300, 300, 4))
    positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nm
    simulation = Simulation(scatterer=particle, source=source)
    result = simulation.fields(positions=positions)
    incident = simulation.fields(positions=positions, kind="incident")
    np.testing.assert_allclose(result.electric.magnitude, incident.electric.magnitude, atol=2e-10)
    np.testing.assert_allclose(result.magnetic.magnitude, incident.magnetic.magnitude, atol=2e-12)
    figure = result.plot(field="electric", component="x", part="phase", show=False)
    assert len(figure.data) == 1 and len(figure.layout.shapes) == 1
    with pytest.raises(ValueError, match="outside"):
        simulation.fields(positions=positions, kind="scattered")


@pytest.mark.parametrize("coated", [False, True])
def test_focused_fields_converge(coated):
    """Resolve a displaced, circularly polarized beam at three quadratures."""
    particle = (CoreShell(core_diameter=220 * ureg.nm, shell_thickness=80 * ureg.nm, core_material=1.65 + 0.02j, shell_material=1.45, medium=1.33, position=[60, -35, 40] * ureg.nm) if coated else Sphere(diameter=380 * ureg.nm, material=1.65 + 0.02j, medium=1.33, position=[60, -35, 40] * ureg.nm))
    beam = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=2 * ureg.mW, polarization=LeftCircular())
    simulation = Simulation(scatterer=particle, source=beam)
    positions = np.array([[70, -20, 50], [150, -15, 70], [420, 40, 150]]) * ureg.nm
    results = [simulation.fields(positions=positions, polar_samples=n, azimuth_samples=2*n) for n in (4, 8, 16)]
    for name in ("electric", "magnetic"):
        vectors = [getattr(result, name).magnitude for result in results]
        coarse = np.linalg.norm(vectors[0] - vectors[2]) / np.linalg.norm(vectors[2])
        fine = np.linalg.norm(vectors[1] - vectors[2]) / np.linalg.norm(vectors[2])
        assert fine < coarse
        assert fine < 2e-4


def test_coherent_scattered_fields_and_index_matched_shell():
    """Coherent superposition preserves total = incident + scattered outside."""
    source = PlaneWaveSuperposition(wavelength=600 * ureg.nm, directions=[[0, 0, 1], [0, 0, -1]], electric_fields=np.array([[1., 0, 0], [0.4j, 0, 0]]) * ureg.V / ureg.m)
    particle = CoreShell(core_diameter=200 * ureg.nm, shell_thickness=70 * ureg.nm, core_material=1.5, shell_material=1.33, medium=1.33)
    points = np.array([[300., 40., 20.], [70., -300., 100.]]) * ureg.nm
    simulation = Simulation(scatterer=particle, source=source)
    total, incident, scattered = (simulation.fields(positions=points, kind=kind) for kind in ("total", "incident", "scattered"))
    np.testing.assert_allclose(total.electric.magnitude, incident.electric.magnitude + scattered.electric.magnitude, atol=1e-11)
    np.testing.assert_allclose(total.magnetic.magnitude, incident.magnetic.magnitude + scattered.magnetic.magnitude, atol=1e-13)


def test_position_set_through_simulation():
    """Position paths preserve coordinates and agree with scalar calculations."""
    from PyMieSim import Photodiode, PositionSet
    path = PositionSet.line(start=[-50, 0, 0] * ureg.nm, stop=[50, 0, 0] * ureg.nm, samples=3)
    source = Gaussian(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, waist=150 * ureg.nm, optical_power=1 * ureg.mW)
    detector = Photodiode(numerical_aperture=0.25, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=64)
    particle = Sphere(diameter=100 * ureg.nm, material=1.59, medium=1., position=path)
    result = Simulation(scatterer=particle, source=source, detector=detector).run("coupling")
    assert result.dims == ("scatterer:x",)
    np.testing.assert_allclose(result.coords["scatterer:x"], path.coordinates[:, 0].m_as("meter"))
    expected = []
    for position in path.coordinates:
        particle = Sphere(diameter=100 * ureg.nm, material=1.59, medium=1., position=position)
        expected.append(Simulation(scatterer=particle, source=source, detector=detector).run("coupling").quantity.m_as("watt"))
    np.testing.assert_allclose(result.quantity.m_as("watt"), expected, rtol=2e-12)


def test_scattered_nearfield_complex_farfield_limit():
    """The outgoing near field converges to the same complex far field."""
    particle = Sphere(diameter=380 * ureg.nm, material=1.65 + 0.02j, medium=1.33)
    beam = PlaneWave(wavelength=620 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    simulation = Simulation(scatterer=particle, source=beam)
    elevation, azimuth = 0.26, 0.67
    direction = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    elevation_basis = np.array([-np.sin(elevation) * np.cos(azimuth), -np.sin(elevation) * np.sin(azimuth), np.cos(elevation)])
    azimuth_basis = np.array([-np.sin(azimuth), np.cos(azimuth), 0])
    distance = 1000 * ureg.um
    electric = simulation.fields(positions=direction * distance, kind="scattered").electric.m_as("V/m")
    near = np.array([electric @ elevation_basis, electric @ azimuth_basis])
    far = np.array([value.m_as("V/m")[0] for value in simulation.farfields(phi=[elevation] * ureg.radian, theta=[azimuth] * ureg.radian, distance=distance).electric])
    np.testing.assert_allclose(near, far, rtol=1e-3, atol=1e-8)


def test_focused_field_convergence_diagnostic():
    """Report independently computed successive complex-field changes."""
    particle = Sphere(diameter=300 * ureg.nm, material=1.5, medium=1.33)
    beam = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=1 * ureg.mW, polarization=0 * ureg.degree)
    simulation = Simulation(source=beam, scatterer=particle)
    points = [[0, 0, 0], [300, 70, 50]] * ureg.nm
    result = simulation.field_convergence(positions=points, resolutions=((2, 4), (4, 8), (8, 16)))
    assert result.electric_relative_change.shape == (2,)
    assert result.magnetic_relative_change.shape == (2,)
    assert result.electric_relative_change[1] < result.electric_relative_change[0]
    assert result.magnetic_relative_change[1] < result.magnetic_relative_change[0]
    with pytest.raises(ValueError, match="strictly increase"):
        simulation.field_convergence(positions=points, resolutions=((4, 8), (8, 8)))


@pytest.mark.parametrize("coated", [False, True])
def test_small_sphere_complex_farfield_matches_dipole_reference(coated):
    """The signed complex far field approaches the electrostatic dipole limit.

    This independent Rayleigh-limit reference combines the static coated-sphere
    polarizability with the radiated electric dipole field. The unit vectors
    follow increasing elevation and increasing azimuth, respectively.
    """
    host = 1.33
    core = 1.65 + 0.02j
    shell = 1.45
    wavelength = 620 * ureg.nm
    source = PlaneWave(wavelength=wavelength, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    elevation, azimuth = 0.26, 0.67
    direction = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    basis = np.array([[-np.sin(elevation) * np.cos(azimuth), -np.sin(elevation) * np.sin(azimuth), np.cos(elevation)], [-np.sin(azimuth), np.cos(azimuth), 0]])
    incident = np.array([0.6, 0.8j, 0])
    wave_number = 2 * np.pi * host / wavelength.m_as("meter")
    radius_distance = 1e-3
    errors = []
    for radius_nm in (8, 4, 2):
        radius = radius_nm * ureg.nm
        if coated:
            core_fraction = 0.6**3
            eps_core, eps_shell, eps_host = core**2, shell**2, host**2
            numerator = (eps_shell - eps_host) * (eps_core + 2 * eps_shell) + core_fraction * (eps_core - eps_shell) * (eps_host + 2 * eps_shell)
            denominator = (eps_shell + 2 * eps_host) * (eps_core + 2 * eps_shell) + 2 * core_fraction * (eps_shell - eps_host) * (eps_core - eps_shell)
            polarizability = radius.m_as("meter")**3 * numerator / denominator
            particle = CoreShell(core_diameter=1.2 * radius, shell_thickness=0.4 * radius, core_material=core, shell_material=shell, medium=host)
        else:
            polarizability = radius.m_as("meter")**3 * (core**2 - host**2) / (core**2 + 2 * host**2)
            particle = Sphere(diameter=2 * radius, material=core, medium=host)
        expected = wave_number**2 * polarizability * np.exp(1j * wave_number * radius_distance) / radius_distance * basis @ (incident - direction * np.dot(direction, incident))
        simulation = Simulation(scatterer=particle, source=source)
        actual = np.array([field.m_as("V/m")[0] for field in simulation.farfields(phi=[elevation] * ureg.radian, theta=[azimuth] * ureg.radian, distance=radius_distance * ureg.m).electric])
        errors.append(np.linalg.norm(actual - expected) / np.linalg.norm(expected))
    assert errors[1] < errors[0] * 0.35
    assert errors[2] < errors[1] * 0.35
    assert errors[2] < 2e-4


@pytest.mark.parametrize("coated", [False, True])
def test_displaced_focused_complex_nearfield_farfield_limit(coated):
    """Both signed components agree at large radius for displaced particles."""
    particle = (CoreShell(core_diameter=220 * ureg.nm, shell_thickness=80 * ureg.nm, core_material=1.65 + 0.02j, shell_material=1.45, medium=1.33, position=[60, -35, 40] * ureg.nm) if coated else Sphere(diameter=380 * ureg.nm, material=1.65 + 0.02j, medium=1.33, position=[60, -35, 40] * ureg.nm))
    beam = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=2 * ureg.mW, polarization=LeftCircular())
    simulation = Simulation(scatterer=particle, source=beam)
    elevation, azimuth = 0.26, 0.67
    direction = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    basis = np.array([[-np.sin(elevation) * np.cos(azimuth), -np.sin(elevation) * np.sin(azimuth), np.cos(elevation)], [-np.sin(azimuth), np.cos(azimuth), 0]])
    distance = 1000 * ureg.um
    near = simulation.fields(positions=direction * distance, kind="scattered", polar_samples=16, azimuth_samples=32).electric.m_as("V/m")
    far = np.array([field.m_as("V/m")[0] for field in simulation.farfields(phi=[elevation] * ureg.radian, theta=[azimuth] * ureg.radian, distance=distance).electric])
    np.testing.assert_allclose(basis @ near, far, rtol=5e-4)


@pytest.mark.parametrize("coated", [False, True])
def test_focused_fields_approach_electrostatic_reference(coated):
    """Displaced tiny spheres converge to independently solved electrostatics.

    Static potential coefficients follow the continuity of potential and
    normal displacement at both spherical interfaces. The nonmagnetic static
    H field approaches the incident H. This is a small-particle limit, not a
    full-size independent focused-field benchmark.
    """
    host, core, shell = 1.33, 1.65 + 0.02j, 1.45
    center = np.array([70., -45., 80.]) * ureg.nm
    source = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=1 * ureg.mW, polarization=LeftCircular())
    offsets = np.array([[0.15, 0.1, 0.12], [0.75, 0.1, 0.1], [1.4, 0.3, 0.2]])
    errors_e, errors_h = [], []
    for radius_nm in (8, 4, 2):
        radius = radius_nm * ureg.nm
        if coated:
            fraction = 0.6**3
            eps_core, eps_shell, eps_host = core**2, shell**2, host**2
            matrix = np.array([[1, -1, -1 / fraction, 0], [eps_core, -eps_shell, 2 * eps_shell / fraction, 0], [0, 1, 1, -1], [0, eps_shell, -2 * eps_shell, 2 * eps_host]], dtype=complex)
            coefficients = np.linalg.solve(matrix, [0, 0, 1, eps_host])
            particle = CoreShell(core_diameter=1.2 * radius, shell_thickness=0.4 * radius, core_material=core, shell_material=shell, medium=host, position=center)
        else:
            effective = (core**2 - host**2) / (core**2 + 2 * host**2)
            coefficients = np.array([3 * host**2 / (core**2 + 2 * host**2), 3 * host**2 / (core**2 + 2 * host**2), 0, -effective])
            particle = Sphere(diameter=2 * radius, material=core, medium=host, position=center)
        simulation = Simulation(scatterer=particle, source=source)
        incident = simulation.fields(positions=center, kind="incident", polar_samples=8, azimuth_samples=16)
        actual = simulation.fields(positions=center + offsets * radius, polar_samples=8, azimuth_samples=16)
        electric_origin = incident.electric.m_as("V/m")
        magnetic_origin = incident.magnetic.m_as("A/m")
        expected = []
        for offset in offsets:
            distance = np.linalg.norm(offset)
            if distance < 0.6 or not coated and distance < 1:
                coefficient_a, coefficient_b = coefficients[0], 0
            elif distance < 1:
                coefficient_a, coefficient_b = coefficients[1], coefficients[2]
            else:
                coefficient_a, coefficient_b = 1, coefficients[3]
            normal = offset / distance
            expected.append(coefficient_a * electric_origin + coefficient_b / distance**3 * (electric_origin - 3 * normal * (normal @ electric_origin)))
        expected = np.asarray(expected)
        errors_e.append(np.linalg.norm(actual.electric.m_as("V/m") - expected) / np.linalg.norm(expected))
        errors_h.append(np.linalg.norm(actual.magnetic.m_as("A/m") - magnetic_origin) / (np.sqrt(len(offsets)) * np.linalg.norm(magnetic_origin)))
    assert errors_e[2] < errors_e[1] < errors_e[0]
    assert errors_h[2] < errors_h[1] < errors_h[0]
    assert errors_e[2] < 0.05 and errors_h[2] < 0.05


@pytest.mark.parametrize("coated", [False, True])
@pytest.mark.parametrize("kind", ["total", "scattered"])
def test_native_vector_field_matches_component_api(coated, kind):
    """The batched E/H kernel preserves every complex Cartesian component."""
    particle = (CoreShell(core_diameter=200 * ureg.nm, shell_thickness=100 * ureg.nm, core_material=1.5 + 0.02j, shell_material=2., medium=1.33) if coated else Sphere(diameter=400 * ureg.nm, material=1.5 + 0.02j, medium=1.33))
    source = PlaneWave(wavelength=600 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    setup = Setup(scatterer=particle, source=source)
    points = np.array([[0, 0, 0], [30, 20, 25], [130, 30, -10], [300, -70, 40]]) * ureg.nm
    electric, magnetic = setup.get_electromagnetic_nearfields(*points.T, kind)
    component_method = setup.get_total_nearfields if kind == "total" else setup.get_scattered_nearfields
    for vector, components, units in ((electric, ("Ex", "Ey", "Ez"), "V/m"), (magnetic, ("Hx", "Hy", "Hz"), "A/m")):
        expected = np.column_stack([component_method(*points.T, component).m_as(units) for component in components])
        np.testing.assert_allclose(vector.m_as(units), expected, rtol=2e-13, atol=1e-14)


@pytest.mark.parametrize("coated", [False, True])
def test_reinitializing_particle_invalidates_internal_field_coefficients(coated):
    """Reusing a particle at another wavelength agrees with a fresh particle."""
    geometry = dict(core_diameter=220 * ureg.nm, shell_thickness=80 * ureg.nm, core_material=1.65 + 0.02j, shell_material=1.45, medium=1.33) if coated else dict(diameter=380 * ureg.nm, material=1.65 + 0.02j, medium=1.33)
    particle_type = CoreShell if coated else Sphere
    particle = particle_type(**geometry)
    source_first = PlaneWave(wavelength=620 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    source_second = PlaneWave(wavelength=640 * ureg.nm, polarization=PolarizationState(jones_vector=[0.6, 0.8j]), amplitude=1 * ureg.V / ureg.m)
    points = np.array([[0, 0, 0], [30, 20, 25], [130, 30, -10], [300, -70, 40]]) * ureg.nm
    first = Setup(scatterer=particle, source=source_first)
    first.get_electromagnetic_nearfields(*points.T, 'total')
    second = Setup(scatterer=particle, source=source_second)
    fresh = Setup(scatterer=particle_type(**geometry), source=source_second)
    for observed, expected in zip(second.get_electromagnetic_nearfields(*points.T, 'total'), fresh.get_electromagnetic_nearfields(*points.T, 'total')):
        np.testing.assert_allclose(observed.magnitude, expected.magnitude, rtol=2e-13, atol=1e-14)
