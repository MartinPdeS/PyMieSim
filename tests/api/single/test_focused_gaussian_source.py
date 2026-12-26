"""Public contracts for the waist-defined Gaussian source."""

if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from PyMieSim import FocusedGaussian, Gaussian, GaussianPlaneWave, GaussianPlaneWaveSet, GaussianSet, InfiniteCylinder, IntegratingSphere, PolarizationState, Simulation, Sphere, ureg


@pytest.fixture
def parameters():
    """Return a fresh set of unit-bearing source inputs per test."""
    return dict(
        wavelength=620 * ureg.nanometer,
        waist=320 * ureg.nanometer,
        optical_power=2 * ureg.milliwatt,
        polarization=31 * ureg.degree,
    )


def sampled_fields(*, source, diameter_nm=830, medium_index=1.33, position=None):
    """Sample both complex field components in asymmetric directions, in V/m."""
    sphere = Sphere(diameter=diameter_nm * ureg.nanometer, material=1.62, medium=medium_index, position=position)
    fields = Simulation(source=source, scatterer=sphere).farfields(
        phi=[-17, 28, 63] * ureg.degree,
        theta=[7, 85, 143] * ureg.degree,
        distance=1 * ureg.millimeter,
    ).electric
    return np.array([component.m_as("volt/meter") for component in fields])


def test_equivalent_units(parameters):
    """Equivalent input units give the same physical properties and fields."""
    beam = Gaussian(**parameters)
    converted = Gaussian(
        wavelength=0.62 * ureg.micrometer,
        waist=0.32 * ureg.micrometer,
        optical_power=0.002 * ureg.watt,
        polarization=np.deg2rad(31) * ureg.radian,
    )
    for name in ("waist", "wavelength", "optical_power"):
        quantity = parameters[name]
        assert getattr(converted, name).m_as(quantity.units) == pytest.approx(quantity.magnitude)
    np.testing.assert_allclose(sampled_fields(source=converted), sampled_fields(source=beam), rtol=2e-11, atol=0)


def test_particle_position_units_and_default(parameters):
    """Expose the signed position in length units and preserve the centered default."""
    beam = Gaussian(**parameters)
    geometry = dict(diameter=830 * ureg.nanometer, material=1.62, medium=1.33)
    np.testing.assert_array_equal(Sphere(**geometry).position.m_as("meter"), np.zeros(3))
    positions = ureg.Quantity(np.array([0.3, 0, -0.2, 0, 0.1])[::-2], "micrometer")
    displaced = Sphere(**geometry, position=positions)
    with pytest.raises(TypeError):
        Gaussian(**parameters, particle_position=positions)
    positions.magnitude[:] = 0
    np.testing.assert_allclose(displaced.position.m_as("nanometer"), [100, -200, 300])
    np.testing.assert_array_equal(sampled_fields(source=beam), sampled_fields(source=beam, position=positions))



@pytest.mark.parametrize(
    "position",
    [
        [1, 2, 3],
        [1, 2, 3] * ureg.second,
        1 * ureg.meter,
        [1, 2] * ureg.meter,
        [[1, 2, 3]] * ureg.meter,
        [0, np.inf, np.nan] * ureg.meter,
        [0, 1j, 0] * ureg.meter,
    ],
)
def test_particle_position_requires_finite_length_vector(position):
    """Reject missing units, incompatible dimensions, invalid shape, and nonfinite coordinates."""
    with pytest.raises((ValueError, TypeError)):
        Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33, position=position)


@pytest.mark.parametrize("name,unit", [("wavelength", "nm"), ("waist", "nm"), ("optical_power", "mW")])
@pytest.mark.parametrize("value", [0, -1, np.inf, np.nan])
def test_invalid_physical_values(parameters, name, unit, value):
    """Lengths and optical power must be positive finite scalars."""
    parameters[name] = value * ureg(unit)
    with pytest.raises(ValueError):
        Gaussian(**parameters)


@pytest.mark.parametrize("value", [320, 320 * ureg.second, [320, 640] * ureg.nanometer])
def test_waist_requires_scalar_length(parameters, value):
    """Reject missing units, incompatible dimensions, and vector waists."""
    parameters["waist"] = value
    with pytest.raises((ValueError, TypeError)):
        Gaussian(**parameters)


def test_zero_polarization(parameters):
    """A zero Jones vector cannot define a beam carrying finite power."""
    parameters["polarization"] = PolarizationState(jones_vector=[0j, 0j])
    with pytest.raises(ValueError, match="polarization"):
        Gaussian(**parameters)


def test_jones_vector_normalization_and_phase(parameters):
    """Scaling a Jones state preserves its phase and leaves power under source control."""
    vector = np.array([1.0, 0.4j])
    parameters["polarization"] = PolarizationState(jones_vector=vector)
    reference = sampled_fields(source=Gaussian(**parameters))
    parameters["polarization"] = PolarizationState(jones_vector=3j * vector)
    np.testing.assert_allclose(sampled_fields(source=Gaussian(**parameters)), 1j * reference, rtol=1e-12, atol=0)


def test_optical_power_scaling(parameters):
    """Quadrupling source power doubles the complex fields and quadruples collected power."""
    fields, powers = [], []
    for factor in (1, 4):
        beam = Gaussian(**(parameters | {"optical_power": factor * parameters["optical_power"]}))
        fields.append(sampled_fields(source=beam))
        simulation = Simulation(
            source=beam,
            scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33),
            detector=IntegratingSphere(sampling=256),
        )
        powers.append(simulation.run("coupling").quantity.m_as("watt"))
    assert powers[0] > 0
    np.testing.assert_allclose(fields[1], 2 * fields[0], rtol=1e-12, atol=0)
    assert powers[1] == pytest.approx(4 * powers[0], rel=1e-12, abs=0)


def test_reused_source_tracks_medium_and_expansion_order(parameters):
    """A reused beam matches a fresh expansion as sphere size and host index change."""
    reused = Gaussian(**parameters)
    for diameter, medium in [(280, 1.33), (1800, 1.33), (410, 1.33), (410, 1.0), (410, 1.33)]:
        configuration = dict(diameter_nm=diameter, medium_index=medium)
        fresh = sampled_fields(source=Gaussian(**parameters), **configuration)
        np.testing.assert_allclose(sampled_fields(source=reused, **configuration), fresh, rtol=2e-12, atol=0)


def test_plane_wave_observables_unavailable(parameters):
    """Plane-wave cross sections and amplitude functions reject focused illumination."""
    simulation = Simulation(
        source=Gaussian(**parameters),
        scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33),
    )
    for measure in ("Qsca", "Csca"):
        assert measure not in simulation.available_measures
        with pytest.raises(ValueError, match=measure):
            simulation.run(measure)
    with pytest.raises(ValueError, match="get_farfields"):
        simulation.s1s2(angles=[45] * ureg.degree).amplitudes


@pytest.mark.parametrize("field_type", ["incident", "scattered", "total"])
def test_nearfields_reject_focused_source(parameters, field_type):
    """Each near-field route reports the supported focused-beam domain."""
    simulation = Simulation(
        source=Gaussian(**parameters),
        scatterer=Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33),
    )
    with pytest.raises(ValueError, match="Gaussian"):
        simulation.nearfields().compute("Ex", type=field_type, sampling=3)


def test_unsupported_geometry(parameters):
    """A cylinder cannot silently use the plane-wave solver for a focused beam."""
    cylinder = InfiniteCylinder(diameter=300 * ureg.nanometer, material=1.62, medium=1.33)
    with pytest.raises(ValueError, match="homogeneous Sphere"):
        Simulation(source=Gaussian(**parameters), scatterer=cylinder)


def test_phase_function_matches_angle_sampled_fields(parameters):
    """The structured phase pattern agrees with intensities at three asymmetric mesh points."""
    sphere = Sphere(diameter=830 * ureg.nanometer, material=1.62, medium=1.33)
    simulation = Simulation(source=Gaussian(**parameters), scatterer=sphere)
    phase_function = simulation.spf(sampling=13).SPF
    # The 13-point mesh spans elevations [-90, 90] and azimuths [-180, 180] in degrees.
    fields = simulation.farfields(
        phi=[-30, 15, 60] * ureg.degree, theta=[30, 120, -60] * ureg.degree, distance=1 * ureg.meter
    ).electric
    intensity = sum(abs(field.m_as("volt/meter")) ** 2 for field in fields)
    samples = phase_function[[4, 7, 10], [7, 10, 4]]
    np.testing.assert_allclose(samples / samples[0], intensity / intensity[0], rtol=1e-12, atol=0)


def test_gaussian_source_names_select_explicit_models(parameters):
    """The historical NA keyword cannot silently select waist-defined GLMT scattering."""
    assert FocusedGaussian is Gaussian
    assert GaussianSet is not GaussianPlaneWaveSet
    assert Gaussian is not GaussianPlaneWave
    approximation = parameters.copy()
    approximation.pop("waist")
    approximation["numerical_aperture"] = 0.3
    with pytest.raises(TypeError):
        Gaussian(**approximation)
    with pytest.raises(TypeError):
        GaussianPlaneWave(**parameters)
