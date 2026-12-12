"""Angular Mueller response, Stokes handedness and absolute normalization."""

import matplotlib.pyplot as plt
import numpy as np
import pytest
from PyMieSim import (
    CoreShell, Experiment, Gaussian, GaussianPlaneWave, InfiniteCylinder, MuellerMatrix,
    PhotodiodeSet, PlaneWave, PlaneWaveSet, PolarizationState, Simulation, Sphere, SphereSet,
    ThreeLayerSphere, ureg,
)
from PyMieSim.single.setup import Setup


def source(*, wavelength=600, polarization=0 * ureg.degree):
    """Return a unit-amplitude plane wave at a vacuum wavelength in nm."""
    return PlaneWave(wavelength=wavelength * ureg.nm, polarization=polarization, amplitude=1 * ureg.volt / ureg.meter)


def sphere(*, diameter=400):
    """Return an absorbing sphere with diameter in nm in a transparent medium."""
    return Sphere(diameter=diameter * ureg.nm, material=1.6 + 0.04j, medium=1.33)


@pytest.fixture(params=["homogeneous", "one_shell", "two_shells"])
def simulation(request):
    """Exercise all three spherical geometries with the same illumination."""
    if request.param == "homogeneous":
        particle = sphere()
    elif request.param == "one_shell":
        particle = CoreShell(core_diameter=240 * ureg.nm, shell_thickness=70 * ureg.nm,
                             core_material=1.7, shell_material=1.5, medium=1.33)
    else:
        particle = ThreeLayerSphere(
            core_diameter=200 * ureg.nm, inner_shell_thickness=25 * ureg.nm, outer_shell_thickness=45 * ureg.nm,
            core_material=2.4, inner_shell_material=1.45, outer_shell_material=2.05, medium=1.33,
        )
    return Simulation(source=source(), scatterer=particle)


def test_matrix_symmetry_and_partial_polarization(simulation):
    """A nondepolarizing sphere preserves the Stokes cone boundary."""
    response = simulation.mueller_matrix(sampling=37)
    assert isinstance(response, MuellerMatrix)
    matrix = response.matrix.magnitude
    assert response.shape == matrix.shape == (37, 4, 4)
    np.testing.assert_array_equal(matrix[:, :2, 2:], 0)
    np.testing.assert_array_equal(matrix[:, 2:, :2], 0)
    np.testing.assert_array_equal(matrix[:, 0, 0], matrix[:, 1, 1])
    np.testing.assert_array_equal(matrix[:, 0, 1], matrix[:, 1, 0])
    np.testing.assert_array_equal(matrix[:, 2, 2], matrix[:, 3, 3])
    np.testing.assert_array_equal(matrix[:, 2, 3], -matrix[:, 3, 2])
    np.testing.assert_allclose(response.M11.magnitude**2, (response.M12**2 + response.M33**2 + response.M34**2).magnitude, rtol=2e-13)
    for vector in ([1, 0, 0, 0], [1, 0.3, -0.5, 0.2], [1, 0, 0, 1]):
        np.testing.assert_allclose(response.apply(stokes=vector).magnitude, matrix @ vector, atol=1e-14)
    relative = simulation.mueller_matrix(sampling=37, normalization="relative")
    np.testing.assert_allclose(relative.matrix.magnitude, matrix / matrix[:, :1, :1], atol=2e-14)


@pytest.mark.parametrize("samples", [32, 64])
def test_integrals_and_units(simulation, samples):
    """Integrate M11 in solid angle to recover Csca, unit probability and signed g."""
    cosine, weights = np.polynomial.legendre.leggauss(samples)
    angles = np.arccos(cosine) * ureg.radian
    differential = simulation.mueller_matrix(angles=angles, normalization="differential_cross_section")
    phase = simulation.mueller_matrix(angles=angles, normalization="phase_function")
    area = 2 * np.pi * weights @ differential.M11.m_as("m**2/sr")
    probability = phase.M11.m_as("1/sr")
    np.testing.assert_allclose(area, simulation.run("Csca").to("m**2").magnitude, rtol=2e-12)
    np.testing.assert_allclose(2 * np.pi * weights @ probability, 1, rtol=2e-12)
    np.testing.assert_allclose(2 * np.pi * weights @ (cosine * probability), simulation.run("g").magnitude, rtol=2e-12)
    power = differential.apply(stokes=[1, 0, 0, 0] * ureg.watt / ureg.meter**2)
    np.testing.assert_allclose(power.m_as("W/sr")[:, 0], differential.M11.magnitude, atol=0)


@pytest.mark.parametrize("phase", [1., 1j, -1j])
def test_signed_conversion_against_complex_farfields(phase):
    """Check U and V signs for a nontrivial local Jones pair at zero azimuth."""
    # The local perpendicular projection of a lab input at azimuth zero is -Ey.
    polarization = PolarizationState(jones_vector=[1 / np.sqrt(5), -2 * phase / np.sqrt(5)])
    illuminated = Simulation(scatterer=sphere(), source=source(polarization=polarization))
    angles = np.array([43., 79., 128.]) * ureg.degree
    distance = 2 * ureg.mm
    parallel, perpendicular = illuminated.get_farfields(
        phi=90 * ureg.degree - angles, theta=np.zeros(3) * ureg.degree, distance=distance,
    )
    scale = 2 * np.pi * 1.33 * (distance / (600 * ureg.nm)).m_as("")
    first, second = parallel.magnitude * scale, perpendicular.magnitude * scale
    correlation = first * second.conj()
    expected = np.stack((abs(first)**2 + abs(second)**2, abs(first)**2 - abs(second)**2,
                         2 * correlation.real, -2 * correlation.imag), axis=-1)
    response = Simulation(scatterer=sphere(), source=source()).mueller_matrix(angles=angles)
    assert np.max(abs(response.M34.magnitude)) > 1e-3
    predicted = response.apply(stokes=[1, -0.6, 0.8 * phase.real, 0.8 * phase.imag])
    np.testing.assert_allclose(predicted.magnitude, expected, rtol=2e-12, atol=2e-14)


def test_rayleigh_limit():
    """Unpolarized dipole scattering is perpendicular at 90 degrees."""
    particle = Sphere(diameter=1 * ureg.nm, material=1.5, medium=1.)
    response = Simulation(scatterer=particle, source=source()).mueller_matrix(sampling=3, normalization="relative")
    np.testing.assert_allclose(response.M12.magnitude, [0, -1, 0], atol=1e-8)
    np.testing.assert_allclose(response.M33.magnitude, [1, 0, -1], atol=1e-5)


def test_cartesian_order_and_detector_independence():
    """Check wavelength and diameter ordering with a reversed, nonuniform angular grid."""
    wavelengths = [510, 630]
    diameters = [80, 300, 450]
    experiment = Experiment(
        source_set=PlaneWaveSet(wavelength=wavelengths * ureg.nm, polarization=0 * ureg.degree,
                                amplitude=1 * ureg.volt / ureg.meter),
        scatterer_set=SphereSet(diameter=diameters * ureg.nm, material=1.6 + 0.04j, medium=1.33),
        detector_set=PhotodiodeSet(numerical_aperture=0.25, sampling=64, phi_offset=[10, 70] * ureg.degree,
                                   gamma_offset=0 * ureg.degree),
    )
    angles = np.array([10, 25, 155, 180])[::-1] * ureg.degree
    response = experiment.mueller_matrix(angles=angles, normalization="phase_function")
    assert response.dims == ("source:wavelength", "scatterer:diameter", "scattering_angle")
    assert response.shape == (2, 3, 4, 4, 4)
    np.testing.assert_allclose(response.coords["scatterer:diameter"].m_as("nm"), diameters)
    for row, wavelength in enumerate(wavelengths):
        for column, diameter in enumerate(diameters):
            single = Simulation(scatterer=sphere(diameter=diameter), source=source(wavelength=wavelength))
            expected = single.mueller_matrix(angles=angles, normalization="phase_function")
            np.testing.assert_allclose(response.matrix.magnitude[row, column], expected.matrix.magnitude, atol=1e-14)


def test_representation_and_illumination():
    """Plane-wave approximations share the scattering matrix regardless of incident power."""
    setup = Setup(scatterer=sphere(), source=source())
    response = setup.get_representation("mueller", angles=90 * ureg.degree)
    beam = GaussianPlaneWave(wavelength=600 * ureg.nm, polarization=32 * ureg.degree,
                             optical_power=5 * ureg.mW, numerical_aperture=0.3)
    result = Simulation(scatterer=sphere(), source=beam).mueller_matrix(angles=[90] * ureg.degree)
    assert response.shape == (1, 4, 4)
    np.testing.assert_allclose(response.matrix.magnitude, result.matrix.magnitude)
    for figure, count in [(result.plot(show=False), 4), (result.plot_matrix(show=False), 16)]:
        assert len(figure.axes) == count
        plt.close(figure)


def test_unsupported_models():
    """A cylindrical or focused-beam response needs a different optical model."""
    cylinder = InfiniteCylinder(diameter=100 * ureg.nm, material=1.6, medium=1.33)
    beam = Gaussian(wavelength=600 * ureg.nm, waist=2 * ureg.um, polarization=0 * ureg.degree, optical_power=1 * ureg.mW)
    for particle, illumination in ((cylinder, source()), (sphere(), beam)):
        with pytest.raises(ValueError, match="spherical particle"):
            Simulation(scatterer=particle, source=illumination).mueller_matrix()


def test_zero_scattering_and_validation():
    """Preserve undefined normalized entries and reject unphysical inputs."""
    matched = ThreeLayerSphere(
        core_diameter=200 * ureg.nm, inner_shell_thickness=25 * ureg.nm, outer_shell_thickness=45 * ureg.nm,
        core_material=1.33, inner_shell_material=1.33, outer_shell_material=1.33, medium=1.33,
    )
    simulation = Simulation(scatterer=matched, source=source())
    for normalization in ("relative", "phase_function"):
        assert np.isnan(simulation.mueller_matrix(normalization=normalization).matrix.magnitude).all()
    for options in (dict(angles=[10]), dict(angles=[5] * ureg.nm), dict(angles=[np.nan] * ureg.degree), dict(angles=[-3] * ureg.degree), dict(angles=[181] * ureg.degree), dict(sampling=1),
                    dict(angles=[30] * ureg.degree, sampling=2), dict(angles=[[1]] * ureg.degree),
                    dict(normalization="unknown"), dict(angles=[] * ureg.degree)):
        with pytest.raises(ValueError):
            simulation.mueller_matrix(**options)
    for invalid in ([1, 2], [1, 0, 0, 2], [-1, 0, 0, 0], [1, 0, np.nan, 0], [1, 1j, 0, 0]):
        with pytest.raises(ValueError):
            simulation.mueller_matrix().apply(stokes=invalid)


@pytest.mark.parametrize("unit,endpoint", [(ureg.degree, 180), (ureg.radian, np.pi)])
def test_backscatter_rounding(unit, endpoint):
    """Retain the backscatter endpoint when it is represented in single precision."""
    simulation = Simulation(scatterer=sphere(), source=source())
    result = simulation.mueller_matrix(angles=np.array([endpoint], dtype=np.float32) * unit)
    expected = simulation.mueller_matrix(angles=180 * ureg.degree)
    np.testing.assert_array_equal(result.matrix.magnitude, expected.matrix.magnitude)


def test_exact_matching_distinguished_from_weak_scattering():
    """Only exactly matched particles have an undefined phase matrix."""
    for particle in (
        Sphere(diameter=250 * ureg.nm, material=1.33, medium=1.33),
        CoreShell(core_diameter=160 * ureg.nm, shell_thickness=45 * ureg.nm, core_material=1.33, shell_material=1.33, medium=1.33),
    ):
        simulation = Simulation(scatterer=particle, source=source())
        assert np.all(simulation.mueller_matrix().matrix.magnitude == 0)
        assert np.isnan(simulation.mueller_matrix(normalization="relative").matrix.magnitude).all()
        assert np.isnan(simulation.mueller_matrix(normalization="phase_function").matrix.magnitude).all()
    weak = Sphere(diameter=250 * ureg.nm, material=1.33 + 1e-8, medium=1.33)
    result = Simulation(scatterer=weak, source=source()).mueller_matrix(normalization="relative")
    np.testing.assert_allclose(result.M11.magnitude, 1)
