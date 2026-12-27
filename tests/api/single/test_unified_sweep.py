"""Unified scalar and Cartesian sweep simulation API."""

from concurrent.futures import CancelledError
import numpy as np
import pytest
from PyMieSim import CoreShell, CoherentMode, Gaussian, GaussianPlaneWave, InfiniteCylinder, LabeledArray, Photodiode, PlaneWave, Simulation, Sphere, Sweep, ThreeLayerSphere, ureg
from PyMieSim.experiment.setup import Experiment
from PyMieSim.experiment.scatterer_set import SphereSet
from PyMieSim.experiment.source_set import PlaneWaveSet


def test_single_and_multiple_measures():
    """Return labeled scalar and multi-measure results with distinct units."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    simulation = Simulation(source=source, scatterer=particle)
    single = simulation.run('Qsca')
    multi = simulation.run('Qsca', 'Csca')
    assert isinstance(single, LabeledArray)
    assert single.dims == ()
    assert multi.dims == ('measure',)
    np.testing.assert_allclose(multi['Qsca'].as_numpy(), single.as_numpy())
    assert multi['Csca'].attrs['units']['Csca'] == ureg.meter**2
    with pytest.raises(KeyError):
        multi['unknown']


def test_cartesian_sweeps_match_experiment():
    """Two independent axes preserve ordering, units and the existing numerical engine."""
    wavelengths = [500, 600] * ureg.nm
    diameters = [100, 200, 300] * ureg.nm
    source = PlaneWave(wavelength=Sweep(wavelengths), polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=Sweep(diameters), material=1.5, medium=1.)
    result = Simulation(source=source, scatterer=particle).run('Qsca', 'Csca')
    source_set = PlaneWaveSet(wavelength=wavelengths, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle_set = SphereSet(diameter=diameters, material=1.5, medium=1.)
    expected = Experiment(source_set=source_set, scatterer_set=particle_set).run('Qsca', 'Csca')
    assert result.dims == ('measure', 'source:wavelength', 'scatterer:diameter')
    assert result.shape == (2, 2, 3)
    np.testing.assert_allclose(result.as_numpy(), expected.as_numpy())
    assert len(result['Qsca'].plot(x='diameter', show=False).data) == 2
    assert len(result.as_dataframe()) == 6


def test_sweep_units_and_shape_validation():
    """Equivalent length units agree, and malformed sweep axes are rejected."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    first = Sphere(diameter=Sweep([100, 200] * ureg.nm), material=1.5, medium=1.)
    second = Sphere(diameter=Sweep([0.1, 0.2] * ureg.um), material=1.5, medium=1.)
    np.testing.assert_allclose(Simulation(source=source, scatterer=first).run('Qsca').as_numpy(), Simulation(source=source, scatterer=second).run('Qsca').as_numpy())
    for value in ([], [[1, 2]], 2):
        with pytest.raises(ValueError):
            Sweep(value)


@pytest.mark.parametrize('particle_kind', ['sphere', 'coated', 'three_layer', 'cylinder'])
def test_scatterer_models_match_single_calculations(particle_kind):
    """Every supported geometry agrees with independent scalar calculations."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    sizes = [100, 200] * ureg.nm
    if particle_kind == 'sphere':
        particle = Sphere(diameter=Sweep(sizes), material=1.5, medium=1.)
        singles = [Sphere(diameter=size, material=1.5, medium=1.) for size in sizes]
    elif particle_kind == 'coated':
        particle = CoreShell(core_diameter=Sweep(sizes), shell_thickness=20 * ureg.nm, core_material=1.4, shell_material=1.6, medium=1.)
        singles = [CoreShell(core_diameter=size, shell_thickness=20 * ureg.nm, core_material=1.4, shell_material=1.6, medium=1.) for size in sizes]
    elif particle_kind == 'three_layer':
        particle = ThreeLayerSphere(core_diameter=Sweep(sizes), inner_shell_thickness=20 * ureg.nm, outer_shell_thickness=30 * ureg.nm, core_material=1.4, inner_shell_material=1.6, outer_shell_material=1.5, medium=1.)
        singles = [ThreeLayerSphere(core_diameter=size, inner_shell_thickness=20 * ureg.nm, outer_shell_thickness=30 * ureg.nm, core_material=1.4, inner_shell_material=1.6, outer_shell_material=1.5, medium=1.) for size in sizes]
    else:
        particle = InfiniteCylinder(diameter=Sweep(sizes), material=1.5, medium=1.)
        singles = [InfiniteCylinder(diameter=size, material=1.5, medium=1.) for size in sizes]
    result = Simulation(source=source, scatterer=particle).run('Qsca')
    expected = [Simulation(source=source, scatterer=single).run('Qsca').magnitude for single in singles]
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)


def test_gaussian_plane_wave_source_sweep():
    """A wavelength sweep of the Gaussian plane-wave approximation matches scalar cases."""
    wavelengths = [500, 600] * ureg.nm
    source = GaussianPlaneWave(wavelength=Sweep(wavelengths), polarization=0 * ureg.degree, numerical_aperture=.2, optical_power=1 * ureg.mW)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    result = Simulation(source=source, scatterer=particle).run('Qsca')
    expected = []
    for wavelength in wavelengths:
        single_source = GaussianPlaneWave(wavelength=wavelength, polarization=0 * ureg.degree, numerical_aperture=.2, optical_power=1 * ureg.mW)
        expected.append(Simulation(source=single_source, scatterer=particle).run('Qsca').magnitude)
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)


def test_singleton_sweep_axis_and_measure_slicing():
    """Retain explicitly requested singleton axes and update sliced metadata."""
    diameter_sweep = Sweep([100] * ureg.nm)
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    result = Simulation(source=source, scatterer=particle).run('Qsca', 'Csca')
    assert result.dims == ('measure', 'scatterer:diameter')
    assert result.shape == (2, 1)
    selected = result.isel({'measure': slice(1, None)})
    assert selected.attrs['measures'] == ('Csca',)
    assert selected['Csca'].units == ureg.meter**2
    with pytest.raises(ValueError, match='Select a measure'):
        result.mean()
    with pytest.raises(ValueError, match='Select a measure'):
        result.mean(dim='measure')


def test_sweep_progress_and_cancellation():
    """Forward chunk controls without materializing another output grid."""
    diameter_sweep = Sweep([100, 200, 300] * ureg.nm)
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    simulation = Simulation(source=source, scatterer=particle)
    updates = []
    simulation.run('Qsca', max_chunk_bytes=8, progress=lambda completed, total: updates.append((completed, total)))
    assert updates == [(1, 3), (2, 3), (3, 3)]
    with pytest.raises(CancelledError):
        simulation.run('Qsca', cancel=lambda: True)


def test_representation_sweep_handling():
    """Use the sweep Mueller implementation and reject unsupported field plots clearly."""
    diameter_sweep = Sweep([100, 200] * ureg.nm)
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    simulation = Simulation(source=source, scatterer=particle)
    assert simulation.mueller_matrix(sampling=5).shape == (2, 5, 4, 4)
    with pytest.raises(ValueError, match='single configuration'):
        simulation.farfields()


def test_farfields_sampled_and_structured_share_field_properties():
    """Single field interface preserves complex components, units and direction order."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    simulation = Simulation(source=source, scatterer=particle)
    phi = [10, 30, 60] * ureg.degree
    theta = [0, 45, 80] * ureg.degree
    fields = simulation.farfields(phi=phi, theta=theta, distance=1 * ureg.m)
    expected = simulation._single_setup().get_farfields(phi=phi, theta=theta, distance=1 * ureg.m)
    for observed, reference in zip(fields.electric, expected):
        np.testing.assert_allclose(observed.m_as('V/m'), reference.m_as('V/m'))
    np.testing.assert_allclose(fields.intensity.m_as('V**2/m**2'), sum(abs(value.m_as('V/m'))**2 for value in expected))
    assert len(fields.plot(show=False).data) == 1
    grid = simulation.farfields(sampling=5)
    assert grid.intensity.shape == (5, 5)
    with pytest.raises(ValueError, match='both'):
        simulation.farfields(phi=phi)


def test_detector_sweep_matches_scalar_coupling():
    """Unified detector sweeps preserve coupling and named axes."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    offsets = [10, 40] * ureg.degree
    offset_sweep = Sweep(offsets)
    detector = Photodiode(numerical_aperture=0.2, phi_offset=offset_sweep, gamma_offset=0 * ureg.degree, sampling=100)
    result = Simulation(source=source, scatterer=particle, detector=detector).run('coupling')
    expected = []
    for offset in offsets:
        single_detector = Photodiode(numerical_aperture=.2, phi_offset=offset, gamma_offset=0 * ureg.degree, sampling=100)
        expected.append(Simulation(source=source, scatterer=particle, detector=single_detector).run('coupling').magnitude)
    assert result.dims == ('detector:phi_offset',)
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)


def test_focused_gaussian_sphere_sweep_with_detector():
    """Reuse a scalar detector while sweeping a focused-beam sphere."""
    diameter_sweep = Sweep([100, 200] * ureg.nm)
    source = Gaussian(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, waist=1 * ureg.um, optical_power=1 * ureg.mW)
    particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    detector = Photodiode(numerical_aperture=.2, phi_offset=45 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=100)
    result = Simulation(source=source, scatterer=particle, detector=detector).run('coupling')
    expected = []
    for diameter in [100, 200] * ureg.nm:
        single = Sphere(diameter=diameter, material=1.5, medium=1.)
        expected.append(Simulation(source=source, scatterer=single, detector=detector).run('coupling').magnitude)
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)


def test_coherent_detector_sweep_matches_scalar():
    """Coherent detector rotation sweeps preserve independently evaluated power."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    rotations = [0, 30] * ureg.degree
    rotation_sweep = Sweep(rotations)
    detector = CoherentMode(mode_number='LP01', numerical_aperture=.2, phi_offset=45 * ureg.degree, gamma_offset=0 * ureg.degree, rotation=rotation_sweep, sampling=100)
    result = Simulation(source=source, scatterer=particle, detector=detector).run('coupling')
    expected = []
    for rotation in rotations:
        single_detector = CoherentMode(mode_number='LP01', numerical_aperture=.2, phi_offset=45 * ureg.degree, gamma_offset=0 * ureg.degree, rotation=rotation, sampling=100)
        expected.append(Simulation(source=source, scatterer=particle, detector=single_detector).run('coupling').magnitude)
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)


def test_ambiguous_short_axis_and_custom_weights_are_explicit():
    """Never guess an axis or silently discard user-specified detector weights."""
    source_aperture = Sweep([.1, .2])
    detector_aperture = Sweep([.1, .2])
    source = GaussianPlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, numerical_aperture=source_aperture, optical_power=1 * ureg.mW)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    detector = Photodiode(numerical_aperture=detector_aperture, phi_offset=45 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=100)
    result = Simulation(source=source, scatterer=particle, detector=detector).run('coupling')
    with pytest.raises(ValueError, match='ambiguous'):
        result.plot(x='NA', show=False)
    weighted_detector = Photodiode(numerical_aperture=.2, phi_offset=45 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=100)
    weighted_detector.angular_weights = np.zeros(100)
    diameter_sweep = Sweep([100, 200] * ureg.nm)
    swept_particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    single_source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    with pytest.raises(ValueError, match='angular weights'):
        Simulation(source=single_source, scatterer=swept_particle, detector=weighted_detector)


def test_singleton_source_aperture_sweep_retained():
    """A named one-value source aperture remains a sweep dimension."""
    aperture = Sweep([.2])
    source = GaussianPlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, numerical_aperture=aperture, optical_power=1 * ureg.mW)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    result = Simulation(source=source, scatterer=particle).run('Qsca')
    assert result.dims == ('source:numerical_aperture',)
    assert result.shape == (1,)


def test_sampled_stokes_and_s1s2():
    """Field representations use the same selected angles as the native setup."""
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=100 * ureg.nm, material=1.5, medium=1.)
    simulation = Simulation(source=source, scatterer=particle)
    phi = [10, 30, 60] * ureg.degree
    theta = [0, 45, 80] * ureg.degree
    stokes = simulation.stokes(phi=phi, theta=theta)
    reference = simulation._single_setup().get_stokes(phi=phi, theta=theta, distance=1 * ureg.m)
    for observed, expected in zip(stokes.values, reference):
        np.testing.assert_allclose(observed.magnitude, expected.magnitude)
    assert len(stokes.plot(show=False).data) == 1
    amplitudes = simulation.s1s2(angles=phi)
    reference_s1, reference_s2 = simulation._single_setup().get_s1s2(angles=phi)
    np.testing.assert_allclose(amplitudes.S1.magnitude, reference_s1.magnitude)
    np.testing.assert_allclose(amplitudes.S2.magnitude, reference_s2.magnitude)


def test_sweep_representation_and_scalar_hint():
    """Report the diameter shape and summarize the corrected configuration."""
    diameter = np.arange(1, 2001) * ureg.nm
    with pytest.raises(ValueError, match=r"scalar diameter.*\(2000,\).*Sweep\(diameter\)"):
        Sphere(diameter=diameter, material=1.5, medium=1.)
    particle = Sphere(diameter=Sweep(diameter), material=1.5, medium=1.)
    assert repr(particle) == "Sphere(diameter=Sweep(1 … 2000 nm, 2000 samples), material=1.5, medium=1.0, max_order=auto)"
    assert repr(Sweep([2])) == "Sweep(2, 1 sample)"


@pytest.mark.parametrize("shape", [(), (0,), (1, 1), (2, 1), (2, 3)])
def test_invalid_sweep_shape(shape):
    """Suggest squeezing only when it produces a valid sweep axis."""
    with pytest.raises(ValueError) as error:
        Sweep(np.empty(shape) * ureg.nm)
    assert str(shape) in str(error.value)
    assert ("squeeze()" in str(error.value)) == (shape == (2, 1))


def test_numpy_protocol():
    """Convert labeled values with NumPy's dtype and copy semantics."""
    values = np.array([[1., 4.], [3., 2.]])
    result = LabeledArray(values=values, dims=["x", "y"])
    np.testing.assert_array_equal(np.asarray(result), values)
    assert np.max(result) == 4.
    assert np.argmax(result) == 1
    assert np.asarray(result, dtype=np.float32).dtype == np.float32
    assert np.shares_memory(np.asarray(result, copy=False), result.values)
    assert not np.shares_memory(np.array(result, copy=True), result.values)
    with pytest.raises(ValueError):
        np.asarray(result, dtype=np.float32, copy=False)
