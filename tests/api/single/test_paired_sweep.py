"""Exercise aligned sweeps through the unified simulation API."""

if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__]))

from concurrent.futures import CancelledError
import numpy as np
import pytest
from PyMieSim import CoreShell, Gaussian, Photodiode, PlaneWave, PositionSet, Simulation, Sphere, Sweep, ureg


def test_paired_sweeps_match_scalar_results_and_preserve_units():
    """Rows pair wavelengths and diameters instead of forming a product."""
    wavelengths = [500, 600, 700] * ureg.nm
    diameters = [100, 200, 300] * ureg.nm
    beam = PlaneWave(wavelength=Sweep(wavelengths), polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=Sweep(diameters), material=1.5, medium=1.)
    simulation = Simulation(source=beam, scatterer=particle, paired=True)
    completed = []
    result = simulation.run('Qsca', 'Csca', progress=lambda done, total: completed.append((done, total)))
    assert result.dims == ('measure', 'sample') and result.shape == (2, 3)
    assert completed == [(3, 3)]
    table = result.as_dataframe()
    np.testing.assert_array_equal(table['source:wavelength'], wavelengths.m_as('nm'))
    np.testing.assert_array_equal(table['scatterer:diameter'], diameters.m_as('nm'))
    selected = result.isel({'sample': slice(1, None)})
    np.testing.assert_array_equal(selected.attrs['paired_coordinates']['scatterer:diameter'].m_as('nm'), [200, 300])
    assert result.isel({'sample': 0}).attrs['paired_coordinates']['source:wavelength'].m_as('nm') == 500
    np.testing.assert_array_equal(result.attrs['paired_coordinates']['scatterer:diameter'].m_as('nm'), diameters.m_as('nm'))
    for index, (wavelength, diameter) in enumerate(zip(wavelengths, diameters)):
        one_beam = PlaneWave(wavelength=wavelength, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
        one_particle = Sphere(diameter=diameter, material=1.5, medium=1.)
        expected = Simulation(source=one_beam, scatterer=one_particle).run('Qsca', 'Csca')
        np.testing.assert_allclose(result.isel({'sample': index}).as_numpy(), expected.as_numpy(), rtol=2e-12)
    with pytest.raises(CancelledError):
        simulation.run('Qsca', cancel=lambda: True)
    progress = []
    chunked = simulation.run('Qsca', 'Csca', max_chunk_bytes=16, progress=lambda done, total: progress.append((done, total)))
    np.testing.assert_allclose(chunked.as_numpy(), result.as_numpy())
    assert progress == [(1, 3), (2, 3), (3, 3)]
    progress.clear()
    with pytest.raises(CancelledError):
        simulation.run('Qsca', max_chunk_bytes=8, cancel=lambda: bool(progress), progress=lambda *_: progress.append(1))


def test_paired_broadcast_and_mismatched_lengths():
    """Length-one axes broadcast while incompatible lengths fail early."""
    beam = PlaneWave(wavelength=Sweep([600] * ureg.nm), polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particle = Sphere(diameter=Sweep([100, 200, 300] * ureg.nm), material=1.5, medium=1.)
    result = Simulation(source=beam, scatterer=particle, paired=True).run('Qsca')
    assert result.shape == (3,)
    np.testing.assert_array_equal(result.attrs['paired_coordinates']['source:wavelength'].m_as('nm'), [600, 600, 600])
    bad_beam = PlaneWave(wavelength=Sweep([500, 600] * ureg.nm), polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    with pytest.raises(ValueError, match='lengths'):
        Simulation(source=bad_beam, scatterer=particle, paired=True)


def test_paired_position_scan_matches_single_simulations():
    """Focused core-shell positions align with the corresponding diameters."""
    path = PositionSet.line(start=[-50, 0, 0] * ureg.nm, stop=[50, 0, 0] * ureg.nm, samples=2)
    diameters = [160, 240] * ureg.nm
    beam = Gaussian(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, waist=200 * ureg.nm, optical_power=1 * ureg.mW)
    detector = Photodiode(numerical_aperture=.25, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=64)
    particle = CoreShell(core_diameter=Sweep(diameters), shell_thickness=40 * ureg.nm, core_material=1.59, shell_material=1.42, medium=1., position=path)
    result = Simulation(source=beam, scatterer=particle, detector=detector, paired=True).run('coupling')
    table = result.as_dataframe()
    np.testing.assert_allclose(table['scatterer:x'], path.coordinates[:, 0].m_as('meter'))
    expected = []
    for diameter, point in zip(diameters, path.coordinates):
        single = CoreShell(core_diameter=diameter, shell_thickness=40 * ureg.nm, core_material=1.59, shell_material=1.42, medium=1., position=point)
        expected.append(Simulation(source=beam, scatterer=single, detector=detector).run('coupling').quantity.m_as('watt'))
    np.testing.assert_allclose(result.quantity.m_as('watt'), expected, rtol=2e-12)


@pytest.mark.parametrize('particle_kind', ['sphere', 'coated', 'cylinder'])
def test_paired_sweep_supports_dispersive_materials(particle_kind):
    """Material and host models broadcast and evaluate at each wavelength."""
    from PyMieSim import InfiniteCylinder, TabulatedMaterial, TabulatedMedium
    material = TabulatedMaterial(name='particle', wavelengths=[500, 800] * ureg.nm, refractive_indices=[1.4, 1.6])
    host = TabulatedMedium(name='host', wavelengths=[500, 800] * ureg.nm, refractive_indices=[1.1, 1.2])
    wavelengths = [550, 700] * ureg.nm
    source = PlaneWave(wavelength=Sweep(wavelengths), polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    if particle_kind == 'coated':
        particle = CoreShell(core_diameter=160 * ureg.nm, shell_thickness=40 * ureg.nm, core_material=material, shell_material=1.5, medium=host)
    else:
        particle_type = Sphere if particle_kind == 'sphere' else InfiniteCylinder
        particle = particle_type(diameter=240 * ureg.nm, material=material, medium=host)
    result = Simulation(scatterer=particle, source=source, paired=True).run('Qsca')
    expected = []
    for wavelength in wavelengths:
        single_source = PlaneWave(wavelength=wavelength, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
        expected.append(Simulation(scatterer=particle, source=single_source).run('Qsca').magnitude)
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12)
