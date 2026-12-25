"""Core-shell position sweeps under focused Gaussian illumination."""

import numpy as np
import pytest
from PyMieSim import CoreShell, CoreShellSet, Experiment, Gaussian, GaussianSet, Photodiode, PhotodiodeSet, PlaneWave, PositionSet, Simulation, ureg


def test_focused_coreshell_cartesian_position_scan():
    """Cartesian scans preserve positions and match individual simulations."""
    points = [[0, 0, 0], [60, 0, 0], [130, 0, 0]] * ureg.nanometer
    diameters = [160, 250] * ureg.nanometer
    beam = dict(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree,
                waist=200 * ureg.nanometer, optical_power=1 * ureg.milliwatt)
    detector = dict(numerical_aperture=0.25, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=128)
    particles = CoreShellSet(core_diameter=diameters, shell_thickness=40 * ureg.nanometer,
                             core_material=1.59, shell_material=1.42, medium=1.0, position=points)
    experiment = Experiment(source_set=GaussianSet(**beam), scatterer_set=particles, detector_set=PhotodiodeSet(**detector))
    result = experiment.run("coupling")
    assert result.dims == ("scatterer:core_diameter", "scatterer:x")
    np.testing.assert_allclose(result.coords["scatterer:x"], points[:, 0].m_as("meter"), atol=0)
    expected = []
    for diameter in diameters:
        row = []
        for point in points:
            particle = CoreShell(core_diameter=diameter, shell_thickness=40 * ureg.nanometer,
                                 core_material=1.59, shell_material=1.42, medium=1.0, position=point)
            row.append(Simulation(source=Gaussian(**beam), scatterer=particle, detector=Photodiode(**detector)).run("coupling").quantity.m_as("watt"))
        expected.append(row)
    np.testing.assert_allclose(result.quantity.m_as("watt"), expected, rtol=2e-12, atol=0)
    np.testing.assert_allclose(result.isel({"scatterer:x": slice(1, None)}).metadata["positions"].m_as("nanometer"), points[1:].m_as("nanometer"))
    streamed = np.concatenate([chunk.values.ravel() for chunk in experiment.iter_chunks("coupling", chunk_size=2)])
    np.testing.assert_allclose(streamed, np.asarray(expected).ravel(), rtol=2e-12, atol=0)


def test_focused_coreshell_sequential_position_scan():
    """Paired scans broadcast one position or use one point for each row."""
    path = PositionSet.line(start=[-50, 90, 0] * ureg.nanometer,
                            stop=[150, 10, 60] * ureg.nanometer, samples=3)
    beam = dict(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree,
                waist=200 * ureg.nanometer, optical_power=1 * ureg.milliwatt)
    detector = dict(numerical_aperture=0.25, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=128)
    particles = CoreShellSet.build_sequential(target_size=3, core_diameter=200 * ureg.nanometer,
                        shell_thickness=40 * ureg.nanometer, core_material=1.59, shell_material=1.42,
                        medium=1.0, position=path)
    experiment = Experiment(source_set=GaussianSet.build_sequential(target_size=3, **beam),
                            scatterer_set=particles, detector_set=PhotodiodeSet.build_sequential(target_size=3, **detector))
    expected = []
    for point in path.coordinates:
        particle = CoreShell(core_diameter=200 * ureg.nanometer, shell_thickness=40 * ureg.nanometer,
                             core_material=1.59, shell_material=1.42, medium=1.0, position=point)
        expected.append(Simulation(source=Gaussian(**beam), scatterer=particle, detector=Photodiode(**detector)).run("coupling").quantity.m_as("watt"))
    np.testing.assert_allclose(experiment.get_sequential("coupling"), expected, rtol=2e-12, atol=0)


@pytest.mark.parametrize("bad", [[[0, 1]], [], [[0, 1, np.inf]], [[1, 1j, 0]]])
def test_coreshell_set_rejects_invalid_positions(bad):
    """Reject malformed and non-real position axes."""
    with pytest.raises(ValueError):
        CoreShellSet(core_diameter=100 * ureg.nanometer, shell_thickness=40 * ureg.nanometer,
                     core_material=1.5, shell_material=1.4, medium=1.0, position=bad * ureg.nanometer)


def test_coreshell_displacement_rejects_plane_wave():
    """Do not silently discard a nonzero core-shell position under a plane wave."""
    particle = CoreShell(core_diameter=200 * ureg.nanometer, shell_thickness=40 * ureg.nanometer,
                         core_material=1.5, shell_material=1.4, medium=1.0, position=[1, 2, 3] * ureg.nanometer)
    source = PlaneWave(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree, amplitude=1 * ureg.volt / ureg.meter)
    with pytest.raises(ValueError, match="requires Gaussian"):
        Simulation(source=source, scatterer=particle)


def test_coreshell_sequential_broadcasts_single_position():
    """One position broadcasts to every paired row."""
    point = [10, 20, -30] * ureg.nanometer
    particles = CoreShellSet.build_sequential(target_size=3, core_diameter=200 * ureg.nanometer,
                        shell_thickness=40 * ureg.nanometer, core_material=1.59, shell_material=1.42,
                        medium=1.0, position=point)
    np.testing.assert_allclose(particles.position.m_as("nanometer"), np.tile(point.m_as("nanometer"), (3, 1)))


def test_zero_position_allows_plane_wave():
    """An explicit origin retains the ordinary plane-wave behavior."""
    particle = CoreShell(core_diameter=200 * ureg.nanometer, shell_thickness=40 * ureg.nanometer,
                         core_material=1.5, shell_material=1.4, medium=1.0,
                         position=[0, 0, 0] * ureg.nanometer)
    source = PlaneWave(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree,
                       amplitude=1 * ureg.volt / ureg.meter)
    assert np.isfinite(Simulation(source=source, scatterer=particle).run("Qsca").magnitude)
