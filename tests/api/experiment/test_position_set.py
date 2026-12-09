"""Exercise the position axis through both experiment execution modes."""

import numpy as np
import pytest
from PyMieSim import Experiment, Gaussian, GaussianSet, Photodiode, PhotodiodeSet, PositionSet, Simulation, Sphere, SphereSet, ureg


beam = dict(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, waist=150 * ureg.nm, optical_power=1 * ureg.mW)
detector = dict(numerical_aperture=0.25, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=128)
geometry = dict(material=[1.59], medium=[1.0])


def single_power(*, diameter, point):
    """Return independently configured single-sphere detector power in watts."""
    sphere = Sphere(diameter=diameter, material=1.59, medium=1.0, position=point)
    return Simulation(source=Gaussian(**beam), scatterer=sphere, detector=Photodiode(**detector)).run("coupling").quantity.m_as("W")


def test_position_axis_crosses_diameter():
    """Each point contributes one configuration at each sphere diameter."""
    points = [[0, 0, 0], [50, 0, 0], [150, 0, 0]] * ureg.nm
    diameters = [80, 130] * ureg.nm
    spheres = SphereSet(**geometry, diameter=diameters, position=points)
    experiment = Experiment(source_set=GaussianSet(**beam), scatterer_set=spheres, detector_set=PhotodiodeSet(**detector))
    result = experiment.run("coupling")
    assert tuple(result.dims) == ("scatterer:diameter", "scatterer:x")
    np.testing.assert_allclose(result.coords["scatterer:x"], points[:, 0].m_as("m"), atol=0)
    expected = [[single_power(diameter=d, point=p) for p in points] for d in diameters]
    np.testing.assert_allclose(result.quantity.m_as("W"), expected, rtol=1e-12, atol=0)
    selected = result.isel({"scatterer:x": slice(1, None)})
    np.testing.assert_allclose(selected.metadata["positions"].m_as("nm"), points[1:].m_as("nm"), atol=0)
    with pytest.raises(ValueError):
        experiment.run("Qsca")


@pytest.mark.parametrize("plane", ["xy", "xz", "yz"])
def test_circle_geometry(plane):
    center = [20, 40, -90] * ureg.nm
    path = PositionSet.circle(center=center, radius=0.1 * ureg.um, plane=plane, samples=4)
    expected = np.tile(center.m_as("nm"), (4, 1))
    expected[:, "xyz".index(plane[0])] += [100, 0, -100, 0]
    expected[:, "xyz".index(plane[1])] += [0, 100, 0, -100]
    np.testing.assert_allclose(path.coordinates.m_as("nm"), expected, atol=1e-12)


def test_diagonal_line_and_sequential_rows():
    path = PositionSet.line(start=[-50, 90, 0] * ureg.nm, stop=[0.15, 0.01, 0.06] * ureg.um, samples=3)
    np.testing.assert_allclose(path.coordinates.m_as("nm"), [[-50, 90, 0], [50, 50, 30], [150, 10, 60]], atol=1e-12)
    spheres = SphereSet.build_sequential(target_size=3, diameter=100 * ureg.nm, position=path, **geometry)
    exp = Experiment(source_set=GaussianSet.build_sequential(target_size=3, **beam), scatterer_set=spheres,
                     detector_set=PhotodiodeSet.build_sequential(target_size=3, **detector))
    expected = [single_power(diameter=100 * ureg.nm, point=p) for p in path.coordinates]
    np.testing.assert_allclose(exp.get_sequential("coupling"), expected, rtol=1e-12, atol=0)
    cartesian = Experiment(source_set=GaussianSet(**beam), scatterer_set=SphereSet(diameter=100 * ureg.nm, position=path, **geometry),
                           detector_set=PhotodiodeSet(**detector)).run("coupling")
    np.testing.assert_array_equal(cartesian.coords["scatterer:position"], [0, 1, 2])
    np.testing.assert_allclose(cartesian.metadata["positions"].m_as("nm"), path.coordinates.m_as("nm"), atol=0)


@pytest.mark.parametrize("bad", [[[0, 1]], [], [[0, 1, np.inf]], [[1, 1j, 0]]])
def test_invalid_positions(bad):
    with pytest.raises(ValueError):
        SphereSet(diameter=100 * ureg.nm, position=bad * ureg.nm, **geometry)
