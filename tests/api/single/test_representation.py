#!/usr/bin/env python
# -*- coding: utf-8 -*-

import numpy as np
import pytest
from PyMieSim.units import ureg
from unittest.mock import patch
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
from PyMieSim.single.scatterer import Sphere
from PyMieSim.single.source import Gaussian, GaussianPlaneWave, PlaneWave
from PyMieSim.polarization import PolarizationState
from PyMieSim.single.detector import Photodiode
from PyMieSim.single.setup import Setup

representation_list = ["farfields", "stokes", "spf", "s1s2", "footprint"]


@patch("matplotlib.pyplot.show")
@pytest.mark.parametrize("representation", representation_list)
def test_plottings(mock_show_plt, representation):

    source = GaussianPlaneWave(
        wavelength=750 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )

    scatterer = Sphere(
        diameter=100 * ureg.nanometer,
        medium=1.0,
        material=1.4
    )

    detector = Photodiode(
        sampling=100,
        numerical_aperture=0.2,
        gamma_offset=0 * ureg.degree,
        phi_offset=0 * ureg.degree,
        medium=1.0
    )

    setup = Setup(
        scatterer=scatterer,
        source=source,
        detector=detector,
    )

    data = setup.get_representation(representation)

    assert data is not None
    data.plot()
    plt.close()


@patch("matplotlib.pyplot.show")
@pytest.mark.parametrize("representation", ["spf", "stokes", "farfields"])
def test_source_vectors(mock_show_plt, representation):
    source = GaussianPlaneWave(
        wavelength=750 * ureg.nanometer, polarization=45 * ureg.degree,
        optical_power=1 * ureg.watt, numerical_aperture=0.3,
    )
    sphere = Sphere(diameter=100 * ureg.nanometer, medium=1.0, material=1.4)
    data = Setup(scatterer=sphere, source=source).get_representation(representation, sampling=25)
    figure = data.plot(show_axis_label=True, show_grid=True)
    axis = figure.axes[0]
    assert axis._axis3don and axis._draw_grid
    assert (axis.get_xlabel(), axis.get_ylabel(), axis.get_zlabel()) == ("x", "y", "z")
    plt.close(figure)

    for options, expected_count in [({}, 0), ({"show_source_vectors": True}, 2)]:
        figure = data.plot(show_source_geometry=False, show_axis_label=False, **options)
        axis = figure.axes[0]
        assert sum(isinstance(artist, Line3DCollection) for artist in axis.collections) == expected_count
        assert not axis.get_legend_handles_labels()[1]
        assert axis.get_xlim() == axis.get_zlim()
        plt.close(figure)


@patch("matplotlib.pyplot.show")
@pytest.mark.parametrize(("source_type", "expected_surfaces", "expected_lines"), [
    (Gaussian, 2, 3), (PlaneWave, 1, 5), (GaussianPlaneWave, 1, 5),
])
@pytest.mark.parametrize("representation", ["spf", "stokes", "farfields"])
def test_source_geometry(mock_show, representation, source_type, expected_surfaces, expected_lines):
    options = {
        Gaussian: {"waist": 350 * ureg.nanometer, "optical_power": 1 * ureg.milliwatt},
        GaussianPlaneWave: {"numerical_aperture": 0.3, "optical_power": 1 * ureg.milliwatt},
        PlaneWave: {"amplitude": 1 * ureg.volt / ureg.meter},
    }
    source = source_type(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree, **options[source_type])
    position = [350, -700, 1050] * ureg.nanometer if source_type is Gaussian else None
    sphere = Sphere(position=position, diameter=100 * ureg.nanometer, medium=1.0, material=1.4)
    data = Setup(scatterer=sphere, source=source).get_representation(representation, sampling=25)
    figure = data.plot()
    axis = figure.axes[0]
    assert not axis._axis3don
    assert not axis._draw_grid
    assert sum(isinstance(artist, Poly3DCollection) for artist in axis.collections) == expected_surfaces
    assert sum(isinstance(artist, Line3DCollection) for artist in axis.collections) == expected_lines
    assert axis.get_legend() is None
    marker, = [line for line in axis.lines if line.get_label() == "Scatterer center"]
    expected = np.array([0., 0., -2.25 + 0.7 * 1.1])
    if source_type is Gaussian:
        expected += np.array([1., -2., 3.]) * 0.14 * 1.1
    np.testing.assert_allclose(np.asarray(marker.get_data_3d()).ravel(), expected)
    assert axis.get_zlim()[0] < -2.25
    plt.close(figure)


if __name__ == "__main__":
    pytest.main(["-W error", __file__])
