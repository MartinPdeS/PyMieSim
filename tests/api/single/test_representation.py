#!/usr/bin/env python
# -*- coding: utf-8 -*-

import numpy as np
import pytest
from PyMieSim.units import ureg
from unittest.mock import patch
from PyMieSim.single.scatterer import Sphere
from PyMieSim.single.source import Gaussian, GaussianPlaneWave, PlaneWave
from PyMieSim.polarization import PolarizationState
from PyMieSim.single.detector import Photodiode
from PyMieSim.single.setup import Setup

representation_list = ["farfields", "stokes", "spf", "s1s2", "footprint"]


@patch("plotly.graph_objects.Figure.show")
@pytest.mark.parametrize("representation", representation_list)
def test_plottings(mock_show, representation):
    source = GaussianPlaneWave(
        wavelength=750 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )

    scatterer = Sphere(diameter=100 * ureg.nanometer, medium=1.0, material=1.4)

    detector = Photodiode(
        sampling=100, numerical_aperture=0.2, gamma_offset=0 * ureg.degree, phi_offset=0 * ureg.degree, medium=1.0
    )

    setup = Setup(
        scatterer=scatterer,
        source=source,
        detector=detector,
    )

    data = setup.get_representation(representation)

    assert data is not None
    assert data.plot().data
    mock_show.assert_called_once()


@patch("plotly.graph_objects.Figure.show")
@pytest.mark.parametrize("representation", ["spf", "stokes", "farfields"])
def test_source_vectors(mock_show, representation):
    source = GaussianPlaneWave(
        wavelength=750 * ureg.nanometer,
        polarization=45 * ureg.degree,
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )
    sphere = Sphere(diameter=100 * ureg.nanometer, medium=1.0, material=1.4)
    data = Setup(scatterer=sphere, source=source).get_representation(representation, sampling=25)
    figure = data.plot(show_axis_label=True, show_grid=True)
    scene = figure.layout.scene
    assert figure.layout.title.text is None
    assert figure.layout.margin.t == 0
    assert figure.data[0].name
    assert figure.layout.paper_bgcolor == scene.bgcolor == "rgba(0,0,0,0)"
    assert all(scene[key + "axis"].showbackground is False for key in "xyz")
    assert figure.layout.legend.borderwidth == 1
    assert figure.data[0].colorbar.borderwidth == 1
    assert "rect.cbbg" in figure.to_html(include_plotlyjs=False)
    custom = data.plot(background_color="ivory", show=False)
    assert custom.layout.paper_bgcolor == custom.layout.scene.bgcolor == "ivory"
    assert scene.aspectmode == "manual"
    assert scene.camera.projection.type == "orthographic"
    scales = [scene.aspectratio[key] / np.ptp(scene[key + "axis"].range) for key in "xyz"]
    np.testing.assert_allclose(scales, scales[0])
    assert scene.xaxis.visible and scene.xaxis.showgrid
    assert (scene.xaxis.title.text, scene.yaxis.title.text, scene.zaxis.title.text) == ("x", "y", "z")
    for options, expected_count in [({}, 0), ({"show_source_vectors": True}, 2)]:
        figure = data.plot(show_source_geometry=False, show_axis_label=False, **options)
        assert sum(t.type == "cone" for t in figure.data) == expected_count
        assert not figure.layout.showlegend
        assert figure.layout.scene.xaxis.range == figure.layout.scene.zaxis.range


@patch("plotly.graph_objects.Figure.show")
@pytest.mark.parametrize(
    ("source_type", "expected_surfaces", "expected_lines"),
    [
        (Gaussian, 2, 2),
        (PlaneWave, 4, 2),
        (GaussianPlaneWave, 4, 2),
    ],
)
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
    assert not figure.layout.scene.xaxis.visible
    assert not figure.layout.scene.xaxis.showgrid
    assert sum(t.type == "surface" for t in figure.data) == expected_surfaces
    assert sum(t.type == "cone" for t in figure.data) == expected_lines
    assert not figure.layout.showlegend
    planes = [trace for trace in figure.data if trace.name == "Wavefront"]
    grids = [trace for trace in figure.data if trace.name == "Wavefront grid"]
    assert len(grids) == len(planes) == (0 if source_type is Gaussian else 3)
    for plane, grid in zip(planes, grids):
        assert grid.mode == "lines"
        for axis in ("x", "y", "z"):
            coordinates = np.asarray(getattr(plane, axis))
            lines = np.asarray(getattr(grid, axis)).reshape(10, 6)
            np.testing.assert_array_equal(lines[:, :-1], np.vstack((coordinates, coordinates.T)))
            assert np.isnan(lines[:, -1]).all()
    (marker,) = [t for t in figure.data if t.name == "Scatterer center"]
    expected = np.array([0.0, 0.0, -2.25 + 0.7 * 1.1])
    if source_type is Gaussian:
        expected += np.array([1.0, -2.0, 3.0]) * 0.14 * 1.1
    np.testing.assert_allclose(np.asarray([marker.x, marker.y, marker.z]).ravel(), expected)
    assert figure.layout.scene.zaxis.range[0] < -2.25


def test_farfield_heatmap_coordinates_and_values(tmp_path):
    """Match hover values to the native mesh and verify offline export."""
    source = PlaneWave(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree,
                       amplitude=1 * ureg.volt / ureg.meter)
    sphere = Sphere(diameter=250 * ureg.nanometer, medium=1.0, material=1.4)
    far = Setup(scatterer=sphere, source=source).get_representation("farfields", sampling=11)
    figure = far.plot_heatmap(show=False)
    trace = figure.data[0]
    np.testing.assert_allclose(trace.x, far.mesh.spherical_mesh.theta.m_as("degree")[0])
    np.testing.assert_allclose(trace.y, far.mesh.spherical_mesh.phi.m_as("degree")[:, 0])
    np.testing.assert_allclose(trace.customdata, np.abs(far.E_phi.magnitude)**2)
    assert len(far.plot_heatmap(kind="complex", show=False).data) == 4
    phase = far.plot_heatmap(kind="phase", show=False).data[-1]
    assert (phase.zmin, phase.zmax) == (-np.pi, np.pi)
    assert figure.layout.yaxis.title.text == "Elevation φ (degrees)"
    output = tmp_path / "heatmap.html"
    figure.write_html(output)
    assert "Plotly.newPlot" in output.read_text(encoding="utf-8")


if __name__ == "__main__":
    pytest.main(["-W error", __file__])
