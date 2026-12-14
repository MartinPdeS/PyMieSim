#!/usr/bin/env python
"""Regression tests for the high-level experiment API."""

import numpy as np
import pytest
from plotly.graph_objects import Figure
from PyMieSim import LabeledArray, Measure
from PyMieSim import Experiment
from PyMieSim.experiment.polarization_set import PolarizationSet
from PyMieSim.experiment.scatterer_set import SphereSet
from PyMieSim.experiment.source_set import GaussianPlaneWaveSet
from PyMieSim.units import ureg
from PyMieSim.single.setup import Setup
from PyMieSim.single.scatterer import Sphere
from PyMieSim.single.source import PlaneWave
from PyMieSim.experiment.source_set import PlaneWaveSet
from PyMieSim.polarization import PolarizationState


def _setup():
    source = GaussianPlaneWaveSet(
        wavelength=[600, 700] * ureg.nanometer,
        polarization=PolarizationSet(angles=0 * ureg.degree),
        optical_power=[1e-3] * ureg.watt,
        numerical_aperture=[0.2],
    )
    scatterer = SphereSet(
        diameter=[100, 200] * ureg.nanometer,
        material=[1.4],
        medium=[1.0],
    )
    return Experiment(scatterer_set=scatterer, source_set=source)


def test_get_rejects_empty_measure_list():
    with pytest.raises(ValueError, match="At least one measure"):
        _setup().run().as_labeled_array()


def test_get_rejects_unknown_measure():
    with pytest.raises(ValueError, match="Unknown measure"):
        _setup().run("not_a_measure").as_labeled_array()


def test_labeled_array_as_numpy_preserves_measure_order_and_shape():
    experiment = _setup()

    values = experiment.run("Qext", "Qsca").as_labeled_array().as_numpy()

    assert values.shape == (2, 2, 2)
    np.testing.assert_allclose(values[0], experiment.run("Qext").as_labeled_array().as_numpy())
    np.testing.assert_allclose(values[1], experiment.run("Qsca").as_labeled_array().as_numpy())


def test_labeled_array_as_numpy_keeps_simulation_shape():
    values = _setup().run("Qsca").as_labeled_array().as_numpy()

    assert values.shape == (2, 2)


def test_labeled_array_converts_to_numpy_and_dataframe():
    result = _setup().run("Qsca").as_labeled_array()

    np.testing.assert_allclose(result.as_numpy(), result.to_numpy())
    dataframe = result.as_dataframe()

    assert type(dataframe).__name__ == "DataFrame"
    assert list(dataframe.columns) == [
        "source:wavelength",
        "scatterer:diameter",
        "Qsca",
    ]
    assert dataframe.attrs["measures"] == ("Qsca",)


def test_labeled_array_converts_multiple_measures_to_tabular_columns():
    result = _setup().run("Qext", "Qsca").as_labeled_array()

    values = result.as_numpy()
    dataframe = result.as_dataframe()

    assert values.shape == (2, 2, 2)
    assert type(dataframe).__name__ == "DataFrame"
    assert list(dataframe.columns) == [
        "source:wavelength",
        "scatterer:diameter",
        "Qext",
        "Qsca",
    ]
    assert len(dataframe) == 4


def test_get_labeled_array_preserves_grid_coordinates():
    wavelengths = [600, 700] * ureg.nanometer
    diameters = [80, 175, 320] * ureg.nanometer
    amplitude = 1 * ureg.volt / ureg.meter
    angle = 0 * ureg.degree
    experiment = Experiment(
        source_set=PlaneWaveSet(wavelength=wavelengths, polarization=PolarizationSet(angles=angle), amplitude=amplitude),
        scatterer_set=SphereSet(diameter=diameters, material=1.6, medium=1.33),
    )
    preview = experiment.preview()
    assert "Cartesian (run) — 6 configurations" in preview
    assert "scatterer:diameter: 80–320 nm (3)" in preview
    result = experiment.run("Qsca").as_labeled_array()
    assert isinstance(result, LabeledArray)
    assert result.dims == ("source:wavelength", "scatterer:diameter")
    assert result.shape == (2, 3)
    for axis, coordinates in zip(result.dims, (wavelengths, diameters)):
        assert result.attrs["coordinate_units"][axis] == ureg.meter
        np.testing.assert_allclose(result.coords[axis], coordinates.to("meter").magnitude, rtol=1e-12, atol=0)
    expected = np.empty((2, 3))
    for row, wavelength in enumerate(wavelengths):
        source = PlaneWave(wavelength=wavelength, polarization=PolarizationState(angle=angle), amplitude=amplitude)
        for column, diameter in enumerate(diameters):
            sphere = Sphere(diameter=diameter, material=1.6, medium=1.33)
            expected[row, column] = Setup(source=source, scatterer=sphere).get("Qsca").magnitude
    np.testing.assert_allclose(result.to_numpy(), expected, rtol=1e-12, atol=0)


def test_labeled_array_repr_is_informative():
    result = _setup().run("Qsca").as_labeled_array()

    representation = repr(result)

    assert representation.startswith("LabeledArray(")
    assert "shape=(2, 2)" in representation
    assert "source:wavelength" in representation


def test_get_labeled_array_stacks_measures_on_a_named_dimension():
    result = _setup().run("Qext", "Qsca").as_labeled_array()

    assert result.dims[0] == "measure"
    assert result.shape == (2, 2, 2)
    assert list(result.coords["measure"]) == ["Qext", "Qsca"]


def test_labeled_array_supports_indexing_and_reduction():
    result = _setup().run("Qsca").as_labeled_array()

    selected = result.isel({"source:wavelength": 0})
    reduced = result.mean("source:wavelength")
    reduced_with_x = result.mean(x="source:wavelength")

    assert selected.dims == ("scatterer:diameter",)
    assert selected.shape == (2,)
    assert reduced.dims == ("scatterer:diameter",)
    np.testing.assert_allclose(reduced.to_numpy(), result.to_numpy().mean(axis=0))
    np.testing.assert_allclose(reduced_with_x.to_numpy(), reduced.to_numpy())


@pytest.mark.parametrize("indices", [[1.3 + 0j, 1.4 + 0j], [1.3 + 0j, 1.3 + 0.1j]])
def test_plot_material_coordinates(indices):
    """Export lossless and absorbing indices without changing the source coordinates."""
    result = LabeledArray(
        [0.1, 0.2], ["scatterer:material"], {"scatterer:material": np.array(indices)}, {}, "Qsca"
    )
    figure = result.plot(x="scatterer:material", show=False)
    assert "Plotly.newPlot" in figure.to_html(include_plotlyjs=False)
    expected = np.asarray(indices)
    np.testing.assert_array_equal(figure.data[0].x, expected.astype(str) if expected.imag.any() else expected.real)
    np.testing.assert_array_equal(result.coords["scatterer:material"], expected)


def test_labeled_array_plot_supports_parameter_x_and_measure_y():
    result = _setup().run("Qsca").as_labeled_array()
    figure = Figure()

    plotted = result.plot(
        x="scatterer:diameter",
        y="Qsca",
        ax=figure,
        show=False,
    )

    assert plotted is figure
    assert len(figure.data) == 2 and figure.layout.showlegend
    assert [trace.name for trace in figure.data] == ["λ<sub>src</sub>=600 nm", "λ<sub>src</sub>=700 nm"]
    assert figure.layout.xaxis.title.text == "Scatterer diameter (µm)"
    np.testing.assert_allclose(figure.data[0].x, [0.1, 0.2])
    np.testing.assert_allclose(figure.data[0].y, result.values[0])


def test_labeled_array_plot_uses_parameter_x_and_measure_y():
    result = _setup().run("Qsca").as_labeled_array().mean(x="source:wavelength")
    figure = Figure()

    plotted = result.plot(
        x="scatterer:diameter",
        y="Qsca",
        ax=figure,
        show=False,
    )

    assert plotted is figure
    assert len(figure.data) == 1
    np.testing.assert_allclose(figure.data[0].y, result.values)


def test_labeled_array_plot_supports_standard_deviation_band():
    result = _setup().run("Qsca").as_labeled_array()
    figure = Figure()

    plotted = result.plot(
        x="source:wavelength",
        y="Qsca",
        std="scatterer:diameter",
        ax=figure,
        show=False,
    )

    assert plotted is figure
    line, band = figure.data
    assert band.fill == "toself" and figure.layout.showlegend
    assert figure.layout.xaxis.title.text == "Source wavelength (nm)"
    assert figure.layout.yaxis.title.text == "Qsca"
    np.testing.assert_allclose(line.y, result.values.mean(axis=1))
    np.testing.assert_allclose(band.y[: len(line.y)], line.y - result.values.std(axis=1, ddof=1))


def test_labeled_array_plot_selects_requested_measure_from_multi_measure_result():
    result = _setup().run("Qext", "Qsca").as_labeled_array()
    figure = Figure()

    plotted = result.plot(
        x="source:wavelength",
        y="Qext",
        std="scatterer:diameter",
        ax=figure,
        show=False,
    )

    assert plotted is figure
    line, band = figure.data
    assert line.name == "Qext" and band.fill == "toself"
    np.testing.assert_allclose(line.y, result.values[0].mean(axis=1))


def test_labeled_array_plot_supports_remaining_parameter_sweeps():
    values = np.arange(2 * 3 * 4, dtype=float).reshape(2, 3, 4)
    result = LabeledArray(
        values,
        ["detector:NA", "detector:phi_offset", "detector:cache_numerical_aperture"],
        {
            "detector:NA": [0.1, 0.2],
            "detector:phi_offset": [0, 1, 2],
            "detector:cache_numerical_aperture": [0.05, 0.08, 0.1, 0.12],
        },
        {"measures": ("coupling",)},
        "coupling",
    )
    figure = Figure()

    plotted = result.plot(
        x="detector:phi_offset",
        y="coupling",
        std="detector:NA",
        ax=figure,
        show=False,
    )

    assert plotted is figure
    assert len(figure.data) == 8
    for index, trace in enumerate(figure.data[::2]):
        np.testing.assert_allclose(trace.y, values[:, :, index].mean(axis=0))


@pytest.mark.parametrize("source_na", ["source:NA", "source:numerical_aperture"])
def test_plot_preserves_numerical_aperture_ownership(source_na):
    """Distinguish source and detector NA in the legend and hover labels."""
    coords = {"source:wavelength": [950e-9, 1050e-9], source_na: [0.1, 0.2], "detector:NA": [0.03, 0.05]}
    attrs = {"coordinate_units": {"source:wavelength": ureg.meter}, "units": {"coupling": ureg.watt}}
    values = np.arange(8).reshape(2, 2, 2) * 1e-15
    result = LabeledArray(values, list(coords), coords, attrs, "coupling")
    figure = result.plot(x="source:wavelength", show=False)
    first = figure.data[0]
    assert first.name == "NA<sub>src</sub>=0.1 · NA<sub>det</sub>=0.03"
    assert "Source numerical aperture: 0.1" in first.hovertemplate
    assert "Detector numerical aperture: 0.03" in first.hovertemplate
    assert figure.layout.legend.orientation == "h"
    assert figure.layout.legend.y > 1
    assert figure.layout.yaxis.title.text == "Coupled power (fW)"
    np.testing.assert_allclose(first.x, [950, 1050])
    np.testing.assert_allclose(first.y, [0, 4])
    np.testing.assert_array_equal(result.values, values)
    np.testing.assert_array_equal(result.coords["source:wavelength"], coords["source:wavelength"])


def test_sweep_legend_style_in_html(tmp_path):
    """Keep the canvas transparent and preserve custom scripts during HTML export."""
    coords = {"x": [1, 2], "detector:NA": [0.1, 0.2]}
    result = LabeledArray(np.ones((2, 2)), list(coords), coords, {}, "Qsca")
    figure = result.plot(x="x", show=False)
    assert figure.layout.paper_bgcolor == figure.layout.plot_bgcolor == "rgba(0,0,0,0)"
    assert figure.layout.legend.borderwidth == 1
    assert figure.layout.legend.bgcolor != figure.layout.paper_bgcolor
    html = figure.to_html(include_plotlyjs=False, div_id="sweep", post_script="window.example = true;")
    assert "getElementById('sweep')" in html
    assert "drop-shadow(" in html and "window.example = true;" in html
    destination = tmp_path / "plot.html"
    figure.write_html(destination, include_plotlyjs=False)
    assert "drop-shadow(" in destination.read_text(encoding="utf-8")


def test_plot_converts_filter_angles_and_scales_bands_and_overlays_together():
    """Power overlays share the initial unit even when their magnitudes differ."""
    coords = {"detector:NA": [0.03, 0.05], "detector:polarization_filter": [0, np.pi / 2], "sample": [1, 2]}
    attrs = {"units": {"coupling": ureg.watt}}
    values = np.arange(8).reshape(2, 2, 2) * 1e-15
    result = LabeledArray(values, list(coords), coords, attrs, "coupling")
    figure = result.plot(x="detector:NA", std="sample", show=False)
    line, band = figure.data[2:4]
    assert line.name == "θ<sub>filter</sub>=90°"
    assert line.legendgroup == band.legendgroup and not band.showlegend
    np.testing.assert_allclose(band.y[:2], line.y - np.sqrt(0.5))
    larger = LabeledArray(values * 1000, list(coords), coords, attrs, "coupling")
    larger.plot(x="detector:NA", std="sample", ax=figure, show=False)
    np.testing.assert_allclose(figure.data[6].y, line.y * 1000)
    assert figure.layout.yaxis.title.text == "Coupled power (fW)"
    angles = result.plot(x="detector:polarization_filter", show=False)
    np.testing.assert_allclose(angles.data[0].x, [0, 90])
    assert angles.layout.xaxis.title.text == "Detector polarization filter (°)"


def test_experiment_exposes_available_measures_and_accepts_enum():
    experiment = _setup()

    assert "Qsca" in experiment.available_measures
    result = experiment.run(Measure.QSCA).as_labeled_array()

    assert isinstance(result, LabeledArray)
    assert result.name == "Qsca"
    assert "scatterer:diameter" in result.dims
