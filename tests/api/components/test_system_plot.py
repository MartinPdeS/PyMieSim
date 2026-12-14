import numpy as np
import pytest
from unittest.mock import patch
from PyMieSim.units import ureg
from PyMieSim.single.scatterer import InfiniteCylinder
from PyMieSim.single.source import Gaussian, GaussianPlaneWave, PlaneWave
from PyMieSim.polarization import PolarizationState
from PyMieSim.single.detector import IntegratingSphere, Photodiode
from PyMieSim import CoherentMode, Simulation, Sphere, TabulatedMedium


@patch("plotly.graph_objects.Figure.show")
def test_plot_system(mock_show):
    """
    Test the plot_system function to ensure it can plot a source, scatterer, and detector
    without calling the actual show method from Plotly.

    """
    source = GaussianPlaneWave(
        wavelength=1550 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )

    scatterer = InfiniteCylinder(
        diameter=780 * ureg.nanometer,
        medium=1.0,
        material=1.5,
    )

    scatterer.material.initialize(source.wavelength)
    scatterer.medium.initialize(source.wavelength)

    detector = Photodiode(
        numerical_aperture=0.1,
        gamma_offset=90 * ureg.degree,
        phi_offset=0 * ureg.degree,
        polarization_filter=0 * ureg.degree,
        medium=1.0,
    )

    detector.medium.initialize(source.wavelength)
    detector.initialize_mesh(scatterer)

    figure = Simulation(source=source, scatterer=scatterer, detector=detector).plot_system()
    assert any(trace.name == "Cylinder" for trace in figure.data)
    mock_show.assert_called_once()


@patch("plotly.graph_objects.Figure.show")
def test_plot_system_with_coherent_mode(mock_show):
    """A coherent detector's ModeField binding is available to plot_system."""
    source = GaussianPlaneWave(
        wavelength=1550 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )
    scatterer = InfiniteCylinder(
        diameter=780 * ureg.nanometer,
        medium=1.0,
        material=1.5,
    )
    detector = CoherentMode(
        mode_number="LP02",
        numerical_aperture=0.1,
        gamma_offset=0 * ureg.degree,
        phi_offset=0 * ureg.degree,
        rotation=0 * ureg.degree,
        polarization_filter=0 * ureg.degree,
        medium=1.0,
    )

    Simulation(scatterer=scatterer, source=source, detector=detector).plot_system()
    mock_show.assert_called_once()


@patch("plotly.graph_objects.Figure.show")
@pytest.mark.parametrize("detector", ["photodiode", "integrating_sphere"])
def test_plot_system_with_non_colored_detector(mock_show, detector):
    """Detectors without colored mode fields use their own plot signature."""
    source = GaussianPlaneWave(
        wavelength=1550 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )
    scatterer = InfiniteCylinder(
        diameter=780 * ureg.nanometer,
        medium=1.0,
        material=1.5,
    )

    if detector == "photodiode":
        detector_object = Photodiode(
            numerical_aperture=0.1,
            gamma_offset=90 * ureg.degree,
            phi_offset=0 * ureg.degree,
            polarization_filter=0 * ureg.degree,
            medium=1.0,
        )
    else:
        detector_object = IntegratingSphere(sampling=100)

    Simulation(
        scatterer=scatterer,
        source=source,
        detector=detector_object,
    ).plot_system()
    mock_show.assert_called_once()


@pytest.mark.parametrize("detector_index", [1.0, 1.52])
def test_refracted_samples_on_unit_sphere(detector_index):
    """Tilted detector samples follow Snell refraction to the unit-sphere surface."""
    source = GaussianPlaneWave(
        wavelength=633 * ureg.nanometer,
        polarization=PolarizationState(angle=37 * ureg.degree),
        optical_power=1 * ureg.milliwatt,
        numerical_aperture=0.2,
    )
    scatterer = Sphere(diameter=200 * ureg.nanometer, material=1.59, medium=1.333)
    detector_medium = TabulatedMedium(
        name="Detector medium",
        wavelengths=[600, 666] * ureg.nanometer,
        refractive_indices=[detector_index - 0.01, detector_index + 0.01],
    )
    detector = Photodiode(
        sampling=175,
        numerical_aperture=0.60,
        medium=detector_medium,
        phi_offset=31 * ureg.degree,
        gamma_offset=23 * ureg.degree,
    )
    simulation = Simulation(source=source, scatterer=scatterer, detector=detector)
    with patch("plotly.graph_objects.Figure.show") as show:
        figure = simulation.plot_system()
    show.assert_called_once()
    ax = figure.layout.scene

    labels = [text.text for text in ax.annotations]
    assert "Interface" in labels and "Detector samples" in labels and "Unit sphere" not in labels
    assert any("Detector medium" in label for label in labels)
    assert not figure.layout.annotations
    coordinates = detector.mesh.cartesian
    incident = np.column_stack([component.magnitude for component in (coordinates.x, coordinates.y, coordinates.z)])
    normal = incident[0]
    interface = incident * (0.39 / (incident @ normal))[:, None]
    points = next(trace for trace in figure.data if trace.name == "Detector samples")
    samples = np.column_stack((points.x, points.y, points.z))
    np.testing.assert_allclose(np.linalg.norm(samples, axis=1), 1.0, atol=1e-14)
    assert np.all(samples @ normal > 0.39)
    outgoing = samples - interface
    outgoing /= np.linalg.norm(outgoing, axis=1)[:, None]
    np.testing.assert_allclose(
        detector_index * np.cross(normal, outgoing), 1.333 * np.cross(normal, incident), atol=1e-14
    )
    scene = figure.layout.scene
    assert figure.layout.paper_bgcolor == scene.bgcolor == "rgba(0,0,0,0)"
    assert all(scene[key + "axis"].showbackground is False for key in "xyz")
    assert scene.aspectmode == "manual"
    assert scene.camera.projection.type == "orthographic"
    scales = [scene.aspectratio[key] / np.ptp(scene[key + "axis"].range) for key in "xyz"]
    np.testing.assert_allclose(scales, scales[0])
    assert sum(t.name == "Cone outline" for t in figure.data) == 6


@pytest.mark.parametrize("show_colorbar", [True, False])
def test_refracted_coherent_mode_display_options(show_colorbar):
    """Cone and sphere visibility are independent of sample geometry and field colors."""
    source = GaussianPlaneWave(
        wavelength=633 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.milliwatt,
        numerical_aperture=0.2,
    )
    detector = CoherentMode(
        mode_number="LP02",
        numerical_aperture=0.60,
        cache_numerical_aperture=0.20,
        sampling=150,
        phi_offset=45 * ureg.degree,
        gamma_offset=30 * ureg.degree,
        rotation=27 * ureg.degree,
        medium=1.0,
    )
    simulation = Simulation(
        source=source, scatterer=Sphere(diameter=200 * ureg.nanometer, material=1.59, medium=1.33), detector=detector
    )
    with patch("plotly.graph_objects.Figure.show"):
        figure = simulation.plot_system(
            show_detector_cone=False,
            show_unit_sphere=False,
            show_axes=True,
            show_colorbar=show_colorbar,
            figure_size=6.0,
        )
    ax = figure.layout.scene

    marker = next(t for t in figure.data if t.name == "Detector samples").marker
    assert marker.showscale == show_colorbar
    assert marker.colorbar.borderwidth == figure.layout.legend.borderwidth == 1
    assert not any(t.name in ("Cone outline", "Unit sphere") for t in figure.data) and ax.xaxis.title.text == "x"
    np.testing.assert_allclose((figure.layout.width, figure.layout.height), (600, 600))
    points = next(trace for trace in figure.data if trace.name == "Detector samples")
    np.testing.assert_allclose(points.marker.color, detector.scalar_field.real)
    np.testing.assert_allclose(np.linalg.norm(np.column_stack((points.x, points.y, points.z)), axis=1), 1.0)


def test_matched_media_use_the_same_scene_as_refracted_media():
    """Changing the surrounding index changes the ray path while preserving the labeled view."""
    source = GaussianPlaneWave(
        wavelength=1550 * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        optical_power=1 * ureg.watt,
        numerical_aperture=0.3,
    )
    detector = CoherentMode(
        mode_number="LP01",
        numerical_aperture=0.2,
        phi_offset=30 * ureg.degree,
        gamma_offset=0 * ureg.degree,
        rotation=0 * ureg.degree,
        medium=1.0,
    )
    views = []
    with patch("plotly.graph_objects.Figure.show"):
        for index in (1.0, 1.333):
            scatterer = Sphere(diameter=1800 * ureg.nanometer, material=1.5, medium=index)
            figure = Simulation(source=source, scatterer=scatterer, detector=detector).plot_system()
            ax = figure.layout.scene

            labels = {text.text for text in ax.annotations}
            assert {"Sphere", "Detector samples", "Incident light", "Polarization (E)"} <= labels
            assert not any(t.showscale for t in figure.data if t.type == "surface")
            assert "Interface" in labels
            assert any(surface.name == "Interface" for surface in figure.data)
            views.append(list(ax.camera.eye.to_plotly_json().values()))
            if index == 1.0:
                sides = [trace for trace in figure.data if trace.name == "Cone outline"][1:3]
                assert len(sides) == 2
                for side in sides:
                    start, end = np.asarray([side.x, side.y, side.z]).T
                    np.testing.assert_array_equal(start, [0.0, 0.0, 0.0])
                    np.testing.assert_allclose(np.linalg.norm(end), 1.0)
                points = next(trace for trace in figure.data if trace.name == "Detector samples")
                mesh = detector.mesh.cartesian
                np.testing.assert_allclose(
                    np.column_stack((points.x, points.y, points.z)),
                    np.column_stack([v.magnitude for v in (mesh.x, mesh.y, mesh.z)]),
                    atol=1e-14,
                )

    np.testing.assert_allclose(*views)


if __name__ == "__main__":
    pytest.main(["-W error", __file__])


@pytest.mark.parametrize("focused", [False, True])
def test_system_draws_incident_source(*, focused):
    """Show the incident geometry even without a detector."""
    illumination = dict(wavelength=532 * ureg.nanometer, polarization=0 * ureg.degree)
    if focused:
        source = Gaussian(**illumination, waist=2 * ureg.micrometer, optical_power=5 * ureg.milliwatt)
    else:
        source = PlaneWave(**illumination, amplitude=1 * ureg.volt / ureg.meter)
    sphere = Sphere(diameter=600 * ureg.nanometer, material=1.59, medium=1.33)
    figure = Simulation(source=source, scatterer=sphere).plot_system(show=False)
    names = [trace.name for trace in figure.data]
    assert names.count("Wavefront") == names.count("Wavefront grid") == (0 if focused else 3)
    assert names.count("Gaussian envelope") == (1 if focused else 0)
