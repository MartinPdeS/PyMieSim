import numpy as np
import pytest
from mpl_toolkits.mplot3d.art3d import Path3DCollection
from unittest.mock import patch
from PyMieSim.units import ureg

from PyMieSim.single.scatterer import InfiniteCylinder
from PyMieSim.single.source import Gaussian
from PyMieSim.polarization import PolarizationState
from PyMieSim.single.detector import IntegratingSphere, Photodiode
from PyMieSim import CoherentMode, Simulation, Sphere, TabulatedMedium
import matplotlib.pyplot as plt

@patch("matplotlib.pyplot.show")
def test_plot_system(mock_show):
    """
    Test the plot_system function to ensure it can plot a source, scatterer, and detector
    without calling the actual show method from PyVista.

    """
    source = Gaussian(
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
        medium=1.0
    )

    detector.medium.initialize(source.wavelength)
    detector.initialize_mesh(scatterer)

    figure = plt.figure()
    ax = figure.add_subplot(111, projection="3d")

    scatterer._add_to_ax(ax)
    source._add_to_ax(ax)
    detector._add_to_ax(ax)

    plt.show()
    mock_show.assert_called_once()


@patch("matplotlib.pyplot.show")
def test_plot_system_with_coherent_mode(mock_show):
    """A coherent detector's ModeField binding is available to plot_system."""
    source = Gaussian(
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


@patch("matplotlib.pyplot.show")
@pytest.mark.parametrize("detector", ["photodiode", "integrating_sphere"])
def test_plot_system_with_non_colored_detector(mock_show, detector):
    """Detectors without colored mode fields use their own plot signature."""
    source = Gaussian(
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
    source = Gaussian(wavelength=633 * ureg.nanometer, polarization=PolarizationState(angle=37 * ureg.degree),
                      optical_power=1 * ureg.milliwatt, numerical_aperture=.2)
    scatterer = Sphere(diameter=200 * ureg.nanometer, material=1.59, medium=1.333)
    detector_medium = TabulatedMedium(name="Detector medium", wavelengths=[600, 666] * ureg.nanometer,
                                      refractive_indices=[detector_index-.01, detector_index+.01])
    detector = Photodiode(sampling=175, numerical_aperture=.60, medium=detector_medium,
                          phi_offset=31 * ureg.degree, gamma_offset=23 * ureg.degree)
    simulation = Simulation(source=source, scatterer=scatterer, detector=detector)
    with patch("matplotlib.pyplot.show") as show:
        figure = simulation.plot_system()
    try:
        show.assert_called_once()
        ax = figure.axes[0]
        figure.canvas.draw()
        labels = [text.get_text() for text in ax.texts]
        assert "Interface" in labels and "Detector samples" in labels and "Unit sphere" not in labels
        assert any("Detector medium" in label for label in labels)
        assert not figure.texts
        coordinates = detector.mesh.cartesian
        incident = np.column_stack([component.magnitude for component in (coordinates.x, coordinates.y, coordinates.z)])
        normal = incident[0]
        interface = incident * (.39 / (incident @ normal))[:, None]
        points = next(collection for collection in ax.collections if isinstance(collection, Path3DCollection))
        samples = np.column_stack(points._offsets3d)
        np.testing.assert_allclose(np.linalg.norm(samples, axis=1), 1., atol=1e-14)
        assert np.all(samples @ normal > .39)
        outgoing = samples - interface
        outgoing /= np.linalg.norm(outgoing, axis=1)[:, None]
        np.testing.assert_allclose(detector_index * np.cross(normal, outgoing),
                                   1.333 * np.cross(normal, incident), atol=1e-14)
        assert len(ax.lines) == 6
    finally:
        plt.close(figure)


@pytest.mark.parametrize("show_colorbar", [True, False])
def test_refracted_coherent_mode_display_options(show_colorbar):
    """Cone and sphere visibility are independent of sample geometry and field colors."""
    source = Gaussian(wavelength=633 * ureg.nanometer, polarization=PolarizationState(angle=0 * ureg.degree),
                      optical_power=1 * ureg.milliwatt, numerical_aperture=.2)
    detector = CoherentMode(mode_number="LP02", numerical_aperture=.60, cache_numerical_aperture=.20,
                            sampling=150, phi_offset=45 * ureg.degree, gamma_offset=30 * ureg.degree,
                            rotation=27 * ureg.degree, medium=1.)
    simulation = Simulation(source=source, scatterer=Sphere(diameter=200 * ureg.nanometer, material=1.59, medium=1.33),
                            detector=detector)
    with patch("matplotlib.pyplot.show"):
        figure = simulation.plot_system(show_detector_cone=False, show_unit_sphere=False, show_axes=True,
                                        show_colorbar=show_colorbar, figure_size=6.)
    try:
        ax = figure.axes[0]
        figure.canvas.draw()
        assert len(figure.axes) == 1 + show_colorbar
        assert not ax.lines and ax.get_xlabel() == "x"
        np.testing.assert_allclose(figure.get_size_inches(), (6., 6.))
        points = next(collection for collection in ax.collections if isinstance(collection, Path3DCollection))
        np.testing.assert_allclose(points.get_array(), detector.scalar_field.real)
        np.testing.assert_allclose(np.linalg.norm(np.column_stack(points._offsets3d), axis=1), 1.)
    finally:
        plt.close(figure)


if __name__ == "__main__":
    pytest.main(["-W error", __file__])
