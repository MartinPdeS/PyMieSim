"""
How distribution width changes the scattering phase function
============================================================

Compare lognormal number distributions at a 1 µm median diameter under
532 nm unpolarized light. The sphere and medium indices are 1.59 and 1.33. The right
panel shows the unpolarized phase function per unit solid angle, normalized so
its integral over the sphere is one. Intensities are averaged before
normalization; averaging complex amplitudes or equally weighted normalized
single-particle phase functions would give a different result.

``diameter_sampling`` controls the number of diameter quadrature nodes, not the
number of physical particles. ``angular_sampling`` independently controls the
resolution of the plotted scattering angles. Increase diameter sampling to
check convergence of the ensemble phase function.

This uses the non-interacting approximation: no interparticle electromagnetic
coupling, multiple scattering, or interparticle interference. Refer to PackLab
for correlation-based dependent-scattering approximations when correlations
matter. The comparison isolates width at fixed number median; the arithmetic
mean diameter and particle volume therefore also change with width.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Measure, ParticleSizeDistribution, PlaneWave, PolarizationState, Simulation, Sphere, ureg


MEDIAN_DIAMETER = 1.0 * ureg.micrometer
WAVELENGTH = 532 * ureg.nanometer
PARTICLE_INDEX = 1.59
MEDIUM_INDEX = 1.33
WIDTHS = (1.0, 1.05, 1.15, 1.30)
DIAMETER_SAMPLING = 128
ANGULAR_SAMPLING = 901


def ensemble_phase_function(distribution, angles):
    """Return an incoherent, normalized unpolarized phase function and mean g.

    The two orthogonal polarization intensities are averaged for each sphere.
    All diameters share wavelength and medium, so the common amplitude scale
    cancels during normalization. Gauss-Legendre angular integration checks
    the normalization independently of the displayed angular grid.
    """
    source = PlaneWave(
        wavelength=WAVELENGTH, amplitude=1 * ureg.volt / ureg.meter,
        polarization=PolarizationState(angle=0 * ureg.degree),
    )
    cosine, angular_weights = np.polynomial.legendre.leggauss(512)
    evaluation_angles = np.concatenate([angles, np.arccos(cosine)]) * ureg.radian
    mean_intensity = np.zeros(len(evaluation_angles))
    scattering_weights = []
    asymmetries = []
    for diameter, fraction in zip(distribution.diameters, distribution.number_fractions):
        simulation = Simulation(
            source=source,
            scatterer=Sphere(diameter=diameter, material=PARTICLE_INDEX, medium=MEDIUM_INDEX),
        )
        s1, s2 = simulation.s1s2(angles=evaluation_angles).amplitudes
        intensity = (np.abs(s1.magnitude) ** 2 + np.abs(s2.magnitude) ** 2) / 2
        mean_intensity += fraction * intensity
        scattering_weights.append(fraction * simulation.run(Measure.CSCA).magnitude)
        asymmetries.append(simulation.run(Measure.G).magnitude)

    integrated = mean_intensity[len(angles):]
    normalization = 2 * np.pi * np.dot(angular_weights, integrated)
    phase = mean_intensity[:len(angles)] / normalization
    g_from_angles = 2 * np.pi * np.dot(angular_weights, cosine * integrated) / normalization
    g_from_cross_sections = np.dot(scattering_weights, asymmetries) / np.sum(scattering_weights)
    np.testing.assert_allclose(g_from_angles, g_from_cross_sections, atol=2e-7, rtol=0)
    # The unscaled angular integral must agree with the Mie scattering cross
    # section up to the common wavenumber-squared factor for all diameters.
    wavenumber = 2 * np.pi * MEDIUM_INDEX / WAVELENGTH.to('meter').magnitude
    np.testing.assert_allclose(normalization / wavenumber ** 2, np.sum(scattering_weights), rtol=2e-7, atol=0)
    return phase, g_from_angles


def make_figure(diameter_sampling=DIAMETER_SAMPLING, angular_sampling=ANGULAR_SAMPLING):
    """Plot the number distributions and their ensemble phase functions."""
    angles = np.linspace(0, np.pi, angular_sampling)
    diameters_um = np.linspace(0.2, 2.5, 1000)
    colors = ('#253449', '#007f86', '#4676c4', '#d26435')
    phase_functions = []
    figure = make_subplots(
        rows=1, cols=2, column_widths=[0.4, 0.6], horizontal_spacing=0.17,
        subplot_titles=("Number distributions", "Scattering phase function"),
    )
    for width, color in zip(WIDTHS, colors):
        distribution = ParticleSizeDistribution.lognormal(MEDIAN_DIAMETER, width, sampling=diameter_sampling)
        phase, asymmetry = ensemble_phase_function(distribution, angles)
        phase_functions.append(phase)
        label = "Single size" if width == 1 else f"Geometric SD = {width:.2f}"
        if width == 1:
            figure.add_vline(x=1, line_color=color, line_dash="dash", annotation_text=label, row=1, col=1)
        else:
            sigma = np.log(width)
            density = np.exp(-0.5 * (np.log(diameters_um) / sigma) ** 2) / (diameters_um * sigma * np.sqrt(2 * np.pi))
            figure.add_scatter(
                x=diameters_um, y=density, mode="lines", line_color=color, fill="tozeroy",
                name=label, legendgroup=label, showlegend=False, row=1, col=1,
            )
        figure.add_scatter(
            x=np.rad2deg(angles), y=phase, mode="lines", line_color=color, line_dash="dash" if width == 1 else "solid",
            name=f"{label} (g = {asymmetry:.3f})", legendgroup=label, row=1, col=2,
        )
    figure.update_xaxes(title_text="Particle diameter [µm]", range=[0.2, 2.5], row=1, col=1)
    figure.update_yaxes(title_text="Number probability density [µm⁻¹]", range=[0, 10], row=1, col=1)
    figure.update_xaxes(title_text="Scattering angle [degrees]", range=[0, 180], dtick=30, row=1, col=2)
    figure.update_yaxes(title_text="Normalized phase function [sr⁻¹]", type="log", row=1, col=2)
    figure.update_layout(template="plotly_white", height=530, legend=dict(orientation="h", y=-0.25))
    return figure, np.asarray(phase_functions)


# %%
figure, phase_functions = make_figure()
figure.show()
