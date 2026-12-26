"""
Compare Gaussian and plane-wave phase functions
=====================================================

How much does focusing change the angular pattern for a 600 nm sphere?
Compare the PlaneWave approximation with the waist-defined Gaussian source
at two waists. Each curve integrates to one over solid angle. The lower
panel shows the percentage change in the fraction of light scattered per
steradian at each angle.

Circular polarization and a sphere centered on the beam axis give an
azimuth-independent intensity, so one meridian suffices. Zero degrees is
the forward direction.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Gaussian, PlaneWave, LeftCircular, Simulation, Sphere, ureg

sphere = Sphere(diameter=600 * ureg.nanometer, material=1.59, medium=1.33)
wavelength = 532 * ureg.nanometer
illumination = dict(wavelength=wavelength, optical_power=5 * ureg.milliwatt, polarization=LeftCircular())
angle = np.linspace(0, np.pi, 721)
angle_degrees = np.rad2deg(angle)


def phase_function(*, source):
    """Return the solid-angle-normalized angular intensity in inverse steradians."""
    simulation = Simulation(source=source, scatterer=sphere)
    elevation_field, azimuth_field = simulation.farfields(
        phi=(np.pi / 2 - angle) * ureg.radian,
        theta=np.zeros_like(angle) * ureg.radian,
        distance=1 * ureg.meter,
    ).electric
    intensity = abs(elevation_field.m_as("volt/meter")) ** 2 + abs(azimuth_field.m_as("volt/meter")) ** 2
    return intensity / (2 * np.pi * np.trapezoid(intensity * np.sin(angle), angle))


# Normalization cancels the plane-wave amplitude.
reference = phase_function(source=PlaneWave(
    wavelength=wavelength, polarization=LeftCircular(), amplitude=1 * ureg.volt / ureg.meter,
))

# %%
figure = make_subplots(rows=2, cols=1, shared_xaxes=True)
figure.add_scatter(x=angle_degrees, y=reference, mode="lines", line_color="black", name="Plane wave", row=1, col=1)
figure.add_hline(y=0, line_color="black", line_width=1, row=2, col=1)
for waist_um, color, style in [(2.0, "teal", "dash"), (0.35, "sienna", "solid")]:
    focused = phase_function(source=Gaussian(**illumination, waist=waist_um * ureg.micrometer))
    label = f"Gaussian · {waist_um:g} µm"
    for row, values in enumerate((focused, 100 * (focused / reference - 1)), start=1):
        figure.add_scatter(
            x=angle_degrees, y=values, mode="lines", line_color=color, line_dash=style,
            name=label, legendgroup=label, showlegend=row == 1, row=row, col=1,
        )
figure.update_yaxes(title_text="Phase function [sr⁻¹]", type="log", row=1, col=1)
figure.update_yaxes(title_text="Change from plane wave [%]", row=2, col=1)
figure.update_xaxes(range=[0, 180], dtick=30)
figure.update_xaxes(title_text="Scattering angle [degrees]", row=2, col=1)
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), height=600)
figure.show()

# %%
# For this sphere, the 2 µm waist gives nearly the same angular pattern as
# the plane-wave approximation. At a 0.35 µm waist the normalized phase function
# drops by about 12% at 90 degrees and 55% at 180 degrees.
