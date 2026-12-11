"""
Compare Gaussian and plane-wave phase functions
=====================================================

How much does focusing change the angular pattern for a 600 nm sphere?
Compare the GaussianPlaneWave approximation with the waist-defined Gaussian source
at two waists. Each curve integrates to one over solid angle. The lower
panel shows the percentage change in the fraction of light scattered per
steradian at each angle.

Circular polarization and a sphere centered on the beam axis give an
azimuth-independent intensity, so one meridian suffices. Zero degrees is
the forward direction.
"""
import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import Gaussian, GaussianPlaneWave, LeftCircular, Simulation, Sphere, ureg

sphere = Sphere(diameter=600 * ureg.nanometer, material=1.59, medium=1.33)
wavelength = 532 * ureg.nanometer
illumination = dict(wavelength=wavelength, optical_power=5 * ureg.milliwatt, polarization=LeftCircular())
angle = np.linspace(0, np.pi, 721)
angle_degrees = np.rad2deg(angle)


def phase_function(*, source):
    """Return the solid-angle-normalized angular intensity in inverse steradians."""
    simulation = Simulation(source=source, scatterer=sphere)
    elevation_field, azimuth_field = simulation.get_farfields(
        phi=(np.pi / 2 - angle) * ureg.radian,
        theta=np.zeros_like(angle) * ureg.radian,
        distance=1 * ureg.meter,
    )
    intensity = abs(elevation_field.m_as("volt/meter")) ** 2 + abs(azimuth_field.m_as("volt/meter")) ** 2
    return intensity / (2 * np.pi * np.trapezoid(intensity * np.sin(angle), angle))


# GaussianPlaneWave uses waist = 0.61 * wavelength / NA. Its normalized angular
# pattern is independent of NA, so one reference curve serves both waists.
reference_waist = 2 * ureg.micrometer
reference = phase_function(source=GaussianPlaneWave(
    **illumination, numerical_aperture=(0.61 * wavelength / reference_waist).to("").magnitude,
))

# %%
figure, (pattern, change) = plt.subplots(2, 1, sharex=True, figsize=(8, 6), layout="constrained")
pattern.semilogy(angle_degrees, reference, color="black", label="GaussianPlaneWave")
change.axhline(0, color="black", linewidth=0.8)
for waist_um, color, style in [(2.0, "teal", "--"), (0.35, "sienna", "-")]:
    focused = phase_function(source=Gaussian(**illumination, waist=waist_um * ureg.micrometer))
    pattern.semilogy(angle_degrees, focused, color=color, linestyle=style, label=f"Gaussian · {waist_um:g} µm")
    change.plot(angle_degrees, 100 * (focused / reference - 1), color=color, linestyle=style)

pattern.set_ylabel("Phase function [sr⁻¹]")
pattern.legend()
change.set(xlabel="Scattering angle [degrees]", ylabel="Change from GaussianPlaneWave [%]", xlim=(0, 180))
change.set_xticks(np.arange(0, 181, 30))
plt.show()

# %%
# For this sphere, the 2 µm waist gives nearly the same angular pattern as
# the plane-wave approximation. At a 0.35 µm waist the normalized phase function
# drops by about 12% at 90 degrees and 55% at 180 degrees.
