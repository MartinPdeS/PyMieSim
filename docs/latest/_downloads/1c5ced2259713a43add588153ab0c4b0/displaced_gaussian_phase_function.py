"""
3D scattering from a sphere displaced across a Gaussian beam
==========================================================

The beam propagates along +z with incident linear polarization along x.
The 100 nm sphere is centered 150 nm along +x from the beam waist, in the
focal plane. Its displacement is parallel to the polarization axis.

The surface radius shows the angular scattering intensity relative to its
peak. Color shows the same intensity on a logarithmic scale. The red arrow
marks beam propagation and the blue arrow marks the x polarization axis.
The teal envelope sketches
the focused illumination in display units. The orange point marks the sphere
center, three waist radii along +x from the narrowest part of the envelope.
"""
from PyMieSim import Gaussian, Simulation, Sphere, ureg

source = Gaussian(
    wavelength=532 * ureg.nanometer,
    waist=50 * ureg.nanometer,
    optical_power=5 * ureg.milliwatt,
    polarization=0 * ureg.degree,
    particle_position=[150, 0, 0] * ureg.nanometer,
)

sphere = Sphere(
    diameter=100 * ureg.nanometer,
    material=1.59,
    medium=1.33
)

simulation = Simulation(source=source, scatterer=sphere)

figure = simulation.spf(sampling=61)

figure.plot(scale="log")
