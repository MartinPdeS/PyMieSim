"""
Collect side-scattered power from a focused Gaussian beam
=========================================================

Place a 600 nm sphere at the waist of an unclipped beam and collect light
with a photodiode oriented at 90 degrees. The waist sets the Gaussian
envelope radius (the paraxial 1/e field radius). The optical power is the
total incident beam power in the host medium.
"""

from PyMieSim import Gaussian, Measure, Photodiode, Simulation, Sphere, ureg

source = Gaussian(
    wavelength=532 * ureg.nanometer,
    waist=2 * ureg.micrometer,
    optical_power=5 * ureg.milliwatt,
    polarization=0 * ureg.degree,
)
sphere = Sphere(diameter=600 * ureg.nanometer, material=1.59, medium=1.33)
detector = Photodiode(
    numerical_aperture=0.3,
    phi_offset=90 * ureg.degree,
    gamma_offset=0 * ureg.degree,
    medium=1.33,
    sampling=2000,
)
simulation = Simulation(source=source, scatterer=sphere, detector=detector)
collected_power = simulation.run(Measure.COUPLING).quantity
print(f"Power collected by the side detector: {collected_power.to('nanowatt'):.2f~P}")

# %%
# Rotate the schematic to see the detector's collection cone at 90° to
# the beam. The sphere and beam envelope are drawn for visibility.
figure = simulation.plot_system()
