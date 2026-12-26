"""
Collect focused-beam scattering from a coated sphere
====================================================

Place a concentric core-shell sphere at the waist of an unclipped Gaussian
beam and collect its side-scattered light. The shell thickness is radial; the
particle's outer diameter is the core diameter plus twice this thickness.
This calculation describes far fields and detector power, not near fields.
"""

from PyMieSim import CoreShell, Gaussian, Measure, Photodiode, Simulation, ureg

source = Gaussian(
    wavelength=532 * ureg.nanometer,
    waist=500 * ureg.nanometer,
    optical_power=5 * ureg.milliwatt,
    polarization=0 * ureg.degree,
)
particle = CoreShell(
    core_diameter=300 * ureg.nanometer,
    shell_thickness=50 * ureg.nanometer,
    core_material=1.5,
    shell_material=1.4,
    medium=1.33,
)
detector = Photodiode(
    numerical_aperture=0.3,
    phi_offset=90 * ureg.degree,
    gamma_offset=0 * ureg.degree,
    medium=1.33,
    sampling=2000,
)
simulation = Simulation(source=source, scatterer=particle, detector=detector)
power = simulation.run(Measure.COUPLING).quantity
print(f"Side-scattered detector power: {power.to('nanowatt'):.2f~P}")

# %%
# Visualize the angular scattering response. Increase detector sampling
# separately to check the accuracy of the collected power.
figure = simulation.spf(sampling=100).plot()
