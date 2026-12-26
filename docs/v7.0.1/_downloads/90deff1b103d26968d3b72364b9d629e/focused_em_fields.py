"""
Focused electromagnetic fields of a displaced coated sphere
===========================================================

The plot shows the complex electric-field magnitude, not irradiance. Increase
both quadrature sample counts and compare complex fields for convergence.
"""

import numpy as np
from PyMieSim import CoreShell, Gaussian, LeftCircular, Simulation, ureg

polarization = LeftCircular()
beam = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer, optical_power=2 * ureg.milliwatt, polarization=polarization)
particle = CoreShell(core_diameter=220 * ureg.nanometer, shell_thickness=80 * ureg.nanometer, core_material=1.65 + 0.02j, shell_material=1.45, medium=1.33, position=[60, -35, 40] * ureg.nanometer)
simulation = Simulation(source=beam, scatterer=particle)

x, z = np.meshgrid(np.linspace(-600, 600, 17), np.linspace(-600, 600, 17))
positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nanometer
fields = simulation.fields(positions=positions, polar_samples=6, azimuth_samples=12)
print("Electric field at the beam focus:", fields.electric[8, 8])
print("Magnetic field at the beam focus:", fields.magnetic[8, 8])

# %%
figure = fields.plot(field="electric", component="magnitude", vectors=True, show=False)
figure.show()
