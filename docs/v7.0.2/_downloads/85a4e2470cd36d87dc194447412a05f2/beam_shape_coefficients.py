"""
Regular multipole illumination of a sphere
==========================================

Specify the electric and magnetic incident multipoles in the documented
PyMieSim normalization and inspect the resulting complex fields. Increase the
angular sample counts and multipole truncation to check convergence.
"""

import numpy as np
from PyMieSim import BeamShapeCoefficients, Simulation, Sphere, ureg

electric_coefficients = {(1, 0): 1.0, (2, 1): 0.3j}
magnetic_coefficients = {(2, -1): 0.2}
beam = BeamShapeCoefficients(wavelength=620 * ureg.nanometer, electric=electric_coefficients, magnetic=magnetic_coefficients, amplitude=1 * ureg.volt / ureg.meter)
particle = Sphere(diameter=300 * ureg.nanometer, material=1.5, medium=1.33)
simulation = Simulation(source=beam, scatterer=particle)

x, z = np.meshgrid(np.linspace(-400, 400, 9), np.linspace(-400, 400, 9))
positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nanometer
fields = simulation.fields(positions=positions, polar_samples=6, azimuth_samples=12)
print("Electric field at the center:", fields.electric[4, 4])
print("Magnetic field at the center:", fields.magnetic[4, 4])

# %%
figure = fields.plot(field="electric", vectors=True, show=False)
figure.show()
