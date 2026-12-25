"""
Identify electric and magnetic scattering resonances
====================================================

Resolve the first three multipole orders of a 400 nm absorbing sphere as the
vacuum wavelength changes. Integrated scattering efficiencies add across
orders; their complex angular amplitudes interfere.
"""

import numpy as np
import plotly.graph_objects as go
from PyMieSim import PlaneWave, Simulation, Sphere, ureg

wavelengths = np.linspace(400, 900, 101) * ureg.nanometer
electric_scattering = []
magnetic_scattering = []
for wavelength in wavelengths:
    particle = Sphere(diameter=400 * ureg.nanometer, material=2.1 + 0.02j, medium=1.0)
    source = PlaneWave(wavelength=wavelength, polarization=0 * ureg.degree, amplitude=1 * ureg.volt / ureg.meter)
    modes = Simulation(scatterer=particle, source=source).multipoles()
    electric_scattering.append(modes.electric_scattering[:3])
    magnetic_scattering.append(modes.magnetic_scattering[:3])
electric_scattering = np.asarray(electric_scattering)
magnetic_scattering = np.asarray(magnetic_scattering)

figure = go.Figure()
for order in range(3):
    figure.add_scatter(x=wavelengths.magnitude, y=electric_scattering[:, order], name=f"Electric n={order + 1}")
    figure.add_scatter(x=wavelengths.magnitude, y=magnetic_scattering[:, order], name=f"Magnetic n={order + 1}", line_dash="dash")
figure.update_layout(xaxis_title="Vacuum wavelength (nm)", yaxis_title="Scattering efficiency")
figure.show()

# %%
# At one wavelength, add the complex amplitudes before calculating intensity.
# Summing the individual intensities would omit interference between modes.

angles = np.linspace(0, 180, 181) * ureg.degree
s1_orders, s2_orders = modes.angular_amplitudes(angles=angles)
print("Electric coefficient phases (rad):", np.angle(modes.electric[:3]))
print("S1 intensity at 90 degrees:", abs(s1_orders.sum(axis=0)[90])**2)
