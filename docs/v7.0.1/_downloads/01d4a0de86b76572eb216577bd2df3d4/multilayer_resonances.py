"""
Absorption and resonances in concentric layers
==============================================

Resolve power deposition from the core outward and follow the two lowest
electric and magnetic orders across a vacuum wavelength scan.
"""

import numpy as np
from PyMieSim import MultilayerSphere, PlaneWave, Simulation, ureg

radii = [45, 70, 95, 125] * ureg.nm
materials = [3.5 + 0.03j, 2.8, 3.2 + 0.01j, 3.5]
particle = MultilayerSphere(radii=radii, materials=materials, medium=1.0)
source = PlaneWave(wavelength=650 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
simulation = Simulation(source=source, scatterer=particle)
absorbed = simulation.layer_absorption()
total = simulation.run("Pabs").quantity
print("Sum of layers and total absorption", absorbed.sum(), total)
print(absorbed.to("attowatt"))

# %%
simulation.multipoles().plot_contributions()

# %%
# A minimum of the electric coefficient is a candidate for further study.
# Check internal excitation and refine the wavelength grid before interpreting it.

wavelengths = np.linspace(400, 1000, 121) * ureg.nm
spectrum = simulation.multipoles(wavelengths=wavelengths, max_order=2)
print(spectrum.resonances(family="magnetic", order=1))
print(spectrum.anapole_candidates(order=1))

# %%
spectrum.plot_spectrum(orders=(1, 2))

# %%
spectrum.plot_phase(orders=(1, 2))

# %%
spectrum.plot_argand(orders=(1, 2))
