"""
Coupled scattering from a dimer
===============================

Compare the integrated cross sections with a map of the local electric field.
The beam propagates along z. Both spheres participate in the coupled solve.
"""

import numpy as np
from PyMieSim import PlaneWave, Simulation, Sphere, SphereCluster, ureg

left = Sphere(diameter=160 * ureg.nm, material=1.8, medium=1.0, position=[-110, 0, 0] * ureg.nm)
right = Sphere(diameter=140 * ureg.nm, material=2.1 + 0.02j, medium=1.0, position=[110, 0, 0] * ureg.nm)
cluster = SphereCluster(particles=[left, right])
source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
simulation = Simulation(source=source, scatterer=cluster)
result = simulation.run("Csca", "Cext", "Cabs", tolerance=1e-7)
print(result["Csca"].quantity.to("nm^2"), result.diagnostics)

# %%
simulation.plot_system()

# %%
# Resolve the near field separately. Convergence of integrated power alone
# cannot establish the accuracy of fields inside the gap.

x, z = np.meshgrid(np.linspace(-275, 275, 65), np.linspace(-175, 175, 43))
positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nm
resolved = Simulation(source=source, scatterer=cluster, max_order=10)
fields = resolved.fields(positions=positions)
fields.plot(quantity="enhancement", reference=source.amplitude)

# %%
resolved.farfields(sampling=61).plot_3d()
