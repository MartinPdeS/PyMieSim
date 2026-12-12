"""
Polarization from an unpolarized beam
=====================================

Vary the outer coating of a spherical particle. A zero outer thickness
gives the one-shell reference. The signed Q/I contrast is positive for
preferential parallel scattering and negative for perpendicular scattering.
"""

import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, ThreeLayerSphereSet, ureg

particles = ThreeLayerSphereSet(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=[0, 20, 45] * ureg.nanometer,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
illumination = PlaneWaveSet(
    wavelength=600 * ureg.nanometer,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
experiment = Experiment(source_set=illumination, scatterer_set=particles)
response = experiment.mueller_matrix(sampling=361, normalization="relative")
print(response.dims, response.shape)
thicknesses = response.coords["scatterer:outer_shell_thickness"].m_as("nm")
angles = response.angles.m_as("degree")
contrast = response.M12.magnitude
print("Q/I at 90 degrees", contrast[:, 180].round(4))

# %%
# Each curve is one outer thickness. The response is defined in the local
# scattering plane at each angle.

figure, axis = plt.subplots(figsize=(8, 4), layout="constrained")
axis.axhline(0, color="0.6", linewidth=0.8)
for thickness, trace, style in zip(thicknesses, contrast, ("-", "--", "-.")):
    axis.plot(angles, trace, linestyle=style, linewidth=2, label=f"{thickness:.0f} nm")
axis.set(xlabel="Scattering angle (degrees)", ylabel="Scattered Q/I", xlim=(0, 180), xticks=np.arange(0, 181, 30))
axis.legend(title="Outer shell", frameon=False)
axis.grid(alpha=0.2)
plt.show()
