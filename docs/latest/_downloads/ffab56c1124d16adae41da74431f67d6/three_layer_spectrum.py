"""
How a second coating changes the scattering spectrum
====================================================

Start with a 200 nm core and a 25 nm inner shell in a transparent medium.
Compare the original particle with two outer coatings. All refractive
indices are illustrative constants, so the spectral changes here come
from the size parameters. A zero outer thickness removes that layer.
"""

import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import Experiment, Measure, PlaneWaveSet, ThreeLayerSphereSet, ureg

wavelengths = np.arange(400, 801) * ureg.nanometer
thicknesses = [0, 20, 45] * ureg.nanometer
source = PlaneWaveSet(
    wavelength=wavelengths,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
particles = ThreeLayerSphereSet(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=thicknesses,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
experiment = Experiment(source_set=source, scatterer_set=particles)
result = experiment.run(Measure.CSCA, Measure.QSCA)
area = result["Csca"].to("micrometer**2").as_numpy()
efficiency = result["Qsca"].as_numpy()
print(result["Csca"].dims, area.shape)

# %%
# Rows correspond to vacuum wavelengths and columns to outer thicknesses.
# Compare the scattering cross section with the efficiency, which divides
# that cross section by the projected area of each particle.

row = np.flatnonzero(wavelengths.magnitude == 600)[0]
for column, thickness in enumerate(thicknesses.magnitude):
    print(f"{thickness:2d} nm coating at 600 nm   Csca = {area[row, column]:.5f} µm²   Qsca = {efficiency[row, column]:.4f}")

# %%
figure, axes = plt.subplots(ncols=2, figsize=(10, 4), layout="constrained")
colors = ("#485569", "#008578", "#c84c21")
for axis, values, label in zip(axes, (area, efficiency), ("Scattering cross section (µm²)", "Scattering efficiency")):
    for column, thickness in enumerate(thicknesses.magnitude):
        axis.plot(wavelengths.magnitude, values[:, column], color=colors[column], linewidth=2, label=f"{thickness} nm")
    axis.set(xlabel="Vacuum wavelength (nm)", ylabel=label, xlim=(400, 800), ylim=(0, None))
    axis.grid(alpha=0.2)
    axis.spines[["top", "right"]].set_visible(False)
axes[0].legend(title="Outer shell", frameon=False)
plt.show()
