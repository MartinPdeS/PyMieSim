"""
Two rotating polarizers
========================

How much power reaches a photodiode behind two ideal linear polarizers?
Sweep both angles independently, then compare a slice with Malus's law.
"""

import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import Experiment, GaussianPlaneWaveSet, LinearPolarizer, PhotodiodeSet, SphereSet, ureg

angles = np.arange(181) * ureg.degree
source = GaussianPlaneWaveSet(
    wavelength=532 * ureg.nm,
    polarization=30 * ureg.degree,
    optical_power=1 * ureg.milliwatt,
    numerical_aperture=0.2,
)
particles = SphereSet(diameter=400 * ureg.nm, material=1.6, medium=1.0)
detectors = PhotodiodeSet(
    numerical_aperture=0.4,
    gamma_offset=90 * ureg.degree,
    phi_offset=0 * ureg.degree,
    sampling=1000,
    optics=[LinearPolarizer(angle=angles), LinearPolarizer(angle=angles)],
)
experiment = Experiment(source_set=source, scatterer_set=particles, detector_set=detectors)
power = experiment.run("coupling").to("nanowatt")
print(power.dims, power.shape)

# %%
# Axis 0 is the first polarizer encountered by the light. The bright diagonal
# shows aligned polarizers. Its brightness varies because the first polarizer
# selects a different component of the scattered light at each angle.

figure, axes = plt.subplots(ncols=2, figsize=(10, 4), layout="constrained")
image = axes[0].pcolormesh(angles.magnitude, angles.magnitude, power.magnitude.T, shading="nearest", cmap="inferno")
axes[0].set(xlabel="First polarizer (°)", ylabel="Second polarizer (°)", aspect="equal")
figure.colorbar(image, ax=axes[0], label="Power (nW)")

# With the first angle fixed at 30°, the second polarizer transmits half the
# aligned power at 75° and extinguishes the signal at 120°.

relative = power.magnitude[30] / power.magnitude[30, 30]
prediction = np.cos(np.deg2rad(angles.magnitude - 30)) ** 2
np.testing.assert_allclose(relative, prediction, atol=1e-14)
axes[1].plot(angles.magnitude, prediction, label="Malus’s law")
axes[1].plot(angles.magnitude[::10], relative[::10], "o", label="PyMieSim", fillstyle="none")
axes[1].set(xlabel="Second polarizer (°)", ylabel="Fraction of aligned power", title="First polarizer fixed at 30°")
axes[1].legend()
plt.show()
