"""
Polarization conversion by a three-layer sphere
===============================================

How does a circular input become partly linearly polarized? Calculate the
scattering-plane response once, then apply different incident Stokes vectors.
Use a 200 nm core, 25 and 45 nm coatings and illustrative real indices.
The matrix is independent of the plane wave's initial Jones vector.
"""

import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import PlaneWave, Simulation, ThreeLayerSphere, ureg

particle = ThreeLayerSphere(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=45 * ureg.nanometer,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
source = PlaneWave(
    wavelength=600 * ureg.nanometer,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
simulation = Simulation(scatterer=particle, source=source)
response = simulation.mueller_matrix(angles=np.arange(181) * ureg.degree)
print(response.shape)
print(response.matrix.magnitude[90].round(4))

# %%
# M11 gives the angular intensity response to unpolarized light. The other
# three panels divide by M11 to reveal the polarization response even where
# the scattered signal is weak.

figure = response.plot(normalized=True, show=False)
plt.show()

# %%
# For unpolarized light Q/I equals M12/M11. Changing the sign of incident V
# reverses the scattered U component. All three inputs have equal intensity.

for incident in ([1, 0, 0, 0], [1, 0, 0, 1], [1, 0, 0, -1]):
    output = response.apply(stokes=incident).magnitude[90]
    print(f"Input {incident} at 90° gives normalized I, Q, U, V = {(output / output[0]).round(4)}")

# %%
# Display the full matrix on a shared vertical scale. Rows give the output
# components and columns give the inputs, both in I, Q, U, V order.

figure = response.plot_matrix(show=False)
plt.show()
