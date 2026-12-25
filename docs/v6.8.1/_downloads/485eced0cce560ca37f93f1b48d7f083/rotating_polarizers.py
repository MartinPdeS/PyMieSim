"""
Two rotating polarizers
========================

How much power reaches a photodiode behind two ideal linear polarizers?
Sweep both angles independently, then compare a slice with Malus's law.
"""

from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, LinearPolarizer, PhotodiodeSet, SphereSet, ureg

angles = np.arange(181) * ureg.degree
source = PlaneWaveSet(
    wavelength=532 * ureg.nm,
    polarization=30 * ureg.degree,
    amplitude=1e5 * ureg.volt / ureg.meter,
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

figure = make_subplots(rows=1, cols=2, horizontal_spacing=0.24, subplot_titles=("Transmitted power", "First polarizer fixed at 30°"))
figure.add_heatmap(
    x=angles.magnitude, y=angles.magnitude, z=power.magnitude.T, colorscale="Inferno",
    colorbar=dict(title="nW", x=0.39, thickness=12), row=1, col=1,
)
figure.update_xaxes(title_text="First polarizer (°)", constrain="domain", row=1, col=1)
figure.update_yaxes(title_text="Second polarizer (°)", scaleanchor="x", row=1, col=1)

# With the first angle fixed at 30°, the second polarizer transmits half the
# aligned power at 75° and extinguishes the signal at 120°.

relative = power.magnitude[30] / power.magnitude[30, 30]
prediction = np.cos(np.deg2rad(angles.magnitude - 30)) ** 2
np.testing.assert_allclose(relative, prediction, atol=1e-14)
figure.add_scatter(x=angles.magnitude, y=prediction, mode="lines", name="Malus’s law", row=1, col=2)
figure.add_scatter(x=angles.magnitude[::10], y=relative[::10], mode="markers", marker_symbol="circle-open", name="PyMieSim", row=1, col=2)
figure.update_xaxes(title_text="Second polarizer (°)", row=1, col=2)
figure.update_yaxes(title_text="Fraction of aligned power", row=1, col=2)
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25))
figure.show()
