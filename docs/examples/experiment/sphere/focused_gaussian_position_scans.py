"""
Scan a sphere across and around a Gaussian waist
================================================

Move a 100 nm sphere through an x-polarized beam. A fixed photodiode
collects scattered power while the beam waist stays at the origin.
Each point represents a separate sphere configuration.
"""
import matplotlib.pyplot as plt
import numpy as np
from PyMieSim import Experiment, GaussianSet, PhotodiodeSet, PositionSet, SphereSet, ureg


source = GaussianSet(wavelength=532 * ureg.nm, waist=150 * ureg.nm,
                     polarization=0 * ureg.degree, optical_power=1 * ureg.mW)
detector = PhotodiodeSet(numerical_aperture=0.25, phi_offset=35 * ureg.degree,
                         gamma_offset=0 * ureg.degree, sampling=128)
geometry = dict(diameter=100 * ureg.nm, material=[1.59], medium=[1.0])

# %%
# A straight scan retains the signed x coordinate as its plotting axis.
# For selected offsets, pass the coordinates directly, for example
# ``position=[[0, 0, 0], [50, 0, 0], [150, 0, 0]] * ureg.nm``.
line = PositionSet.line(start=[-200, 0, 0] * ureg.nm, stop=[200, 0, 0] * ureg.nm, samples=31)
spheres = SphereSet(position=line, **geometry)
power = Experiment(source_set=source, scatterer_set=spheres, detector_set=detector).run("coupling")

# %%
figure, axis = plt.subplots()
power.to("nW").plot(x="scatterer:x", ax=axis, show=False, legend=False)
axis.xaxis.set_major_formatter(lambda meters, _: f"{meters * 1e9:g}")
axis.set(xlabel="Sphere x position (nm)", ylabel="Collected power (nW)")
figure.tight_layout()
plt.show()

# %%
# A circular scan changes both x and y. The result uses one ordered position
# index and retains all three physical coordinates. Recover the azimuth from
# those coordinates to plot the power around the beam at fixed radius.
circle = PositionSet.circle(radius=150 * ureg.nm, plane="xy", samples=36)
spheres = SphereSet(position=circle, **geometry)
power = Experiment(source_set=source, scatterer_set=spheres, detector_set=detector).run("coupling")
xyz = power.metadata["positions"].m_as("nm")
angle = np.rad2deg(np.unwrap(np.arctan2(xyz[:, 1], xyz[:, 0])))

# %%
figure, axis = plt.subplots()
axis.plot(angle, power.quantity.m_as("nW"), ".-")
axis.set(xlabel="Sphere azimuth (degrees)", ylabel="Collected power (nW)")
figure.tight_layout()
plt.show()
