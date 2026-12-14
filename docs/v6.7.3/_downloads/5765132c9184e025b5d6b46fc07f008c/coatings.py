"""
How much of a coating signal comes from increased size?
=======================================================

Keep a 120 nm core of index 1.59 fixed in a medium of index 1.33 at
532 nm. Compare a lower-index shell with two controls. A shell matching
the host should be invisible. A shell matching the core should scatter
like a homogeneous sphere of the enlarged diameter.
"""

import plotly.graph_objects as go
import numpy as np
from PyMieSim import CoreShellSet, Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg

thickness = np.arange(1, 51)
source = PlaneWaveSet(
    wavelength=[532] * ureg.nm,
    polarization=PolarizationSet(angles=0 * ureg.degree),
    amplitude=[1] * ureg.volt / ureg.meter,
)
curves = {}
for index in (1.33, 1.45, 1.59):
    particle = CoreShellSet(
        core_diameter=[120] * ureg.nm,
        shell_thickness=thickness * ureg.nm,
        core_material=[1.59],
        shell_material=[index],
        medium=[1.33],
    )
    curves[index] = Experiment(source_set=source, scatterer_set=particle).run("Csca").quantity.m_as("nm**2")
solid = SphereSet(diameter=(120 + 2 * thickness) * ureg.nm, material=[1.59], medium=[1.33])
reference = Experiment(source_set=source, scatterer_set=solid).run("Csca").quantity.m_as("nm**2")
np.testing.assert_allclose(curves[1.59], reference, rtol=1e-6)
np.testing.assert_allclose(curves[1.33], curves[1.33][0], rtol=1e-6)

# %%
figure = go.Figure()
for index, cross_section in curves.items():
    figure.add_scatter(x=thickness, y=cross_section, mode="lines", name=f"Shell index {index}")
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), xaxis_title="Radial coating thickness (nm)", yaxis_title="Scattering cross section (nm²)")
figure.show()

# %%
# At each thickness all three particles have the same outer diameter.
# The difference between curves measures the effect of shell contrast.
#
# At 50 nm thickness, the intermediate shell produces a cross section
# between the two controls even though all outer diameters are 220 nm.
