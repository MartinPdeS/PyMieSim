"""
Can one scattering measurement determine nanoparticle size?
===========================================================

A single scattering cross section at 532 nm is consistent with several
diameters if composition is unknown. Use a 100 nm sphere of index 1.50
in water as a synthetic target. Locate the same signal on two other
index curves. The target is noise-free and the medium index is fixed.
"""

import plotly.graph_objects as go
from plotly.colors import qualitative
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg

diameter = np.linspace(40, 180, 281)
source = PlaneWaveSet(
    wavelength=[532] * ureg.nm,
    polarization=PolarizationSet(angles=0 * ureg.degree),
    amplitude=[1] * ureg.volt / ureg.meter,
)
curves = {}
for index in (1.4, 1.5, 1.6):
    spheres = SphereSet(diameter=diameter * ureg.nm, material=[index], medium=[1.33])
    result = Experiment(source_set=source, scatterer_set=spheres).run("Csca")
    curves[index] = result.quantity.m_as("nm**2")
target = curves[1.5][diameter == 100].item()

# %%
figure = go.Figure()
for color, (index, cross_section) in zip(qualitative.Plotly, curves.items()):
    assert np.all(np.diff(cross_section) > 0) and cross_section[0] < target < cross_section[-1]
    inferred = np.interp(target, cross_section, diameter)
    figure.add_scatter(x=diameter, y=cross_section, line_color=color, legendgroup=str(index), mode="lines", name=f"n = {index}, match at {inferred:.1f} nm")
    figure.add_scatter(x=[inferred], y=[target], mode="markers", marker_color=color, legendgroup=str(index), showlegend=False)
figure.add_hline(y=target, line_color="gray", line_dash="dash")
figure.update_yaxes(type="log")
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), xaxis_title="Diameter (nm)", yaxis_title="Scattering cross section (nm²)")
figure.show()

# %%
# Higher contrast requires a smaller sphere for this particular signal.
# Interpolation assumes monotonicity on the selected interval. At larger
# sizes, resonances may create multiple solutions even at fixed index.
#
# The same signal gives diameters from about 85 to 139 nm across these
# three index hypotheses.
