"""
Where should a detector sit to separate two particle sizes?
===========================================================

Compare 400 and 500 nm spheres of index 1.50 in air under 650 nm illumination.
A detector at zero degrees looks forward. Ignore the direct beam and stray
light. Rank positions by absolute power difference for an ideal detector
with angle-independent additive noise.
"""

import plotly.graph_objects as go
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, PhotodiodeSet, PolarizationSet, SphereSet, ureg

angle = np.arange(15, 166, 2)
source = PlaneWaveSet(
    wavelength=[650] * ureg.nm,
    polarization=PolarizationSet(angles=90 * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)
detector = PhotodiodeSet(
    numerical_aperture=[0.15], phi_offset=angle * ureg.degree, gamma_offset=0 * ureg.degree, sampling=[1024]
)
signals = {}
for diameter in (400, 500):
    particle = SphereSet(diameter=[diameter] * ureg.nm, material=[1.50], medium=[1.0])
    experiment = Experiment(source_set=source, scatterer_set=particle, detector_set=detector)
    signals[diameter] = experiment.run("coupling").quantity.m_as("nW")
difference = abs(signals[500] - signals[400])
best = angle[difference.argmax()]

# %%
figure = go.Figure()
for diameter, signal in signals.items():
    figure.add_scatter(x=angle, y=signal, mode="lines", name=f"{diameter} nm")
figure.add_vline(x=float(best), line_color="gray", line_dash="dash", annotation_text=f"Largest gap at {best}°")
figure.update_yaxes(type="log")
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), xaxis_title="Detector offset (degrees)", yaxis_title="Collected power (nW)")
figure.show()

# %%
# The selected angle is the best sampled position for this criterion.
# Equal vertical gaps on a log scale represent equal ratios. Shot noise or
# direct beam leakage would require a different ranking.
#
# The largest absolute gap occurs at the first sampled angle, 15 degrees.
# Near 70 degrees the curves cross, making the two sizes difficult to
# distinguish even though each produces a measurable signal.
