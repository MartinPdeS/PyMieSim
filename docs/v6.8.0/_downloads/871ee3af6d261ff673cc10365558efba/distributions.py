"""
How does size dispersion change spectral resonances?
====================================================

Compare two lognormal number distributions with the same median diameter
of 1.5 µm and different geometric standard deviations. Hold the particle
index at 1.59 and the host index at 1.0 to isolate size effects. Assume
independent scattering in an optically thin sample.
"""

import plotly.graph_objects as go
import numpy as np
from PyMieSim import Experiment, ParticleSizeDistribution, PlaneWaveSet, PolarizationSet, SphereSet, ureg

wavelength = np.linspace(450, 800, 151)
source = PlaneWaveSet(
    wavelength=wavelength * ureg.nm,
    polarization=PolarizationSet(angles=0 * ureg.degree),
    amplitude=[1] * ureg.volt / ureg.meter,
)

# %%
figure = go.Figure()
for width in (1.005, 1.08):
    distribution = ParticleSizeDistribution.lognormal(median_diameter=1500 * ureg.nm, geometric_std=width, sampling=128)
    particles = SphereSet(diameter=distribution.diameters, material=[1.59], medium=[1.0])
    experiment = Experiment(source_set=source, scatterer_set=particles)
    mean = experiment.average_size_distribution(distribution, "Csca").as_simulation_result()
    figure.add_scatter(x=wavelength, y=mean.to("micrometer**2").magnitude, mode="lines", name=f"Geometric SD {width}")
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), xaxis_title="Vacuum wavelength (nm)", yaxis_title="Mean cross section per particle (µm²)")
figure.show()

# %%
# Different diameters peak at different wavelengths, smoothing the average.
# The mean projected area also changes with width at fixed median. Compare
# the shape as well as the level, and refine quadrature before fitting data.
#
# Near 500 nm, a narrow distribution preserves the peak. The broader
# population smooths that peak into a shoulder.
