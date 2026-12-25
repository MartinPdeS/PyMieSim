"""
Size distribution: independent scattering only
==============================================

Average isolated-sphere cross sections over a lognormal number distribution.
This is the non-interacting approximation: no interparticle electromagnetic
coupling, multiple scattering, positional correlations, or interference between
particles is modeled. The result is a mean per particle, not a sample total.
"""
import numpy as np
import plotly.graph_objects as go
from PyMieSim import (
    Measure,
    Experiment, ParticleSizeDistribution, PlaneWaveSet, PolarizationSet, SphereSet, ureg,
)

source = PlaneWaveSet(
    wavelength=np.linspace(400, 800, 40) * ureg.nanometer,
    polarization=PolarizationSet(angles=0 * ureg.degree),
    amplitude=[1] * ureg.volt / ureg.meter,
)

# %%
figure = go.Figure()
for sampling in (16, 32, 64):
    distribution = ParticleSizeDistribution.lognormal(
        median_diameter=150 * ureg.nanometer,
        geometric_std=1.25,
        sampling=sampling,
    )
    experiment = Experiment(
        source_set=source,
        scatterer_set=SphereSet(diameter=distribution.diameters, material=[1.5], medium=[1.0]),
    )
    result = experiment.average_size_distribution(
        distribution, Measure.CSCA,
    ).as_simulation_result().to("nanometer ** 2")
    figure.add_scatter(x=result.coords["source:wavelength"] * 1e9, y=result.magnitude, mode="lines", name=f"{sampling} quadrature nodes")

figure.update_layout(
    template="plotly_white", legend=dict(orientation="h", y=-0.25),
    xaxis_title="Wavelength [nm]",
    yaxis_title="Mean scattering cross section per particle [nm²]",
    title="Lognormal sizes — non-interacting particles only"
)
figure.show()
