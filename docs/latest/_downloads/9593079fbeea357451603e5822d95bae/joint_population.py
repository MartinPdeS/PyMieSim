"""
Joint particle size and material populations
============================================

Two populations can have identical size and material marginals yet produce
unequal scattering when those properties are correlated. This example computes
the independent-particle number average for correlated and independent cases.
The weights represent particle numbers, not volume or detected intensity.
"""

import plotly.graph_objects as go
from PyMieSim import Experiment, JointParticleDistribution, Measure, PlaneWaveSet, SphereSet, ureg

wavelengths = [450, 500, 550, 600, 650, 700] * ureg.nanometer
source = PlaneWaveSet(wavelength=wavelengths, polarization=0 * ureg.degree,
                      amplitude=1 * ureg.volt / ureg.meter)
populations = {
    "Correlated": JointParticleDistribution(
        diameters=[100, 300] * ureg.nanometer,
        properties={"material": [1.4, 1.8]},
        number_weights=[[0.4, 0.1], [0.1, 0.4]],
    ),
    "Independent": JointParticleDistribution(
        diameters=[100, 300] * ureg.nanometer,
        properties={"material": [1.4, 1.8]},
        number_weights=[[0.25, 0.25], [0.25, 0.25]],
    ),
}
figure = go.Figure()
for label, population in populations.items():
    particles = SphereSet(diameter=population.diameters, material=population.properties["material"], medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=particles)
    result = experiment.average_size_distribution(population, Measure.CSCA).as_simulation_result().to("nanometer ** 2")
    figure.add_scatter(x=wavelengths.magnitude, y=result.magnitude, mode="lines+markers", name=label)
figure.update_layout(template="plotly_white", title="Size–material correlation in independent scattering",
                     xaxis_title="Vacuum wavelength [nm]", yaxis_title="Mean scattering cross section [nm²]")
figure.show()
