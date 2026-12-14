"""
Scattering efficiency of a sphere
=================================

PyMieSim makes it easy to create a source and a scatterer. With these objects
defined, it is possible to use PyMieSim to find the scattering efficiency of the
scatterer. This feature can be used to plot a graph of the scattering efficiency
of a sphere as a function of the permittivity and the size parameter.
"""

import numpy
from PyMieSim import (
    Measure,
    ureg,
    SphereSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)
import plotly.graph_objects as go


polarization_state = PolarizationSet(
    angles=90 * ureg.degree,
)

permittivity = numpy.linspace(-10, 50, 400)

index = numpy.sqrt(permittivity.astype(complex))

diameter = numpy.linspace(1, 200, 400) * ureg.nanometer

source = PlaneWaveSet(
    wavelength=[400] * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = SphereSet(
    diameter=diameter,
    material=index,
    medium=[1]
)

experiment = Experiment(scatterer_set=scatterer, source_set=source)

data = experiment.run(Measure.QSCA).as_numpy()

# %%
figure = go.Figure()
figure.add_heatmap(
    x=permittivity, y=diameter.to("nanometer").magnitude, z=numpy.log(data),
    colorscale="Viridis", colorbar_title="ln(Qsca)",
)
figure.update_layout(template="plotly_white", xaxis_title="Relative permittivity", yaxis_title="Diameter (nm)")
figure.show()
