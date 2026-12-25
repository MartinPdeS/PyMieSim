"""
InfiniteCylinder Scatterer Bohren-Huffman figure 8.7
====================================================

"""

# %%
import numpy
import plotly.graph_objects as go
from plotly.colors import qualitative
from PyMieSim import (
    Measure,
    ureg,
    InfiniteCylinderSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)
from PyMieSim.directories import validation_data_path


theoretical = numpy.genfromtxt(
    f"{validation_data_path}/bohren_huffman/figure_87.csv", delimiter=","
)

diameter = numpy.geomspace(10, 6000, 800) * ureg.nanometer
volume = numpy.pi * (diameter.to_base_units().magnitude / 2) ** 2

source = PlaneWaveSet(
    wavelength=[632.8] * ureg.nanometer,
    polarization=PolarizationSet(angles=[0, 90] * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = InfiniteCylinderSet(
    diameter=diameter,
    material=[1.55],
    medium=[1],
)

experiment = Experiment(
    scatterer_set=scatterer,
    source_set=source,
)

values = experiment.run(Measure.CSCA).as_numpy()

data = values / volume * 1e-4 / 100

# %%
figure = go.Figure()
diameter_um = diameter.to("micrometer").magnitude
for index, angle in enumerate((0, 90)):
    figure.add_scatter(x=diameter_um, y=data[index], mode="lines", name=f"PyMieSim {angle}°",
                       line_color=qualitative.Plotly[index], legendgroup=str(angle))
    figure.add_scatter(x=diameter_um, y=theoretical[index], mode="lines", name=f"B&H 8.7 {angle}°",
                       line=dict(color="black", dash="dash", width=1), legendgroup=str(angle))
figure.update_layout(template="plotly_white", xaxis_title="Diameter (µm)", yaxis_title="Scattering width / geometric area (µm⁻¹)")
figure.show()
