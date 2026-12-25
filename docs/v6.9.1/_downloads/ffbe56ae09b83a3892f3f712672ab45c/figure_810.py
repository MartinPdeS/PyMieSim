"""
InfiniteCylinder Scatterer Bohren-Huffman figure 8.10
=====================================================

"""

# %%
import numpy
import plotly.graph_objects as go
from PyMieSim import (
    PlaneWave,
    InfiniteCylinder,
    PolarizationState,
    Simulation,
    ureg,
)
from PyMieSim.directories import validation_data_path

theoretical = numpy.genfromtxt(
    f"{validation_data_path}/bohren_huffman/figure_810.csv", delimiter=","
)

x = theoretical[:, 0]
y = theoretical[:, 1]

polarization_state = PolarizationState(angle=90 * ureg.degree)

source = PlaneWave(
    wavelength=470 * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = InfiniteCylinder(
    diameter=3000 * ureg.nanometer,
    material=(1.0 + 0.07j),
    medium=1.0,
)

setup = Simulation(
    scatterer=scatterer,
    source=source
)

s1s2 = setup.s1s2(sampling=800)

data = (numpy.abs(s1s2.S1) ** 2 + numpy.abs(s1s2.S2) ** 2) * (
    0.5 / (numpy.pi * source.wavenumber_vacuum.to_base_units())
) ** (1 / 4)


# %%
figure = go.Figure()
figure.add_scatter(x=s1s2.phi.to("degree").magnitude, y=data.magnitude, mode="lines", name="PyMieSim")
figure.add_scatter(x=x, y=y, mode="lines", line_dash="dash", name="Bohren & Huffman 8.10")
figure.update_layout(template="plotly_white", xaxis_title="Scattering angle (°)", yaxis_title="Phase function", yaxis_type="log")
figure.show()


# -
