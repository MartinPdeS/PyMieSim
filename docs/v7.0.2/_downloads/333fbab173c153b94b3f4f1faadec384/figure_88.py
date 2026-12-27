"""
InfiniteCylinder Scatterer Bohren-Huffman figure 8.8
====================================================

"""

# Standard library imports
import numpy as np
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

# Load theoretical data
theoretical_data = np.genfromtxt(
    f"{validation_data_path}/bohren_huffman/figure_88.csv", delimiter=","
)

# Define parameters
medium_index = 1.335
# The packaged reference curves use 632.8 nm as the wavelength in the medium.
vacuum_wavelength = medium_index * (632.8 * ureg.nanometer)
polarization_set = PolarizationSet(angles=[0, 90] * ureg.degree)  # Create polarization set
diameters = np.geomspace(10, 6000, 800) * ureg.nanometer  # Diameters from 10 nm to 6 μm
index = 1.55  # Refractive index of the cylinder

# Cross-sectional area is cylinder volume per unit axial length.
geometric_areas = np.pi * (diameters / 2) ** 2

# Configure the plane wave
source = PlaneWaveSet(
    wavelength=vacuum_wavelength,
    polarization=polarization_set,
    amplitude=1 * ureg.volt / ureg.meter,
)

# Setup cylindrical scatterers
scatterer = InfiniteCylinderSet(
    diameter=diameters,
    material=[1.55],
    medium=[medium_index],
)

# Create experimental setup
experiment = Experiment(scatterer_set=scatterer, source_set=source)

# Compute PyMieSim scattering cross section data
csca_data = experiment.run(Measure.CSCA).quantity

normalized_csca = (
    (csca_data / geometric_areas).to("1 / micrometer").magnitude
)  # Normalize the data as per specific needs

# %%
# Plotting the results
figure = go.Figure()
diameter_um = diameters.to("micrometer").magnitude
for index, angle in enumerate((0, 90)):
    figure.add_scatter(x=diameter_um, y=normalized_csca[index], mode="lines", name=f"PyMieSim {angle}°",
                       line_color=qualitative.Plotly[index], legendgroup=str(angle))
    figure.add_scatter(x=diameter_um, y=theoretical_data[index], mode="lines", name=f"B&H 8.8 {angle}°",
                       line=dict(color="black", dash="dash", width=1), legendgroup=str(angle))
figure.update_layout(template="plotly_white", xaxis_title="Diameter (µm)", yaxis_title="Scattering width / geometric area (µm⁻¹)")
figure.show()
