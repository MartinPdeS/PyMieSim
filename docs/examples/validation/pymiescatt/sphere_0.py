"""
Sphere Particles: 0
===================

"""

# Standard library imports
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.colors import qualitative
from PyMieSim import (
    ureg,
    SphereSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)
from PyMieSim.directories import validation_data_path


# Define parameters
wavelength = 632.8 * ureg.nanometer  # Wavelength of the light source in meters
polarization = PolarizationSet(angles=0 * ureg.degree)
medium_index = 1.21
index = 1.4
diameters = (
    np.geomspace(10, 1_000, 50) * ureg.nanometer
)  # Geometric space for diameters

# Setup source
source = PlaneWaveSet(
    wavelength=[632.8] * ureg.nanometer,
    polarization=polarization,
    amplitude=1 * ureg.volt / ureg.meter,
)

# Setup scatterer
scatterer = SphereSet(
    diameter=diameters,
    material=[1.4],
    medium=[1.21],
)

# Define experiment setup
experiment = Experiment(scatterer_set=scatterer, source_set=source)

comparison_measures = ["Qsca", "Qext", "Qabs", "g", "Qpr", "Qback"]

# Simulate using PyMieSim
pymiesim = experiment.run(*comparison_measures).as_numpy()

pymiescatt_dataframe = pd.read_csv(
    validation_data_path / "pymiescatt/example_shpere_0.csv"
)

# %%
# Plot results
figure = go.Figure()
reference_nm = pymiescatt_dataframe["diameter"] * 1e9
simulation_nm = diameters.to("nanometer").magnitude
for values, measure, color in zip(pymiesim, comparison_measures, qualitative.Plotly):
    figure.add_scatter(
        x=reference_nm, y=pymiescatt_dataframe[measure], mode="lines", name=f"PyMieScatt {measure}",
        line=dict(color=color, width=3), legendgroup=measure,
    )
    figure.add_scatter(
        x=simulation_nm, y=values, mode="lines", name=f"PyMieSim {measure}",
        line=dict(color="black", dash="dash", width=1.5), legendgroup=measure,
    )
figure.update_layout(template="plotly_white", xaxis_title="Diameter (nm)", yaxis_title="Scattering parameters")
figure.show()
