"""
Core-Shell Particles: 0
=======================

"""

# Standard library imports
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.colors import qualitative
from PyMieSim import (
    ureg,
    CoreShellSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)
from PyMieSim.directories import validation_data_path

# Define parameters
wavelength = 600 * ureg.nanometer  # Light source wavelength in meters
polarization = PolarizationSet(angles=0 * ureg.degree)
medium_index = 1.0
core_index = 1.5
shell_index = 1.4
shell_thickness = 600 * ureg.nanometer  # Shell width in meters
core_diameters = np.geomspace(10, 500, 40) * ureg.nanometer  # Core diameters in meters

# Setup source
source = PlaneWaveSet(
    wavelength=[600] * ureg.nanometer,
    polarization=polarization,
    amplitude=1 * ureg.volt / ureg.meter,
)

# Setup scatterer
scatterer = CoreShellSet(
    core_diameter=core_diameters,
    shell_thickness=[300] * ureg.nanometer,
    core_material=[1.5],
    shell_material=[1.4],
    medium=[1.0],
)

# Define experiment setup
experiment = Experiment(scatterer_set=scatterer, source_set=source)

comparison_measures = ["Qsca", "Qext", "Qabs", "g", "Qpr", "Qback"]

# Simulate using PyMieSim
pymiesim = experiment.run(*comparison_measures).as_numpy()

pymiescatt_dataframe = pd.read_csv(
    validation_data_path / "pymiescatt/example_coreshell_0.csv"
)

# %%
figure = go.Figure()
reference_nm = pymiescatt_dataframe["core_diameter"]
simulation_nm = core_diameters.to("nanometer").magnitude
for values, measure, color in zip(pymiesim, comparison_measures, qualitative.Plotly):
    figure.add_scatter(
        x=reference_nm, y=pymiescatt_dataframe[measure], mode="lines", name=f"PyMieScatt {measure}",
        line=dict(color=color, width=3), legendgroup=measure,
    )
    figure.add_scatter(
        x=simulation_nm, y=values, mode="lines", name=f"PyMieSim {measure}",
        line=dict(color="black", dash="dash", width=1.5), legendgroup=measure,
    )
figure.update_layout(template="plotly_white", xaxis_title="Core diameter (nm)", yaxis_title="Scattering parameters")
figure.show()
