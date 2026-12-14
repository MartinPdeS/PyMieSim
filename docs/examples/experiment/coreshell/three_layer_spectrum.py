"""
How a second coating changes the scattering spectrum
====================================================

Start with a 200 nm core and a 25 nm inner shell in a transparent medium.
Compare the original particle with two outer coatings. All refractive
indices are illustrative constants, so the spectral changes here come
from the size parameters. A zero outer thickness removes that layer.
"""

from plotly.subplots import make_subplots
from plotly.colors import qualitative
import numpy as np
from PyMieSim import Experiment, Measure, PlaneWaveSet, ThreeLayerSphereSet, ureg

wavelengths = np.arange(400, 801) * ureg.nanometer
thicknesses = [0, 20, 45] * ureg.nanometer
source = PlaneWaveSet(
    wavelength=wavelengths,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
particles = ThreeLayerSphereSet(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=thicknesses,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
experiment = Experiment(source_set=source, scatterer_set=particles)
result = experiment.run(Measure.CSCA, Measure.QSCA)
area = result["Csca"].to("micrometer**2").as_numpy()
efficiency = result["Qsca"].as_numpy()
print(result["Csca"].dims, area.shape)

# %%
# Rows correspond to vacuum wavelengths and columns to outer thicknesses.
# Compare the scattering cross section with the efficiency, which divides
# that cross section by the projected area of each particle.

row = np.flatnonzero(wavelengths.magnitude == 600)[0]
for column, thickness in enumerate(thicknesses.magnitude):
    print(f"{thickness:2d} nm coating at 600 nm   Csca = {area[row, column]:.5f} µm²   Qsca = {efficiency[row, column]:.4f}")

# %%
figure = make_subplots(rows=1, cols=2, horizontal_spacing=0.16)
for panel, (values, label) in enumerate([(area, "Scattering cross section (µm²)"), (efficiency, "Scattering efficiency")], start=1):
    for column, thickness in enumerate(thicknesses.magnitude):
        figure.add_scatter(
            x=wavelengths.magnitude, y=values[:, column], mode="lines", name=f"{thickness} nm",
            line_color=qualitative.Plotly[column], legendgroup=str(column), showlegend=panel == 1, row=1, col=panel,
        )
    figure.update_yaxes(title_text=label, rangemode="tozero", row=1, col=panel)
figure.update_xaxes(title_text="Vacuum wavelength (nm)", range=[400, 800])
figure.update_layout(template="plotly_white", legend_title_text="Outer shell", legend=dict(orientation="h", y=-0.25))
figure.show()
