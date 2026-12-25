"""
Polarization from an unpolarized beam
=====================================

Vary the outer coating of a spherical particle. A zero outer thickness
gives the one-shell reference. The signed Q/I contrast is positive for
preferential parallel scattering and negative for perpendicular scattering.
"""

import plotly.graph_objects as go
from PyMieSim import Experiment, PlaneWaveSet, ThreeLayerSphereSet, ureg

particles = ThreeLayerSphereSet(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=[0, 20, 45] * ureg.nanometer,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
illumination = PlaneWaveSet(
    wavelength=600 * ureg.nanometer,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
experiment = Experiment(source_set=illumination, scatterer_set=particles)
response = experiment.mueller_matrix(sampling=361, normalization="relative")
print(response.dims, response.shape)
thicknesses = response.coords["scatterer:outer_shell_thickness"].m_as("nm")
angles = response.angles.m_as("degree")
contrast = response.M12.magnitude
print("Q/I at 90 degrees", contrast[:, 180].round(4))

# %%
# Each curve is one outer thickness. The response is defined in the local
# scattering plane at each angle.

figure = go.Figure()
figure.add_hline(y=0, line_color="gray", line_width=1)
for thickness, trace, style in zip(thicknesses, contrast, ("solid", "dash", "dashdot")):
    figure.add_scatter(x=angles, y=trace, mode="lines", line_dash=style, name=f"{thickness:.0f} nm")
figure.update_xaxes(title_text="Scattering angle (degrees)", range=[0, 180], dtick=30)
figure.update_layout(template="plotly_white", yaxis_title="Scattered Q/I", legend_title_text="Outer shell")
figure.show()
