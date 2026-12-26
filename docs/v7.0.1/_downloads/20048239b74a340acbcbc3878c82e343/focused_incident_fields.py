"""
Visualize focused Gaussian incident electric and magnetic fields
================================================================

Evaluate the vector angular spectrum on an x-z plane. Intensities here are
normalized separately for display. This example shows the illumination in a
uniform medium; it does not include scattering by a particle.
"""

import plotly.graph_objects as go
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Gaussian, PlaneWaveSuperposition, ureg

beam = Gaussian(wavelength=633 * ureg.nm, waist=247.07 * ureg.nm,
                polarization=0 * ureg.degree, optical_power=1 * ureg.mW)
illumination = PlaneWaveSuperposition.from_gaussian(source=beam, polar_samples=24, azimuth_samples=48)
x = np.linspace(-1, 1, 101)
z = np.linspace(-1.5, 1.5, 121)
x_grid, z_grid = np.meshgrid(x, z)
positions = np.stack((x_grid, np.zeros_like(x_grid), z_grid), axis=-1) * ureg.um
fields = illumination.incident_fields(positions=positions)
electric_intensity = np.sum(abs(fields.electric.m_as('V/m'))**2, axis=-1)
magnetic_intensity = np.sum(abs(fields.magnetic.m_as('A/m'))**2, axis=-1)

# %%
# Compare the two normalized squared magnitudes on the same color scale.

figure = make_subplots(rows=1, cols=2, subplot_titles=("Electric |E|²", "Magnetic |H|²"))
for column, values in enumerate((electric_intensity, magnetic_intensity), start=1):
    figure.add_trace(go.Heatmap(x=z, y=x, z=(values / values.max()).T, coloraxis="coloraxis"), row=1, col=column)
figure.update_xaxes(title_text="Propagation z (µm)")
figure.update_yaxes(title_text="Transverse x (µm)")
figure.update_layout(coloraxis=dict(colorscale="Magma", cmin=0, cmax=1), template="plotly_white")
figure.show()
