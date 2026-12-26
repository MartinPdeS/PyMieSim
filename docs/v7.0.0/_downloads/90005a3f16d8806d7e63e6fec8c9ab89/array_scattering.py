"""
Array-based scattering calculations
===================================

This example demonstrates how to compute far fields, S1/S2 amplitudes and
Stokes parameters using arbitrary ``phi`` and ``theta`` arrays.
"""

import numpy as np
from PyMieSim import (
    ureg,
    Sphere,
    PlaneWave,
    Simulation,
    PolarizationState,
)
from plotly.subplots import make_subplots


# %%
# Create a simple plane wave source
source = PlaneWave(
    wavelength=632.8 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=200 * ureg.nanometer,
    material=1.5,
    medium=1.0,
)

setup = Simulation(
    scatterer=scatterer,
    source=source
)

phi = np.linspace(0, np.pi, 150) * ureg.radian
theta = np.linspace(0, np.pi / 2, 150) * ureg.radian

E_para, E_perp = setup.farfields(phi=phi, theta=theta, distance=1 * ureg.meter).electric

# %%
figure = make_subplots(rows=1, cols=2, subplot_titles=['Far field E_para', 'Far field E_perp'])
for index, (name, values) in enumerate((("E_para", np.abs(E_para)), ("E_perp", np.abs(E_perp)))):
    figure.add_scatter(
        x=phi.magnitude, y=values.magnitude, mode="lines", name=name, row=index // 2 + 1, col=index % 2 + 1,
    )
figure.update_xaxes(title_text="Phi (radians)")
figure.update_yaxes(title_text="Magnitude (V/m)", col=1)
figure.update_layout(template="plotly_white", showlegend=False, height=400)
figure.show()

# %%
# S1 and S2 scattering amplitudes
S1, S2 = setup.s1s2(angles=phi).amplitudes

# %%
figure = make_subplots(rows=1, cols=2, subplot_titles=['Scattering amplitude S1', 'Scattering amplitude S2'])
for index, (name, values) in enumerate((("S1", np.abs(S1)), ("S2", np.abs(S2)))):
    figure.add_scatter(
        x=phi.magnitude, y=values.magnitude, mode="lines", name=name, row=index // 2 + 1, col=index % 2 + 1,
    )
figure.update_xaxes(title_text="Phi (radians)")
figure.update_yaxes(title_text="Magnitude", col=1)
figure.update_layout(template="plotly_white", showlegend=False, height=400)
figure.show()

# %%
# Stokes parameters
I, Q, U, V = setup.stokes(phi=phi, theta=theta, distance=1 * ureg.meter).values

# %%
figure = make_subplots(rows=2, cols=2, subplot_titles=['Stokes I', 'Stokes Q', 'Stokes U', 'Stokes V'])
for index, (name, values) in enumerate((("I", I), ("Q", Q), ("U", U), ("V", V))):
    figure.add_scatter(
        x=phi.magnitude, y=values.magnitude, mode="lines", name=name, row=index // 2 + 1, col=index % 2 + 1,
    )
figure.update_xaxes(title_text="Phi (radians)")
figure.update_yaxes(title_text="Intensity", col=1)
figure.update_layout(template="plotly_white", showlegend=False, height=620)
figure.show()
