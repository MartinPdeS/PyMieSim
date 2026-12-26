"""
See how particle size reshapes angular scattering
=================================================

Total scattering efficiency cannot describe where the scattered power goes.
This example compares normalized unpolarized phase functions for three sphere
diameters at the same wavelength. As the size parameter increases, the forward
lobe narrows and the angular pattern develops more structure.

Each curve integrates to one over solid angle. Hover over a curve to see
the scattering efficiency ``Qsca`` and asymmetry factor ``g`` for that diameter.
"""
import plotly.graph_objects as go
import numpy as np
from PyMieSim import Measure, PlaneWave, PolarizationState, Simulation, Sphere, ureg

wavelength = 532 * ureg.nanometer
angles = np.linspace(0, np.pi, 1201)
source = PlaneWave(
    wavelength=wavelength,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)

# %%
figure = go.Figure()
for diameter in (80, 300, 1000):
    simulation = Simulation(
        scatterer=Sphere(
            diameter=diameter * ureg.nanometer,
            material=1.59,
            medium=1.33,
        ),
        source=source,
    )
    s1, s2 = simulation.s1s2(angles=angles * ureg.radian).amplitudes
    intensity = (np.abs(s1.magnitude) ** 2 + np.abs(s2.magnitude) ** 2) / 2
    normalization = 2 * np.pi * np.trapezoid(intensity * np.sin(angles), angles)
    phase_function = intensity / normalization
    qsca = simulation.run(Measure.QSCA).magnitude
    asymmetry = simulation.run(Measure.G).magnitude
    figure.add_scatter(
        x=np.rad2deg(angles),
        y=phase_function,
        mode="lines",
        line=dict(width=2.5, simplify=False),
        name=f"{diameter} nm",
        hovertemplate=(
            f"<b>{diameter} nm</b> · Qsca = {qsca:.2f} · g = {asymmetry:.2f}<br>"
            "Angle %{x:.1f}°<br>Phase function %{y:.3g} sr⁻¹<extra></extra>"
        ),
    )

figure.update_layout(
    template="plotly_white",
    height=470,
    colorway=["#3356B4", "#C64F16", "#008474"],
    margin=dict(l=70, r=16, t=70, b=62),
    legend=dict(orientation="h", font_size=11, x=0.5, xanchor="center", y=1.04, yanchor="bottom"),
    xaxis=dict(title="Scattering angle (°)", range=[0, 180], dtick=30, automargin=True),
    yaxis=dict(title="Phase function (sr⁻¹)", type="log", dtick=1, exponentformat="power", ticklabelstandoff=5, automargin=True),
)
figure.show()
