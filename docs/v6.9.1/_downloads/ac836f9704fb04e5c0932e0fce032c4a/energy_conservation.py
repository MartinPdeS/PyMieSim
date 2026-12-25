"""
Energy-conservation validation
==============================

Check the identity ``Qext = Qsca + Qabs`` over a wavelength sweep for a
lossy sphere. This is an internal consistency validation that is independent
of plotting and can be reused as a compact regression example.
"""

import plotly.graph_objects as go
import numpy as np
from PyMieSim import PlaneWave, Measure, PolarizationState, Simulation, Sphere, ureg


wavelengths = np.linspace(450, 750, 25) * ureg.nanometer
residuals = []

for wavelength in wavelengths:
    source = PlaneWave(
        wavelength=wavelength,
        polarization=PolarizationState(angle=0 * ureg.degree),
        amplitude=1 * ureg.volt / ureg.meter,
    )
    simulation = Simulation(
        scatterer=Sphere(
            diameter=180 * ureg.nanometer,
            material=1.6 + 0.03j,
            medium=1.0,
        ),
        source=source,
    )
    qext = simulation.run(Measure.QEXT).magnitude
    qsca = simulation.run(Measure.QSCA).magnitude
    qabs = simulation.run(Measure.QABS).magnitude
    residuals.append(float(qext - qsca - qabs))

residuals = np.asarray(residuals)
print(f"Maximum absolute residual: {np.max(np.abs(residuals)):.3e}")
assert np.max(np.abs(residuals)) < 1e-10

# %%
figure = go.Figure()
figure.add_scatter(x=wavelengths.to("nanometer").magnitude, y=residuals, mode="lines+markers")
figure.update_layout(template="plotly_white", xaxis_title="Wavelength [nm]", yaxis_title="Qext - Qsca - Qabs")
figure.add_hline(y=0, line_color="black", line_width=1)
figure.show()
