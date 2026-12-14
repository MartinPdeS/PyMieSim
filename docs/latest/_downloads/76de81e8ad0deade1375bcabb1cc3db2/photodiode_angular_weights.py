"""
Photodiode Angular Weights
==========================

This example demonstrates how to build a custom angular mask on top of the
single-detector Fibonacci mesh using ``angular_weights``.
"""

import numpy as np
from plotly.subplots import make_subplots
from PyMieSim import (
    Measure,
    ureg,
    PolarizationState,
    PlaneWave,
    Sphere,
    Photodiode,
    Simulation,
)


source = PlaneWave(
    wavelength=1064 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=1200 * ureg.nanometer,
    material=1.46,
    medium=1.0,
)

detector = Photodiode(
    numerical_aperture=0.18,
    phi_offset=30 * ureg.degree,
    gamma_offset=10 * ureg.degree,
    sampling=500,
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
    detector=detector,
)

baseline_coupling = setup.run(Measure.COUPLING)

# Rebuild the current mesh explicitly so the example can derive weights from it.
detector.initialize_mesh(scatterer)

x_coordinates = np.asarray(detector.mesh.cartesian.x.magnitude)
y_coordinates = np.asarray(detector.mesh.cartesian.y.magnitude)
z_coordinates = np.asarray(detector.mesh.cartesian.z.magnitude)

# Keep only one side of the collectio n cone to form a simple half-aperture mask.
active_points = x_coordinates >= 0.50
angular_weights = np.zeros(detector.sampling, dtype=np.complex128)
angular_weights[active_points] = 1.0

detector.angular_weights = angular_weights

weighted_active_points = np.abs(detector.angular_weights) > 0.0

masked_coupling = setup.run(Measure.COUPLING)

# %%
figure = make_subplots(
    rows=1, cols=3, specs=[[{"type": "scene"}, {"type": "scene"}, {"type": "xy"}]],
    subplot_titles=("Full detector", "Masked detector", "Coupled power"),
)
active = weighted_active_points
for column, mask, color, label in [
    (1, slice(None), "#4c72b0", "Full"),
    (2, active, "#4c72b0", "Active"),
    (2, ~active, "#d9d9d9", "Blocked"),
]:
    figure.add_scatter3d(
        x=x_coordinates[mask], y=y_coordinates[mask], z=z_coordinates[mask],
        mode="markers", marker=dict(color=color, size=2), name=label, row=1, col=column,
    )
figure.update_scenes(
    xaxis_range=[-1, 1], yaxis_range=[-1, 1], zaxis_range=[-1, 1], aspectmode="cube",
    camera=dict(projection_type="orthographic", eye=dict(x=1.3, y=1, z=0.67)),
)
power = [baseline_coupling.to("microwatt").magnitude, masked_coupling.to("microwatt").magnitude]
figure.add_bar(x=["Full", "Masked"], y=power, marker_color=["#4c72b0", "#dd8452"], name="Power (µW)", row=1, col=3)
figure.update_yaxes(title_text="Coupling (µW)", row=1, col=3)
figure.update_layout(template="plotly_white", showlegend=False, height=420)
figure.show()
