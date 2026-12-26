"""
Parameter-grid scaling
=======================

Measure the effect of expanding two sweep dimensions: particle diameter and
material refractive index.
"""

import time
import plotly.graph_objects as go
import numpy as np
from PyMieSim import Measure, Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg


def run_grid(size: int) -> tuple[float, int]:
    source = PlaneWaveSet(
        wavelength=[600] * ureg.nanometer,
        polarization=PolarizationSet(angles=[0] * ureg.degree),
        amplitude=1 * ureg.volt / ureg.meter,
    )
    scatterer = SphereSet(
        diameter=np.linspace(100, 1000, size) * ureg.nanometer,
        material=np.linspace(1.3, 1.8, size),
        medium=[1.0],
    )
    experiment = Experiment(scatterer_set=scatterer, source_set=source)

    start = time.perf_counter()
    result = experiment.run(Measure.QSCA).as_numpy()
    return time.perf_counter() - start, int(np.asarray(result).size)


grid_sizes = [2, 4, 8, 12]
measurements = [run_grid(size) for size in grid_sizes]
runtime_seconds, result_sizes = np.asarray(measurements).T
configuration_counts = np.square(grid_sizes)

# %%
figure = go.Figure()
figure.add_scatter(x=configuration_counts, y=runtime_seconds, mode="lines+markers")
figure.update_layout(
    template="plotly_white",
    xaxis_title="Number of parameter combinations",
    yaxis_title="Runtime [s]",
    title="PyMieSim parameter-grid scaling",
)

for combinations, runtime, results in zip(
    configuration_counts, runtime_seconds, result_sizes
):
    print(f"{combinations:4d} combinations | {runtime:.4f} s | {int(results)} results")

figure.show()
