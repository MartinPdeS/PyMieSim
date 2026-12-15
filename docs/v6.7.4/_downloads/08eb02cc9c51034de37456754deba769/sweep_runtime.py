"""
Runtime scaling with sweep size
================================

Measure how long a ``Qsca`` calculation takes as the number of sphere
diameters increases.
"""

import time
import plotly.graph_objects as go
import numpy as np
from PyMieSim import Measure, Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg


def run_sweep(number_of_diameters: int) -> tuple[float, int]:
    source = PlaneWaveSet(
        wavelength=[600] * ureg.nanometer,
        polarization=PolarizationSet(angles=[0] * ureg.degree),
        amplitude=1 * ureg.volt / ureg.meter,
    )
    scatterer = SphereSet(
        diameter=np.linspace(100, 1000, number_of_diameters) * ureg.nanometer,
        material=[1.5],
        medium=[1.0],
    )
    experiment = Experiment(scatterer_set=scatterer, source_set=source)

    start = time.perf_counter()
    values = experiment.run(Measure.QSCA).as_numpy()
    elapsed = time.perf_counter() - start
    return elapsed, int(np.asarray(values).size)


sweep_sizes = [10, 25, 50, 100, 200, 400]
measurements = [run_sweep(size) for size in sweep_sizes]
runtime_seconds, result_sizes = np.asarray(measurements).T

for size, runtime, result_size in zip(sweep_sizes, runtime_seconds, result_sizes):
    print(f"{size:4d} diameters | {runtime:.4f} s | {int(result_size)} results")

# %%
figure = go.Figure()
figure.add_scatter(x=sweep_sizes, y=runtime_seconds, mode="lines+markers")
figure.update_layout(
    template="plotly_white",
    xaxis_title="Number of diameters",
    yaxis_title="Runtime [s]",
    title="PyMieSim runtime scaling",
)
figure.show()
