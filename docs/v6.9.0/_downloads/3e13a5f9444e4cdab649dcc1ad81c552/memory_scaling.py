"""
Memory scaling with sweep size
===============================

Estimate Python-managed peak memory for increasingly large parameter sweeps.
``tracemalloc`` does not include all native allocations made by the C++
extension; use an operating-system profiler for complete process memory.
"""

import gc
import tracemalloc
import plotly.graph_objects as go
import numpy as np
from PyMieSim import Measure, Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg


def peak_memory(number_of_diameters: int) -> float:
    gc.collect()
    tracemalloc.start()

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
    Experiment(scatterer_set=scatterer, source_set=source).run(Measure.QSCA).as_numpy()

    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return peak_bytes / 1024**2


sweep_sizes = [10, 25, 50, 100, 200, 400]
peak_memory_mib = [peak_memory(size) for size in sweep_sizes]

for size, memory in zip(sweep_sizes, peak_memory_mib):
    print(f"{size:4d} diameters | {memory:.3f} MiB peak Python memory")

# %%
figure = go.Figure()
figure.add_scatter(x=sweep_sizes, y=peak_memory_mib, mode="lines+markers")
figure.update_layout(
    template="plotly_white",
    xaxis_title="Number of diameters",
    yaxis_title="Peak Python memory [MiB]",
    title="PyMieSim memory scaling",
)
figure.show()
