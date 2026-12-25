"""Measure elapsed time and process peak RSS for a detector sweep.

Run each scenario in a fresh process, for example::

    OMP_NUM_THREADS=4 python tools/sweep_scaling.py --mode dense
    OMP_NUM_THREADS=4 python tools/sweep_scaling.py --mode stream --chunk-size 16
"""

import argparse
import json
import os
import platform
import resource
import statistics
import sys
import time
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, PolarizationSet, SphereSet, PhotodiodeSet, ureg

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--mode", choices=("dense", "stream"), default="dense")
parser.add_argument("--detectors", type=int, default=64)
parser.add_argument("--sampling", type=int, default=1000)
parser.add_argument("--chunk-size", type=int, default=16)
parser.add_argument("--repeats", type=int, default=3)
arguments = parser.parse_args()
if min(arguments.detectors, arguments.sampling, arguments.chunk_size, arguments.repeats) < 1:
    parser.error("counts must be positive")
source = PlaneWaveSet(wavelength=[650] * ureg.nanometer, polarization=PolarizationSet(angles=0 * ureg.degree), amplitude=[1] * ureg.volt / ureg.meter)
scatterer = SphereSet(diameter=[500] * ureg.nanometer, material=[1.5], medium=[1.0])
detector = PhotodiodeSet(numerical_aperture=np.linspace(0.05, 0.9, arguments.detectors), sampling=[arguments.sampling], phi_offset=[0] * ureg.degree, gamma_offset=[0] * ureg.degree, medium=[1.0])
experiment = Experiment(source_set=source, scatterer_set=scatterer, detector_set=detector)
if arguments.mode == "dense":
    experiment.run("coupling")
else:
    for chunk in experiment.iter_chunks("coupling", chunk_size=arguments.chunk_size):
        pass
times = []
for _ in range(arguments.repeats):
    start = time.perf_counter()
    if arguments.mode == "dense":
        checksum = float(np.sum(experiment.run("coupling").as_numpy()))
    else:
        checksum = sum(float(np.sum(chunk.values)) for chunk in experiment.iter_chunks("coupling", chunk_size=arguments.chunk_size))
    times.append(time.perf_counter() - start)
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
if sys.platform.startswith("linux"):
    peak *= 1024
print(json.dumps({"mode": arguments.mode, "detectors": arguments.detectors, "sampling": arguments.sampling,
                  "chunk_size": arguments.chunk_size, "threads": os.environ.get("OMP_NUM_THREADS", "runtime default"),
                  "platform": platform.platform(), "python": platform.python_version(), "numpy": np.__version__,
                  "seconds": times, "median_seconds": statistics.median(times), "peak_rss_bytes": peak,
                  "checksum_watt": checksum}, indent=2))
