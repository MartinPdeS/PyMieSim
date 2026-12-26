"""Report focused-field runtime and process peak memory for a fixed workload.

Run from an installed checkout, for example::

    python tools/benchmark_focused_fields.py --particle coated --grid 17 --polar 6 --azimuth 12

The process peak includes imports, setup and all measured iterations. Set
OMP_NUM_THREADS explicitly when comparing runs on the same machine.
"""

import argparse
import json
import resource
import sys
from time import perf_counter
import numpy as np
from PyMieSim import CoreShell, Gaussian, LeftCircular, Simulation, Sphere, ureg

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--particle", choices=("sphere", "coated"), default="sphere")
parser.add_argument("--grid", type=int, default=17)
parser.add_argument("--polar", type=int, default=6)
parser.add_argument("--azimuth", type=int, default=12)
parser.add_argument("--repeat", type=int, default=3)
arguments = parser.parse_args()
if min(arguments.grid, arguments.polar, arguments.azimuth) < 2 or arguments.repeat < 1:
    parser.error("grid and angular counts must be at least two; repeat must be positive")
beam = Gaussian(wavelength=620 * ureg.nm, waist=300 * ureg.nm, optical_power=2 * ureg.mW, polarization=LeftCircular())
if arguments.particle == "sphere":
    particle = Sphere(diameter=380 * ureg.nm, material=1.65 + 0.02j, medium=1.33, position=[60, -35, 40] * ureg.nm)
else:
    particle = CoreShell(core_diameter=220 * ureg.nm, shell_thickness=80 * ureg.nm, core_material=1.65 + 0.02j, shell_material=1.45, medium=1.33, position=[60, -35, 40] * ureg.nm)
simulation = Simulation(source=beam, scatterer=particle)
x, z = np.meshgrid(np.linspace(-600, 600, arguments.grid), np.linspace(-600, 600, arguments.grid))
positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nm
runtimes = []
for iteration in range(arguments.repeat):
    start = perf_counter()
    result = simulation.fields(positions=positions, polar_samples=arguments.polar, azimuth_samples=arguments.azimuth)
    runtimes.append(perf_counter() - start)
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
peak_bytes = peak if sys.platform == "darwin" else peak * 1024
print(json.dumps({"particle": arguments.particle, "grid": arguments.grid, "polar_samples": arguments.polar, "azimuth_samples": arguments.azimuth, "runtime_seconds": runtimes, "peak_process_bytes": peak_bytes, "electric_shape": result.electric.shape}, indent=2))
