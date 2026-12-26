"""Measure homogeneous spheres in air using a fresh process for each sweep."""

import argparse
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from statistics import median
from time import perf_counter

ENGINES = ("PyMieSim", "miepython", "miepython-JIT", "PyMieScatt")
MEASURES = ("Qext", "Qsca", "Qback", "g")
SIZES = (0.01, 0.1, 1.0, 5.0, 20.0, 100.0, 500.0, 1000.0)


def worker(*, engine, count, repeats):
    """Time one process and return seconds, peak MiB and dimensionless checks.

    Parameters
    ----------
    engine : str
        Package and JIT mode, imported locally to isolate initialization.
    count, repeats : int
        Number of diameters and number of warm calls.
    """
    import numpy as np

    start = perf_counter()
    if engine == "PyMieSim":
        from PyMieSim import Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg
    elif engine == "PyMieScatt":
        import scipy.integrate

        # PyMieScatt imports the old name even though MieQ never integrates.
        if not hasattr(scipy.integrate, "trapz"):
            scipy.integrate.trapz = scipy.integrate.trapezoid
        from PyMieScatt import MieQ
    else:
        import miepython

        if miepython.USE_JIT != engine.endswith("-JIT"):
            raise RuntimeError("Unexpected miepython backend")
    initialization = perf_counter() - start

    def solve(*, diameter, index):
        """Return Qext, Qsca, Qback and g as a (4, N) array for diameters in nm."""
        if engine == "PyMieSim":
            source = PlaneWaveSet(
                wavelength=[650] * ureg.nanometer,
                polarization=PolarizationSet(angles=[0] * ureg.degree),
                amplitude=1 * ureg.volt / ureg.meter,
            )
            particles = SphereSet(diameter=diameter * ureg.nanometer, material=[index], medium=[1.0])
            result = Experiment(source_set=source, scatterer_set=particles).run(*MEASURES)
            return np.stack([result[name].as_numpy().reshape(-1) for name in MEASURES])
        if engine == "PyMieScatt":
            values = np.asarray([MieQ(m=index, wavelength=650, diameter=value) for value in diameter])
            return values[:, [0, 1, 5, 3]].T
        return np.asarray(miepython.efficiencies(m=index.conjugate(), d=diameter, lambda0=650)).reshape(4, -1)

    grid = np.linspace(100, 1000, count) if count > 1 else np.array([500.0])
    timings = []
    for _ in range(repeats + 1):
        start = perf_counter()
        values = solve(diameter=grid, index=1.4)
        timings.append(perf_counter() - start)
        if values.shape != (4, count) or not np.isfinite(values).all():
            raise ValueError(f"Invalid output for {engine}")
        checksum = values.mean(axis=1).tolist()
        del values
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
    first = timings.pop(0)
    checks = []
    if count == 1:
        for absorption in (0.0, 0.01):
            results = solve(diameter=np.asarray(SIZES) * 650 / np.pi, index=complex(1.5, absorption))
            for size, row in zip(SIZES, results.T, strict=True):
                checks.append(dict(x=size, k=absorption, Qabs=row[0] - row[1], **dict(zip(MEASURES, row))))
    return dict(
        engine=engine,
        count=count,
        threads=int(os.environ["OMP_NUM_THREADS"]),
        import_s=initialization,
        first_s=first,
        warm_s=timings,
        median_s=median(timings),
        particles_s=count / median(timings),
        peak_MiB=peak,
        means=checksum,
        checks=checks,
    )


def main():
    """Run sequential workers and save raw measurements with environment metadata."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=[1, 100, 10000])
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 2, 4])
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--worker", choices=ENGINES)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    args = parser.parse_args()
    if min(*args.counts, *args.threads, args.repeats) < 1:
        parser.error("Counts, threads and repeats must be positive")
    if args.worker:
        print(json.dumps(worker(engine=args.worker, count=args.counts[0], repeats=args.repeats), allow_nan=False))
        return
    packages = ["PyMieSim", "miepython", "PyMieScatt", "numpy", "scipy", "numba", "llvmlite", "shapely", "plotly"]
    cpu = platform.processor()
    if sys.platform == "darwin":
        cpu = (
            subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
            or cpu
        )
    report = dict(
        utc=datetime.now(timezone.utc).isoformat(),
        system=platform.platform(),
        cpu=cpu,
        logical_cpus=os.cpu_count(),
        python=sys.version,
        versions={key: version(key) for key in packages},
        runs=[],
    )
    with tempfile.TemporaryDirectory() as cache:
        for count in sorted(set([1, *args.counts])):
            for engine in ENGINES:
                for threads in sorted(set([1, *args.threads])) if engine == "PyMieSim" and count > 1 else [1]:
                    env = dict(
                        os.environ,
                        OMP_NUM_THREADS=str(threads),
                        OMP_DYNAMIC="FALSE",
                        OPENBLAS_NUM_THREADS="1",
                        MKL_NUM_THREADS="1",
                        VECLIB_MAXIMUM_THREADS="1",
                        NUMBA_CACHE_DIR=cache,
                        MIEPYTHON_USE_JIT=str(int(engine.endswith("-JIT"))),
                    )
                    command = [
                        sys.executable,
                        *(["-S"] if sys.flags.no_site else []),
                        __file__,
                        "--worker",
                        engine,
                        "--counts",
                        str(count),
                        "--repeats",
                        str(args.repeats),
                    ]
                    row = json.loads(subprocess.check_output(command, env=env, text=True))
                    print(engine, count, threads, row["median_s"], flush=True)
                    report["runs"].append(row)
                    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
