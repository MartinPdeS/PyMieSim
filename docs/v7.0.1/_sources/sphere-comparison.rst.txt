PyMieSim, miepython and PyMieScatt for homogeneous spheres
==========================================================

For a 500 nm sphere of index 1.4 in air at 650 nm, all four configurations
give a scattering efficiency of **1.629016**. This agreement does not extend
to every size. In particular, check the large-sphere backscattering results
below before using this release for that regime.

Sweep performance
-----------------

On an Apple M3 running macOS 27.2.1 and Python 3.13.7, miepython with JIT
had the shortest warm times at all three tested sizes. For 10,000 spheres,
requesting four OpenMP threads reduced PyMieSim's median from 225 to 69.5 ms,
a 3.23-fold speedup. The one-sphere case includes constructing the experiment.

.. list-table:: Median time in milliseconds and throughput for the largest sweep
   :header-rows: 1

   * - Implementation
     - 1
     - 100
     - 10,000
     - Spheres/s
   * - PyMieSim 6.6.1 (1 thread)
     - 0.771
     - 3.07
     - 225
     - 44,510
   * - PyMieSim (2 threads)
     - —
     - 2.32
     - 125
     - 79,817
   * - PyMieSim (4 threads)
     - —
     - 1.65
     - 69.5
     - 143,851
   * - miepython 3.0.2
     - 0.0737
     - 6.18
     - 599
     - 16,697
   * - miepython 3.0.2 with JIT
     - 0.00913
     - 0.193
     - 18.1
     - 552,092
   * - PyMieScatt 1.8.1.1
     - 0.110
     - 9.93
     - 981
     - 10,189

.. figure:: ../benchmarks/performance.svg
   :alt: One-thread timings and memory, plus PyMieSim scaling from one to four requested threads.

   Dashed line shows ideal scaling. Peak resident memory includes the
   interpreter, imports, compilation and the sweep. The first JIT process
   starts with an empty Numba cache. Subsequent processes reuse it.

Each process computes extinction, scattering, backscattering efficiencies
and asymmetry parameter in double precision. The single point uses 500 nm.
Sweeps span 100–1000 nm linearly at the same index and wavelength. PyMieSim
uses one multi-measure Experiment, miepython uses its array interface and
PyMieScatt calls MieQ in a Python loop and computes extra outputs. These
are end-to-end API costs including conversion to arrays. They cannot isolate
the speed of the underlying numerical kernels.

One first call precedes five timed calls in each process. Imports and the
first call are recorded separately. For example, the first JIT import took
7.95 s including compilation. The shortest calls are particularly sensitive
to timer noise. Each configuration ran once on one host. Use the individual
samples in the download when assessing variability.

Where the solutions differ
--------------------------

The validation grid varies the size parameter :math:`x = \pi d / \lambda`
in air and uses refractive index 1.5 with imaginary index magnitude :math:`k` of 0 or 0.01. PyMieSim and
PyMieScatt receive positive imaginary parts and miepython negative ones.
The download includes the four outputs and absorption by subtraction.

.. figure:: ../benchmarks/agreement.svg
   :alt: Differences between PyMieSim and miepython grow for large lossless spheres, especially in backscattering.

   Absolute differences between PyMieSim and non-JIT miepython. Values below
   1e-16 are drawn at 1e-16. Lines connect sampled points only.

At :math:`x=0.01` and zero absorption the leading Rayleigh prediction for
scattering efficiency is 2.306805e-9. PyMieSim and miepython give 2.306821e-9.
PyMieScatt switches to its Rayleigh approximation here and returns zero for
the asymmetry parameter, compared with about 0.00001983 for the other two.

**Large lossless sphere, x = 500.** PyMieSim and PyMieScatt both give
a backscattering efficiency of 2.03237. Both miepython configurations give
0.85526. Direct spherical Bessel derivatives give 0.85526323 at both 560
and 580 multipoles. The scattering efficiencies differ less, at 2.03857
versus 2.04265 respectively.

Holding the series at 549 terms and varying only the starting depth of
the downward logarithmic derivative recurrence reproduces the discrepancy.
The reference script gives 2.032371, 0.855106 and 0.855263 for 16, 32 and
64 extra entries. Both affected implementations use 16 in this case.
This suggests insufficient recurrence depth. Check convergence independently
when quantitative backscattering matters. This comparison tests numerical
agreement and supplies no experimental validation.

Reproduce the measurements
--------------------------

Download :download:`the raw JSON <../benchmarks/results.json>`,
:download:`the runner <../benchmarks/compare.py>`,
:download:`the figure script <../benchmarks/figures.py>`,
:download:`the independent calculation <../benchmarks/reference.py>` and
:download:`the dependency list <../benchmarks/requirements.txt>`.
In a clean Python 3.13 environment on macOS or Linux, place the files in
one directory and run the following there. The Plotly SVG export uses Kaleido
and requires Chrome. Keep the original JSON separately
because the runner writes results.json in the current directory.

.. code-block:: bash

   python -m pip install -r requirements.txt
   python compare.py
   python figures.py
   python reference.py

For larger sweeps add ``--counts 1 100 10000 1000000`` to the runner.
The million-point case can require substantial time and memory. The runner
provides the old SciPy trapz import name in the PyMieScatt worker only.
MieQ does not call that integration function.
