Performance and scaling
=======================

.. _benchmark_examples:

See :doc:`sphere-comparison` for measurements against miepython and PyMieScatt.


Choose the API based on the shape of the problem:

* Use ``Simulation`` for one or a few configurations and for interactive
  exploration.
* Use ``Experiment`` for Cartesian parameter grids and repeated measurements.
* Use ``run(...).as_numpy()`` when plotting and unit metadata are not
  needed; this avoids DataFrame construction.

Request related measures together
----------------------------------

For a Cartesian sweep, pass all the measures you need to one call::

   results = experiment.run("Qsca", "Qext", "Qabs")
   scattering = results["Qsca"].as_numpy()

Each source and particle combination is initialized once per call. The
measures share its scattering coefficients. If the experiment includes
detectors, the solver repeats detector-independent values along the detector
axes to preserve the result shape. Adding ``"coupling"`` evaluates the power
for each detector using the same initialized particle.

Separate calls recompute the scattering solution. OpenMP distributes source
and particle combinations across threads, so a sweep varying only detector
settings runs on one worker.

Grid size and memory
--------------------

An experiment grid contains the Cartesian product of all non-singleton
parameters. A sweep with dimensions ``(100, 50, 20)`` has 100,000 simulation
configurations, even if each individual calculation is inexpensive. Check the
shape before running::

   print(experiment.array_shape)
   print(experiment.total_iterations)

Start with a small grid, verify the physics, then increase resolution. Split
very large sweeps into chunks when their complete DataFrame or NumPy array does
not fit comfortably in memory.

Timing fairly
-------------

For reproducible timing:

* run several repetitions and report the median;
* exclude imports, plotting, and notebook display from the timed region;
* record Python, PyMieSim, NumPy, compiler, operating-system, and CPU details;
* use the same parameter values and requested measures for every comparison;
* warm up the first call before collecting timings.

The runnable :ref:`benchmark examples <benchmark_examples>` follow this
pattern. Sphinx-Gallery also exports them as notebooks.

Output choices
--------------

``.as_numpy()`` is usually fastest for numeric post-processing. DataFrame
output is available through ``.as_dataframe()`` when you need tabular
interoperability. Request only the measures needed for the study, especially
for large grids.

Far fields and near fields
--------------------------

Field representations can dominate runtime and memory because they add an
angular or spatial sampling dimension. Begin with a coarse mesh, inspect
convergence, and increase sampling only after the desired features are
resolved. Do not include plotting in solver benchmarks.

Reproducible examples
---------------------

* :download:`parameter-grid benchmark <../examples/benchmarks/parameter_grid.py>`
* :download:`sweep-runtime benchmark <../examples/benchmarks/sweep_runtime.py>`
* :download:`reproducible sweep benchmark <../examples/benchmarks/reproducible_parameter_sweep.py>`

Streaming, progress and memory
------------------------------

``Experiment.run`` automatically evaluates large output grids in bounded
chunks (default 64 MiB per chunk). The final labeled result still occupies
memory proportional to the complete grid. For results too large to retain,
consume ``Experiment.iter_chunks`` and write or reduce each chunk immediately::

    for chunk in experiment.iter_chunks("Csca", chunk_size=10000):
        print(chunk.start, chunk.stop, chunk.grid_shape, chunk.values.shape)

Values are in standard PyMieSim measure units. Their first axis follows the
requested measure order; the second contains a contiguous row-major segment
of the flattened grid. ``run`` and ``iter_chunks`` accept a
``progress(completed, total)`` callback and a ``cancel()`` callback. If the
latter returns true, ``concurrent.futures.CancelledError`` is raised before
the next chunk. Cancellation does not interrupt a native calculation already
underway. Smaller chunks improve responsiveness but can repeat setup work.
The output chunk size is not an upper bound on all native working memory.

Reproduce the detector-heavy runtime and process peak-memory benchmark from a
development checkout (run each case in a fresh process)::

    OMP_NUM_THREADS=1 python tools/sweep_scaling.py --mode dense
    OMP_NUM_THREADS=4 python tools/sweep_scaling.py --mode dense
    OMP_NUM_THREADS=4 python tools/sweep_scaling.py --mode stream --chunk-size 16

The JSON report includes individual timings, median, peak process RSS, workload,
thread count, platform and checksum. RSS includes interpreter, libraries,
warm-up and native allocations; compare fresh processes, and run representative
parameter sets on the target machine before drawing performance conclusions.


Focused electromagnetic fields
------------------------------

The native field path returns all three E and H components in batches and
reuses initialized spherical coefficients. It still sums plane-wave solutions
for each angular direction, so the cost grows with grid size and the product
of the angular sample counts. The benchmark below reports individual runtimes
and the peak memory of the full process, including imports::

    OMP_NUM_THREADS=1 python tools/benchmark_focused_fields.py --particle sphere --grid 17 --polar 6 --azimuth 12 --repeat 3
    OMP_NUM_THREADS=1 python tools/benchmark_focused_fields.py --particle coated --grid 17 --polar 6 --azimuth 12 --repeat 3

Compare versions on the same machine and environment. Peak memory is not the
incremental allocation for the calculation alone. Choose samples by checking
complex-field convergence, not by benchmarking speed alone.
