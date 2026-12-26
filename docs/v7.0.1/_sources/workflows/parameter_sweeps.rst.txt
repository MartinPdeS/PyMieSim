.. _workflow_parameter_sweeps:

Parameter sweeps
================

Use :class:`PyMieSim.Sweep` to mark an independent Cartesian axis. Define the
source and particle separately, then pass them to ``Simulation``.

.. code-block:: python

   import numpy as np
   from PyMieSim import Measure, PlaneWave, Simulation, Sphere, Sweep, ureg

   wavelengths = np.linspace(400, 800, 5) * ureg.nanometer
   wavelength_sweep = Sweep(wavelengths)
   source = PlaneWave(
       wavelength=wavelength_sweep,
       polarization=0 * ureg.degree,
       amplitude=1 * ureg.volt / ureg.meter,
   )
   diameters = np.linspace(100, 500, 10) * ureg.nanometer
   diameter_sweep = Sweep(diameters)
   particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.0)
   simulation = Simulation(source=source, scatterer=particle)

   result = simulation.run(Measure.QSCA, Measure.QEXT)
   result["Qsca"].plot(x="wavelength")

This grid contains five wavelengths and ten diameters. The result maps each requested measure to a result whose parameter axes
have lengths five and ten. ``Qsca`` and ``Qext`` are dimensionless. Curves at different diameters
can move spectral resonances even when the refractive index is fixed.

The plot displays source wavelengths in nanometers and scatterer diameters
in micrometers. Hover over a curve for the full parameter names and values.
For sweeps with two numerical apertures, the subscripts in
NA\ :sub:`src` and NA\ :sub:`det` identify the source and detector.
Display conversions leave the stored result and coordinates unchanged.

Each selected entry is a unit-aware ``LabeledArray``.  Use ``.as_numpy()`` when a
raw NumPy array is preferable, ``.as_dataframe()`` for tabular interoperability,
or ``Experiment.get_sequential`` for aligned sequential configurations.

Extracting NumPy and pandas data
---------------------------------

The result remains labeled by default. Convert it explicitly when
using libraries that expect a raw array or a pandas table:

.. code-block:: python

   result = simulation.run(Measure.QSCA)

   values = result.as_numpy()
   print(values.shape)

   dataframe = result.as_dataframe()
   print(dataframe[["source:wavelength", "scatterer:diameter", "Qsca"]])

For multiple measures, ``as_dataframe()`` creates one output column per measure:

.. code-block:: python

   result = simulation.run(Measure.QEXT, Measure.QSCA)
   dataframe = result.as_dataframe()
   # Columns: source:wavelength, scatterer:diameter, Qext, Qsca

See the :ref:`experiment gallery <experiment_index>` for larger
examples.

Explicit one-value ``Sweep`` axes are retained; singleton values that are
not swept are omitted. Use ``result["Qsca"].isel({"source:wavelength": 0})``
to select a position. Inspect ``dims``, ``coords``, ``attrs["coordinate_units"]``
and ``units`` on the selected measure before converting or plotting.

The unified sweep interface supports spherical and cylindrical particles,
plane-wave and focused Gaussian sources, and photodiode or coherent-mode
detectors. A ``PositionSet`` can be passed as a sphere or core-shell position
to scan a focused beam. Focused-beam sweep measures currently require a detector
and are limited to coupling. Set ``paired=True`` to pair sweep rows; custom
detector angular weights use their existing experiment interfaces. ``Experiment.run`` offers
``drop_unique_level`` to control its own singleton axes. See
:ref:`sphx_glr_gallery_single_sweep_diameter.py`.


Scanning a focused-beam position
--------------------------------

A path is a single ordered sweep axis; it can also be crossed with a
diameter ``Sweep``. The path is relative to the Gaussian waist.

.. code-block:: python

   from PyMieSim import Gaussian, Photodiode, PositionSet, Simulation, Sphere, ureg

   path = PositionSet.line(start=[-100, 0, 0] * ureg.nanometer,
                           stop=[100, 0, 0] * ureg.nanometer, samples=5)
   beam = Gaussian(wavelength=532 * ureg.nanometer, waist=300 * ureg.nanometer,
                   polarization=0 * ureg.degree, optical_power=1 * ureg.milliwatt)
   particle = Sphere(diameter=200 * ureg.nanometer, material=1.5, medium=1.0, position=path)
   detector = Photodiode(numerical_aperture=0.25, phi_offset=35 * ureg.degree,
                         gamma_offset=0 * ureg.degree, sampling=128)
   simulation = Simulation(source=beam, scatterer=particle, detector=detector)
   result = simulation.run("coupling")
   print(result.dims, result.attrs["positions"])


Paired parameter sweeps
-----------------------

To pair wavelengths and diameters row by row instead of evaluating their full
Cartesian product, pass ``paired=True`` to the simulation. Length-one sweeps
broadcast; other sweep lengths must agree.

.. code-block:: python

   from PyMieSim import PlaneWave, Simulation, Sphere, Sweep, ureg

   wavelengths = Sweep([500, 600, 700] * ureg.nanometer)
   diameters = Sweep([100, 200, 300] * ureg.nanometer)
   beam = PlaneWave(wavelength=wavelengths, polarization=0 * ureg.degree,
                    amplitude=1 * ureg.volt / ureg.meter)
   particle = Sphere(diameter=diameters, material=1.5, medium=1.0)
   simulation = Simulation(source=beam, scatterer=particle, paired=True)
   result = simulation.run("Qsca", "Csca")
   print(result.dims)  # ("measure", "sample")
   print(result.attrs["paired_coordinates"])
   table = result.as_dataframe()

The table contains the paired parameter values and their units are recorded in
``table.attrs["units"]``. Selecting a sample with ``isel`` also selects its
paired coordinates. Paired runs evaluate the requested measures together in
native chunks. The output buffer per chunk is bounded by ``max_chunk_bytes``.
The returned array still holds all rows. Progress callbacks receive completed
and total sample counts after each chunk. Cancellation is polled before each
chunk.
