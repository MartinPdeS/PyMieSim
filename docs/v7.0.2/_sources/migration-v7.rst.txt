Migrating from PyMieSim 6 to 7
===============================

Start with the return value of each calculation. Both ``Simulation.run`` and
``Experiment.run`` now return a ``LabeledArray``. Remove imports of the old
result classes and replace ``result.measure`` with ``result.name`` for a single
measure. Use ``result.attrs`` for metadata. Existing set-based workflows can
continue to use ``Experiment``.

Results
-------

``Simulation.run`` returns a ``LabeledArray`` for both single and multiple
measures. ``SimulationResult`` and ``SimulationResults`` are removed. A single
measure is already a labeled array, so it no longer needs
``.as_labeled_array()``. For multiple measures, select one by name to access
its unit-bearing quantity:

.. code-block:: python

   from PyMieSim import PlaneWave, Simulation, Sphere, ureg

   source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree,
                      amplitude=1 * ureg.V / ureg.m)
   particle = Sphere(diameter=250 * ureg.nm, material=1.5, medium=1.0)
   simulation = Simulation(source=source, scatterer=particle)
   results = simulation.run("Qsca", "Csca")
   efficiency = results["Qsca"].quantity
   cross_section = results["Csca"].quantity
   values = results.as_numpy()
   table = results.as_dataframe()

A scalar result has no sweep dimensions; several measures add a ``measure``
dimension. Sweep results retain explicitly requested singleton axes. Read
``dims``, ``coords`` and ``attrs`` when consuming results programmatically.

Sweeps and sampled representations
----------------------------------

Wrap a parameter's values in ``Sweep`` to use the unified ``Simulation`` API.
Independent sweeps form a Cartesian product; ``paired=True`` pairs them row by
row. The lower-level ``Experiment`` interface remains available where it offers
capabilities not yet exposed by ``Simulation``.

Use the representation methods for sampled angles. The ``Simulation`` methods
``get_farfields``, ``get_stokes`` and ``get_s1s2`` are removed:

.. code-block:: python

   directions_phi = [0, 30] * ureg.degree
   directions_theta = [0, 90] * ureg.degree
   farfields = simulation.farfields(phi=directions_phi, theta=directions_theta)
   elevation_field, azimuth_field = farfields.electric
   stokes = simulation.stokes(phi=directions_phi, theta=directions_theta)
   amplitudes = simulation.s1s2(angles=[30, 60] * ureg.degree).amplitudes

The two far-field components follow the positive elevation and azimuth unit
vectors specified in :doc:`theory`. Check any downstream Cartesian projection
against those definitions. ``fields`` gives Cartesian complex E and H in V/m
and A/m, respectively; it has distinct physical and convergence limitations
from a far-field representation.

New spherical workflows
-----------------------

Use ``SphereCluster`` for a coupled group of homogeneous spheres and
``MultilayerSphere`` for a single concentric particle. Structured illumination
supports ``Psca``, ``Pabs`` and ``Pext`` in watts. Adaptive scalar runs expose
``result.diagnostics``. Paired sweeps now report progress and check
cancellation between native chunks. See :doc:`workflows/spherical_waves`.
