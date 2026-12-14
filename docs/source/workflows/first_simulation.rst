.. _workflow_first_simulation:

Your first simulation
=====================

Use :class:`PyMieSim.Simulation` for one source, one scatterer, and an
optional detector.  This is the simplest way to calculate scattering
properties.

.. code-block:: python

   from PyMieSim import (
       Measure,
       PlaneWave,
       PolarizationState,
       Simulation,
       Sphere,
       ureg,
   )

   source = PlaneWave(
       wavelength=750 * ureg.nanometer,
       polarization=PolarizationState(angle=0 * ureg.degree),
       amplitude=1 * ureg.volt / ureg.meter,
   )

   simulation = Simulation(
       scatterer=Sphere(
           diameter=200 * ureg.nanometer,
           material=1.5,
           medium=1.0,
       ),
       source=source,
   )

   result = simulation.run(Measure.QSCA, Measure.QEXT)
   print(result)

The result is a ``SimulationResults`` mapping with ``"Qsca"`` and ``"Qext"``
keys. Each entry is a ``SimulationResult`` containing a scalar dimensionless
quantity, accessible as ``result["Qsca"].quantity``. For the real refractive index used here,
absorption vanishes, so scattering and extinction efficiencies agree.

Next: :ref:`workflow_parameter_sweeps`.
