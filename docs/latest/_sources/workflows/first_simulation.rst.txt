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
       Simulation,
       Sphere,
       ureg,
   )

   source = PlaneWave(
       wavelength=750 * ureg.nanometer,
       polarization=0 * ureg.degree,
       amplitude=1 * ureg.volt / ureg.meter,
   )

   particle = Sphere(diameter=200 * ureg.nanometer, material=1.5, medium=1.0)
   simulation = Simulation(scatterer=particle, source=source)

   result = simulation.run(Measure.QSCA, Measure.QEXT)
   print(result)

The result is a ``LabeledArray`` with ``"Qsca"`` and ``"Qext"`` on its
measure axis. Select a measure to access its dimensionless quantity, for
example ``result["Qsca"].quantity``. For the real refractive index used here,
absorption vanishes, so scattering and extinction efficiencies agree.

Next: :ref:`workflow_parameter_sweeps`.
