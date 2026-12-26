.. _workflow_visualizing_fields:

Visualizing fields
==================

The setup facade exposes the existing plotting and representation helpers.
First create a simulation, then request the representation that matches the
question you want to investigate.

.. code-block:: python

   from PyMieSim import (
       PlaneWave,
       Simulation,
       Sphere,
       ureg,
   )

   particle = Sphere(diameter=500 * ureg.nanometer, material=1.5, medium=1.0)
   source = PlaneWave(wavelength=700 * ureg.nanometer, polarization=0 * ureg.degree,
                      amplitude=1 * ureg.volt / ureg.meter)
   simulation = Simulation(scatterer=particle, source=source)

   simulation.plot_system()
   farfields = simulation.farfields()
   farfields.plot()

For structured near-fields, far-fields, Stokes parameters, and footprints,
see the :ref:`single-particle gallery <single_index>`.

Focused electric and magnetic fields
------------------------------------

A focused Gaussian or coherent plane-wave superposition can illuminate a
homogeneous or core-shell sphere. The coordinates and particle position are
relative to the beam origin. This example computes both complex peak phasors
on an x-z plane and draws the displaced particle interfaces:

.. code-block:: python

   import numpy as np
   from PyMieSim import CoreShell, Gaussian, LeftCircular, Simulation, ureg

   beam = Gaussian(
       wavelength=620 * ureg.nanometer,
       waist=300 * ureg.nanometer,
       optical_power=2 * ureg.milliwatt,
       polarization=LeftCircular(),
   )
   particle = CoreShell(
       core_diameter=220 * ureg.nanometer,
       shell_thickness=80 * ureg.nanometer,
       core_material=1.65 + 0.02j,
       shell_material=1.45,
       medium=1.33,
       position=[60, -35, 40] * ureg.nanometer,
   )
   simulation = Simulation(source=beam, scatterer=particle)

   x, z = np.meshgrid(np.linspace(-600, 600, 17), np.linspace(-600, 600, 17))
   positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nanometer
   fields = simulation.fields(positions=positions, polar_samples=6, azimuth_samples=12)
   print(fields.electric)  # complex V/m, shape (17, 17, 3)
   print(fields.magnetic)  # complex A/m, shape (17, 17, 3)
   fields.plot(field="electric", component="magnitude", vectors=True, phase=0.0)
   fields.plot(field="magnetic", component="y", part="phase")

   # Use a few representative points for an affordable convergence check.
   probe = [[70, -20, 50], [420, 40, 150]] * ureg.nanometer
   convergence = simulation.field_convergence(positions=probe)
   print(convergence.electric_relative_change)
   print(convergence.magnetic_relative_change)

Arrows show the real field projected onto the plane at the specified time
phase; their common scale is chosen for display. The color map uses the
magnitude of the complex field, not irradiance. Select
``kind="incident"`` or ``kind="scattered"`` to inspect those fields;
scattered fields are defined by this API only outside the particle. Values
at interfaces have a one-sided convention. For accuracy, repeat with larger
``polar_samples`` and ``azimuth_samples`` and compare the complex fields at
representative points; sharp resonances and large displacements may need more
samples. This implementation sums rotated plane-wave solutions and can be
computationally expensive for dense grids.

For arbitrary coherent illumination, define unit propagation directions and
transverse complex electric amplitudes in V/m at the origin. For example,
the following counter-propagating waves form a standing wave:

.. code-block:: python

   from PyMieSim import PlaneWaveSuperposition, Sphere, Simulation, ureg
   import numpy as np

   directions = [[0, 0, 1], [0, 0, -1]]
   amplitudes = np.array([[1, 0, 0], [1, 0, 0]]) * ureg.volt / ureg.meter
   beam = PlaneWaveSuperposition(
       wavelength=600 * ureg.nanometer,
       directions=directions,
       electric_fields=amplitudes,
   )
   particle = Sphere(diameter=300 * ureg.nanometer, material=1.5, medium=1.0)
   simulation = Simulation(source=beam, scatterer=particle)
   positions = [[20, 10, 0], [300, 30, 50]] * ureg.nanometer
   fields = simulation.fields(positions=positions)
   print(fields.electric, fields.magnetic)

The phasor convention is :math:`e^{-i\omega t}` and the incident spatial phase
is :math:`e^{+i\mathbf{k}\cdot\mathbf{r}}`. The host is homogeneous,
lossless and nonmagnetic. ``PlaneWaveSuperposition`` supports fields,
far fields, Stokes parameters and scattering, extinction and absorption powers
in watts. General regular
beam-shape coefficients are supported through the separate source below. See :doc:`../validation` for validation coverage and
:doc:`../theory` for the far-field basis conventions.


Beam-shape coefficients
-----------------------

Regular electric and magnetic multipoles offer a compact way to specify a
structured incident field. Coefficients are indexed by ``(n, m)`` and use the
normalization given in :class:`PyMieSim.BeamShapeCoefficients`; published GLMT
coefficients may require conversion before use.

.. code-block:: python

   from PyMieSim import BeamShapeCoefficients, Simulation, Sphere, ureg

   electric = {(1, 0): 1.0, (2, 1): 0.3j}
   magnetic = {(2, -1): 0.2}
   beam = BeamShapeCoefficients(
       wavelength=620 * ureg.nanometer,
       electric=electric,
       magnetic=magnetic,
       amplitude=1 * ureg.volt / ureg.meter,
   )
   particle = Sphere(diameter=300 * ureg.nanometer, material=1.5, medium=1.33)
   simulation = Simulation(source=beam, scatterer=particle)
   positions = [[20, 10, 0], [300, 30, 50]] * ureg.nanometer
   fields = simulation.fields(positions=positions, polar_samples=16, azimuth_samples=32)
   print(fields.electric, fields.magnetic)

The coefficients describe regular incident multipoles about the source origin.
A nonzero azimuthal index can describe vortex-like phase structure. The current
solver uses the coefficients directly at the origin. It samples their
angular spectrum for displacement and incident-field reconstruction. Refine
both angular quadrature and the particle multipole order, especially for
large displacements and high incident orders.

You can also project a finite plane-wave spectrum, including a discretized
Gaussian, into the same coefficient convention:

.. code-block:: python

   from PyMieSim import BeamShapeCoefficients, Gaussian, PlaneWaveSuperposition, Simulation, Sphere, ureg

   gaussian_beam = Gaussian(wavelength=620 * ureg.nanometer, waist=300 * ureg.nanometer,
                            optical_power=1 * ureg.milliwatt, polarization=0 * ureg.degree)
   spectrum = PlaneWaveSuperposition.from_gaussian(source=gaussian_beam, medium_index=1.33)
   coefficients = BeamShapeCoefficients.from_plane_wave_superposition(source=spectrum, max_order=8)
   particle = Sphere(diameter=300 * ureg.nanometer, material=1.5, medium=1.33)
   simulation = Simulation(source=coefficients, scatterer=particle)
   positions = [[20, 10, 0], [300, 30, 50]] * ureg.nanometer
   fields = simulation.fields(positions=positions, polar_samples=20, azimuth_samples=40)
   print(fields.electric, fields.magnetic)

The expansion is truncated; increase ``max_order`` and the angular quadrature
until the complex fields converge over the region of interest. A Gaussian
spectrum's host index is retained and must match the particle's host.
