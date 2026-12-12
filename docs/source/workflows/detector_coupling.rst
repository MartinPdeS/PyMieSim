.. _workflow_detector_coupling:

Detector coupling
==================

Add a detector to a :class:`PyMieSim.Simulation` when the quantity of interest
is collected or coupled power rather than only a scatterer property.

.. code-block:: python

   from PyMieSim import (
       Measure,
       GaussianPlaneWave,
       Photodiode,
       PolarizationState,
       Simulation,
       Sphere,
       ureg,
   )

   source = GaussianPlaneWave(
       wavelength=1000 * ureg.nanometer,
       polarization=PolarizationState(angle=30 * ureg.degree),
       optical_power=1 * ureg.watt,
       numerical_aperture=0.3,
   )

   detector = Photodiode(
       sampling=500,
       numerical_aperture=0.2,
       phi_offset=0 * ureg.degree,
       gamma_offset=0 * ureg.degree,
       medium=1.0,
   )

   simulation = Simulation(
       scatterer=Sphere(
           diameter=300 * ureg.nanometer,
           material=1.5,
           medium=1.0,
       ),
       source=source,
       detector=detector,
   )

   coupling = simulation.run(Measure.COUPLING)
   print(coupling)

The output is a scalar quantity in watts. It is power collected within the
detector cone for the specified source power. Repeat with larger ``sampling``
to check angular integration convergence before comparing small differences.

For a GaussianPlaneWave source, ``optical_power`` specifies the beam power in the
scatterer's host medium. The simulated peak field is
:math:`E_0 = \sqrt{2 I_0/(n\epsilon_0 c)}`, where :math:`I_0` is
``source.peak_intensity`` and :math:`n` is the host index at the source
wavelength. The standalone ``source.amplitude`` is the vacuum reference.
For a plane wave, the supplied amplitude is already the peak field in the host.

For a photodiode with a ``polarization_filter``, the analyzer projects the
complex electric field at each angular sample onto its Jones state. The
photodiode sums the resulting intensities over the collection cone.

For angularly varying detector parameters, use ``PhotodiodeSet`` and
``Experiment``.  See the :ref:`coupling examples
<sphx_glr_gallery_single_coupling.py>` and experiment gallery.

Polarizers and wave plates
--------------------------

Pass ideal, spatially uniform elements to ``optics`` in the order light
encounters them. For example, a quarter-wave plate followed by a linear
polarizer can distinguish opposite circular polarizations.

.. code-block:: python

   from PyMieSim import LinearPolarizer, QuarterWavePlate

   detector = Photodiode(
       numerical_aperture=0.2,
       phi_offset=0 * ureg.degree,
       gamma_offset=0 * ureg.degree,
       optics=[
           QuarterWavePlate(angle=0 * ureg.degree),
           LinearPolarizer(angle=-45 * ureg.degree),
       ],
   )
   simulation = Simulation(
       source=source,
       scatterer=Sphere(diameter=300 * ureg.nm, material=1.5, medium=1.0),
       detector=detector,
   )
   print(simulation.run("coupling"))

Angles run from detector vertical toward horizontal. A polarizer angle selects
its transmission axis. A plate angle selects the fast axis. In the fast/slow
basis, the slow component is multiplied by :math:`+i` for a quarter-wave plate
and :math:`-1` for a half-wave plate. With this convention the path above
passes the local Jones state :math:`(1,i)/\sqrt{2}`.
The photodiode sums intensities across rays, preserving the relative phase
of each ray's components. The same optical matrix acts on every ray in the
common collection basis. The reported coupling is transmitted power in watts.
Use either a nonempty optical path or the legacy ``polarization_filter``.

Sweeping the angles
~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   import numpy as np
   from PyMieSim import PhotodiodeSet

   angles = np.arange(181) * ureg.degree
   detectors = PhotodiodeSet(
       numerical_aperture=0.4,
       gamma_offset=90 * ureg.degree,
       phi_offset=0 * ureg.degree,
       optics=[LinearPolarizer(angle=angles), LinearPolarizer(angle=angles)],
   )

Each angle array adds an independent axis to ``Experiment.run("coupling")``.
The example produces 32,761 powers per source, particle and geometry.
PyMieSim numbers elements of each type from zero in propagation order,
including explicitly named elements. The axes above are
``detector:linear_polarizer_0:angle`` and ``detector:linear_polarizer_1:angle``.
Set ``name="first"`` to label an axis ``detector:first:angle``.
Names must be unique within a path and cannot contain a colon.
The detector copies the angles during construction. Result coordinates
use radians. Singleton axes are omitted unless ``drop_unique_level=False``.

For 181 paired measurements, use ``PhotodiodeSet.build_sequential`` with
``target_size=181`` and the same detector arguments. Scalar angles broadcast
to all rows. Build the source and particle sets with the same target size
and call ``experiment.get_sequential("coupling")``.
