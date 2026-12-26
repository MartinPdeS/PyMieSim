Why can Mie scattering efficiency exceed one?
=============================================

A 500 nm sphere in air with refractive index 1.4 scatters as much power
as falls on **1.629 times its projected area** at a vacuum wavelength of
650 nm. The incident wave extends beyond the geometric outline of the
particle. Its interaction with the sphere depends on interference between
the incident and scattered fields.

For a sphere of diameter :math:`d` under plane-wave illumination, divide
the scattered power by the incident irradiance to get a cross section
:math:`C_{sca}` in square metres. The dimensionless efficiency is

.. math::

   Q_{sca} = \frac{C_{sca}}{\pi (d/2)^2}.

Here the projected area is 0.196 square micrometres and the scattering
cross section is about 0.320 square micrometres. A detector collects only
the light within its acceptance and transmission limits.

Reproduce the calculation in Python
-----------------------------------

Install with ``python -m pip install PyMieSim``. This example uses a
constant real index and a plane wave with a peak electric field of 1 V/m.
The field amplitude cancels in the efficiency.

.. literalinclude:: ../snippets/sphere.py
   :language: python
   :start-after: """

:download:`Download the Python example <../snippets/sphere.py>` or
`open the online calculator <https://pymiesim.onrender.com/experiment>`__.

Try changing the diameter to 250 nm. The projected area falls by a factor
of four, while the efficiency falls to about 0.258. Both factors enter the
scattered power at fixed irradiance. Follow :doc:`getting_started` to sweep
diameter and add a detector, or see :doc:`measures` for related quantities.
