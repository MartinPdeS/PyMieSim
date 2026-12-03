Monochromatic, diffraction-limited Gaussian beam.

.. py:class:: Gaussian(wavelength, polarization, numerical_aperture, optical_power)

.. py:method:: Gaussian.__init__
   :no-typesetting:

Parameters
----------

.. list-table::
   :class: api-fields
   :header-rows: 1

   * - Parameter
     - Description
     - Accepted quantity
   * - ``wavelength``
     - Wavelength in vacuum.
     - Length (e.g. nm)
   * - ``polarization``
     - :class:`~PyMieSim.polarization.PolarizationState`, Jones vector, or linear polarization angle.
     - State or angle
   * - .. py:attribute:: Gaussian.numerical_aperture
          :no-typesetting:

       ``numerical_aperture``
     - Numerical aperture of the incident beam.
     - Dimensionless
   * - .. py:attribute:: Gaussian.optical_power
          :no-typesetting:

       ``optical_power``
     - Optical power carried by the beam.
     - Power (e.g. W)

Derived properties
------------------

.. list-table::
   :class: api-fields
   :header-rows: 1

   * - Property
     - Description
     - Returned quantity
   * - .. py:attribute:: Gaussian.waist
          :no-typesetting:

       ``waist``
     - Beam waist radius.
     - Length
   * - .. py:attribute:: Gaussian.area
          :no-typesetting:

       ``area``
     - Effective beam area.
     - Area
   * - .. py:attribute:: Gaussian.peak_intensity
          :no-typesetting:

       ``peak_intensity``
     - Peak on-axis intensity.
     - Power per area
