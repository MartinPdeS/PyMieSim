Plane-wave scattering at the peak irradiance of a Gaussian beam.

.. py:class:: GaussianPlaneWave(wavelength, polarization, numerical_aperture, optical_power)

.. py:method:: GaussianPlaneWave.__init__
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
   * - .. py:attribute:: GaussianPlaneWave.numerical_aperture
          :no-typesetting:

       ``numerical_aperture``
     - Numerical aperture of the incident beam.
     - Dimensionless
   * - .. py:attribute:: GaussianPlaneWave.optical_power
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
   * - .. py:attribute:: GaussianPlaneWave.waist
          :no-typesetting:

       ``waist``
     - Beam waist radius.
     - Length
   * - .. py:attribute:: GaussianPlaneWave.area
          :no-typesetting:

       ``area``
     - Effective beam area.
     - Area
   * - .. py:attribute:: GaussianPlaneWave.peak_intensity
          :no-typesetting:

       ``peak_intensity``
     - Peak on-axis intensity.
     - Power per area
