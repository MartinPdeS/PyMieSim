Monochromatic plane wave with a uniform incident field.

.. py:class:: PlaneWave(wavelength, polarization, amplitude)

.. py:method:: PlaneWave.__init__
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
   * - ``amplitude``
     - Electric field amplitude.
     - Electric field (e.g. V/m)
