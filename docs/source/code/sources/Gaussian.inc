Unclipped Gaussian beam for single-particle GLMT far fields and detector coupling.

.. py:class:: Gaussian(*, wavelength, polarization, waist, optical_power, particle_position=None)

   Supply the vacuum wavelength, a polarization angle or Jones state, the
   Gaussian envelope radius (the paraxial 1/e field radius), and the total
   incident power in the host. The homogeneous sphere defaults to the beam
   waist. Supply a length quantity of shape ``(3,)`` as ``particle_position``
   to set its Cartesian coordinates relative to the waist. The beam propagates
   along :math:`+z`, and the far-field observation frame is fixed at the waist.

   See :ref:`the detector example <sphx_glr_gallery_single_focused_gaussian_coupling.py>`
   for a calculation with physical units and :ref:`gaussian-glmt` for the beam
   expansion and power normalization.

   See the 3D scattering pattern for a sphere displaced across the beam in
   :ref:`sphx_glr_gallery_interpretation_displaced_gaussian_phase_function.py`.
