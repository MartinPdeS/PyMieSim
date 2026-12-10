Source sets
===========

.. currentmodule:: PyMieSim.experiment.source_set

.. autosummary::
   :nosignatures:
   :template: api-class.rst
   :toctree: ../generated

   PlaneWaveSet
   GaussianPlaneWaveSet
   GaussianSet

Use ``GaussianSet(waist=...)`` for focused-beam detector coupling with a
homogeneous sphere. To sweep the peak-irradiance plane-wave approximation
with numerical aperture, use ``GaussianPlaneWaveSet(numerical_aperture=...)``.
