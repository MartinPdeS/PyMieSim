Scatterer sets
==============

.. currentmodule:: PyMieSim.experiment.scatterer_set

.. autosummary::
   :nosignatures:
   :template: api-class.rst
   :toctree: ../generated

   SphereSet
   CoreShellSet
   InfiniteCylinderSet

Sphere position scans
---------------------

Pass an ordered length array of shape ``(N, 3)`` to ``SphereSet(position=...)``.
The coordinates are sphere centers relative to the waist of a ``GaussianSet``.
Each row contributes one position to the Cartesian product with diameter,
material, medium and source parameters. Omitting position centers the sphere.
In ``SphereSet.build_sequential``, a single center broadcasts to every row.

A scan along one Cartesian axis uses ``scatterer:x``, ``scatterer:y`` or
``scatterer:z`` as its result dimension. Other paths use the zero-based
``scatterer:position`` row index. The ordered Cartesian lengths are available
in ``result.metadata["positions"]``.

.. autoclass:: PyMieSim.PositionSet
   :members: line, circle, coordinates
