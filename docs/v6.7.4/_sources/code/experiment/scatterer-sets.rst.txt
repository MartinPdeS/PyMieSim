Scatterer sets
==============

.. currentmodule:: PyMieSim.experiment.scatterer_set

.. autosummary::
   :nosignatures:
   :template: api-class.rst
   :toctree: ../generated

   SphereSet
   CoreShellSet
   ThreeLayerSphereSet
   InfiniteCylinderSet

Two concentric shells
---------------------

``ThreeLayerSphereSet`` orders its axes as ``core_diameter``,
``inner_shell_thickness``, ``outer_shell_thickness``, ``core_material``,
``inner_shell_material``, ``outer_shell_material`` and ``medium``.
The length inputs accept scalar or one-dimensional quantities.
Supply absolute refractive indices or material models. Cartesian sweeps
evaluate every combination. For paired rows, use ``build_sequential`` with
``target_size`` and pass sequential source and detector sets.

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
