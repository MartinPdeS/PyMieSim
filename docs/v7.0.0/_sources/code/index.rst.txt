API Reference
=============

Start with :doc:`public_api` to choose an interface and understand its return
values. Use ``Simulation`` for a single particle, a coupled sphere cluster,
or a parameter sweep. ``Experiment`` provides lower-level control over sets of
sources, scatterers and detectors.

Choosing a model
----------------

* For interacting particles or multiple concentric layers, see
  :doc:`../workflows/spherical_waves`.
* For independent particles with a distribution of sizes or materials, see
  :doc:`../workflows/particle_size_distributions`.
* For Cartesian and paired parameter scans, see :doc:`../workflows/parameter_sweeps`.
* For complex E and H, see :doc:`../workflows/visualizing_fields`.

Explore the public interfaces
-----------------------------

.. grid:: 1 2 3 3
   :gutter: 2

   .. grid-item-card:: Stable Python API
      :link: public_api
      :link-type: doc

      Recommended entry point for the supported public interface.

   .. grid-item-card:: Single module
      :link: single
      :link-type: doc

      Configure one particle, source, and detector.

   .. grid-item-card:: Experiment module
      :link: experiment
      :link-type: doc

      Sweep combinations of sources, scatterers, and detectors.

   .. grid-item-card:: Materials
      :link: material
      :link-type: doc

      Define refractive-index models and material data.

   .. grid-item-card:: Polarization
      :link: polarization
      :link-type: doc

      Describe polarization states and polarization sets.

.. toctree::
   :hidden:
   :maxdepth: 1

   public_api.rst
   single.rst
   experiment.rst
   material.rst
   polarization.rst
