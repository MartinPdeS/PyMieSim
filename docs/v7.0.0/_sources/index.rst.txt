PyMieSim
========

The diagram shows the :doc:`angular scattering pattern <gallery/interpretation/phase_function_size_regimes>`
of a 1 µm sphere in water at 532 nm. Radius and color show intensity relative
to the forward peak on a decibel scale.

`Open the free online Mie scattering calculator <https://pymiesim.onrender.com/>`__ or follow the :doc:`scattering-efficiency` example for a 500 nm sphere.

Choose your starting point
--------------------------

* Planning a measurement? Explore :doc:`gallery/applications/index`.
* New to the package? Start with :doc:`getting_started`.
* Have a calculation in mind? Use :ref:`choosing_an_interface`.
* Need to understand the physics? Read :doc:`theory` and :doc:`measures`.
* Installation failing? Check :doc:`compatibility` and :doc:`troubleshooting`.
* Preparing a reproducible study? See :doc:`reproducibility` and :doc:`performance`.
* Comparing sphere solvers? Check :doc:`sphere-comparison`.
* Checking scientific coverage? Explore the :doc:`validation` gallery.

* Upgrading from 6.x? Read :doc:`migration-v7`.

Choose the model that matches your sample
-----------------------------------------

For a few spheres at known positions, :doc:`workflows/spherical_waves`
explains how to include multiple scattering and inspect the field between
particles. For a distribution of independent particles, use
:doc:`workflows/particle_size_distributions`. The latter averages responses
without coupling the particles.

.. toctree::
   :maxdepth: 2
   :hidden:

   Start <getting_started>
   Guide <guide>
   Examples <examples>
   Validation <validation>
   Migration to 7.0 <migration-v7>
   API <code/index>
   Resources <resources>
