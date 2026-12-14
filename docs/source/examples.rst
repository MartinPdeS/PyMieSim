.. _examples_gallery:

Coding examples
===============

Each gallery contains runnable Python scripts and their outputs. Start with a
small example, then follow the interpretation gallery to connect numerical
results to physical conclusions. Measure requests use ``Measure`` members;
result names and table column names remain strings such as ``"Qsca"``.

.. grid:: 1 2 3 3
   :gutter: 2

   .. grid-item-card:: Scientific applications
      :link: /gallery/applications/index
      :link-type: doc

      Explore vesicle detection, nanoparticle sizing, coatings, beams, detectors and size distributions.

   .. grid-item-card:: Single particle
      :link: /gallery/single/index
      :link-type: doc

      Scattering properties, fields, polarization, and detector coupling.

   .. grid-item-card:: Parameter sweeps
      :link: /gallery/experiment/index
      :link-type: doc

      Explore wavelength, diameter, material, and detector grids.

   .. grid-item-card:: Inverse fitting
      :link: /gallery/inverse/index
      :link-type: doc

      Fit bounded parameters to scalar or unit-bearing measurements.

   .. grid-item-card:: Interpret results
      :link: /gallery/interpretation/index
      :link-type: doc

      Understand resonances, angular scattering, and fit residuals.

   .. grid-item-card:: Validation
      :link: /gallery/validation/index
      :link-type: doc

      Compare with reference results and physical consistency checks.

   .. grid-item-card:: Benchmarks
      :link: /gallery/benchmarks/index
      :link-type: doc

      Measure runtime and memory use for reproducible studies.

   .. grid-item-card:: Extras
      :link: /gallery/extras/index
      :link-type: doc

      Explore detector weights, mode profiles, and additional plots.

Focused Gaussian illumination
-----------------------------

Start with :ref:`side-scattered power from a sphere at the beam waist
<sphx_glr_gallery_single_focused_gaussian_coupling.py>`. To see how the waist
affects the angular distribution, :ref:`compare the Gaussian and plane-wave
phase functions <sphx_glr_gallery_interpretation_focused_gaussian_phase_function.py>`.
Plot :ref:`the 3D scattering pattern for a transversely displaced sphere
<sphx_glr_gallery_interpretation_displaced_gaussian_phase_function.py>`.

Sweep the sphere along a :ref:`line or circle through the focal plane
<sphx_glr_gallery_experiment_sphere_focused_gaussian_position_scans.py>`.

.. toctree::
   :hidden:
   :maxdepth: 2

   /gallery/applications/index
   /gallery/single/index
   /gallery/experiment/index
   /gallery/inverse/index
   /gallery/interpretation/index
   /gallery/validation/index
   /gallery/benchmarks/index
   /gallery/extras/index
