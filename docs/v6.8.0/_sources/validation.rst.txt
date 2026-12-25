Validation gallery and coverage
===============================

The :ref:`validation examples <validation_index>` show published comparisons
and internal consistency checks. Comparisons apply only to their specified
geometries, parameters and conventions. An identity or convergence test is
not an independent reference, and passing one example does not validate an
entire parameter space.

.. list-table:: Current checks
   :header-rows: 1
   :widths: 23 43 34

   * - Case
     - Reference and coverage
     - Tolerance or limitation
   * - Homogeneous spheres
     - PyMieScatt tabulated efficiencies and asymmetry; absorbing index
       1.4 + 0.3i with diameter sweep at 1000 nm.
     - Tests use 1% relative tolerance; ``g`` also has absolute tolerance
       0.001 because the reference rounds small values.
   * - Absorbing sphere
     - Scott Prahl's Mie results: index 1.5 + 0.5i, diameter and vacuum
       wavelength 1000 nm, medium index 1; Qsca, Qext and g.
     - 0.1% relative tolerance against rounded published values.
   * - Coated spheres
     - PyMieScatt: absorbing core 1.4 + 0.3i, shell 1.3, thickness 300 nm,
       80 core diameters from 10 to 6000 nm, wavelength 1000 nm.
     - 1% relative and 1e-6 absolute tolerances for Qext, Qsca, Qabs, g, Qpr.
   * - Angular and focused-beam cases
     - :ref:`GLMT examples <sphx_glr_gallery_validation_glmt>` compare
       displaced-beam intensities to published angular curves and an experimental
       focal-field linecut.
     - Digitization, experimental noise and differences in beam models limit
       agreement; see the example descriptions and tests for thresholds.
   * - Energy and detector consistency
     - :ref:`Energy conservation <sphx_glr_gallery_validation_energy_conservation.py>`
       and :ref:`internal checks <sphx_glr_gallery_validation_internal>`.
     - Internal consistency only; not independent validation of detector coupling.

The checks above do not establish accuracy across all size parameters,
absorptions, angles or refractive indices. Independent near-field and general
focused-beam detector-coupling coverage remains limited. For each new regime,
compare against an independent source and increase sampling until the reported
quantity stabilizes. Use absolute errors near physical zeros, where relative
errors can be misleading. Population convergence diagnostics are described in
:doc:`workflows/particle_size_distributions`.

Run the reference checks from a development checkout with::

    python -m pytest tests/reference

The examples and source data include the reference citations, units and
normalization conventions; the test files specify the exact assertions.
