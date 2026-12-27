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
   * - Focused core-shell sphere
     - Independently coded `Aden–Kerker coated-sphere coefficients
       <https://doi.org/10.1063/1.1699834>`__ using SciPy, combined with
       direct Cartesian integration of the incident plane-wave spectrum.
       Absorbing and lossless cases at centered and displaced positions,
       medium indices 1 and 1.33, circular polarization and an asymmetric
       observation direction.
     - Five cases, not a measured benchmark. Both complex field components in
       V/m agree within 2e-8 relative tolerance; separate 24/48/96-point polar
       quadratures check numerical convergence. The full-sphere detector power
       is also checked against a solid-angle integral of the computed fields.
   * - Focused and superposed-wave near fields
     - Complex E and H are compared with independently solved four-equation
       spherical interface systems using SciPy radial functions, for homogeneous
       and coated spheres, three sizes, absorption and displacement. The reference
       uses the same discrete incident spectrum to isolate particle response.
       Separate checks cover Maxwell curl, boundary continuity, electrostatic
       limits, matched-medium waves and angular quadrature refinement.
     - Six reference cases sample the core, shell and exterior. They are not
       a measured benchmark or exhaustive coverage; the incident spectrum and
       rotations are shared, so the particle comparison is not independent of
       those conventions.
   * - Regular beam-shape coefficients
     - Analytic first-order fields, independently evaluated spherical harmonics,
       convergence to an oblique plane wave through a displaced sphere, and
       reconstruction of axial plane waves, standing waves and a focused
       Gaussian, plus the azimuthal phase winding of a vortex multipole.
     - Quadrature and truncation convergence must be checked for each case.
   * - Energy and detector consistency
     - :ref:`Energy conservation <sphx_glr_gallery_validation_energy_conservation.py>`
       and :ref:`internal checks <sphx_glr_gallery_validation_internal>`.
     - Internal consistency only; not independent validation of detector coupling.

Far-field components use the positive elevation and azimuth unit vectors
described in :doc:`theory`. A previous comparison projected onto both opposite
vectors and incorrectly reported a global sign mismatch. The corrected test
now checks both signed components, including displaced focused beams. An
independent electric-dipole limit checks the absolute complex far-field sign
for small homogeneous and coated spheres.

The checks above do not establish accuracy across all size parameters,
absorptions, angles or refractive indices. Independent near-field and general
focused-beam detector-coupling coverage remains limited beyond the specified
reference cases. For each new regime,
compare against an independent source and increase sampling until the reported
quantity stabilizes. Use absolute errors near physical zeros, where relative
errors can be misleading. Population convergence diagnostics are described in
:doc:`workflows/particle_size_distributions`.

Run the reference checks from a development checkout with::

    python -m pytest tests/reference
    python -m pytest tests/physics/test_focused_gaussian_coreshell.py
    python -m pytest tests/physics/test_electromagnetic_fields.py
    python -m pytest tests/reference/test_focused_nearfield_reference.py

The examples and source data include the reference citations, units and
normalization conventions; the test files specify the exact assertions.

Coupled and layered sphere checks
---------------------------------

``tests/reference/test_coupled_spheres.py`` solves an off-axis absorbing
dimer at order three by projecting the boundary conditions directly onto
SciPy vector harmonics. The reference solves for internal and outgoing
waves independently of the C++ translation coefficients. It compares
complex E and impedance-scaled H at two exterior points and one point
inside each particle. The relative tolerance is 3e-9 with an absolute
floor of 2e-11 V/m for the unit-amplitude reference.

``tests/physics/test_generalized_spherical.py`` checks global translation,
integrated far-field power, layer fluxes, tangential continuity and
reduction to a coated sphere. The dimer comparison tests the finite-order
system. It does not establish convergence for near-contact clusters.
See :doc:`workflows/spherical_waves` for the diagnostic definitions.
