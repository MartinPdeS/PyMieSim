Coupled and layered spheres
===========================

Use a cluster to model coherent interactions between a few homogeneous
spheres. A population average describes independent particles and does not
include these interactions.

.. code-block:: python

   from PyMieSim import PlaneWave, Simulation, Sphere, SphereCluster, ureg

   left = Sphere(diameter=160 * ureg.nm, material=1.8, medium=1.0,
                 position=[-110, 0, 0] * ureg.nm)
   right = Sphere(diameter=140 * ureg.nm, material=2.1 + 0.02j, medium=1.0,
                  position=[110, 0, 0] * ureg.nm)
   cluster = SphereCluster(particles=[left, right])
   source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree,
                      amplitude=1 * ureg.V / ureg.m)
   simulation = Simulation(source=source, scatterer=cluster)
   results = simulation.run("Csca", "Cext", "Cabs", tolerance=1e-7)
   print(results["Csca"].quantity.to("nm^2"), results.diagnostics)
   simulation.farfields(sampling=61).plot_3d()

Check convergence
-----------------

The generalized solver uses a homogeneous, nonmagnetic, lossless host.
A cluster of N spheres at order L has 2 N L (L + 2) complex unknowns.
The dense solve supports at most 2048 unknowns and order 15. A single
concentric particle supports order 50. Treat very small gaps, touching
particles, high contrast, large size parameters and strongly absorbing
layers as challenging regimes. Layer matching uses unscaled regular and
outgoing waves and can lose precision for extreme arguments.

With ``tolerance``, inspect ``results.diagnostics["converged"]``.
The solver compares successive orders and requires two consecutive changes
within tolerance. The denominator for each measure is the larger of its
magnitude and the corresponding extinction magnitude. The history contains
the maximum change over the selected measures at each order. A run that
reaches its limit returns its last estimate with a false convergence flag.
Use ``simulation.convergence("Csca", tolerance=1e-7, max_order=12)``
to obtain just the diagnostics.

The linear residual measures backward error. Energy balance compares an
angular integral with extinction and absorption. The integral is skipped
when more than 160 polar nodes would be needed. Neither test bounds the
physical error. Refinement applies to the requested scalar results only.
For near fields and far fields, compare separate simulations with increasing
``max_order`` on the same grid. Refine illumination quadrature independently.
A simulation caches its spherical solution. Create a new simulation after
changing a source or geometry.

Concentric layers and resonance spectra
----------------------------------------

.. code-block:: python

   import numpy as np
   from PyMieSim import MultilayerSphere

   radii = [45, 70, 95, 125] * ureg.nm
   materials = [3.5 + 0.03j, 2.8, 3.2 + 0.01j, 3.5]
   particle = MultilayerSphere(radii=radii, materials=materials, medium=1.0)
   simulation = Simulation(source=source, scatterer=particle)
   print(simulation.layer_absorption().to("attowatt"))
   wavelengths = np.linspace(400, 1000, 121) * ureg.nm
   spectrum = simulation.multipoles(wavelengths=wavelengths, max_order=2)
   print(spectrum.resonances(family="magnetic", order=1))
   print(spectrum.anapole_candidates(order=1))
   spectrum.plot_spectrum(orders=(1, 2))
   spectrum.plot_phase()
   spectrum.plot_argand()

Supply one material per increasing outer radius. A material model is evaluated
at each vacuum wavelength. Absorbed powers are in watts, core first. Lossless
layers can have small signed roundoff errors. Check the sum against ``Pabs``.
Sample fields on each side of an interface to inspect the limiting values.

Spectra use plane-wave Mie coefficients. The linewidth estimate uses linear
interpolation at half the sampled peak height. The approximate quality factor
is peak wavelength divided by linewidth. Missing crossings return None.
Check grid refinement and background effects before using these values.
Electric-mode minima only identify candidates for internal-field analysis.
The two arrays in ``kerker_mismatch`` measure normalized dipole differences
and sums. Check higher orders before inferring directional cancellation.
``backscatter_interference`` subtracts the incoherent sum over orders from
the coherent squared backward amplitude.

Structured light and plotting
-----------------------------

.. code-block:: python

   from PyMieSim import PlaneWaveSuperposition

   beam = PlaneWaveSuperposition.bessel(
       wavelength=532 * ureg.nm, amplitude=1 * ureg.V / ureg.m,
       cone_angle=25 * ureg.degree, charge=1, samples=64,
   )
   simulation = Simulation(source=beam, scatterer=particle)
   print(simulation.run("Psca", "Pabs", "Pext").as_dataframe())
   x, z = np.meshgrid(np.linspace(-250, 250, 41), np.linspace(-250, 250, 41))
   positions = np.stack((x, np.zeros_like(x), z), axis=-1) * ureg.nm
   fields = simulation.fields(positions=positions)
   fields.plot(component="Ex", quantity="phase")
   fields.plot(quantity="enhancement", reference=1 * ureg.V / ureg.m, color_range=(0, 3))
   fields.plot_streamlines()
   fields.animate(component="Ex")

The cone has azimuthal polarization and a phase winding in that basis.
Its amplitude is divided evenly over directions. Increase the direction
count to test convergence. For a standing wave use
``PlaneWaveSuperposition.standing_wave(wavelength=532 * ureg.nm, amplitude=1 * ureg.V / ureg.m)``.
The two x-polarized waves travel along opposite z directions.
The optional phase shifts the backward wave at the origin.

Use powers in watts for structured illumination. Cross sections use incident
plane-wave irradiance, and efficiencies require a single projected particle
area. The generalized path supports scalar configurations without a detector.
Stokes I is peak-normalized and Q, U, V are fractional. Enhancement is squared
field magnitude divided by squared reference amplitude. Streamlines use
the in-plane time-averaged Poynting vector. For a Cartesian volume use
``fields.plot_isosurface(level=1.0)`` with a level in V/m inside the data range.

See :ref:`sphx_glr_gallery_single_cluster_geometry.py` and
:ref:`sphx_glr_gallery_single_multilayer_resonances.py`.
