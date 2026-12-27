PyMieSim usage guide
====================

First simulation
----------------

Create a source, a scatterer, and a ``Simulation``.  Physical quantities use
the built-in ``ureg`` unit registry, while refractive indices are
dimensionless real or complex values.

.. code-block:: python

    from PyMieSim import (
        PlaneWave,
        PolarizationState,
        Simulation,
        Sphere,
        ureg,
    )

    source = PlaneWave(
        wavelength=633 * ureg.nanometer,
        polarization=0 * ureg.degree,
        amplitude=1e5 * ureg.volt / ureg.meter,
    )

    scatterer = Sphere(
        diameter=200 * ureg.nanometer,
        material=1.5 + 0.01j,
        medium=1.0,
    )

    simulation = Simulation(scatterer=scatterer, source=source)
    qsca = simulation.run("Qsca")
    print(qsca.quantity)

This prints a dimensionless scattering efficiency, approximately:

.. code-block:: text

   0.2080989068292113 dimensionless

Inspect the measures supported by the configured simulation with:

.. code-block:: python

   print(simulation.available_measures)

Read the measure name, quantity and units from the labeled array.

.. code-block:: python

   result = simulation.run("Qsca")
   print(result.name, result.quantity, result.units)

Focused Gaussian illumination
-----------------------------

Use ``Gaussian(waist=...)`` for the focused GLMT beam. Existing single-particle
scripts using ``Gaussian(numerical_aperture=...)`` should change the source name
to ``GaussianPlaneWave`` to retain their plane-wave scattering calculation.
For experiments, use ``GaussianSet(waist=...)`` for the focused solver and
``GaussianPlaneWaveSet(numerical_aperture=...)`` for the approximation.

Illuminate a homogeneous sphere with an unclipped beam and collect its
scattered power. The single-particle GLMT solver also returns complex fields
through the usual far-field methods.

.. code-block:: python

    from PyMieSim import Gaussian, IntegratingSphere, Simulation, Sphere, ureg

    source = Gaussian(
        wavelength=532 * ureg.nanometer,
        waist=2 * ureg.micrometer,
        optical_power=5 * ureg.milliwatt,
        polarization=0 * ureg.degree,
    )
    simulation = Simulation(
        scatterer=Sphere(diameter=600 * ureg.nanometer, material=1.59, medium=1.33,
                         position=[0.35, -0.15, 0.8] * ureg.micrometer),
        source=source,
        detector=IntegratingSphere(sampling=2000),
    )
    power = simulation.run("coupling").quantity

``Sphere.position`` gives the sphere center relative to the waist as
``[x, y, z]``, with positive ``z`` downstream. The default is the waist.
Far-field and detector coordinates stay fixed relative to the waist.

The forward angular spectrum per transverse wavevector area is proportional
to exp[-(waist * transverse_wavenumber)^2 / 4] for propagating waves in the
host. Each plane wave carries the input polarization rotated along its
meridian. The solver normalizes axial power to the specified optical power.
The waist is the Gaussian envelope radius (the paraxial 1/e field radius).
For tight focusing the vector intensity profile can depart from a Gaussian.
The amplitude property gives the paraxial vacuum reference field.

Units and material conventions
------------------------------

Always attach units to wavelengths, lengths, powers, and angles:

.. code-block:: python

   633 * ureg.nanometer
   200 * ureg.nanometer
   1e-3 * ureg.watt
   0 * ureg.degree

Refractive indices are dimensionless.  A complex index such as
``1.5 + 0.01j`` represents an absorbing material under PyMieSim's optical
convention.  Built-in and tabulated materials have supported wavelength
ranges; use ``load_material`` and ``validate_wavelength`` when working with
real material data.

Parameter sweeps
----------------

Use ``Experiment`` when you want to evaluate several wavelengths, particle
sizes, or material parameters.  Results retain named dimensions and
coordinates, and can be converted to NumPy or pandas explicitly.

.. code-block:: python

   import numpy as np
   from PyMieSim import (
       Experiment,
       PlaneWaveSet,
       PolarizationSet,
       SphereSet,
       ureg,
   )

   source = PlaneWaveSet(
       wavelength=np.linspace(500, 700, 5) * ureg.nanometer,
       polarization=PolarizationSet(angles=0 * ureg.degree),
       amplitude=1e5 * ureg.volt / ureg.meter,
   )
   scatterer = SphereSet(
       diameter=np.linspace(100, 500, 9) * ureg.nanometer,
       material=1.5,
       medium=1.0,
   )

   experiment = Experiment(scatterer_set=scatterer, source_set=source)
   result = experiment.run("Qsca")
   values = result.as_numpy()
   dataframe = result.as_dataframe()

The experiment grid has five wavelength values and nine diameter values, so
``values.shape`` is ``(5, 9)``.  See the
`parameter sweep guide <https://martinpdes.github.io/PyMieSim/workflows/parameter_sweeps.html>`_
for multiple measures and plotting.

NumPy functions such as ``np.asarray(result)``, ``np.max(result)`` and
``np.argmax(result)`` operate on the numeric magnitudes. Conversion drops
dimension labels, coordinates and units. Select a single measure before
comparing values with different units. Use ``np.array(result, copy=True)``
to edit an independent copy.

Detector coupling
-----------------

Add a detector when you need collected or coupled power rather than only a
scatterer property:

.. code-block:: python

   from PyMieSim import (
       PlaneWave,
       Photodiode,
       PolarizationState,
       Simulation,
       Sphere,
       ureg,
   )

   single_source = PlaneWave(
       wavelength=633 * ureg.nanometer,
       polarization=0 * ureg.degree,
       amplitude=1e5 * ureg.volt / ureg.meter,
   )
   single_scatterer = Sphere(
       diameter=200 * ureg.nanometer,
       material=1.5 + 0.01j,
       medium=1.0,
   )

   detector = Photodiode(
       sampling=500,
       numerical_aperture=0.2,
       phi_offset=0 * ureg.degree,
       gamma_offset=0 * ureg.degree,
       medium=1.0,
   )
   simulation = Simulation(
       scatterer=single_scatterer,
       source=single_source,
       detector=detector,
   )
   coupling = simulation.run("coupling")
   print(coupling.quantity)

``coupling`` requires a detector.  Other available detector types include
``CoherentMode`` and ``IntegratingSphere``; see the
`detector coupling guide <https://martinpdes.github.io/PyMieSim/workflows/detector_coupling.html>`_.

Common issues
-------------

* If ``import PyMieSim`` fails, run ``python -m pip show PyMieSim`` and check
  that it uses the same Python executable as your script.
* If a constructor reports a unit error, check that every dimensional input
  has units and convert it with ``.to(...)`` when necessary.
* If ``coupling`` is unavailable, add a detector and inspect
  ``simulation.available_measures``.
* For slow or memory-heavy sweeps, print ``experiment.array_shape`` and
  ``experiment.total_iterations`` before requesting a result.
* Use ``figure = simulation.plot_system(show=False)`` on servers or in CI.
  Save the interactive plot with ``figure.write_html("system.html")``.
  Static image export with ``figure.write_image("system.png")`` requires Kaleido.

Plotting methods now return Plotly figures. For parameter sweeps, pass an
existing Plotly figure as ``ax`` to overlay results. Replace calls to
``axis.set_xlabel(...)`` with ``figure.update_xaxes(title=...)`` and use
``figure.data`` to inspect traces. Size arguments use hundreds of pixels.
The validation examples use the same Plotly figures as the rest of the gallery.

See the `online documentation <https://martinpdes.github.io/PyMieSim/>`_ for
theory, performance guidance, runnable examples, and advanced near-field and
far-field workflows.

Code structure
--------------

Here is the architecture for a standard workflow using PyMieSim:

.. image:: https://github.com/MartinPdeS/PyMieSim/raw/master/docs/images/code_structure.png
   :width: 1000
   :align: center
   :alt: Code structure of a standard workflow using PyMieSim.

Building from source manually
-----------------------------

The equivalent lower-level workflow is:

.. code-block:: bash

   python -m pip install --no-build-isolation -Cbuild-dir=build -e .

The editable workflow is preferred because it keeps the Python sources and
compiled extensions aligned. A released wheel does not require a compiler or
the native build toolchain.

Citing PyMieSim
---------------

If you use PyMieSim in academic work, please cite:

.. code-block:: text

   @article{PoinsinetdeSivry-Houle:23,
       author = {Martin Poinsinet de Sivry-Houle and Nicolas Godbout and Caroline Boudoux},
       journal = {Opt. Continuum},
       title = {PyMieSim: an open-source library for fast and flexible far-field Mie scattering simulations},
       volume = {2},
       number = {3},
       pages = {520--534},
       year = {2023},
       doi = {10.1364/OPTCON.473102},
   }
