Stable Python API
=================

.. _choosing_an_interface:

Choose an interface
-------------------

``Simulation`` calculates a single configuration, Cartesian sweep or paired
sweep from a source and a scatterer. ``Experiment`` supports existing set-based
workflows and lower-level configuration. Both return
``LabeledArray`` results. ``fit_parameters`` estimates bounded parameters from
observations.

.. code-block:: python

    from PyMieSim import Measure, PlaneWave, Simulation, Sphere, Sweep, ureg

    source = PlaneWave(
        wavelength=532 * ureg.nanometer,
        polarization=0 * ureg.degree,
        amplitude=1 * ureg.volt / ureg.meter,
    )
    particle = Sphere(diameter=180 * ureg.nanometer, material=1.59, medium=1.0)
    simulation = Simulation(source=source, scatterer=particle)
    scalar = simulation.run(Measure.QSCA)
    print(scalar.quantity)

    diameters = [150, 180, 210] * ureg.nanometer
    diameter_sweep = Sweep(diameters)
    particles = Sphere(diameter=diameter_sweep, material=1.59, medium=1.0)
    sweep_simulation = Simulation(source=source, scatterer=particles)
    results = sweep_simulation.run("Qsca", "Csca")
    results["Qsca"].plot(x="diameter")

``Sweep`` defines one independent Cartesian axis. A vector such as a particle
position retains its physical meaning and is not interpreted as a sweep.
The unified sweep path supports photodiode and coherent-mode detectors.
Position paths are supported for focused spherical simulations; custom detector
angular weights use set-based workflows. Custom multipole orders are currently
available only for scalar simulations.

.. _reading_results:

Read, select, and export results
--------------------------------

``Simulation.run`` and ``Experiment.run`` return ``LabeledArray`` for both
single and multiple measures. A multiple-measure result has a ``measure``
dimension; select a measure before accessing its physical units or converting
units. Coordinate units are stored in ``attrs["coordinate_units"]``.

.. code-block:: python

    scattering = results["Csca"]
    print(scattering.to("nanometer ** 2").quantity)
    print(scattering.dims, scattering.coords)
    values = scattering.as_numpy()
    table = results.as_dataframe()

``as_numpy()`` returns magnitudes in their current units; each measure may
have different units. CSV does not preserve units or dataframe attributes, so
record them separately. Explicit one-value ``Sweep`` axes are retained;
ordinary singleton configuration axes are omitted in ``Simulation``.
``Experiment.run`` exposes ``drop_unique_level`` to control its own axes.

The native labeled-array interface has a ``.pyi`` file. Run ``make typecheck``
and ``make stubcheck`` after installing the development dependencies.

Particle-size distributions
---------------------------

``ParticleSizeDistribution`` supports discrete, monodisperse, uniform, lognormal,
truncated-normal, triangular, and mixed number-based populations.
``Experiment.average_size_distribution`` averages homogeneous-sphere sweeps
using the non-interacting approximation, as specified in its docstring.
It excludes multiple scattering and interparticle interference. For a better
approximation when particle correlations matter, refer to
`PackLab <https://martinpdes.github.io/PackLab/docs/latest/scattering.html>`_.
See :ref:`particle_size_distributions` for physical weighting rules,
limitations, and an example.

Inverse fitting
---------------

The NumPy-only ``fit_parameters`` API fits bounded physical parameters against
unit-aware observations without adding SciPy as a dependency. See
:ref:`inverse_fitting` for the forward-model adapter pattern and limitations.

Far-field values
----------------

``simulation.farfields()`` computes complex components on a spherical mesh.
For paired directions, supply both elevation ``phi`` and azimuth ``theta``:

.. code-block:: python

    phi = [10, 30, 60] * ureg.degree
    theta = [0, 45, 80] * ureg.degree
    fields = simulation.farfields(phi=phi, theta=theta, distance=1 * ureg.meter)
    electric_phi, electric_theta = fields.electric
    squared_field = fields.intensity
    fields.plot()

The electric components are in V/m. ``intensity`` is :math:`|E|^2` in
V²/m²; it is not irradiance. Sampled directions produce a Plotly scatter plot;
``plot_heatmap`` requires a structured mesh.


Structured electromagnetic fields
----------------------------------

``Simulation.fields`` returns Cartesian complex electric and magnetic fields
for spherical particles under plane waves, focused Gaussians, coherent plane-wave
superpositions, or ``BeamShapeCoefficients``. ``field_convergence`` compares
successive angular quadratures for focused Gaussians and multipole sources.
See :ref:`workflow_visualizing_fields` for examples, sampling limitations,
field units and the vector-harmonic convention.


Coupled and layered particles
------------------------------

See :doc:`../workflows/spherical_waves` for normalization, supported geometry,
numerical limits and resonance analysis.

.. autoclass:: PyMieSim.MultilayerSphere

.. autoclass:: PyMieSim.SphereCluster
   :members: plot

.. autoclass:: PyMieSim.MultipoleSpectrum
   :members:


Simulation and illumination reference
--------------------------------------

.. autoclass:: PyMieSim.Simulation
   :members: run, convergence, fields, field_convergence, farfields, multipoles, layer_absorption

.. autoclass:: PyMieSim.Sweep

.. autoclass:: PyMieSim.ParticlePopulation
   :members: average

.. autoclass:: PyMieSim.PlaneWaveSuperposition
   :members: bessel, standing_wave, from_gaussian, incident_fields

.. autoclass:: PyMieSim.BeamShapeCoefficients
   :members: from_plane_wave_superposition, to_plane_wave_superposition

.. autoclass:: PyMieSim.ElectromagneticFields
   :members: plot, plot_streamlines, plot_isosurface, animate
