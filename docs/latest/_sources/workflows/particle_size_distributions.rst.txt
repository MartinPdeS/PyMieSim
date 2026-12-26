.. _particle_size_distributions:

Particle-size distributions: independent scattering
===================================================

PyMieSim can average the response of homogeneous, core-shell and three-layer spheres over a **number-based
particle-size distribution**, using discrete weights or quadrature for continuous distributions.

.. warning::

   This feature uses the **non-interacting (independent-scattering)
   approximation only**. Each particle responds to the prescribed incident
   illumination in isolation. It excludes electromagnetic coupling between
   particles, multiple scattering, positional correlations, and interference
   between fields scattered by different particles.

   It does not predict the response of a dense suspension, an aggregate, or an
   optically thick sample. Low concentration alone does not guarantee that
   multiple scattering is negligible: propagation distance also matters.
   PyMieSim does not infer or verify whether your sample meets these assumptions.

For a better approximation when particle correlations matter, refer to
`PackLab's correlation-based dependent-scattering calculations
<https://martinpdes.github.io/PackLab/docs/latest/scattering.html>`_. These
incorporate interparticle correlations; they are not a general solver for full
electromagnetic multiple scattering.

Averaging uses the independent-scattering approximation without a mode argument.
Results record this assumption in their metadata, including when exported
to dataframes.

Discrete sizes
--------------

Supply particle counts or number fractions at each diameter::

    from PyMieSim import (
        Measure,
        Experiment, ParticleSizeDistribution, PlaneWaveSet,
        PolarizationSet, SphereSet, ureg,
    )

    distribution = ParticleSizeDistribution(
        diameters=[100, 200, 400] * ureg.nanometer,
        number_weights=[1, 2, 1],
    )
    source = PlaneWaveSet(
        wavelength=[450, 550, 650] * ureg.nanometer,
        polarization=PolarizationSet(angles=0 * ureg.degree),
        amplitude=[1] * ureg.volt / ureg.meter,
    )
    spheres = SphereSet(
        diameter=distribution.diameters,
        material=[1.5],
        medium=[1.0],
    )
    experiment = Experiment(scatterer_set=spheres, source_set=source)
    result = experiment.average_size_distribution(
        distribution, Measure.CSCA, Measure.CEXT, Measure.G,
    )
    scattering = result["Csca"].to("nanometer ** 2")
    table = scattering.as_dataframe()

The return value is a ``LabeledArray``. Select measures by name and convert
units on the selected array.

For these three wavelengths, each selected measure has shape ``(3,)`` after
removing the diameter axis. Cross sections carry area units and ``g`` is
dimensionless. The exported table contains one averaged response per wavelength,
not a separate response for every diameter.

Weights are normalized to sum to one. They must be **number weights**, not
volume fractions, mass fractions, or intensity-weighted size estimates.
For histogram measurements, use the number of particles in each bin. Samples
of a probability density require integration weights (including bin widths);
supplying only density values generally gives the wrong average.

The experiment diameter nodes must match ``distribution.diameters`` in the
same order. By default, the method averages over diameter and retains the
remaining parameter axes. It applies the same size distribution at each point.

Joint populations
-----------------

To model mixtures of materials correlated with diameter, provide a joint
number distribution. The first weight axis corresponds to diameter; subsequent
axes follow the order of the property mapping::

    from PyMieSim import JointParticleDistribution

    population = JointParticleDistribution(
        diameters=[100, 200] * ureg.nanometer,
        properties={"material": [1.4, 1.6]},
        number_weights=[[0.4, 0.1], [0.1, 0.4]],
    )
    spheres = SphereSet(
        diameter=population.diameters,
        material=population.properties["material"],
        medium=[1.0],
    )
    experiment = Experiment(scatterer_set=spheres, source_set=source)
    result = experiment.average_size_distribution(
        population, Measure.CSCA,
    )

See the :ref:`joint population example <sphx_glr_gallery_experiment_sphere_joint_population.py>`
for a comparison of correlated and independent material mixtures.

The marginal diameter distribution is derived from the joint weights and is
available as ``population.size_distribution``. Property values and their order
must match the experiment axes. For material objects, use the same instances in
both places; identical names need not describe identical optical properties.
The distribution accepts length units for geometrical properties such as
``shell_thickness``.

The weights describe four independent particle types. For coated particles,
the diameter axis is ``scatterer:core_diameter``; the projected area uses the
outside diameter, including shell thicknesses. Other particle axes, including
material and shell thickness, may also be included in the joint distribution.
Cylinders and sequential sets are not supported.

Cross sections and detector coupling are number-weighted. Efficiencies default
to the ratio of mean cross section to mean projected area (area-weighted); use
``efficiency_weighting="number"`` for a number-weighted mean efficiency.
Anisotropy ``g`` defaults to scattering-cross-section weighting, appropriate
for an independent ensemble phase function. ``g_weighting="number"`` gives a
number-weighted statistic. ``g_weighting="detector"`` weights by collected
power and is a detector-weighted statistic, not bulk ensemble anisotropy.
A zero total physical weight makes the requested statistic undefined.

Use ``population_convergence`` with at least three experiments built at
increasing quadrature sample counts to compare the last two refinements::

    from PyMieSim import population_convergence

    distributions = [ParticleSizeDistribution.lognormal(
        median_diameter=200 * ureg.nanometer, geometric_std=1.3, sampling=n,
    ) for n in (16, 32, 64)]
    experiments = [Experiment(source_set=source, scatterer_set=SphereSet(
        diameter=distribution.diameters, material=[1.5], medium=[1.0],
    )) for distribution in distributions]
    diagnostic = population_convergence(
        experiments=experiments, distributions=distributions,
        measure=Measure.CSCA, rtol=0.01,
    )
    print(diagnostic.converged, diagnostic.max_absolute_changes)

This is an empirical refinement check, not an error bound. Convergence can be
misleading near narrow resonances; increase sampling further, and keep the
physical distribution and other parameters fixed across experiments.

Lognormal sizes
---------------

A lognormal number distribution can be constructed with::

    distribution = ParticleSizeDistribution.lognormal(
        median_diameter=200 * ureg.nanometer,
        geometric_std=1.3,
        sampling=32,
    )

Build the ``SphereSet`` using these new ``distribution.diameters`` before
averaging. The median is the **number median diameter**, and ``geometric_std``
is dimensionless: the standard deviation of log diameter is its natural
logarithm. A geometric standard deviation of one produces a single diameter.

Gauss-Hermite quadrature samples the full lognormal distribution without an
explicit cutoff. Nodes and weights are integration points, not histogram bins.
Increase ``sampling`` and compare the optical results to check convergence;
broad distributions and sharp Mie resonances can require more points. Tail
nodes can extend far beyond an intended particle-size range and increase
computation cost; use a discrete distribution for explicitly bounded
populations.

More distribution families
--------------------------

All constructors return the same ``ParticleSizeDistribution`` type, so use
``distribution.diameters`` in the ``SphereSet`` and call
``experiment.average_size_distribution(distribution, Measure.CSCA)`` as above.
All weights represent particle number. The non-interacting approximation and
PackLab guidance at the top of this page apply to every family.

.. list-table:: Available constructors
   :header-rows: 1
   :widths: 25 45 30

   * - Constructor
     - Parameters
     - Interpretation
   * - ``monodisperse``
     - ``diameter``
     - All particles have one diameter.
   * - ``uniform``
     - ``minimum_diameter``, ``maximum_diameter``, ``sampling=32``
     - Constant number density per unit diameter within the bounds.
   * - ``lognormal``
     - ``median_diameter``, ``geometric_std``, ``sampling=32``
     - Normal distribution of log diameter.
   * - ``truncated_normal``
     - ``mean_diameter``, ``standard_deviation``, required positive bounds,
       ``sampling=64``
     - Normal density conditioned on the bounded interval.
   * - ``triangular``
     - ``minimum_diameter``, ``mode_diameter``, ``maximum_diameter``,
       ``sampling=16``
     - Linear density on either side of a peak.
   * - ``mixture``
     - ``distributions``, ``number_weights``
     - Combine populations by their particle counts or number fractions.

For example::

    single_size = ParticleSizeDistribution.monodisperse(diameter=200 * ureg.nanometer)
    uniform = ParticleSizeDistribution.uniform(
        minimum_diameter=100 * ureg.nanometer,
        maximum_diameter=300 * ureg.nanometer,
    )
    normal = ParticleSizeDistribution.truncated_normal(
        mean_diameter=200 * ureg.nanometer,
        standard_deviation=40 * ureg.nanometer,
        minimum_diameter=100 * ureg.nanometer,
        maximum_diameter=300 * ureg.nanometer,
    )
    triangular = ParticleSizeDistribution.triangular(
        minimum_diameter=100 * ureg.nanometer,
        mode_diameter=180 * ureg.nanometer,
        maximum_diameter=300 * ureg.nanometer,
    )
    bimodal = ParticleSizeDistribution.mixture(
        distributions=[single_size, uniform],
        number_weights=[3, 1],
    )

The normal parameters describe the **untruncated** distribution. Conditioning
on the specified bounds generally changes its actual mean and standard
deviation. Bounds are explicit so negative particle sizes are never generated.
Use ``monodisperse`` when the width is zero.

Uniform and truncated-normal constructors use Gauss-Legendre quadrature.
Triangular distributions integrate each nonempty side of the peak separately:
``sampling`` is the point count **per side**, so an interior peak produces twice
that many nodes. An endpoint peak is supported. Always compare optical results
at increasing sampling, particularly for a normal distribution on an interval
much wider than its standard deviation or when Mie resonances are sharp.

Mixtures preserve each component's quadrature nodes. In the example, 75% of
particles belong to ``single_size`` and 25% to ``uniform``, regardless of how
many nodes either component has. Duplicate diameters are retained. These are
mixtures of sizes, not a joint distribution of size and composition.

What the average means
----------------------

Let :math:`w_i` be normalized number fractions, :math:`d_i` diameters, and
:math:`A_i=\pi d_i^2/4` projected areas. The supported reductions are:

.. math::

   \overline{C} = \sum_i w_i C_i,
   \qquad
   Q_{\mathrm{ensemble}} =
   \frac{\sum_i w_i C_i}{\sum_i w_i A_i},
   \qquad
   g_{\mathrm{ensemble}} =
   \frac{\sum_i w_i C_{\mathrm{sca},i} g_i}
        {\sum_i w_i C_{\mathrm{sca},i}}.

Cross sections ``Csca``, ``Cext``, ``Cabs``, ``Cback``, ``Cforward``, and
``Cpr`` are means **per particle**, in area units. Their corresponding
``Q`` measures divide by mean projected area by default. Use
``efficiency_weighting="number"`` for arithmetic number averages instead. Asymmetry ``g`` is weighted by scattered
power through ``Csca``; it is undefined when the mean scattering cross section
is zero, in which case the method raises ``ValueError``.

``coupling`` is the number-averaged **single-particle detector power**, in
watts, for identical illumination and detector geometry. Even for a coherent
mode detector, this averages individual powers, never complex amplitudes.
There is no integration over particle positions, illumination gradients, or
relative optical phases. It is not the total detected power of a suspension.
Complex multipole coefficients, ``Qratio``, and ``Cratio`` are not supported.

A sample's particle count, concentration, and path length are not supplied or
inferred. Multiplying a mean cross section by number density gives an
independent-scattering coefficient; predicting transmitted or detected light
through a sample requires a suitable propagation model and its own validity
assessment.

The result's ``attrs`` dictionary records the
approximation, assumptions, weighting rule, diameter nodes, and number
fractions. These records survive unit conversion and labeled-array/dataframe
export.

For the cross-section integration and scattering-weighted asymmetry
conventions, see `Geer et al. (2021), Section 2
<https://gmd.copernicus.org/articles/14/7497/2021/gmd-14-7497-2021.html#section2>`_.

API
---

.. autoclass:: PyMieSim.ParticleSizeDistribution
   :members:

.. autoclass:: PyMieSim.JointParticleDistribution
   :members:

.. automethod:: PyMieSim.Experiment.average_size_distribution

Convenient homogeneous-sphere populations
-----------------------------------------

For homogeneous spheres without a detector, ``ParticlePopulation`` builds the
underlying independent-scattering calculation from the distribution. Define
source, distribution and population separately:

.. code-block:: python

    from PyMieSim import ParticlePopulation, ParticleSizeDistribution, PlaneWave, ureg

    diameters = [100, 200, 300] * ureg.nm
    distribution = ParticleSizeDistribution(diameters=diameters, number_weights=[1, 3, 1])
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree,
                       amplitude=1 * ureg.volt / ureg.meter)
    population = ParticlePopulation(diameter=distribution, material=1.5, medium=1.0)
    result = population.average("Csca", "Qsca", source=source)
    print(result["Csca"].to("nm**2").quantity)

These are per-particle averages with no interparticle coupling. The ``area``
and ``number`` efficiency weightings and ``scattering`` and ``number``
asymmetry weightings retain the meanings described above. A joint distribution
may also include a correlated ``material`` axis. See
:ref:`sphx_glr_gallery_applications_population_average.py`.
