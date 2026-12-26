"""Convenient independent-population API and its physical assumptions."""

import numpy as np
import pytest
from PyMieSim import JointParticleDistribution, ParticlePopulation, ParticleSizeDistribution, PlaneWave, Simulation, Sphere, Sweep, ureg


def test_independent_population_matches_explicit_weighted_sweep():
    """Retain cross-section weighting and number-normalized population metadata."""
    distribution = ParticleSizeDistribution(diameters=[100, 300] * ureg.nm, number_weights=[1, 3])
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    population = ParticlePopulation(diameter=distribution, material=1.5, medium=1.)
    result = population.average('Csca', 'Qsca', source=source)
    diameter_sweep = Sweep(distribution.diameters)
    particle = Sphere(diameter=diameter_sweep, material=1.5, medium=1.)
    single_particle = Simulation(source=source, scatterer=particle).run('Csca')
    expected = single_particle.magnitude @ distribution.number_fractions
    np.testing.assert_allclose(result['Csca'].magnitude, expected)
    assert result.attrs['approximation'] == 'independent_scattering'
    assert result['Csca'].units == ureg.meter**2


def test_joint_population_material_and_validation():
    """Joint diameter/material weights are supported without ambiguous material inputs."""
    distribution = JointParticleDistribution(diameters=[100, 300] * ureg.nm, properties={'material': [1.4, 1.8]}, number_weights=[[.4, .1], [.1, .4]])
    source = PlaneWave(wavelength=532 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    population = ParticlePopulation(diameter=distribution, medium=1.)
    assert np.isfinite(population.average('Csca', source=source).magnitude)
    with pytest.raises(ValueError, match='either'):
        ParticlePopulation(diameter=distribution, material=1.5, medium=1.)
