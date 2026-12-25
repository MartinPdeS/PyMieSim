"""Joint population coordinates, normalization, and coated-particle averaging."""

import numpy as np
import pytest
from PyMieSim import ConstantMaterial, CoreShellSet, Experiment, JointParticleDistribution, PlaneWaveSet, SphereSet, ureg


def test_coated_joint_population_uses_thickness_units_and_correlations():
    """Reduce a three-axis correlated coated population using explicit sums."""
    weights = np.array([[[1, 0], [0, 1]], [[0, 2], [3, 1]]], dtype=float)
    population = JointParticleDistribution(
        diameters=[100, 250] * ureg.nanometer,
        properties={'shell_thickness': [0.01, 0.02] * ureg.micrometer, 'core_material': [1.4, 1.7]},
        number_weights=weights,
    )
    source = PlaneWaveSet(wavelength=600 * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    particles = CoreShellSet(core_diameter=population.diameters, shell_thickness=[10, 20] * ureg.nanometer,
                             core_material=[1.4, 1.7], shell_material=1.5, medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=particles)
    raw = experiment.run('Csca', drop_unique_level=False).as_labeled_array()
    result = experiment.average_size_distribution(population, 'Csca', drop_unique_level=False)
    axes = tuple(raw.dims.index(name) for name in ('scatterer:core_diameter', 'scatterer:shell_thickness', 'scatterer:core_material'))
    expected = np.tensordot(raw.as_numpy(), weights / weights.sum(), axes=(axes, (0, 1, 2)))
    np.testing.assert_allclose(result.as_numpy(), expected, rtol=1e-12, atol=0)
    np.testing.assert_allclose(population.size_distribution.number_fractions, weights.sum(axis=(1, 2)) / weights.sum())
    assert result.attrs['joint_distribution']['dimensions'] == ('scatterer:core_diameter', 'scatterer:shell_thickness', 'scatterer:core_material')


def test_joint_distribution_copies_inputs_and_normalizes_large_weights():
    """Input and returned values cannot mutate the stored number distribution."""
    materials = np.array([1.4, 1.6])
    weights = np.array([[1e308, 0], [0, 1e308]])
    population = JointParticleDistribution(diameters=[100, 200] * ureg.nanometer,
                                           properties={'material': materials}, number_weights=weights)
    materials[:] = 0
    weights[:] = 0
    population.properties['material'][:] = 0
    population.number_fractions[:] = 0
    np.testing.assert_array_equal(population.properties['material'], [1.4, 1.6])
    np.testing.assert_array_equal(population.number_fractions, [[0.5, 0], [0, 0.5]])


@pytest.mark.parametrize('properties, weights', [
    ({}, [[1]]), ({'material': [1.5]}, [[0]]), ({'material': [1.5]}, [[-1]]),
    ({'material': [1.5]}, [[np.nan]]), ({'material': [1.5]}, [[1j]]),
    ({'material': [1.5, 1.6]}, [[1]]), ({'medium': [1]}, [[1]]),
    ({'scatterer:material': [1.5]}, [[1]]),
])
def test_invalid_joint_distributions(properties, weights):
    """Reject invalid weights, shapes, and ambiguous property names."""
    with pytest.raises(ValueError):
        JointParticleDistribution(diameters=[100] * ureg.nanometer, properties=properties, number_weights=weights)


def test_joint_thickness_requires_units_and_matching_coordinates():
    """Reject unitless or unmatched geometric axes instead of silently reordering."""
    source = PlaneWaveSet(wavelength=600 * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    particles = CoreShellSet(core_diameter=[100] * ureg.nanometer, shell_thickness=[10] * ureg.nanometer,
                             core_material=1.5, shell_material=1.4, medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=particles)
    population = JointParticleDistribution(diameters=[100] * ureg.nanometer,
                                           properties={'shell_thickness': [10]}, number_weights=[[1]])
    with pytest.raises(ValueError, match='requires units'):
        experiment.average_size_distribution(population, 'Csca')


def test_joint_distribution_accepts_material_objects_and_checks_identity():
    """Use the configured material objects rather than comparing display names."""
    materials = [ConstantMaterial(refractive_index=1.4), ConstantMaterial(refractive_index=1.6)]
    population = JointParticleDistribution(diameters=[100] * ureg.nanometer,
                                           properties={"material": materials}, number_weights=[[1, 2]])
    source = PlaneWaveSet(wavelength=600 * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    experiment = Experiment(source_set=source, scatterer_set=SphereSet(diameter=population.diameters,
                            material=materials, medium=1.0))
    assert np.isfinite(experiment.average_size_distribution(population, "Csca").as_numpy()).all()
    experiment.scatterer_set = SphereSet(diameter=population.diameters,
                                        material=[ConstantMaterial(refractive_index=1.4), materials[1]], medium=1.0)
    with pytest.raises(ValueError, match="values and order"):
        experiment.average_size_distribution(population, "Csca")
