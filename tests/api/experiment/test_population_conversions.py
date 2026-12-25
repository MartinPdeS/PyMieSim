"""Population arrays convert to unit-aware results without losing metadata."""

import numpy as np
import pytest
from PyMieSim import Experiment, LabeledArray, ParticleSizeDistribution, PlaneWaveSet, SimulationResult, SimulationResults, SphereSet, ureg


def test_population_conversion_preserves_units_values_and_weighting():
    """Convert one and multiple measures and round-trip their metadata."""
    distribution = ParticleSizeDistribution(diameters=[100, 300] * ureg.nanometer, number_weights=[1, 3])
    source = PlaneWaveSet(wavelength=[500, 700] * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    particles = SphereSet(diameter=distribution.diameters, material=1.5, medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=particles)
    array = experiment.average_size_distribution(distribution, "Csca", "g")
    assert isinstance(array, LabeledArray)
    results = array.as_simulation_result()
    assert isinstance(results, SimulationResults)
    assert results["Csca"].units == ureg.meter ** 2
    for index, name in enumerate(("Csca", "g")):
        np.testing.assert_allclose(results[name].magnitude, array.as_numpy()[index])
        assert results[name].metadata["weighting"] == {name: array.attrs["weighting"][name]}
    restored = results.as_labeled_array()
    assert restored.attrs["weighting"] == array.attrs["weighting"]
    assert restored.attrs["assumptions"] == array.attrs["assumptions"]
    single = experiment.average_size_distribution(distribution, "Csca").as_simulation_result()
    assert isinstance(single, SimulationResult)
    np.testing.assert_allclose(single.magnitude, results["Csca"].magnitude)


def test_conversion_rejects_mismatched_measure_coordinates():
    """Measure labels must match their data and metadata order."""
    array = LabeledArray([1., 2.], ["measure"], {"measure": np.array(["g", "Qsca"])},
                         {"measures": ("Qsca", "g"), "units": {"Qsca": ureg.dimensionless, "g": ureg.dimensionless},
                          "coordinate_units": {}}, None)
    with pytest.raises(ValueError, match="Measure coordinates"):
        array.as_simulation_result()
