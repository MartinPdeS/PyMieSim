"""Population arrays retain units and physical weighting metadata."""

import numpy as np
import pytest
from PyMieSim import Experiment, LabeledArray, ParticleSizeDistribution, PlaneWaveSet, SphereSet, ureg


def test_population_selection_preserves_units_values_and_weighting():
    """Select measures without dropping units or independent-scattering assumptions."""
    distribution = ParticleSizeDistribution(diameters=[100, 300] * ureg.nanometer, number_weights=[1, 3])
    source = PlaneWaveSet(wavelength=[500, 700] * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    particles = SphereSet(diameter=distribution.diameters, material=1.5, medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=particles)
    array = experiment.average_size_distribution(distribution, "Csca", "g")
    assert isinstance(array, LabeledArray)
    assert array["Csca"].units == ureg.meter ** 2
    for index, name in enumerate(("Csca", "g")):
        np.testing.assert_allclose(array[name].magnitude, array.as_numpy()[index])
        assert array[name].attrs["weighting"] == {name: array.attrs["weighting"][name]}
        assert array[name].attrs["assumptions"] == array.attrs["assumptions"]
    single = experiment.average_size_distribution(distribution, "Csca")
    np.testing.assert_allclose(single.magnitude, array["Csca"].magnitude)


def test_selection_rejects_mismatched_measure_coordinates():
    """Reject labels whose order disagrees with their metadata."""
    array = LabeledArray([1., 2.], ["measure"], {"measure": np.array(["g", "Qsca"])},
                         {"measures": ("Qsca", "g"), "units": {"Qsca": ureg.dimensionless, "g": ureg.dimensionless},
                          "coordinate_units": {}}, None)
    with pytest.raises(ValueError, match="measure coordinates"):
        array["Qsca"]
