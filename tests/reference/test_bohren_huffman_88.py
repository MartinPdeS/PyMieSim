#!/usr/bin/env python
# -*- coding: utf-8 -*-

import pytest
import numpy as np
from PyMieSim.units import ureg


# PyMieSim imports
from PyMieSim.directories import validation_data_path
from PyMieSim.experiment.scatterer_set import InfiniteCylinderSet
from PyMieSim.experiment.source_set import GaussianPlaneWaveSet
from PyMieSim.experiment.polarization_set import PolarizationSet
from PyMieSim import Experiment


def test_validation():
    """Reproduce the packaged Fig. 8.8 curves at their in-medium wavelength."""
    theoretical_data = np.genfromtxt(
        f"{validation_data_path}/bohren_huffman/figure_88.csv", delimiter=","
    )

    medium_index = 1.335
    # The packaged curves use 632.8 nm for the wavelength in the Bessel arguments.
    vacuum_wavelength = medium_index * (632.8 * ureg.nanometer)
    polarization_values = PolarizationSet(angles=[0, 90] * ureg.degree)
    optical_power = 1e-3 * ureg.watt
    NA = 0.2
    diameters = np.geomspace(10, 6000, 800) * ureg.nanometer
    index = 1.55

    geometric_areas = np.pi * (diameters / 2) ** 2

    source = GaussianPlaneWaveSet(
        wavelength=vacuum_wavelength,
        polarization=polarization_values,
        optical_power=optical_power,
        numerical_aperture=NA,
    )

    scatterer = InfiniteCylinderSet(
        diameter=diameters, material=index, medium=medium_index
    )

    experiment = Experiment(scatterer_set=scatterer, source_set=source)

    csca_data =  experiment.run("Csca").quantity

    normalized_csca = (csca_data / geometric_areas).to("1 / micrometer").magnitude

    assert np.allclose(normalized_csca[0], theoretical_data[0], atol=0, rtol=1e-3), (
        f"Mismatch in Csca for polarization 0: PyMieSim value = {normalized_csca[0]}, "
        f"Theoretical value = {theoretical_data[0]}"
    )
    assert np.allclose(normalized_csca[1], theoretical_data[1], atol=0, rtol=1e-3), (
        f"Mismatch in Csca for polarization 90: PyMieSim value = {normalized_csca[1]}, "
        f"Theoretical value = {theoretical_data[1]}"
    )


if __name__ == "__main__":
    pytest.main(["-W error", "-s", __file__])
