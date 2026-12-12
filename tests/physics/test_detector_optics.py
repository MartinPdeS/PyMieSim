"""Finite-aperture polarization power and optical sweep regressions."""

import numpy as np
import pytest
from PyMieSim import (
    Experiment, HalfWavePlate, LeftCircular, LinearPolarizer, Photodiode,
    PhotodiodeSet, PlaneWave, PlaneWaveSet, PolarizationState, QuarterWavePlate,
    Simulation, Sphere, SphereSet, ureg,
)


degree = ureg.degree
geometry = dict(numerical_aperture=0.4, gamma_offset=31 * degree, phi_offset=13 * degree)
particle = dict(diameter=400 * ureg.nm, material=1.6, medium=1.)
illumination = dict(wavelength=600 * ureg.nm, amplitude=1 * ureg.volt / ureg.meter)


def power(*, optics=None, polarization_filter=None, circular=False):
    """Return power in watts for oblique linear or forward circular illumination."""
    polarization = LeftCircular() if circular else PolarizationState(angle=23 * degree)
    settings = dict(numerical_aperture=0.01, gamma_offset=0 * degree, phi_offset=0 * degree) if circular else geometry
    detector = Photodiode(**settings, optics=optics, polarization_filter=polarization_filter)
    simulation = Simulation(source=PlaneWave(**illumination, polarization=polarization),
                            scatterer=Sphere(**particle), detector=detector)
    return simulation.run("coupling").to("watt").magnitude


def test_polarization_optics():
    """Check lossless retarders, half-wave rotation, order and legacy equivalence."""
    first = LinearPolarizer(angle=17 * degree)
    crossed = LinearPolarizer(angle=107 * degree)
    plate = HalfWavePlate(angle=62 * degree)
    reference = power(polarization_filter=17 * degree)
    assert reference > 0
    np.testing.assert_allclose(power(optics=[first]), reference, rtol=2e-13)
    np.testing.assert_allclose(power(optics=[first, plate, crossed]), reference, rtol=2e-13)
    assert power(optics=[first, crossed, plate]) < reference * 1e-25
    np.testing.assert_allclose(power(optics=[plate, QuarterWavePlate(angle=0.8 * ureg.rad)]), power(optics=[]), rtol=2e-13)


def test_quarter_wave_phase():
    """With +i slow-axis transmission, (1,i) becomes (1,-1) at zero fast-axis angle."""
    plate = QuarterWavePlate(angle=0 * degree)
    total = power(circular=True)
    assert total > 0
    for angle, expected in [(45, 0), (-45, 1)]:
        transmitted = power(circular=True, optics=[plate, LinearPolarizer(angle=angle * degree)])
        assert abs(transmitted / total - expected) < 1e-6


def test_cartesian_polarizers():
    """Validate all 32,761 angle pairs against Malus's law at two apertures."""
    angles = np.arange(181) * degree
    element = LinearPolarizer(angle=angles)
    detectors = PhotodiodeSet(**{**geometry, "numerical_aperture": [0.2, 0.4]}, optics=[element, element])
    experiment = Experiment(source_set=PlaneWaveSet(**illumination, polarization=23 * degree),
                            scatterer_set=SphereSet(**particle), detector_set=detectors)
    result = experiment.run("coupling").to("watt")
    assert result.dims == ("detector:NA", "detector:linear_polarizer_0:angle", "detector:linear_polarizer_1:angle")
    assert result.shape == (2, 181, 181)
    assert element.name is None
    radians = angles.to("radian").magnitude
    np.testing.assert_allclose(result.coords[result.dims[-1]], radians)
    first = np.diagonal(result.magnitude, axis1=1, axis2=2)
    assert np.all(first > 0)
    np.testing.assert_allclose(first[1, 17], power(polarization_filter=17 * degree), rtol=2e-12)
    expected = first[:, :, None] * np.cos(radians[:, None] - radians[None, :]) ** 2
    np.testing.assert_allclose(result.magnitude, expected, rtol=2e-12, atol=first.max() * 1e-15)


def test_paired_optics():
    """Pair unequal angles by row, broadcast a scalar and keep explicit names."""
    angles = [10, 25, 65] * degree
    optics = [LinearPolarizer(angle=angles, name="first"), HalfWavePlate(angle=0 * degree),
              LinearPolarizer(angle=angles + 15 * degree)]
    detectors = PhotodiodeSet.build_sequential(**geometry, target_size=3, optics=optics)
    assert list(detectors.get_mapping())[-3:] == [
        "detector:first:angle", "detector:half_wave_plate_0:angle", "detector:linear_polarizer_1:angle",
    ]
    experiment = Experiment(source_set=PlaneWaveSet.build_sequential(**illumination, polarization=23 * degree, target_size=3),
                            scatterer_set=SphereSet.build_sequential(**particle, target_size=3), detector_set=detectors)
    expected = [power(polarization_filter=angle) * np.cos((2 * angle + 15 * degree).to("rad").magnitude) ** 2 for angle in angles]
    np.testing.assert_allclose(experiment.get_sequential("coupling"), expected, rtol=2e-12)


def test_invalid_optics():
    """Reject ambiguous names, mixed filters and incompatible angle axes."""
    element = LinearPolarizer(angle=0 * degree)
    named = QuarterWavePlate(name="linear_polarizer_0", angle=0 * degree)
    for detector in (Photodiode, PhotodiodeSet):
        with pytest.raises(ValueError, match="Duplicate"):
            detector(**geometry, optics=[element, named])
        with pytest.raises(ValueError, match="polarization_filter"):
            detector(**geometry, polarization_filter=12 * degree, optics=[element])
        for angle in (15, 15 * ureg.dimensionless, 15 * ureg.meter):
            with pytest.raises(ValueError, match="angle"):
                detector(**geometry, optics=[LinearPolarizer(angle=angle)])
        for values in ([], [np.nan], [[1, 2]]):
            with pytest.raises(ValueError, match="finite"):
                detector(**geometry, optics=[LinearPolarizer(angle=values * degree)])
    pair = LinearPolarizer(angle=[0, 90] * degree)
    with pytest.raises(ValueError, match="angles"):
        Photodiode(**geometry, optics=[pair])
    with pytest.raises(ValueError, match="angles"):
        PhotodiodeSet.build_sequential(**geometry, target_size=3, optics=[pair])
