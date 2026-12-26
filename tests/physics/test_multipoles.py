"""Validate spherical multipole efficiencies and coherent angular amplitudes."""

import numpy as np
import pytest
from PyMieSim import CoreShell, Gaussian, PlaneWave, Simulation, Sphere, ThreeLayerSphere, ureg


@pytest.mark.parametrize("particle", [
    Sphere(diameter=400 * ureg.nm, material=1.6 + 0.04j, medium=1.33),
    CoreShell(core_diameter=240 * ureg.nm, shell_thickness=70 * ureg.nm, core_material=1.7 + 0.02j, shell_material=1.5, medium=1.33),
    ThreeLayerSphere(core_diameter=200 * ureg.nm, inner_shell_thickness=25 * ureg.nm, outer_shell_thickness=45 * ureg.nm, core_material=2.4, inner_shell_material=1.45, outer_shell_material=2.05, medium=1.33),
])
def test_modes_recover_scattering_extinction_and_amplitudes(particle):
    """Recover integrated efficiencies and complex amplitudes for each geometry."""
    simulation = Simulation(scatterer=particle, source=PlaneWave(wavelength=600 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m))
    modes = simulation.multipoles()
    for quantity in ("scattering", "extinction", "absorption"):
        measure = {"scattering": "Qsca", "extinction": "Qext", "absorption": "Qabs"}[quantity]
        total = getattr(modes, "electric_" + quantity).sum() + getattr(modes, "magnetic_" + quantity).sum()
        np.testing.assert_allclose(total, simulation.run(measure).magnitude, atol=1e-13, rtol=1e-12)
    angles = np.array([0, 25, 70, 90, 130, 180]) * ureg.degree
    s1, s2 = modes.angular_amplitudes(angles=angles)
    reference_s1, reference_s2 = simulation.s1s2(angles=angles).amplitudes
    np.testing.assert_allclose(s1.sum(axis=0), reference_s1.magnitude, atol=1e-12)
    np.testing.assert_allclose(s2.sum(axis=0), reference_s2.magnitude, atol=1e-12)
    assert np.max(np.abs(np.sum(abs(s1)**2, axis=0) - abs(s1.sum(axis=0))**2)) > 1e-4


def test_rejects_focused_illumination_and_invalid_angles():
    """Do not present plane-wave efficiencies as focused-beam observables."""
    particle = Sphere(diameter=400 * ureg.nm, material=1.5, medium=1.0)
    focused = Gaussian(wavelength=600 * ureg.nm, waist=1 * ureg.um, polarization=0 * ureg.degree, optical_power=1 * ureg.mW)
    with pytest.raises(ValueError, match="plane wave"):
        Simulation(scatterer=particle, source=focused).multipoles()
    source = PlaneWave(wavelength=600 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    modes = Simulation(scatterer=particle, source=source).multipoles()
    for angles in ([-1] * ureg.degree, [181] * ureg.degree, [np.nan] * ureg.radian):
        with pytest.raises(ValueError):
            modes.angular_amplitudes(angles=angles)


@pytest.mark.parametrize("samples", [24, 48, 96])
def test_angular_quadrature_recovers_scattering(samples):
    """Integrate complex angular amplitudes over all solid angles at three resolutions."""
    particle = Sphere(diameter=400 * ureg.nm, material=1.6 + 0.04j, medium=1.33)
    source = PlaneWave(wavelength=600 * ureg.nm, polarization=0 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    modes = Simulation(scatterer=particle, source=source).multipoles()
    mu, weights = np.polynomial.legendre.leggauss(samples)
    first, second = modes.angular_amplitudes(angles=np.arccos(mu) * ureg.radian)
    angular_scattering = weights @ (abs(first.sum(axis=0))**2 + abs(second.sum(axis=0))**2) / modes.size_parameter**2
    np.testing.assert_allclose(angular_scattering, modes.electric_scattering.sum() + modes.magnetic_scattering.sum(), rtol=2e-12)
