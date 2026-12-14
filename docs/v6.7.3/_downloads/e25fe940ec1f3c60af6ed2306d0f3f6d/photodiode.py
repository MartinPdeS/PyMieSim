"""
Photodiode Detector
===================

A 1550 nm plane wave illuminates a sphere. The three grids show the
incident wavefronts. Rotate the scene to see how a photodiode
is positioned relative to the particle.
"""

from PyMieSim import (
    ureg,
    Sphere,
    PlaneWave,
    PolarizationState,
    Photodiode,
    Simulation,
)

polarization_state = PolarizationState(
    angle=0 * ureg.degree,
)

source = PlaneWave(
    wavelength=1550 * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=1800 * ureg.nanometer,
    medium=1.0,
    material=1.5,
)

detector = Photodiode(
    numerical_aperture=0.2,
    gamma_offset=0 * ureg.degree,
    phi_offset=30 * ureg.degree,
    polarization_filter=0 * ureg.degree,
    medium=3,
)

setup = Simulation(scatterer=scatterer, source=source, detector=detector)

# %%
_figure = setup.plot_system()

