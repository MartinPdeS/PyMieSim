"""
Integrating sphere
==================

A 1550 nm plane wave illuminates a sphere. The three grids show the
incident wavefronts. Rotate the scene to see how an integrating sphere
is positioned relative to the particle.
"""
from PyMieSim import (
    ureg,
    Sphere,
    PlaneWave,
    PolarizationState,
    IntegratingSphere,
    Simulation,
)

polarization_state = PolarizationState(
    angle=0 * ureg.degree,
)

source = PlaneWave(
    wavelength=1550 * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=1800 * ureg.nanometer,
    medium=1.0,
    material=1.5,
)

detector = IntegratingSphere(
    sampling=200,
)

setup = Simulation(scatterer=scatterer, source=source, detector=detector)

# %%
_figure = setup.plot_system()
