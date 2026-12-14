"""
Stokes Parameters Computation
=============================

This example demonstrates the computation and visualization of the Stokes parameters using PyMieSim.
"""

from PyMieSim import (
    ureg,
    Sphere,
    PlaneWave,
    PolarizationState,
    Simulation,
)


polarization_state = PolarizationState(angle=0 * ureg.degree)

source = PlaneWave(
    wavelength=750 * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=600 * ureg.nanometer,
    medium=1.0,
    material=1.4,
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
)

stokes = setup.stokes(sampling=100)

# %%
figure = stokes.plot()
