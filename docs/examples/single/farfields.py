"""
Far-Fields Computation and Visualization
========================================

This example demonstrates the process of computing and visualizing the far-fields of a scatterer using PyMieSim.
"""

from PyMieSim import (
    ureg,
    PlaneWave,
    PolarizationState,
    Sphere,
    Simulation,
)

polarization = PolarizationState(angle=30 * ureg.degree)

source = PlaneWave(
    wavelength=1000 * ureg.nanometer,
    polarization=polarization,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=1500 * ureg.nanometer,
    material=1.4,
    medium=1.0,
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
)

far_fields = setup.farfields(sampling=100)

# %%
# Real part of the far field.

figure = far_fields.plot("phi_real")

# %%
# Imaginary part of the far field.

figure = far_fields.plot("phi_imag")

# %%
# Far-field intensity.

figure = far_fields.plot("phi_intensity")
