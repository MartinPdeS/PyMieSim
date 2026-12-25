"""
Hermite-Gauss 01 Mode Detector
==============================

A 1550 nm plane wave illuminates an infinite cylinder. The three grids show the
incident wavefronts. Rotate the scene to see how the HG01 mode detector
is positioned relative to the particle.
"""
from PyMieSim import (
    ureg,
    InfiniteCylinder,
    PlaneWave,
    PolarizationState,
    CoherentMode,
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

scatterer = InfiniteCylinder(
    diameter=1800 * ureg.nanometer,
    medium=1.0,
    material=1.5,
)

detector = CoherentMode(
    mode_number="HG01",
    numerical_aperture=0.2,
    gamma_offset=0 * ureg.degree,
    phi_offset=30 * ureg.degree,
    rotation=0 * ureg.degree,
    polarization_filter=0 * ureg.degree,
    medium=1.0,
)

detector.initialize_mesh(scatterer)

setup = Simulation(scatterer=scatterer, source=source, detector=detector)

# %%
_figure = setup.plot_system()
