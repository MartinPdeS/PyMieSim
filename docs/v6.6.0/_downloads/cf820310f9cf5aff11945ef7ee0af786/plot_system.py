"""
Plot the system across a medium interface
=========================================

A photodiode in air collects light from a sphere in water. The marginal ray
bends away from the interface normal as it enters air. The dots show where
the refracted sampling rays meet the unit sphere centered on the scatterer.
The finite interface position is schematic.
"""

from PyMieSim import GaussianPlaneWave, Photodiode, PolarizationState, Simulation, Sphere, ureg

source = GaussianPlaneWave(
    wavelength=633 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    optical_power=1 * ureg.milliwatt,
    numerical_aperture=0.2,
)
scatterer = Sphere(diameter=200 * ureg.nanometer, material=1.59, medium=1.333)
detector = Photodiode(
    numerical_aperture=0.60,
    sampling=175,
    phi_offset=0 * ureg.degree,
    gamma_offset=0 * ureg.degree,
    medium=1.000,
)
simulation = Simulation(scatterer=scatterer, source=source, detector=detector)

# %%
figure = simulation.plot_system()
