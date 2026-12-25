"""A 500 nm sphere of index 1.4 in air at 650 nm has a scattering efficiency of about 1.629."""

from PyMieSim import PlaneWave, PolarizationState, Simulation, Sphere, ureg

source = PlaneWave(
    wavelength=650 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)
sphere = Sphere(diameter=500 * ureg.nanometer, material=1.4, medium=1.0)
simulation = Simulation(scatterer=sphere, source=source)
print(simulation.run("Qsca").quantity)
