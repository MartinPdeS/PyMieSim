"""
Average an independent population of spherical particles
========================================================

Construct a number-weighted diameter distribution, then evaluate its average
cross sections. Particle positions and multiple scattering are not included.
"""

from PyMieSim import ParticlePopulation, ParticleSizeDistribution, PlaneWave, ureg

distribution = ParticleSizeDistribution(
    diameters=[100, 200, 300] * ureg.nanometer,
    number_weights=[1, 3, 1],
)
source = PlaneWave(
    wavelength=532 * ureg.nanometer,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
population = ParticlePopulation(diameter=distribution, material=1.5 + 0.02j, medium=1.0)
result = population.average("Csca", "Cabs", source=source)
print(result["Csca"].to("nanometer**2").quantity)
print(result.attrs["assumptions"])
