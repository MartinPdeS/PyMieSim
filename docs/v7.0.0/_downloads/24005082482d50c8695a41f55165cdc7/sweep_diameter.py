"""
Sweep a sphere diameter with one simulation
===========================================

Use the same simulation API for a scalar sphere or a Cartesian parameter sweep.
A ``Sweep`` explicitly marks an axis, while ordinary vectors retain their
physical meaning. This example calculates the scattering and absorption
cross sections of a homogeneous absorbing sphere.
"""

from PyMieSim import PlaneWave, Simulation, Sphere, Sweep, ureg

source = PlaneWave(
    wavelength=532 * ureg.nanometer,
    polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
diameters = [100, 150, 200, 250, 300, 350, 400] * ureg.nanometer
diameter_sweep = Sweep(diameters)
particle = Sphere(diameter=diameter_sweep, material=1.5 + 0.02j, medium=1.0)
simulation = Simulation(source=source, scatterer=particle)

result = simulation.run('Csca', 'Cabs')
scattering = result['Csca']
absorption = result['Cabs']
print(scattering.to('nm**2').quantity)
print(absorption.to('nm**2').quantity)

# %%
figure = scattering.plot(x='diameter', show=False)
absorption.plot(x='diameter', ax=figure, show=False)
figure.show()
