"""
Coupling
========

This example demonstrates the process of computing the coupling efficiency of a scatterer to a detector using PyMieSim.
"""

# sphinx_gallery_thumbnail_path = "_static/code-output.png"

from PyMieSim import (
    Measure,
    ureg,
    PlaneWave,
    PolarizationState,
    Sphere,
    Photodiode,
    IntegratingSphere,
    Simulation,
)


polarization = PolarizationState(angle=30 * ureg.degree)

source = PlaneWave(
    wavelength=1000 * ureg.nanometer,
    polarization=polarization,
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=1500 * ureg.nanometer,
    material=1.45,
    medium=1.0,
)





# First detector
side_detector = Photodiode(
    numerical_aperture=0.3,
    phi_offset=90 * ureg.degree,
    gamma_offset=0 * ureg.degree,
    sampling=1000
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
    detector=side_detector
)

side_coupling = setup.run(Measure.COUPLING)


# Second detector
forward_detector = IntegratingSphere(
    sampling=1000
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
    detector=forward_detector
)

forward_coupling = setup.run(Measure.COUPLING)

print(f"Side coupling: {side_coupling} \n Forward coupling: {forward_coupling}  \n Ratio: {side_coupling.quantity / forward_coupling.quantity * 100} %")
