"""
Print sphere properties
=======================

Initialize the scatterer with a source, then call ``print_properties()``.
The printed table uses four decimal places in scientific notation by default.
Efficiencies are dimensionless; geometric lengths and cross sections include
their units in the table. This example produces text rather than a plot.
"""

# sphinx_gallery_thumbnail_path = "_static/code-output.png"

from PyMieSim import (
    ureg,
    Sphere,
    PlaneWave,
    PolarizationState,
)


polarization_state = PolarizationState(angle=0 * ureg.degree)

source = PlaneWave(
    wavelength=1000 * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = Sphere(
    diameter=800 * ureg.nanometer,
    material=1.4,
    medium=1.0,
)

scatterer.init(source=source)

scatterer.print_properties()
