"""
Near-Field Computation and Visualization
=========================================
"""

from PyMieSim import (
    ureg,
    PolarizationState,
    CoreShell,
    PlaneWave,
    Simulation,
)


source = PlaneWave(
    wavelength=100 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = CoreShell(
    core_diameter=200 * ureg.nanometer,
    shell_thickness=100 * ureg.nanometer,
    core_material=1.3 + 2j,
    shell_material=1.5,
    medium=1.0,
)

setup = Simulation(
    scatterer=scatterer,
    source=source,
)

near_field = setup.nearfields()

# %%
_figure = near_field.plot(
    "Ez:real",
    "Ex:real",
    type="total",
    plane_origin=(0.0, 0.0, 0.0),
    plane_normal=(0.0, 1.0, 0.0),
    sampling=100,
    extent_scale=2,
    tight_layout=True,
)
