"""
Scan a core-shell sphere through a focused beam
===============================================

Move a coated particle through the waist of an unclipped Gaussian beam and
calculate power collected by an off-axis photodiode. The positions are ordered
particle centers relative to the waist; shell thickness is radial.
"""

from PyMieSim import CoreShellSet, Experiment, GaussianSet, Measure, PhotodiodeSet, PositionSet, ureg

positions = PositionSet.line(
    start=[-300, 0, 0] * ureg.nanometer,
    stop=[300, 0, 0] * ureg.nanometer,
    samples=13,
)
source = GaussianSet(
    wavelength=532 * ureg.nanometer,
    waist=500 * ureg.nanometer,
    optical_power=5 * ureg.milliwatt,
    polarization=0 * ureg.degree,
)
particles = CoreShellSet(
    core_diameter=300 * ureg.nanometer,
    shell_thickness=50 * ureg.nanometer,
    core_material=1.5,
    shell_material=1.4,
    medium=1.33,
    position=positions,
)
detector = PhotodiodeSet(
    numerical_aperture=0.25,
    phi_offset=60 * ureg.degree,
    gamma_offset=0 * ureg.degree,
    medium=1.33,
    sampling=256,
)
experiment = Experiment(source_set=source, scatterer_set=particles, detector_set=detector)
result = experiment.run(Measure.COUPLING)
print(result.to("nanowatt"))

# %%
# Increasing detector sampling checks collection-angle convergence. The field
# refers to the fixed waist-centered frame, including translation phase.
figure = result.plot(x="scatterer:x")
