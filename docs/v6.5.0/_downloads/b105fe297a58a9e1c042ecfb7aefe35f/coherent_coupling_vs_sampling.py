"""
Sphere: coherent coupling vs sampling
=====================================

"""

import PyOptik
from PyMieSim import from_pyoptik
import numpy
from PyMieSim import (
    Measure,
    ureg,
    CoherentModeSet,
    SphereSet,
    GaussianPlaneWaveSet,
    PolarizationSet,
    Experiment,
)


polarization_set = PolarizationSet(
    angles=[90.0] * ureg.degree,
)

source = GaussianPlaneWaveSet(
    wavelength=[400] * ureg.nanometer,
    polarization=polarization_set,
    optical_power=[1e-3] * ureg.watt,
    numerical_aperture=[0.2],
)
scatterer = SphereSet(
    diameter=[1000] * ureg.nanometer,
    material=[from_pyoptik(PyOptik.load_material(name="specs/SCHOTT-optical/P-BK7"))],
    medium=[1],
)

detector = CoherentModeSet(
    mode_number=["LP01"],
    rotation=[0] * ureg.degree,
    numerical_aperture=[0.1],
    phi_offset=numpy.linspace(-80, 80, 200) * ureg.degree,
    gamma_offset=[0] * ureg.degree,
    sampling=[10, 20, 40, 80, 160],
    polarization_filter=[0] * ureg.degree,
)

experiment = Experiment(scatterer_set=scatterer, source_set=source, detector_set=detector)

result = experiment.run(Measure.COUPLING)

print("Result dimensions and shape:", result.dims, result.shape)
print("Measure units:", result.units)

# %%
result.plot(x="detector:phi_offset")
