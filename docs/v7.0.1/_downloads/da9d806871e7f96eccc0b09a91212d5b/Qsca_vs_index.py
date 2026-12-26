"""
Sphere: Qsca vs index
=====================

Compare the scattering efficiency of an 800 nm diameter sphere
at wavelengths of 500, 1000 and 1500 nm. The material is lossless, so
the horizontal axis shows its real refractive index from 1.3 to 1.9.
Hover over a curve to read the efficiency at a sampled index.
"""
import numpy as np
from PyMieSim import (
    Measure,
    ureg,
    SphereSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)


polarization_set = PolarizationSet(
    angles=[30.0] * ureg.degree,
)

source = PlaneWaveSet(
    wavelength=[500.0, 1000.0, 1500.0] * ureg.nanometer,
    polarization=polarization_set,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = SphereSet(
    diameter=[800.0] * ureg.nanometer,
    material=np.linspace(1.3, 1.9, 100),
    medium=[1.0],
)

experiment = Experiment(scatterer_set=scatterer, source_set=source)

result = experiment.run(Measure.QSCA)

print("Result dimensions and shape:", result.dims, result.shape)
print("Measure units:", result.units)

# %%
result.plot(x="scatterer:material")
