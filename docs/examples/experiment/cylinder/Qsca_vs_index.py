"""
InfiniteCylinder: Qsca vs Index
===============================

Compare the scattering efficiency of an 800 nm diameter infinite cylinder
at wavelengths of 500, 1000 and 1500 nm. The material is lossless, so
the horizontal axis shows its real refractive index from 1.3 to 1.9.
Hover over a curve to read the efficiency at a sampled index.
"""
import numpy as np
from PyMieSim import (
    Measure,
    ureg,
    InfiniteCylinderSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)


polarization_set = PolarizationSet(
    angles=[30.0] * ureg.degree,
)

source = PlaneWaveSet(
    wavelength=[500, 1000, 1500] * ureg.nanometer,
    polarization=polarization_set,
    amplitude=1 * ureg.volt / ureg.meter,
)

scatterer = InfiniteCylinderSet(
    diameter=[800] * ureg.nanometer,
    material=np.linspace(1.3, 1.9, 1500),
    medium=[1.0],
)

experiment = Experiment(scatterer_set=scatterer, source_set=source)

result = experiment.run(Measure.QSCA, Measure.QEXT)

print("Result dimensions and shape:", result["Qsca"].dims, result["Qsca"].shape)
print("Measure units:", {name: result[name].units for name in result.attrs["measures"]})

# %%
result["Qsca"].plot(x="scatterer:material", y="Qsca")
