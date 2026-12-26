"""
Sphere: Qsca vs wavelength
==========================

"""

import PyOptik
from PyMieSim import from_pyoptik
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
    angles=[0.0] * ureg.degree,
)

source = PlaneWaveSet(
    wavelength=np.linspace(400, 1000, 50) * ureg.nanometer,
    polarization=polarization_set,
    amplitude=1 * ureg.volt / ureg.meter,
)

bk7 = from_pyoptik(PyOptik.load_material(name="specs/SCHOTT-optical/P-BK7"))

scatterer = SphereSet(
    diameter=[200] * ureg.nanometer,
    material=[bk7],
    medium=[1],
)

experiment = Experiment(scatterer_set=scatterer, source_set=source)

result = experiment.run(Measure.QSCA, Measure.QPR)

print("Result dimensions and shape:", result["Qsca"].dims, result["Qsca"].shape)
print("Measure units:", {name: result[name].units for name in result.attrs["measures"]})

# %%
result["Qsca"].plot(x="source:wavelength", y="Qsca")
