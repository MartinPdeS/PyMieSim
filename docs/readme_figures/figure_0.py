"""Plot scattering resonances for two sphere diameters."""

import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, PolarizationSet, SphereSet, ureg

source = PlaneWaveSet(
    wavelength=np.linspace(400, 1000, 500) * ureg.nanometer,
    polarization=PolarizationSet(angles=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)
scatterer = SphereSet(diameter=[200, 300] * ureg.nanometer, material=[4], medium=[1])
experiment = Experiment(scatterer_set=scatterer, source_set=source)
experiment.run("Qsca").plot(x="source:wavelength")
