"""
Core-shell scattering with a variable detector aperture
=======================================================

Sweep the detector's cache numerical aperture from 0 to 0.2 for three silver core diameters at a wavelength of 500 nm.
"""

import PyOptik
from PyMieSim import from_pyoptik

# %%
# Importing the package dependencies: numpy, PyMieSim
import numpy
from PyMieSim import (
    Measure,
    ureg,
    PhotodiodeSet,
    CoreShellSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)


polarization_set = PolarizationSet(
    angles=[90.0] * ureg.degree,
)

source = PlaneWaveSet(
    wavelength=[0.5] * ureg.micrometer,
    polarization=polarization_set,
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer = CoreShellSet(
    core_diameter=[1000, 1250, 1500] * ureg.nanometer,
    shell_thickness=[800] * ureg.nanometer,
    core_material=[from_pyoptik(PyOptik.load_material(name="main/Ag/Johnson"))],
    shell_material=[from_pyoptik(PyOptik.load_material(name="specs/SCHOTT-optical/P-BK7"))],
    medium=[from_pyoptik(PyOptik.load_material(name="main/H2O/Daimon-19.0C"), medium=True)],
)

detector = PhotodiodeSet(
    numerical_aperture=[0.3],
    cache_numerical_aperture=numpy.linspace(0.0, 0.2, 200),
    phi_offset=[-180.0] * ureg.degree,
    gamma_offset=[0.0] * ureg.degree,
    sampling=[1000],
    polarization_filter=[1] * ureg.degree,
)

experiment = Experiment(scatterer_set=scatterer, source_set=source, detector_set=detector)

result = experiment.run(Measure.COUPLING)

print("Result dimensions and shape:", result.dims, result.shape)
print("Measure units:", result.units)

# %%
result.plot(x="detector:cache_NA")
