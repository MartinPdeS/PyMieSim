"""
Can a bead calibration predict vesicle detectability?
=====================================================

Compare ideal side-scattered power at 488 nm for a bead and two vesicle
models of the same outer diameter. Use a peak field of 201 kV/m in the
host medium and a 4 nm membrane of index 1.46.
The lumen indices bracket the illustrative range in
`Diameters and Fluorescence Calibration for Extracellular Vesicle Analyses
<https://pmc.ncbi.nlm.nih.gov/articles/PMC7660682/>`__. This is a sensitivity
study. Predicting a detection limit also requires background, transmission,
integration time and noise measurements.
"""

import plotly.graph_objects as go
import numpy as np
from PyMieSim import CoreShellSet, Experiment, PlaneWaveSet, PhotodiodeSet, PolarizationSet, SphereSet, ureg

diameter = np.arange(60, 251, 5)
source = PlaneWaveSet(
    wavelength=[488] * ureg.nm,
    polarization=PolarizationSet(angles=90 * ureg.degree),
    amplitude=2.01e5 * ureg.volt / ureg.meter,
)
detector = PhotodiodeSet(
    numerical_aperture=[0.25], phi_offset=90 * ureg.degree, gamma_offset=0 * ureg.degree, sampling=[1024], medium=[1.34]
)
models = {"Bead, n = 1.59": SphereSet(diameter=diameter * ureg.nm, material=[1.59], medium=[1.34])}
for lumen in (1.34, 1.40):
    models[f"Vesicle, lumen n = {lumen:.2f}"] = CoreShellSet(
        core_diameter=(diameter - 8) * ureg.nm,
        shell_thickness=[4] * ureg.nm,
        core_material=[lumen],
        shell_material=[1.46],
        medium=[1.34],
    )

# %%
figure = go.Figure()
for label, particle in models.items():
    experiment = Experiment(source_set=source, scatterer_set=particle, detector_set=detector)
    power = experiment.run("coupling").quantity.m_as("pW")
    print(label, "at 100 nm (pW)", power[diameter == 100].item())
    figure.add_scatter(x=diameter, y=power, mode="lines", name=label)
figure.update_yaxes(type="log")
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), xaxis_title="Outer diameter (nm)", yaxis_title="Side-scattered power (pW)")
figure.show()

# %%
# Read across at fixed power. Changing the refractive index changes the
# diameter assigned to a signal. A bead diameter alone cannot calibrate
# the physical size of a vesicle.
#
# At 100 nm the bead gives about 127 pW. The two vesicle models give
# about 1.1 and 10.3 pW. The lower-index curve even turns over, so a
# single power can correspond to two diameters.
