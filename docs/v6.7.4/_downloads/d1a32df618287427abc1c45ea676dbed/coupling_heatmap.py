"""
Coupling heatmap of a sphere
=================================

Sweep sphere diameter and refractive index in water. The color scale shows
the power collected by the photodiode at a vacuum wavelength of 400 nm.
"""

import PyOptik
from PyMieSim import from_pyoptik
import numpy
from PyMieSim import (
    Measure,
    ureg,
    PhotodiodeSet,
    SphereSet,
    PlaneWaveSet,
    PolarizationSet,
    Experiment,
)
import plotly.graph_objects as go


polarization_state = PolarizationSet(
    angles=[90] * ureg.degree,
)

source = PlaneWaveSet(
    wavelength=[400] * ureg.nanometer,
    polarization=polarization_state,
    amplitude=1e5 * ureg.volt / ureg.meter,
)

material_values = numpy.linspace(1.3, 2.1, 100)

scatterer = SphereSet(
    diameter=numpy.linspace(1, 2000, 100) * ureg.nanometer,
    material=material_values,
    medium=[from_pyoptik(PyOptik.load_material(name="main/H2O/Daimon-19.0C"), medium=True)],
)

detector = PhotodiodeSet(
    polarization_filter=[0] * ureg.degree,
    numerical_aperture=[0.3],
    phi_offset=[0] * ureg.degree,
    gamma_offset=[0] * ureg.degree,
    sampling=[400]
)

experiment = Experiment(scatterer_set=scatterer, source_set=source, detector_set=detector)

values = experiment.run(Measure.COUPLING).as_numpy()


# %%
figure = go.Figure()
figure.add_heatmap(
    x=material_values, y=scatterer.diameter.to("micrometer").magnitude, z=values,
    colorscale="Viridis", colorbar_title="Power (W)",
)
figure.update_layout(template="plotly_white", xaxis_title="Refractive index", yaxis_title="Diameter (µm)")
figure.show()
