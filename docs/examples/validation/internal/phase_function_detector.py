"""
Goniometric Coupling vs S1 S2 Comparison
========================================

"""
import numpy as np
import plotly.graph_objects as go
from PyMieSim import (
    Measure,
    Experiment,
    PlaneWave,
    PlaneWaveSet,
    PhotodiodeSet,
    PolarizationSet,
    PolarizationState,
    Simulation,
    Sphere,
    SphereSet,
    ureg,
)

# Setup parameters
scatterer_diameter = 0.3 * ureg.micrometer  # Diameter of the scatterer in meters
scatterer_index = 1.4  # Refractive index of the scatterer
source_wavelength = 1.2 * ureg.micrometer  # Wavelength of the source in meters

source = PlaneWaveSet(
    wavelength=[1.2] * ureg.micrometer,
    polarization=PolarizationSet(angles=[0, 90] * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer = SphereSet(
    diameter=scatterer_diameter,
    material=scatterer_index,
    medium=[1.0],
)

detector = PhotodiodeSet(
    numerical_aperture=[0.1],
    phi_offset=np.linspace(-180, 180, 100) * ureg.degree,
    gamma_offset=[0.0] * ureg.degree,
    sampling=[1000]
)

# Configure experiment
experiment = Experiment(scatterer_set=scatterer, source_set=source, detector_set=detector)

# Gather data
data_experiment = experiment.run(Measure.COUPLING).as_numpy()

data_experiment /= data_experiment.max()  # Normalize data

# Single scatterer simulation for S1 and S2
single_source = PlaneWave(
    wavelength=source_wavelength,
    polarization=PolarizationState(angle=90 * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)

single_scatterer = Sphere(
    diameter=scatterer_diameter,
    material=scatterer_index,
    medium=1.0,
)

single_setup = Simulation(
    scatterer=single_scatterer,
    source=single_source
)

s1s2 = single_setup.s1s2(sampling=800)
phi, s1, s2 = s1s2.phi, np.abs(s1s2.S1) ** 2, np.abs(s1s2.S2) ** 2
s1 /= s1.max()  # Normalize S1 data
s2 /= s2.max()  # Normalize S2 data


# %%
figure = go.Figure()
for angle, values in zip((0, 90), data_experiment):
    figure.add_scatterpolar(
        theta=detector.phi_offset.to("degree").magnitude, r=values, mode="lines", name=f"Detector {angle}°",
    )
for name, values in (("S1", s1), ("S2", s2)):
    figure.add_scatterpolar(
        theta=phi.to("degree").magnitude, r=values.magnitude, mode="lines", line_dash="dash", name=f"Computed |{name}|²",
    )
figure.update_layout(template="plotly_white", polar_radialaxis_range=[0, 1], legend=dict(orientation="h", y=-0.25))
figure.show()
