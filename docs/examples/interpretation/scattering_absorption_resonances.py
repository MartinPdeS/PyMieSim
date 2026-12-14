"""
Separate scattering and absorption resonances
=============================================

A peak in extinction does not by itself say where the removed incident power
goes. This wavelength scan separates ``Qext`` into ``Qsca`` and ``Qabs`` for a
lossy sphere. The lower panel shows the single-scattering albedo
``Qsca / Qext``: values near one indicate that extinction is dominated by
scattering, while lower values indicate a larger absorbed fraction.

The calculation concerns one isolated sphere. Peak locations depend on the
particle size, complex refractive index, surrounding medium, and any material
dispersion included in the model.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Measure, PlaneWave, PolarizationState, Simulation, Sphere, ureg

wavelengths = np.linspace(350, 1000, 260)
qsca = np.empty_like(wavelengths)
qabs = np.empty_like(wavelengths)
qext = np.empty_like(wavelengths)

for index, wavelength in enumerate(wavelengths):
    source = PlaneWave(
        wavelength=wavelength * ureg.nanometer,
        polarization=PolarizationState(angle=0 * ureg.degree),
        amplitude=1 * ureg.volt / ureg.meter,
    )
    simulation = Simulation(
        scatterer=Sphere(
            diameter=420 * ureg.nanometer,
            material=1.65 + 0.08j,
            medium=1.33,
        ),
        source=source,
    )
    measures = simulation.run(Measure.QSCA, Measure.QABS, Measure.QEXT)
    qsca[index] = measures["Qsca"].magnitude
    qabs[index] = measures["Qabs"].magnitude
    qext[index] = measures["Qext"].magnitude

single_scattering_albedo = qsca / qext

# %%
figure = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[2, 1], subplot_titles=("Scattering and absorption", "Single-scattering albedo"))
for name, values in (("Qext", qext), ("Qsca", qsca), ("Qabs", qabs)):
    figure.add_scatter(x=wavelengths, y=values, mode="lines", name=name, row=1, col=1)
figure.add_scatter(x=wavelengths, y=single_scattering_albedo, mode="lines", name="Albedo", showlegend=False, row=2, col=1)
figure.update_yaxes(title_text="Efficiency", row=1, col=1)
figure.update_yaxes(title_text="Qsca / Qext", range=[0, 1.05], row=2, col=1)
figure.update_xaxes(title_text="Vacuum wavelength [nm]", row=2, col=1)
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), height=580)
figure.show()
