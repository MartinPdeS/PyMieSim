"""
Diagnose a sphere fit across several wavelengths
================================================

A single scattering measurement can leave diameter and refractive index
ambiguous. A spectrum supplies more structure, while residuals show whether
the fitted isolated-sphere model explains every channel consistently.

The synthetic observation below uses reproducible Gaussian noise and contains
one deliberately biased wavelength.
That channel is assigned a larger uncertainty, so it contributes less to the
weighted objective. ``ParameterFitResult.residuals`` uses
``(prediction - observation) / uncertainty``; a point above the model therefore
has a negative standardized residual.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim import Measure, FitParameter, MeasuredData, PlaneWave, PolarizationState, Simulation, Sphere, fit_parameters, ureg

wavelengths = np.linspace(450, 750, 9) * ureg.nanometer


def scattering_spectrum(diameter, refractive_index):
    """Return isolated-sphere scattering efficiencies at all wavelengths."""
    spectrum = np.empty(wavelengths.size)
    for index, wavelength in enumerate(wavelengths):
        source = PlaneWave(
            wavelength=wavelength,
            polarization=PolarizationState(angle=0 * ureg.degree),
            amplitude=1 * ureg.volt / ureg.meter,
        )
        simulation = Simulation(
            scatterer=Sphere(
                diameter=diameter,
                material=refractive_index,
                medium=1.0,
            ),
            source=source,
        )
        spectrum[index] = simulation.run(Measure.QSCA).magnitude
    return spectrum


observed = scattering_spectrum(
    diameter=310 * ureg.nanometer,
    refractive_index=1.58,
)
uncertainty = np.full_like(observed, 0.015)
uncertainty[5] = 0.08
rng = np.random.default_rng(seed=42)
observed = observed + rng.normal(loc=0.0, scale=uncertainty)
observed[5] += 0.08


def model(parameters):
    return scattering_spectrum(
        diameter=parameters["diameter"],
        refractive_index=parameters["refractive_index"],
    )


result = fit_parameters(
    model=model,
    observation=MeasuredData(values=observed, uncertainty=uncertainty),
    parameters=[
        FitParameter(
            name="diameter",
            initial=240 * ureg.nanometer,
            bounds=(150 * ureg.nanometer, 450 * ureg.nanometer),
        ),
        FitParameter(name="refractive_index", initial=1.45, bounds=(1.2, 2.0)),
    ],
)

print(result.summary())
print(result.parameters)
print("Standardized residual shape:", result.residuals.shape)  # (9,)

wavelength_values = wavelengths.to("nanometer").magnitude

# %%
figure = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[2, 1])
figure.add_scatter(
    x=wavelength_values, y=observed, error_y=dict(array=uncertainty), mode="markers",
    name="Synthetic observation", row=1, col=1,
)
figure.add_scatter(x=wavelength_values, y=result.prediction, mode="lines", name="Fitted isolated-sphere model", row=1, col=1)
figure.add_hline(y=0, line_color="black", line_width=1, row=2, col=1)
figure.add_scatter(x=wavelength_values, y=result.residuals, mode="lines+markers", name="Residual", showlegend=False, row=2, col=1)
figure.update_yaxes(title_text="Qsca", row=1, col=1)
figure.update_yaxes(title_text="Standardized residual", row=2, col=1)
figure.update_xaxes(title_text="Vacuum wavelength [nm]", row=2, col=1)
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25), height=550)
figure.show()
