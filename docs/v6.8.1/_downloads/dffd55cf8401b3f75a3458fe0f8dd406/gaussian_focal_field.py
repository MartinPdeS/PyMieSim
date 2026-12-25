"""
Gaussian focal fields compared with Eismann & Banzer’s measurements
===================================================================

Open circles below are the center row of the experimental x-polarized
focal-field maps in `Supplemental Fig. S2(a) <https://doi.org/10.1021/acsphotonics.4c01831.s002>`_.
Each map was digitized against its own color bar, on a 30 nm grid, then both
were divided by the on-axis x-component intensity. The experiment used 633 nm
illumination focused in air with a 0.90 NA objective. The 2 nm simulation
probe samples the local field through dipole scattering into +y, where the
two far-field polarizations resolve the x and z components.

The effective waist of 247.07 nm minimizes unweighted squared residuals in
the transverse profile over ±600 nm. The longitudinal profile is predicted
with the same waist and normalization. PyMieSim predicts symmetric peaks
around 0.11, while the measured peaks are approximately 0.21 and 0.17.
The finite pupil and experimental aberrations differ from the ideal beam.
This comparison tests the incident field only. The experiment did not measure
the angular scattering pattern of the displaced 100 nm sphere.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim.directories import validation_data_path
from PyMieSim.validation_data.gaussian_beams._models import probe_field_linecut

reference_dir = validation_data_path / "gaussian_beams"
offsets, measured_x, measured_z = np.loadtxt(reference_dir / "eismann_banzer_s2a.csv", delimiter=",", skiprows=1).T
window = np.abs(offsets) <= 600
offsets = offsets[window]
predicted_x, predicted_z = probe_field_linecut(offsets_nm=offsets, waist_nm=247.07)

# %%
figure = make_subplots(rows=1, cols=2, subplot_titles=("Transverse field", "Longitudinal field"))
for column, (measured, predicted) in enumerate([(measured_x, predicted_x), (measured_z, predicted_z)], start=1):
    figure.add_scatter(x=offsets, y=predicted, mode="lines", line_color="teal", name="PyMieSim",
                       legendgroup="model", showlegend=column == 1, row=1, col=column)
    figure.add_scatter(x=offsets, y=measured[window], mode="markers", marker_symbol="circle-open",
                       marker_color="sienna", name="Experiment", legendgroup="data",
                       showlegend=column == 1, row=1, col=column)
figure.update_xaxes(title_text="Lateral offset (nm)")
figure.update_yaxes(title_text="Squared field / |Ex(0)|²", row=1, col=1)
figure.update_layout(template="plotly_white", legend=dict(orientation="h", y=-0.25))
figure.show()
