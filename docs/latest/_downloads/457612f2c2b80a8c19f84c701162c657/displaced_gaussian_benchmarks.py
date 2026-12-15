"""
Displaced Gaussian scattering compared with Lock & Laven
========================================================

Figures 2 and 4 of the
`Lock & Laven paper <https://www.philiplaven.com/Publications/JQSRT_221%282018%29260-272b.pdf>`_
give generalized Lorenz–Mie calculations for a 514.5 nm beam with a 20 µm waist,
displaced 40 µm from a sphere of radius 43.3 µm and relative index 1.33.
In their yz observation plane, V is the x analyzer and H lies in the plane.
VV preserves the incident polarization and VH selects its orthogonal component.
Both axes use the paper's angular and intensity conventions. No scale is fitted.

The reference points are digitized medians on a 3° grid. A point is retained
when the colored trace spans at most 0.12 decades across three adjacent image
columns. This excludes unresolved fringes. The Fig. 2 VH channel vanishes by
reflection symmetry. Displacing the beam perpendicular to the plane in Fig. 4
produces a weak cross-polarized signal. Across the retained angles the median
relative differences are about 3% for VV and 1.5% for Fig. 4 VH.
"""
from plotly.subplots import make_subplots
import numpy as np
from PyMieSim.directories import validation_data_path
from PyMieSim.validation_data.gaussian_beams._models import lock_laven_intensities

reference_dir = validation_data_path / "gaussian_beams"
reference = np.genfromtxt(reference_dir / "lock_laven.csv", delimiter=",", names=True, dtype=None, encoding="utf8")

# %%
# Each column compares one polarization channel at the angles retained from
# the published figure. Lines join consecutive 3° samples only. The lower
# panels show the signed difference, 100 × (PyMieSim / reference − 1), on a
# common scale. Positive values indicate a larger PyMieSim amplitude squared.

model_color = "#254767"
reference_color = "#b45c24"
panels = [(2, "VV", "In-plane"), (4, "VV", "Perpendicular"), (4, "VH", "Perpendicular")]
figure = make_subplots(
    rows=2, cols=3, shared_xaxes=True, row_heights=[2, 1], vertical_spacing=0.18,
    subplot_titles=[f"{offset} · {channel}" for _, channel, offset in panels],
)
for column, (number, channel, offset) in enumerate(panels, start=1):
    points = reference[(reference["figure"] == number) & (reference["channel"] == channel)]
    angles = points["angle_deg"]
    vv, vh = lock_laven_intensities(angles_deg=angles, in_plane=number == 2)
    predicted = vv if channel == "VV" else vh
    observed = points["intensity"]

    # Empty grid slots break the line wherever the reference trace was unresolved.
    grid = np.arange(angles.min(), angles.max() + 1, 3)
    sampled = np.full(grid.shape, np.nan)
    sampled[np.searchsorted(grid, angles)] = predicted
    figure.add_scatter(
        x=grid, y=sampled, mode="lines+markers", line_color=model_color, marker_size=4,
        name="PyMieSim", legendgroup="model", showlegend=column == 1, row=1, col=column,
    )
    figure.add_scatter(
        x=angles, y=observed, mode="markers", marker_symbol="circle-open", marker_color=reference_color,
        name="Lock & Laven (digitized)", legendgroup="reference", showlegend=column == 1, row=1, col=column,
    )
    difference = 100 * (predicted / observed - 1)
    figure.add_scatter(x=angles, y=difference, mode="markers", marker_color=model_color,
                       name="Difference (%)", showlegend=False, row=2, col=column)
    figure.add_annotation(
        text=f"Median |difference| {np.median(np.abs(difference)):.1f}%", showarrow=False,
        x=0.5, y=1.15, xref="x domain", yref="y domain", row=2, col=column,
    )
figure.update_yaxes(type="log", row=1)
figure.update_yaxes(title_text="Squared scattering amplitude", row=1, col=1)
figure.update_yaxes(title_text="Difference (%)", row=2, col=1)
figure.update_yaxes(matches="y4", showticklabels=False, row=2, col=2)
figure.update_yaxes(matches="y4", showticklabels=False, row=2, col=3)
figure.update_xaxes(title_text="Scattering angle (degrees)", row=2, col=2)
figure.update_layout(template="plotly_white", height=580, legend=dict(orientation="h", y=-0.25))
figure.show()
