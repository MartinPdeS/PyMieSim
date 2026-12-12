"""
Validate displaced Gaussian illumination against theory and experiment
======================================================================

Lock & Laven, Part 1: a numerical scattering benchmark
------------------------------------------------------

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
reflection symmetry; displacing the beam perpendicular to the plane in Fig. 4
produces a weak cross-polarized signal. Across the retained angles the median
relative differences are about 3% for VV and 1.5% for Fig. 4 VH.
"""
import matplotlib.pyplot as plt
import numpy as np
from PyMieSim.directories import validation_data_path
from PyMieSim.validation_data.gaussian_beams._models import lock_laven_intensities, probe_field_linecut

reference_dir = validation_data_path / "gaussian_beams"
reference = np.genfromtxt(reference_dir / "lock_laven.csv", delimiter=",", names=True, dtype=None, encoding="utf8")

# %%
# Each column compares one polarization channel at the angles retained from
# the published figure. Lines join consecutive 3° samples only. The lower
# panels show the signed difference, 100 × (PyMieSim / reference − 1), on a
# common scale. Positive values indicate a larger PyMieSim amplitude squared.

figure, axes = plt.subplots(
    2, 3, sharex="col", figsize=(10, 4.8),
    height_ratios=(2, 1), layout="constrained",
)
axes[1, 1].sharey(axes[1, 0])
axes[1, 2].sharey(axes[1, 0])
model_color = "#254767"
reference_color = "#b45c24"
panels = [(2, "VV", "In-plane"), (4, "VV", "Perpendicular"), (4, "VH", "Perpendicular")]
for (amplitude_axis, difference_axis), (number, channel, offset) in zip(axes.T, panels):
    points = reference[(reference["figure"] == number) & (reference["channel"] == channel)]
    angles = points["angle_deg"]
    vv, vh = lock_laven_intensities(angles_deg=angles, in_plane=number == 2)
    predicted = vv if channel == "VV" else vh
    observed = points["intensity"]

    # Empty grid slots break the line wherever the reference trace was unresolved.
    grid = np.arange(angles.min(), angles.max() + 1, 3)
    sampled = np.full(grid.shape, np.nan)
    sampled[np.searchsorted(grid, angles)] = predicted
    amplitude_axis.semilogy(grid, sampled, ".-", color=model_color, lw=1.5, ms=3, label="PyMieSim")
    amplitude_axis.semilogy(angles, observed, "o", ms=4.5, mfc="none", mec=reference_color,
                            label="Lock & Laven (digitized)")
    amplitude_axis.set_title(f"{offset} · {channel}", loc="left", fontsize=11, weight="semibold")
    difference = 100 * (predicted / observed - 1)
    difference_axis.axhline(0, color="0.55", lw=0.9)
    difference_axis.plot(angles, difference, ".", color=model_color, ms=4)
    difference_axis.set_title(
        f"Median absolute difference {np.median(np.abs(difference)):.1f}%", loc="left", fontsize=9
    )
    for axis in (amplitude_axis, difference_axis):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", which="major", color="0.89", lw=0.7)
        axis.set_axisbelow(True)

axes[0, 0].set_ylabel("Squared scattering amplitude")
axes[1, 0].set_ylabel("Difference (%)")
for axis in axes[1, 1:]:
    axis.tick_params(labelleft=False)
figure.supxlabel("Scattering angle (degrees)", fontsize=10)
figure.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper center", ncols=2, frameon=False)
plt.show()

# %%
# Eismann & Banzer: an experimental focal-field benchmark
# -------------------------------------------------------
# Open circles below are the center row of the experimental x-polarized
# focal-field maps in `Supplemental Fig. S2(a) <https://doi.org/10.1021/acsphotonics.4c01831.s002>`_.
# Each map was digitized against its own color bar, on a 30 nm grid, then both
# were divided by the on-axis x-component intensity. The experiment used 633 nm
# illumination focused in air with a 0.90 NA objective. The 2 nm simulation
# probe samples the local field through dipole scattering into +y, where the
# two far-field polarizations resolve the x and z components.
#
# The effective waist of 247.07 nm minimizes unweighted squared residuals in
# the transverse profile over ±600 nm. The longitudinal profile is predicted
# with the same waist and normalization. PyMieSim predicts symmetric peaks
# around 0.11, while the measured peaks are approximately 0.21 and 0.17.
# The finite pupil and experimental aberrations differ from the ideal beam.
# This comparison tests the incident field; it does not experimentally measure
# the angular scattering pattern of the gallery's displaced 100 nm sphere.

offsets, measured_x, measured_z = np.loadtxt(reference_dir / "eismann_banzer_s2a.csv", delimiter=",", skiprows=1).T
window = np.abs(offsets) <= 600
offsets = offsets[window]
predicted_x, predicted_z = probe_field_linecut(offsets_nm=offsets, waist_nm=247.07)

# %%
figure, axes = plt.subplots(1, 2, figsize=(8, 3.5), layout="constrained")
for axis, measured, predicted, title in zip(axes, [measured_x, measured_z], [predicted_x, predicted_z],
                                           ["Transverse field", "Longitudinal field"]):
    axis.plot(offsets, predicted, color="teal", label="PyMieSim")
    axis.plot(offsets, measured[window], "o", mfc="none", ms=4, color="sienna", label="Experiment")
    axis.set(title=title, xlabel="Lateral offset (nm)", ylabel="Squared field / |Ex(0)|²")
    axis.legend()
plt.show()
