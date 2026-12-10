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
figure, axes = plt.subplots(2, 1, figsize=(8, 6), layout="constrained")
for axis, number, stop in zip(axes, [2, 4], [360, 180]):
    angles = np.arange(0, stop + 1, 3)
    vv, vh = lock_laven_intensities(angles_deg=angles, in_plane=number == 2)
    for channel, intensity, color in zip(["VV", "VH"], [vv, vh], ["teal", "sienna"]):
        points = reference[(reference["figure"] == number) & (reference["channel"] == channel)]
        if points.size:
            axis.semilogy(angles, intensity, ".", color=color, label=f"PyMieSim {channel}")
            axis.semilogy(points["angle_deg"], points["intensity"], "o", ms=5, mfc="none",
                          color=color, label=f"Lock & Laven {channel}")
    axis.set(title=f"Figure {number} · " + ("in-plane offset" if number == 2 else "perpendicular offset"),
             xlabel="Scattering angle (degrees)", ylabel="Squared scattering amplitude")
    axis.legend(ncol=2)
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
