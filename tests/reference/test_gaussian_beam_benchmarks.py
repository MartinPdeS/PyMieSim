"""External references for displaced-beam scattering and tightly focused illumination."""

import numpy as np
import pytest
from PyMieSim.directories import validation_data_path
from PyMieSim.validation_data.gaussian_beams._models import lock_laven_intensities, probe_field_linecut

REFERENCE_DIR = validation_data_path / "gaussian_beams"


@pytest.mark.parametrize("figure", [2, 4])
def test_lock_laven_polarization_channels(figure):
    """Match resolved co- and cross-polarized GLMT intensities on the published scale."""
    table = np.genfromtxt(REFERENCE_DIR / "lock_laven.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    points = table[table["figure"] == figure]
    angles = np.unique(points["angle_deg"])
    vv, vh = lock_laven_intensities(angles_deg=angles, in_plane=figure == 2)
    if figure == 2:
        # In-plane mirror symmetry forbids VH even where VV is weak.
        assert np.all(vh <= 1e-20 * vv)

    channels = [("VV", vv)] if figure == 2 else [("VV", vv), ("VH", vh)]
    for name, simulated in channels:
        reference = points[points["channel"] == name]
        assert reference.size >= 10
        relative_error = abs(simulated[np.searchsorted(angles, reference["angle_deg"])] / reference["intensity"] - 1)
        # Raster readout and different localized/vector beam models limit agreement.
        # Test both typical values and the upper tail; never normalize each channel.
        assert np.median(relative_error) < 0.05
        assert np.quantile(relative_error, 0.9) < 0.12


def test_eismann_banzer_experimental_linecut():
    """Check the transverse calibration and longitudinal prediction against Fig. S2(a)."""
    offsets, measured_x, measured_z = np.loadtxt(REFERENCE_DIR / "eismann_banzer_s2a.csv", delimiter=",", skiprows=1).T
    window = np.abs(offsets) <= 600
    offsets, measured_x, measured_z = offsets[window], measured_x[window], measured_z[window]
    predicted_x, predicted_z = probe_field_linecut(offsets_nm=offsets, waist_nm=247.07)

    # Absolute RMS in units of |Ex(0)|² avoids dividing by the longitudinal null.
    # The ideal beam misses the measured asymmetric peak heights (RMS about 0.052).
    assert np.sqrt(np.mean((predicted_x - measured_x)**2)) < 0.04
    assert np.sqrt(np.mean((predicted_z - measured_z)**2)) < 0.065

    measured_50, measured_150 = np.interp([50, 150], offsets, measured_z)
    _, (predicted_50, predicted_150) = probe_field_linecut(offsets_nm=[50, 150], waist_nm=247.07)
    np.testing.assert_allclose(predicted_150 / predicted_50, measured_150 / measured_50, rtol=0.15)
