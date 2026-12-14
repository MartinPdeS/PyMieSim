"""Sanity checks for a completed run. Timings are machine dependent."""

import json
from pathlib import Path
from statistics import median
import numpy as np
from compare import ENGINES, SIZES
from reference import efficiencies


def test_sweep():
    """Check all four methods, warm timing statistics and matched grid means."""
    rows = json.loads(Path(__file__).with_name("results.json").read_text())["runs"]
    counts = {row["count"] for row in rows}
    assert 1 in counts
    for count in counts:
        group = [row for row in rows if row["count"] == count]
        assert {row["engine"] for row in group if row["threads"] == 1} == set(ENGINES)
        for row in group:
            assert row["peak_MiB"] > 0 and min(row["warm_s"]) > 0
            assert row["median_s"] == median(row["warm_s"])
            assert row["particles_s"] == count / row["median_s"]
            np.testing.assert_allclose(row["means"], group[0]["means"], rtol=1e-8, atol=1e-10)
            if count == 1:
                np.testing.assert_allclose(row["means"][1], 1.62901594, rtol=1e-8)
                assert [(point["k"], point["x"]) for point in row["checks"]] == [
                    (loss, size) for loss in (0.0, 0.01) for size in SIZES
                ]
                rayleigh = 8 / 3 * 0.01**4 * ((1.5**2 - 1) / (1.5**2 + 2)) ** 2
                # Allow finite-size corrections of order x squared.
                np.testing.assert_allclose(row["checks"][0]["Qsca"], rayleigh, rtol=1e-4, atol=0)
                for point in row["checks"]:
                    assert -1 <= point["g"] <= 1
                    assert point["Qabs"] >= -1e-12
                    if point["k"] == 0:
                        assert abs(point["Qabs"]) < 1e-12


def test_large_sphere_reference():
    """Check the direct series against a deeper logarithmic derivative recurrence."""
    direct = efficiencies(x=500, index=1.5, orders=580)
    np.testing.assert_allclose(efficiencies(x=500, index=1.5, orders=560), direct, rtol=1e-10)
    np.testing.assert_allclose(efficiencies(x=500, index=1.5, orders=549, padding=64), direct, rtol=1e-9)
