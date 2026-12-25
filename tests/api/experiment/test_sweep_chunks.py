"""Streaming sweeps preserve dense results, optical groups and cancellation."""

from concurrent.futures import CancelledError
import numpy as np
import pytest
from PyMieSim import Experiment, LinearPolarizer, PhotodiodeSet, PlaneWaveSet, SphereSet, ureg


def test_streamed_chunks_match_dense_across_optical_group_boundaries():
    """Split source, scatterer, detector and optical axes at arbitrary offsets."""
    source = PlaneWaveSet(wavelength=[500, 700] * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    scatterer = SphereSet(diameter=[200, 400] * ureg.nanometer, material=1.5, medium=1.0)
    detector = PhotodiodeSet(numerical_aperture=[0.1, 0.3], sampling=100,
                             phi_offset=0 * ureg.degree, gamma_offset=0 * ureg.degree,
                             optics=[LinearPolarizer(angle=[0, 30, 60] * ureg.degree)])
    experiment = Experiment(source_set=source, scatterer_set=scatterer, detector_set=detector)
    dense = experiment.run("Qsca", "coupling", drop_unique_level=False).as_labeled_array().as_numpy()
    progress = []
    chunks = list(experiment.iter_chunks("Qsca", "coupling", chunk_size=5,
                                         progress=lambda done, total: progress.append((done, total))))
    actual = np.concatenate([chunk.values for chunk in chunks], axis=1)
    np.testing.assert_allclose(actual, dense.reshape(2, -1), rtol=1e-12, atol=0)
    assert [chunk.start for chunk in chunks] == [0, 5, 10, 15, 20]
    assert progress[-1] == (24, 24)
    chunked = experiment.run("Qsca", "coupling", drop_unique_level=False, max_chunk_bytes=80).as_labeled_array().as_numpy()
    np.testing.assert_allclose(chunked, dense, rtol=1e-12, atol=0)


def test_cancellation_between_chunks():
    """A cancelled sweep stops before the next native computation."""
    source = PlaneWaveSet(wavelength=500 * ureg.nanometer, polarization=0 * ureg.degree,
                          amplitude=1 * ureg.volt / ureg.meter)
    scatterer = SphereSet(diameter=[200, 400] * ureg.nanometer, material=1.5, medium=1.0)
    experiment = Experiment(source_set=source, scatterer_set=scatterer)
    completed = []
    with pytest.raises(CancelledError):
        list(experiment.iter_chunks("Qsca", chunk_size=1,
                                    progress=lambda done, total: completed.append(done),
                                    cancel=lambda: bool(completed)))
    assert completed == [1]
