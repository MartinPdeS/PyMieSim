"""Regression tests for detector dispersion, paired rows and native worker exceptions."""

import numpy as np
import pytest
from PyMieSim import (
    CoherentMode, CoherentModeSet, Experiment, GaussianPlaneWave, GaussianPlaneWaveSet, Photodiode,
    PhotodiodeSet, PolarizationState, Simulation, Sphere, SphereSet, TabulatedMaterial,
    TabulatedMedium, ureg,
)


def source_set(*, wavelengths, paired):
    """Create one Gaussian source per vacuum wavelength in nanometers."""
    options = dict(wavelength=np.asarray(wavelengths) * ureg.nanometer, numerical_aperture=0.2,
                   polarization=0 * ureg.degree, optical_power=1 * ureg.milliwatt)
    if paired:
        return GaussianPlaneWaveSet.build_sequential(target_size=len(wavelengths), **options)
    return GaussianPlaneWaveSet(**options)


def sphere_set(*, size=None, material=1.5):
    """Create identical 200 nm spheres on a Cartesian or paired axis."""
    options = dict(diameter=200 * ureg.nanometer, material=material, medium=1.0)
    if size is None:
        return SphereSet(**options)
    return SphereSet.build_sequential(target_size=size, **options)


@pytest.mark.parametrize("paired", [False, True])
@pytest.mark.parametrize(("detector_type", "set_type"), [(Photodiode, PhotodiodeSet), (CoherentMode, CoherentModeSet)])
def test_dispersive_detector_coupling(paired, detector_type, set_type):
    """Compare swept detector powers to independent monochromatic constant-index configurations."""
    wavelengths = [510, 780, 600, 690]
    medium = TabulatedMedium(name="detector", wavelengths=[500, 800] * ureg.nanometer, refractive_indices=[1.0, 1.6])
    options = dict(sampling=128, numerical_aperture=0.3, phi_offset=35 * ureg.degree, gamma_offset=0 * ureg.degree)
    if detector_type is CoherentMode:
        options.update(mode_number="LP01", rotation=0 * ureg.degree)
    size = len(wavelengths)
    detectors = (set_type.build_sequential(target_size=size, medium=medium, **options)
                 if paired else set_type(medium=medium, **options))
    experiment = Experiment(source_set=source_set(wavelengths=wavelengths, paired=paired),
                            scatterer_set=sphere_set(size=size if paired else None), detector_set=detectors)
    actual = experiment.get_sequential("coupling") if paired else experiment.run("coupling").to("watt").as_numpy()
    expected = []
    for wavelength in wavelengths:
        source = GaussianPlaneWave(wavelength=wavelength * ureg.nanometer, numerical_aperture=0.2,
                          polarization=PolarizationState(angle=0 * ureg.degree), optical_power=1 * ureg.milliwatt)
        powers = []
        for detector_medium in (1.0 + 0.002 * (wavelength - 500), medium):
            detector = detector_type(medium=detector_medium, **options)
            simulation = Simulation(source=source, scatterer=Sphere(diameter=200 * ureg.nanometer, material=1.5, medium=1.0),
                                    detector=detector)
            powers.append(simulation.run("coupling").to("watt").magnitude)
        assert powers[0] > 0
        np.testing.assert_allclose(powers[1], powers[0], rtol=2e-12, atol=0)
        expected.append(powers[0])
    np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=0)


@pytest.mark.parametrize("size", [1, 3])
def test_paired_row_counts_checked_at_execution(size):
    """Reject shorter and longer components before indexing; allow a corrected configuration."""
    experiment = Experiment(source_set=source_set(wavelengths=[500, 600], paired=True), scatterer_set=sphere_set(size=size))
    for evaluate in (experiment.preview, experiment.get_Qsca_sequential):
        with pytest.raises(ValueError, match="equal lengths"):
            evaluate()
    experiment.scatterer_set = sphere_set(size=2)
    assert experiment.get_sequential("Qsca").shape == (2,)
    experiment.detector_set = PhotodiodeSet.build_sequential(target_size=size, sampling=64, numerical_aperture=0.2,
                                                             phi_offset=0 * ureg.degree, gamma_offset=0 * ureg.degree)
    with pytest.raises(ValueError, match="equal lengths"):
        experiment.get_sequential("coupling")


@pytest.mark.parametrize(("source_paired", "scatterer_paired"), [(True, False), (False, True), (True, True), (False, False)])
def test_execution_matches_sweep_mode(source_paired, scatterer_paired):
    """Reject execution methods whose indexing mode disagrees with a configured component."""
    experiment = Experiment(source_set=source_set(wavelengths=[500, 600], paired=source_paired),
                            scatterer_set=sphere_set(size=2 if scatterer_paired else None))
    if not (source_paired and scatterer_paired):
        with pytest.raises(ValueError, match="sequential sets"):
            experiment.get_sequential("Qsca")
    if source_paired or scatterer_paired:
        with pytest.raises(ValueError, match="Cartesian sets"):
            experiment.run("Qsca")
    if source_paired != scatterer_paired:
        with pytest.raises(ValueError):
            experiment.preview()


@pytest.mark.parametrize(("paired", "measure"), [(False, "Qsca"), (False, "coupling"), (True, "coupling")])
def test_worker_errors_reach_caller_in_row_order(paired, measure):
    """Report the first failing row and keep the experiment usable after correction."""
    # The first invalid wavelength is below the table and the next is above it.
    wavelengths = [600, 450, 900]
    material = TabulatedMaterial(name="particle", wavelengths=[500, 800] * ureg.nanometer, refractive_indices=[1.4, 1.6])
    options = dict(sampling=64, numerical_aperture=0.2, phi_offset=0 * ureg.degree, gamma_offset=0 * ureg.degree)
    if measure == "coupling":
        options["medium"] = TabulatedMedium(name="detector", wavelengths=[500, 800] * ureg.nanometer,
                                            refractive_indices=[1.0, 1.4])
        material = 1.5
    size = len(wavelengths)
    detector = PhotodiodeSet.build_sequential(target_size=size, **options) if paired else PhotodiodeSet(**options)
    experiment = Experiment(source_set=source_set(wavelengths=wavelengths, paired=paired),
                            scatterer_set=sphere_set(size=size if paired else None, material=material), detector_set=detector)
    evaluate = experiment.get_sequential if paired else experiment.run
    with pytest.raises(IndexError, match="below the range"):
        evaluate(measure)
    experiment.source_set = source_set(wavelengths=[600, 550, 750], paired=paired)
    result = evaluate(measure)
    assert np.all((result if paired else result.as_numpy()) > 0)


def test_fused_cartesian_measures():
    """Compare mixed measures against detector-free and individual detector sweeps."""
    sources = source_set(wavelengths=[610, 520], paired=False)
    spheres = SphereSet(diameter=[150, 320] * ureg.nanometer, material=1.5 + 0.02j, medium=1.33)
    experiment = Experiment(source_set=sources, scatterer_set=spheres)
    efficiencies = experiment.run("Qsca", "Qabs")
    angles = [15, 50, 95]
    options = dict(sampling=128, numerical_aperture=0.3, gamma_offset=0 * ureg.degree)
    powers = []

    for angle in angles:
        experiment.detector_set = PhotodiodeSet(phi_offset=angle * ureg.degree, **options)
        powers.append(experiment.run("coupling").to("watt").as_numpy())

    experiment.detector_set = PhotodiodeSet(phi_offset=angles * ureg.degree, **options)
    result = experiment.run("Qabs", "coupling", "Qsca")
    assert tuple(result.coords["measure"]) == ("Qabs", "coupling", "Qsca")
    np.testing.assert_array_equal(result["coupling"].to("watt").as_numpy(), np.stack(powers, axis=-1))

    for name in efficiencies.coords["measure"]:
        assert result[name].dims == result["coupling"].dims
        assert result[name].units == efficiencies[name].units
        expected = np.broadcast_to(efficiencies[name].as_numpy()[..., None], (2, 2, 3))
        np.testing.assert_array_equal(result[name].as_numpy(), expected)


def test_native_measure_selection_errors():
    """Reject malformed requests before starting the Cartesian sweep."""
    experiment = Experiment(source_set=source_set(wavelengths=[600], paired=False), scatterer_set=sphere_set())

    with pytest.raises(ValueError, match="At least one"):
        experiment._get_measures([])

    with pytest.raises(ValueError, match="Unknown measure"):
        experiment._get_measures(["Qsca", "missing"])

    with pytest.raises(RuntimeError, match="detector_set"):
        experiment._get_measures(["Qsca", "coupling"])
