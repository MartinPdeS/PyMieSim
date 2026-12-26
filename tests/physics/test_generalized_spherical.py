"""Public spherical-solver invariants, refinement and visual representations."""

if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from PyMieSim import (
    BeamShapeCoefficients,
    CoreShell,
    Gaussian,
    MultilayerSphere,
    MultipoleSpectrum,
    PlaneWave,
    PlaneWaveSuperposition,
    Simulation,
    Sphere,
    SphereCluster,
    TabulatedMaterial,
    ureg,
)


@pytest.fixture
def wave():
    """Tilt the linear polarization relative to the dimer axis."""
    return PlaneWave(wavelength=500 * ureg.nm, polarization=23 * ureg.degree, amplitude=1 * ureg.V / ureg.m)


def test_dimer_refinement_and_translation(wave):
    """Check energy closure, global translation, nonconvergence and coupling."""
    results = []
    for offset in [np.zeros(3), np.array([44.0, -24.0, 91.0])]:
        a = Sphere(diameter=160 * ureg.nm, material=1.5 + 0.05j, medium=1.2, position=offset * ureg.nm)
        b = Sphere(diameter=100 * ureg.nm, material=1.7 + 0.02j, medium=1.2, position=(offset + [190, 100, 80]) * ureg.nm)
        cluster = SphereCluster(particles=[a, b])
        simulation = Simulation(source=wave, scatterer=cluster)
        result = simulation.run("Csca", "Cabs", "Cext", tolerance=1e-8)
        assert result.diagnostics["converged"]
        assert result.diagnostics["energy_balance_residual"] < 1e-10
        assert result.diagnostics["linear_residual"] < 1e-12
        assert result.diagnostics["multipole_order"] >= 5
        results.append(result.as_numpy())
        assert not simulation.convergence("Csca", tolerance=1e-12, max_order=3)["converged"]
        assert simulation.farfields(sampling=12).plot_3d(show=False).data
        assert simulation.stokes(sampling=12).plot(show=False).data
        assert simulation.spf(sampling=12).plot(show=False).data
        assert len(simulation.plot_system(show=False).data) == 2
    np.testing.assert_allclose(results[0], results[1], rtol=1e-11, atol=0.0)
    assert results[0][0] == pytest.approx(2.5752538226e-15, rel=1e-8, abs=0.0)


def test_layer_fields_and_absorption(wave):
    """Check complex field continuity, flux differences and dispersive layer evaluation."""
    material = TabulatedMaterial(name="layer", wavelengths=[450, 550] * ureg.nm, refractive_indices=[1.5, 1.7])
    radii = np.array([30, 60, 95, 130])
    particle = MultilayerSphere(radii=radii * ureg.nm, materials=[1.5 + 0.03j, material, 1.4 + 0.01j, 1.7 + 0.06j], medium=1.2)
    simulation = Simulation(source=wave, scatterer=particle)
    powers = simulation.layer_absorption().m_as("W")
    assert powers.shape == (4,) and abs(powers[1]) < 1e-29
    assert np.all(powers[[0, 2, 3]] > 0)
    np.testing.assert_allclose(powers.sum(), simulation.run("Pabs").quantity.m_as("W"), rtol=1e-11)
    assert simulation.plot_system(show=False).data
    normal = np.array([1.0, 2.0, 3.0]) / np.sqrt(14)
    points = (radii[:, None] + np.array([-1e-6, 1e-6]))[..., None] * normal * ureg.nm
    fields = simulation.fields(positions=points)
    for field in [fields.electric.magnitude, fields.magnetic.magnitude * 377]:
        assert np.max(abs(np.cross(normal, field[:, 0] - field[:, 1]))) < 2e-7


def test_repeated_layers_match_coated_solution(wave):
    """Subdivide identical materials without changing coefficients, E or H."""
    layers = MultilayerSphere(radii=[30, 60, 90, 120] * ureg.nm, materials=[1.8 + 0.02j] * 2 + [1.4] * 2, medium=1.2)
    coated = CoreShell(core_diameter=120 * ureg.nm, shell_thickness=60 * ureg.nm, core_material=1.8 + 0.02j, shell_material=1.4, medium=1.2)
    actual = Simulation(source=wave, scatterer=layers)
    reference = Simulation(source=wave, scatterer=coated)
    positions = [[0, 0, 0], [32, 20, 7], [95, 20, 13], [230, 0, -12]] * ureg.nm
    for field in ("electric", "magnetic"):
        np.testing.assert_allclose(
            getattr(actual.fields(positions=positions), field).magnitude,
            getattr(reference.fields(positions=positions), field).magnitude,
            rtol=1e-9,
            atol=1e-12,
        )
        np.testing.assert_allclose(getattr(actual.multipoles(), field)[:6], getattr(reference.multipoles(), field)[:6], atol=1e-12)
    np.testing.assert_allclose(actual.run("Qsca", "Qext").as_numpy(), reference.run("Qsca", "Qext").as_numpy(), rtol=1e-11)


def test_structured_power_and_phase(wave):
    """Compare a projected incident wave with independent plane-wave far fields."""
    particle = Sphere(diameter=160 * ureg.nm, material=1.7 + 0.03j, medium=1.2)
    reference = Simulation(source=wave, scatterer=particle)
    vectors = np.array([[*wave.polarization.jones_vector, 0]]) * ureg.V / ureg.m
    plane = PlaneWaveSuperposition(wavelength=wave.wavelength, directions=[[0, 0, 1]], electric_fields=vectors)
    projected = BeamShapeCoefficients.from_plane_wave_superposition(source=plane, max_order=10)
    angles = dict(phi=[-90, -20, 35, 90] * ureg.degree, theta=[32, 12, 76, 15] * ureg.degree, distance=0.001 * ureg.m)
    for source in (plane, projected):
        simulation = Simulation(source=source, scatterer=particle)
        for actual, expected in zip(simulation.farfields(**angles).electric, reference.farfields(**angles).electric):
            np.testing.assert_allclose(actual.magnitude, expected.magnitude, rtol=1e-9, atol=1e-14)
        expected = reference.run("Csca").quantity.m_as("m^2") * 1.2 / (2 * 1.2566370614e-6 * 299792458)
        np.testing.assert_allclose(simulation.run("Psca").quantity.m_as("W"), expected, rtol=1e-10)
        with pytest.raises(ValueError):
            simulation.run("Csca")


def test_structured_sources_and_refinement():
    """Exercise a standing wave, helical cone and focused Gaussian."""
    particle = Sphere(diameter=170 * ureg.nm, material=1.8 + 0.02j, medium=1.1)
    standing = PlaneWaveSuperposition.standing_wave(wavelength=500 * ureg.nm, amplitude=1 * ureg.V / ureg.m)
    vortex = PlaneWaveSuperposition.bessel(wavelength=500 * ureg.nm, amplitude=1 * ureg.V / ureg.m, cone_angle=25 * ureg.degree, charge=1)
    gaussian = Gaussian(wavelength=500 * ureg.nm, polarization=12 * ureg.degree, waist=300 * ureg.nm, optical_power=1 * ureg.mW)
    for source in (standing, vortex, gaussian):
        simulation = Simulation(source=source, scatterer=particle)
        result = simulation.run("Psca", "Pext", "Pabs", tolerance=1e-7)
        assert result.diagnostics["energy_balance_residual"] < 1e-9
        assert np.all(result.as_numpy() > 0)


def test_spectrum_and_unresolved_peaks(wave):
    """Check modal trajectories and distinguish sampled peaks from resolved widths."""
    particle = Sphere(diameter=250 * ureg.nm, material=3.5, medium=1.0)
    simulation = Simulation(source=wave, scatterer=particle)
    spectrum = simulation.multipoles(wavelengths=np.linspace(400, 1100, 101) * ureg.nm, max_order=2)
    assert len(spectrum.resonances()) >= 1 and len(spectrum.anapole_candidates()) >= 1
    assert spectrum.kerker_mismatch[0].shape == (101,)
    assert np.any(spectrum.backscatter_interference < 0)
    assert simulation.multipoles().plot_contributions(show=False).data
    for plot in (spectrum.plot_argand, spectrum.plot_phase, spectrum.plot_spectrum):
        assert len(plot(orders=(1, 2), show=False).data) == 4
    values = np.sqrt(np.array([[0.9], [1.0], [0.5], [1.0], [0.1]]))
    sample = MultipoleSpectrum(wavelengths=np.arange(500, 505) * ureg.nm, electric=values, magnetic=values)
    first, second = sample.resonances()
    assert first["quality_factor"] is None
    assert second["linewidth"].m_as("nm") == pytest.approx(1 + 5 / 9)


def test_field_views(wave):
    """Check the plotted field values and time dependence on two grids."""
    sphere = Sphere(diameter=120 * ureg.nm, material=1.6, medium=1.0)
    simulation = Simulation(source=wave, scatterer=sphere)
    grid = np.linspace(-100, 100, 9)
    x, z = np.meshgrid(grid, grid)
    fields = simulation.fields(positions=np.stack([x, 0 * x, z], axis=-1) * ureg.nm)
    figure = fields.plot(quantity="enhancement", reference=2 * ureg.V / ureg.m, color_range=(0, 2), show=False)
    np.testing.assert_allclose(figure.data[0].z, np.sum(abs(fields.electric.magnitude) ** 2, axis=-1) / 4)
    assert figure.data[0].zmax == 2
    animation = fields.animate(component="Ex", frames=4, show=False)
    np.testing.assert_allclose(animation.frames[1].data[0].z, fields.electric.magnitude[..., 0].imag, atol=1e-12)
    assert len(fields.plot_streamlines(density=0.3, show=False).data) > 1
    volume = np.stack(np.meshgrid(grid, grid, grid, indexing="ij"), axis=-1) * ureg.nm
    fields = simulation.fields(positions=volume)
    assert fields.plot_isosurface(level=1.0, show=False).data[0].type == "isosurface"
