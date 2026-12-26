"""Independent boundary matching, physical limits and sweeps for two concentric coatings."""

import numpy as np
import pytest
from scipy.special import spherical_jn, spherical_yn
from PyMieSim import (
    CoreShell, Experiment, Photodiode, PhotodiodeSet, PlaneWave, PlaneWaveSet, PolarizationState, Simulation,
    Sphere, TabulatedMaterial, ThreeLayerSphere, ThreeLayerSphereSet, ureg,
)
from PyMieSim.single.setup import Setup


def source(*, wavelength=600):
    """Return a linearly polarized 1 V/m plane wave at a vacuum wavelength in nm."""
    return PlaneWave(
        wavelength=wavelength * ureg.nm, polarization=PolarizationState(angle=23 * ureg.degree),
        amplitude=1 * ureg.volt / ureg.meter,
    )


def parameters(*, inner=25, outer=45, indices=(1.61, 2.03, 1.42)):
    """Build a 200 nm core with radial thicknesses in nm and absolute refractive indices."""
    return dict(
        core_diameter=200 * ureg.nm, inner_shell_thickness=inner * ureg.nm,
        outer_shell_thickness=outer * ureg.nm, core_material=indices[0],
        inner_shell_material=indices[1], outer_shell_material=indices[2], medium=1.33,
    )


def boundary_solution(*, order, indices, electric):
    """Solve six tangential continuity equations for a single multipole.

    The unknowns are the core amplitude, two j/y pairs and the exterior
    scattering coefficient. The direct system is used only at moderate orders
    and arguments where the two shell basis functions are well conditioned.
    """
    matrix = np.zeros((6, 6), dtype=complex)
    incident = np.zeros(6, dtype=complex)
    media = (*indices, 1.33)
    for boundary, radius in enumerate((100, 125, 170)):
        rows = slice(2 * boundary, 2 * boundary + 2)
        for side in (0, 1):
            layer = boundary + side
            index = media[layer]
            argument = 2 * np.pi * index * radius / 600
            columns = []
            for bessel in (spherical_jn, spherical_yn):
                value = bessel(order, argument)
                derivative = bessel(order, argument, derivative=True) + value / argument
                columns.append(np.array([derivative, index * value] if electric else [value, index * derivative]))
            regular, irregular = columns
            if layer == 0:
                matrix[rows, 0] = regular
            elif layer == 3:
                matrix[rows, 5] = regular + 1j * irregular
                incident[rows] = regular
            else:
                matrix[rows, 2 * layer - 1:2 * layer + 1] = (-1)**side * np.column_stack(columns)
    return np.linalg.solve(matrix, incident)


@pytest.mark.parametrize("indices", [(1.61, 2.03, 1.42), (1.55 + 0.1j, 0.3 + 2.1j, 1.46 + 0.02j)])
def test_complex_coefficients(indices):
    """Check phase and magnitude of both multipole families against the direct system."""
    particle = ThreeLayerSphere(**parameters(indices=indices))
    particle.init(source=source())
    for electric, external, internal in ((True, particle.an, particle.dn), (False, particle.bn, particle.cn)):
        for order in range(1, 7):
            expected = boundary_solution(order=order, indices=indices, electric=electric)
            np.testing.assert_allclose(
                [external[order - 1], internal[order - 1]], expected[[5, 0]], rtol=2e-10, atol=2e-14,
            )


@pytest.mark.parametrize("inner,outer,indices,diameter,thickness,shell", [
    (0, 45, (1.61, 2.03, 1.42), 200, 45, 1.42),
    (25, 0, (1.61, 2.03, 1.42), 200, 25, 2.03),
    (25, 45, (1.61, 1.61, 1.42), 250, 45, 1.42),
    (25, 45, (1.61, 2.03, 2.03), 200, 70, 2.03),
    (0, 0, (1.61, 2.03, 1.42), 200, 0, None),
    (25, 45, (1.61, 1.61, 1.61), 340, 0, None),
])
def test_reduced_geometry(inner, outer, indices, diameter, thickness, shell):
    """Removing or merging coatings recovers existing sphere and core-shell solutions."""
    particle = ThreeLayerSphere(**parameters(inner=inner, outer=outer, indices=indices))
    if shell is None:
        reference = Sphere(diameter=diameter * ureg.nm, material=indices[0], medium=1.33)
    else:
        reference = CoreShell(core_diameter=diameter * ureg.nm, core_material=indices[0],
                              shell_thickness=thickness * ureg.nm, shell_material=shell, medium=1.33)
    for scatterer in (particle, reference):
        scatterer.init(source=source())
    np.testing.assert_allclose(particle.an[:8], reference.an[:8], atol=2e-13)
    np.testing.assert_allclose(particle.bn[:8], reference.bn[:8], atol=2e-13)


@pytest.mark.parametrize("radius,inside,outside", [(100, 1.61, 2.03), (125, 2.03, 1.42), (170, 1.42, 1.33)])
def test_interface_continuity(radius, inside, outside):
    """Check tangential E and normal displacement from both sides of each interface."""
    setup = Setup(source=source(), scatterer=ThreeLayerSphere(**parameters()))
    normal = np.array([1., 2., 3.]) / np.sqrt(14)
    points = (radius + np.array([-1e-5, 1e-5]))[:, None] * normal * ureg.nm
    fields = np.column_stack([
        setup.get_total_nearfields(*points.T, component).m_as("volt/meter")
        for component in ("Ex", "Ey", "Ez")
    ])
    assert np.linalg.norm(np.cross(normal, fields[0] - fields[1])) < 2e-6
    assert abs(normal @ (inside**2 * fields[0] - outside**2 * fields[1])) < 2e-6


def test_invisible_outer_shell():
    """A host-matched shell preserves area-valued scattering but changes efficiency."""
    values = []
    for outer in (0, 45):
        particle = ThreeLayerSphere(**parameters(outer=outer, indices=(1.61, 2.03, 1.33)))
        result = Simulation(scatterer=particle, source=source()).run("Csca", "Qsca", "Qabs")
        assert abs(result["Qabs"].magnitude) < 1e-12
        values.append((result["Csca"].to("nm**2").magnitude, result["Qsca"].magnitude))
    np.testing.assert_allclose(values[1], np.array(values[0]) * [1, (125 / 170)**2], rtol=1e-12)


@pytest.mark.parametrize("name", ["core_diameter", "inner_shell_thickness", "outer_shell_thickness"])
@pytest.mark.parametrize("factory", [ThreeLayerSphere, ThreeLayerSphereSet])
def test_invalid_geometry(name, factory):
    """Reject negative dimensions before solving a single particle or a grid."""
    options = parameters()
    options[name] = -1 * ureg.nm
    with pytest.raises(ValueError):
        factory(**options)


def test_dispersive_cartesian_and_paired():
    """Compare swept dispersive material indices to independent monochromatic inputs."""
    material = TabulatedMaterial(name="coating", wavelengths=[500, 700] * ureg.nm, refractive_indices=[1.7, 1.9])
    particles = parameters(inner=np.array([5, 35]), indices=(1.61, material, 1.42))
    illumination = dict(wavelength=[500, 700] * ureg.nm, polarization=23 * ureg.degree, amplitude=1 * ureg.volt / ureg.meter)
    experiment = Experiment(scatterer_set=ThreeLayerSphereSet(**particles), source_set=PlaneWaveSet(**illumination))
    result = experiment.run("Qsca", "Qext")
    assert result["Qsca"].dims == ("source:wavelength", "scatterer:inner_shell_thickness")
    paired = Experiment(scatterer_set=ThreeLayerSphereSet.build_sequential(target_size=2, **particles),
                        source_set=PlaneWaveSet.build_sequential(target_size=2, **illumination))
    expected = np.empty((2, 2))
    for row, index in enumerate((1.7, 1.9)):
        for column, thickness in enumerate((5, 35)):
            particle = ThreeLayerSphere(**parameters(inner=thickness, indices=(1.61, index, 1.42)))
            expected[row, column] = Simulation(scatterer=particle, source=source(wavelength=500 + 200 * row)).run("Qsca").magnitude
    np.testing.assert_allclose(result["Qsca"].as_numpy(), expected, rtol=1e-12)
    np.testing.assert_allclose(paired.get_sequential("Qsca"), expected.diagonal(), rtol=1e-12)


def test_absorbing_particle_convergence():
    """Compare integrated intensities, signed angular moments and a longer series."""
    options = parameters(indices=(1.61, 0.3 + 2.1j, 1.42))
    particle = ThreeLayerSphere(**options)
    simulation = Simulation(source=source(), scatterer=particle)
    result = simulation.run("Qsca", "Qabs", "g", "size_parameter")
    assert result["Qabs"].magnitude > 0
    cosine, weights = np.polynomial.legendre.leggauss(64)
    amplitudes = simulation.s1s2(angles=np.arccos(cosine) * ureg.radian).amplitudes
    intensity = sum(abs(component.magnitude)**2 for component in amplitudes)
    integrated = weights @ intensity
    np.testing.assert_allclose(integrated / result["size_parameter"].magnitude**2, result["Qsca"].magnitude, rtol=2e-12)
    np.testing.assert_allclose(weights @ (cosine * intensity) / integrated, result["g"].magnitude, rtol=2e-12)
    extended = ThreeLayerSphere(**options, max_order=particle.an.size + 15)
    refined = Simulation(source=source(), scatterer=extended).run("Qsca", "Qabs", "g")
    assert extended.an.size == particle.an.size + 15
    for name in refined.coords["measure"]:
        np.testing.assert_allclose(refined[name].magnitude, result[name].magnitude, rtol=2e-12)


def test_thin_shell_and_transparent_particle():
    """A vanishing coating approaches the bare result and a matched particle scatters nothing."""
    bare, thin = [
        Simulation(source=source(), scatterer=ThreeLayerSphere(**parameters(outer=thickness))).run("Qsca").magnitude
        for thickness in (0, 1e-7)
    ]
    np.testing.assert_allclose(thin, bare, rtol=1e-8)
    matched = ThreeLayerSphere(**parameters(indices=(1.33, 1.33, 1.33)))
    assert Simulation(source=source(), scatterer=matched).run("Qsca").magnitude == 0


def test_detector_sweep():
    """Fused coupling preserves the detector axis and agrees with individual detector powers."""
    settings = dict(numerical_aperture=0.25, sampling=128, gamma_offset=0 * ureg.degree)
    angles = [10, 70]
    experiment = Experiment(
        source_set=PlaneWaveSet(wavelength=600 * ureg.nm, polarization=23 * ureg.degree, amplitude=1 * ureg.volt / ureg.meter),
        scatterer_set=ThreeLayerSphereSet(**parameters()),
        detector_set=PhotodiodeSet(phi_offset=angles * ureg.degree, **settings),
    )
    sweep = experiment.run("coupling", "Qsca")
    expected = []
    for angle in angles:
        detector = Photodiode(phi_offset=angle * ureg.degree, **settings)
        simulation = Simulation(source=source(), scatterer=ThreeLayerSphere(**parameters()), detector=detector)
        expected.append(simulation.run("coupling").to("watt").magnitude)
    assert expected[0] > expected[1] > 0
    np.testing.assert_allclose(sweep["coupling"].to("watt").as_numpy(), expected, rtol=1e-12)
    np.testing.assert_allclose(sweep["Qsca"].as_numpy(), simulation.run("Qsca").magnitude, rtol=1e-12)


def test_zero_core_and_uninitialized_coefficients():
    """Reject missing core geometry and access before a source is available."""
    with pytest.raises(ValueError):
        ThreeLayerSphere(**{**parameters(), "core_diameter": 0 * ureg.nm})
    particle = ThreeLayerSphere(**parameters())
    with pytest.raises(RuntimeError, match="Initialize"):
        particle.compute_an_bn()
    with pytest.raises(IndexError):
        particle.get_coefficient(type="a", order=0)
