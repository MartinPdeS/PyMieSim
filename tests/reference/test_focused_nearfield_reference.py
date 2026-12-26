"""Independent boundary-system reference for focused spherical near fields."""

if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__]))

import numpy as np
import pytest
from scipy.special import lpmv, spherical_jn, spherical_yn
from PyMieSim import CoreShell, Gaussian, LeftCircular, PlaneWaveSuperposition, Simulation, Sphere, ureg


def radial_functions(*, order, argument):
    """Regular, irregular and outgoing radial waves and Riccati derivatives."""
    regular = spherical_jn(order, argument)
    irregular = spherical_yn(order, argument)
    regular_derivative = spherical_jn(order, argument, derivative=True) + regular / argument
    irregular_derivative = spherical_yn(order, argument, derivative=True) + irregular / argument
    return regular, irregular, regular + 1j * irregular, regular_derivative, irregular_derivative, regular_derivative + 1j * irregular_derivative


@pytest.mark.parametrize("coated", [False, True])
@pytest.mark.parametrize("scale,core_index,shell_index,center_nm,polarization", [
    (1.0, 1.65 + 0.02j, 1.45, (70, -45, 80), LeftCircular()),
    (1.3, 1.4 + 0.2j, 1.7 + 0.05j, (-100, 25, -50), 30 * ureg.degree),
    (0.65, 1.8, 1.35, (0, 0, 0), LeftCircular()),
])
def test_focused_nearfield_matches_independent_boundary_system(coated, scale, core_index, shell_index, center_nm, polarization):
    """Compare complex E and H in every region with independently solved interfaces.

    This test solves four tangential-boundary equations per multipole using
    SciPy radial functions and NumPy linear algebra, independently of native
    Mie and internal coefficient calculations. The same finite angular
    spectrum is used so the check isolates particle response, not quadrature.
    """
    wavelength = 620 * ureg.nm
    host_index = 1.33
    shell_index = shell_index if coated else core_index
    core_radius, outer_radius = 90e-9 * scale, 150e-9 * scale
    center = np.array(center_nm) * ureg.nm
    beam = Gaussian(wavelength=wavelength, waist=300 * ureg.nm, optical_power=1 * ureg.mW, polarization=polarization)
    spectrum = PlaneWaveSuperposition.from_gaussian(source=beam, medium_index=host_index, polar_samples=4, azimuth_samples=8)
    if coated:
        particle = CoreShell(core_diameter=180 * scale * ureg.nm, shell_thickness=60 * scale * ureg.nm, core_material=core_index, shell_material=shell_index, medium=host_index, max_order=12, position=center)
    else:
        particle = Sphere(diameter=300 * scale * ureg.nm, material=core_index, medium=host_index, max_order=12, position=center)
    relative_points = np.array([[30, 20, 10], [100, 25, -20], [220, -60, 80]]) * scale * ureg.nm
    points = center + relative_points
    simulation = Simulation(scatterer=particle, source=beam)
    actual = simulation.fields(positions=points, polar_samples=4, azimuth_samples=8)
    k0 = 2 * np.pi / wavelength.m_as("meter")
    radial_coefficients = []
    for order in range(1, 13):
        c = radial_functions(order=order, argument=k0 * core_index * core_radius)
        si = radial_functions(order=order, argument=k0 * shell_index * core_radius)
        so = radial_functions(order=order, argument=k0 * shell_index * outer_radius)
        h = radial_functions(order=order, argument=k0 * host_index * outer_radius)
        matrix_m = np.array([[c[0], -si[0], -si[1], 0], [core_index*c[3], -shell_index*si[3], -shell_index*si[4], 0], [0, so[0], so[1], -h[2]], [0, shell_index*so[3], shell_index*so[4], -host_index*h[5]]], dtype=complex)
        matrix_n = np.array([[c[3], -si[3], -si[4], 0], [core_index*c[0], -shell_index*si[0], -shell_index*si[1], 0], [0, so[3], so[4], -h[5]], [0, shell_index*so[0], shell_index*so[1], -host_index*h[2]]], dtype=complex)
        coefficients_m = np.linalg.solve(matrix_m, [0, 0, h[0], host_index*h[3]])
        coefficients_n = np.linalg.solve(matrix_n, [0, 0, h[3], host_index*h[0]])
        radial_coefficients.append((coefficients_m, coefficients_n))
    expected_e = np.zeros((len(points), 3), dtype=complex)
    expected_h = np.zeros_like(expected_e)
    for direction, ray in zip(spectrum.directions, spectrum.electric_fields.m_as("V/m")):
        reference = np.array([1., 0., 0.]) if abs(direction[0]) < 0.9 else np.array([0., 1., 0.])
        first = reference - direction * np.dot(reference, direction)
        first /= np.linalg.norm(first)
        second = np.cross(direction, first)
        frame = np.column_stack((first, second, direction))
        local_points = relative_points.m_as("meter") @ frame
        polarization = (ray @ frame[:, :2]) * np.exp(1j * k0 * host_index * np.dot(direction, center.m_as("meter")))
        for point_index, point in enumerate(local_points):
            radius = np.linalg.norm(point)
            if radius < core_radius:
                region, index = 0, core_index
            elif radius < outer_radius:
                region, index = 1, shell_index
            else:
                region, index = 2, host_index
            mu = point[2] / radius
            polar_angle = np.arccos(mu)
            azimuth = np.arctan2(point[1], point[0])
            st, ct = np.sin(polar_angle), np.cos(polar_angle)
            sp, cp = np.sin(azimuth), np.cos(azimuth)
            er = np.array([st*cp, st*sp, ct])
            et = np.array([ct*cp, ct*sp, -st])
            ep = np.array([-sp, cp, 0])
            argument = k0 * index * radius
            for order, (cm, cn) in enumerate(radial_coefficients, start=1):
                radial = radial_functions(order=order, argument=argument)
                if region == 0:
                    fm, dm = cm[0] * radial[0], cm[0] * radial[3]
                    fn, dn = cn[0] * radial[0], cn[0] * radial[3]
                elif region == 1:
                    fm, dm = cm[1] * radial[0] + cm[2] * radial[1], cm[1] * radial[3] + cm[2] * radial[4]
                    fn, dn = cn[1] * radial[0] + cn[2] * radial[1], cn[1] * radial[3] + cn[2] * radial[4]
                else:
                    fm, dm = radial[0] + cm[3] * radial[2], radial[3] + cm[3] * radial[5]
                    fn, dn = radial[0] + cn[3] * radial[2], radial[3] + cn[3] * radial[5]
                associated = lpmv(1, order, mu)
                previous = lpmv(1, order-1, mu) if order > 1 else 0.
                pi = -associated / st
                tau = -(order * mu * associated - (order + 1) * previous) / st
                pol_x, pol_y = polarization
                m_angular = (pol_x * cp + pol_y * sp) * pi * et + (-pol_x * sp + pol_y * cp) * tau * ep
                n_radial = (pol_x * cp + pol_y * sp) * order * (order + 1) * pi * st * er
                n_tangent = (pol_x * cp + pol_y * sp) * tau * et + (-pol_x * sp + pol_y * cp) * pi * ep
                factor = 1j**order * (2 * order + 1) / (order * (order + 1))
                field_e = factor * (fm * m_angular - 1j * (fn / argument * n_radial + dn * n_tangent))
                # Curl interchanges M/N and rotates the two azimuthal parities.
                h_m = (-pol_y * cp + pol_x * sp) * pi * et + (pol_y * sp + pol_x * cp) * tau * ep
                h_n_radial = (-pol_y * cp + pol_x * sp) * order * (order + 1) * pi * st * er
                h_n_tangent = (-pol_y * cp + pol_x * sp) * tau * et + (pol_y * sp + pol_x * cp) * pi * ep
                field_h = factor * index / (1.2566370614e-6 * 299792458) * (fn * h_m - 1j * (fm / argument * h_n_radial + dm * h_n_tangent))
                expected_e[point_index] += frame @ field_e
                expected_h[point_index] += frame @ field_h
    np.testing.assert_allclose(actual.electric.m_as("V/m"), expected_e, rtol=2e-8, atol=1e-8)
    np.testing.assert_allclose(actual.magnetic.m_as("A/m"), expected_h, rtol=2e-8, atol=1e-10)
