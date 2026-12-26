"""Independent boundary projection for a displaced, absorbing sphere dimer."""

if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__]))

import numpy as np
from scipy.special import sph_harm_y, spherical_jn, spherical_yn
from PyMieSim import PlaneWave, Simulation, Sphere, SphereCluster, ureg


def test_dimer_boundary_projection():
    """Solve directly for internal and outgoing fields without translating waves."""
    centers = np.array([[0.0, 0.0, 0.0], [190.0, 100.0, 80.0]])
    radii = [80.0, 50.0]
    indices = [1.5 + 0.05j, 1.7 + 0.02j]
    host = 1.2
    k = 2 * np.pi / 500
    source = PlaneWave(wavelength=500 * ureg.nm, polarization=23 * ureg.degree, amplitude=1 * ureg.V / ureg.m)
    particles = [
        Sphere(diameter=2 * r * ureg.nm, material=index, medium=host, position=center * ureg.nm)
        for center, r, index in zip(centers, radii, indices)
    ]
    cluster = SphereCluster(particles=particles)
    order = 3
    simulation = Simulation(source=source, scatterer=cluster, max_order=order)
    modes = [(n, m) for n in range(1, order + 1) for m in range(-n, n + 1)]

    def waves(*, points, index, outgoing):
        """Return E and impedance-scaled H basis waves at relative points in nm."""
        radius = np.linalg.norm(points, axis=1)
        normal = points / radius[:, None]
        theta = np.arccos(normal[:, 2])
        phi = np.arctan2(normal[:, 1], normal[:, 0])
        azimuth = np.column_stack((-np.sin(phi), np.cos(phi), np.zeros_like(phi)))
        polar = np.cross(azimuth, normal)
        argument = k * index * radius
        electric, magnetic, tangents = [], [], []
        for n, m in modes:
            scalar, gradient = sph_harm_y(n, m, theta, phi, diff_n=1)
            tangent = (gradient[:, 0, None] * polar + (gradient[:, 1] / np.sin(theta))[:, None] * azimuth) / np.sqrt(n * (n + 1))
            transverse = np.cross(normal, tangent)
            tangents.extend([tangent, transverse])
            z = spherical_jn(n, argument)
            slope = spherical_jn(n, argument, derivative=True)
            if outgoing:
                z = z + 1j * spherical_yn(n, argument)
                slope = slope + 1j * spherical_yn(n, argument, derivative=True)
            regular = z[:, None] * transverse
            curl = (slope + z / argument)[:, None] * tangent + (np.sqrt(n * (n + 1)) * scalar * z / argument)[:, None] * normal
            electric.extend([-1j * curl, regular])
            magnetic.extend([index * regular, 1j * index * curl])
        return np.array(electric), np.array(magnetic), np.array(tangents)

    mu, weight = np.polynomial.legendre.leggauss(16)
    angle = np.arange(32) * np.pi / 16
    x, y, z = np.broadcast_arrays(np.sqrt(1 - mu[:, None] ** 2) * np.cos(angle), np.sqrt(1 - mu[:, None] ** 2) * np.sin(angle), mu[:, None])
    normals = np.stack((x, y, z), axis=-1).reshape(-1, 3)
    weights = np.repeat(weight, 32) * np.pi / 16
    rows, rhs = [], []
    for i, center in enumerate(centers):
        points = center + radii[i] * normals
        inside = waves(points=points - center, index=indices[i], outgoing=False)
        exterior = [waves(points=points - origin, index=host, outgoing=True) for origin in centers]
        polar = np.deg2rad(23)
        electric = np.exp(1j * k * host * points[:, 2, None]) * np.array([np.cos(polar), np.sin(polar), 0])
        magnetic = host * np.cross([0, 0, 1], electric)
        project = (inside[2].conj() * weights[None, :, None]).reshape(2 * len(modes), -1)
        for component, incident in enumerate([electric, magnetic]):
            blocks = [basis[component] for basis in exterior] + [
                -inside[component] if j == i else np.zeros_like(inside[component]) for j in range(2)
            ]
            rows.append(project @ np.vstack(blocks).reshape(8 * len(modes), -1).T)
            rhs.append(-project @ incident.ravel())
    matrix = np.vstack(rows)
    scale = np.linalg.norm(matrix, axis=0)
    coefficients = (np.linalg.solve(matrix / scale, np.concatenate(rhs)) / scale).reshape(4, -1)
    points = np.array([[290.0, -30.0, 127.0], [-55.0, 180.0, 96.0], [20.0, 30.0, 17.0], [195.0, 120.0, 93.0]])
    expected = np.zeros((2, 4, 3), complex)
    for i, center in enumerate(centers):
        for j, (subset, index, outgoing) in enumerate([(slice(0, 2), host, True), (slice(i + 2, i + 3), indices[i], False)]):
            basis = waves(points=points[subset] - center, index=index, outgoing=outgoing)
            expected[:, subset] += np.einsum("m,cmij->cij", coefficients[i + 2 * j], basis[:2])
    scattered = simulation.fields(positions=points[:2] * ureg.nm, kind="scattered")
    internal = simulation.fields(positions=points[2:] * ureg.nm)
    for component, field in enumerate(["electric", "magnetic"]):
        actual = np.vstack([getattr(sample, field).magnitude for sample in (scattered, internal)])
        if component:
            actual *= 1.2566370614e-6 * 299792458
        np.testing.assert_allclose(actual, expected[component], rtol=3e-9, atol=2e-11)
