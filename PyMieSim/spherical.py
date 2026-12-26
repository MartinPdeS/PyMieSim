"""Coherent scattering by concentric layers and finite sphere clusters."""

from dataclasses import dataclass
import numpy as np
import plotly.graph_objects as go
from pint import Quantity
from PyMieSim.beam_shape import BeamShapeCoefficients, _transverse_harmonics
from PyMieSim.cluster import SphereCluster
from PyMieSim.fields import ElectromagneticFields
from PyMieSim.illumination import PlaneWaveSuperposition, VACUUM_LIGHT_SPEED, VACUUM_PERMEABILITY
from PyMieSim.mesh import _unit_mesh
from PyMieSim.single.scatterer import Sphere, CoreShell, ThreeLayerSphere, _excite, _layers, _radial
from PyMieSim.single.source import PlaneWave, GaussianPlaneWave, Gaussian
from PyMieSim.single.multipoles import Multipoles
from PyMieSim.units import ureg


@dataclass(frozen=True, kw_only=True)
class MultilayerSphere:
    """Concentric nonmagnetic layers ordered from the center outward.

    Parameters
    ----------
    radii : Quantity
        Strictly increasing outer radii with length units, shape (layers,).
    materials : sequence
        One refractive index or material model per layer.
    medium : float or medium model
        Positive real host refractive index.
    position : Quantity, optional
        Cartesian center with length units. Defaults to the origin.
    """

    radii: Quantity
    materials: tuple
    medium: object
    position: Quantity | None = None

    def __post_init__(self):
        radii = np.asarray(self.radii.m_as("m"))
        if (
            radii.ndim != 1
            or not radii.size
            or np.iscomplexobj(radii)
            or not np.isfinite(radii).all()
            or radii[0] <= 0
            or np.any(np.diff(radii) <= 0)
        ):
            raise ValueError("Layer radii must be finite, positive and strictly increasing.")
        if len(self.materials) != radii.size:
            raise ValueError("Provide one material per layer.")
        center = np.zeros(3) if self.position is None else np.asarray(self.position.m_as("m"))
        if center.shape != (3,) or np.iscomplexobj(center) or not np.isfinite(center).all():
            raise ValueError("Expected three finite Cartesian coordinates.")
        object.__setattr__(self, "position", center * ureg.m)
        object.__setattr__(self, "radii", radii * ureg.m)
        object.__setattr__(self, "materials", tuple(self.materials))


def _index(*, model, wavelength):
    """Evaluate an absolute complex index at the vacuum wavelength."""
    value = complex(model.get_refractive_index(wavelength) if hasattr(model, "get_refractive_index") else model)
    if not np.isfinite(value) or value == 0:
        raise ValueError("Expected a finite nonzero refractive index.")
    return value


class SphericalSolution:
    """Local regular and outgoing waves for a fixed source and particle geometry."""

    def __init__(self, *, source, scatterer, order=None, polar_samples=32, azimuth_samples=64):
        self.source, self.scatterer = source, scatterer
        if not isinstance(scatterer, (SphereCluster, Sphere, CoreShell, ThreeLayerSphere, MultilayerSphere)):
            raise ValueError("A spherical scatterer is required.")
        self.plane = isinstance(source, (PlaneWave, GaussianPlaneWave))
        particles = scatterer.particles if isinstance(scatterer, SphereCluster) else (scatterer,)
        self.centers, self.radii, self.indices = [], [], []
        host = _index(model=particles[0].medium, wavelength=source.wavelength)
        if host.imag or host.real <= 0:
            raise ValueError("A positive lossless host is required.")
        self.host = host.real
        self.k = 2 * np.pi * self.host / source.wavelength.m_as("m")
        self.admittance = self.host / (VACUUM_PERMEABILITY * VACUUM_LIGHT_SPEED)
        for particle in particles:
            if _index(model=particle.medium, wavelength=source.wavelength) != host:
                raise ValueError("All particles must share a common host index.")
            if isinstance(particle, Sphere):
                radii, materials = [particle.diameter.m_as("m") / 2], [particle.material]
            elif isinstance(particle, CoreShell):
                radii = np.cumsum([particle.core_diameter.m_as("m") / 2, particle.shell_thickness.m_as("m")])
                materials = [particle.core_material, particle.shell_material]
            elif isinstance(particle, ThreeLayerSphere):
                radii = np.cumsum(
                    [particle.core_diameter.m_as("m") / 2, particle.inner_shell_thickness.m_as("m"), particle.outer_shell_thickness.m_as("m")]
                )
                materials = [particle.core_material, particle.inner_shell_material, particle.outer_shell_material]
            elif isinstance(particle, MultilayerSphere):
                radii, materials = particle.radii.m_as("m"), particle.materials
            else:
                raise ValueError("A spherical scatterer is required.")
            self.radii.append(np.asarray(radii))
            self.centers.append(particle.position.m_as("m") if hasattr(particle, "position") else np.zeros(3))
            self.indices.append(np.array([_index(model=model, wavelength=source.wavelength) / host for model in materials]))
        self.centers = np.array(self.centers)
        x = self.k * max(r[-1] for r in self.radii)
        minimum = source.max_order if isinstance(source, BeamShapeCoefficients) else getattr(source, "_minimum_multipole_order", 1)
        if order is None:
            order = max(minimum, int(np.ceil(x + 4 * np.cbrt(x) + (2 if len(particles) > 1 else 10))))
        if not isinstance(order, int) or isinstance(order, bool) or not minimum <= order <= (15 if len(particles) > 1 else 50):
            raise ValueError("max_order must cover incident orders and be <=15 for coupled spheres or <=50 otherwise.")
        if len(particles) > 1 and 2 * order * (order + 2) * len(particles) > 2048:
            raise ValueError("Dense coupling exceeds 2048 unknowns. Reduce the order or number of particles.")
        self.order = order
        self.modes = [(n, m) for n in range(1, order + 1) for m in range(-n, n + 1)]
        self.degrees = np.array([n for n, m in self.modes])
        self.tables = [np.asarray(_layers(self.k * r, index, order)) for r, index in zip(self.radii, self.indices)]
        self.response = np.array([table[-1, self.degrees, 1::2] for table in self.tables])
        if self.plane:
            amplitude = source.amplitude.m_as("V/m") / (np.sqrt(self.host) if isinstance(source, GaussianPlaneWave) else 1)
            field = np.array([[*source.polarization.jones_vector, 0]]) * amplitude
            self.irradiance = self.admittance * np.sum(abs(field) ** 2) / 2
            source = PlaneWaveSuperposition(wavelength=source.wavelength, directions=[[0, 0, 1]], electric_fields=field * ureg.V / ureg.m)
        elif isinstance(source, Gaussian):
            source = PlaneWaveSuperposition.from_gaussian(
                source=source, medium_index=self.host, polar_samples=polar_samples, azimuth_samples=azimuth_samples
            )
        elif isinstance(source, BeamShapeCoefficients):
            if (polar_samples, azimuth_samples) == (32, 64):
                polar_samples = max(polar_samples, source.max_order + 1)
                azimuth_samples = max(azimuth_samples, 2 * source.max_order + 1)
            source = source.to_plane_wave_superposition(polar_samples=polar_samples, azimuth_samples=azimuth_samples)
        if not isinstance(source, PlaneWaveSuperposition):
            raise ValueError("Expected a monochromatic source.")
        if not np.isclose(getattr(source, "_gaussian_medium_index", self.host), self.host, rtol=0, atol=1e-14):
            raise ValueError("Gaussian host index mismatch.")
        self.spectrum = source
        self.incident = np.empty_like(self.response)
        for i, center in enumerate(self.centers):
            if isinstance(self.source, BeamShapeCoefficients) and not center.any():
                self.incident[i] = np.array(
                    [[self.source.electric.get(key, 0), self.source.magnetic.get(key, 0)] for key in self.modes]
                ) * self.source.amplitude.m_as("V/m")
                continue
            phase = np.exp(1j * self.k * (source.directions @ center))
            local = PlaneWaveSuperposition(
                wavelength=source.wavelength, directions=source.directions, electric_fields=source.electric_fields * phase[:, None]
            )
            coefficients = BeamShapeCoefficients.from_plane_wave_superposition(source=local, max_order=order)
            self.incident[i] = [[coefficients.electric[key], coefficients.magnetic[key]] for key in self.modes]
        self.exciting = self.incident
        self.residual = None
        if len(particles) > 1:
            values, self.residual = _excite(self.k * self.centers, self.incident.ravel(), self.response.ravel(), order)
            self.exciting = np.asarray(values).reshape(self.incident.shape)
        self.outgoing = self.exciting * self.response
        self.scale = self.admittance / (2 * self.k**2)
        extinction = -self.scale * np.vdot(self.incident, self.outgoing).real
        absorption = -self.scale * np.vdot(self.exciting + self.outgoing, self.outgoing).real
        scattering = self.scale * np.vdot(self.outgoing, self.outgoing).real if len(particles) == 1 else extinction - absorption
        self.measures = dict(Psca=scattering * ureg.W, Pabs=absorption * ureg.W, Pext=extinction * ureg.W)
        if self.plane and self.irradiance > 0:
            for suffix in ("sca", "abs", "ext"):
                area = self.measures["P" + suffix].magnitude / self.irradiance
                self.measures["C" + suffix] = area * ureg.m**2
                if len(particles) == 1:
                    self.measures["Q" + suffix] = area / (np.pi * self.radii[0][-1] ** 2) * ureg.dimensionless

    def multipoles(self):
        """Return plane-wave coefficients for a single concentric sphere."""
        if not self.plane or len(self.tables) != 1:
            raise ValueError("Plane-wave efficiencies require one sphere and a plane wave.")
        table = self.tables[0][-1, 1:]
        radius = self.radii[0][-1]
        return Multipoles(
            orders=np.arange(1, self.order + 1),
            electric=-table[:, 1],
            magnetic=-table[:, 3],
            size_parameter=self.k * radius,
            geometric_cross_section=np.pi * radius**2 * ureg.m**2,
        )

    def layer_absorption(self):
        """Return absorbed power in W per layer by differencing radial Poynting fluxes."""
        if len(self.tables) != 1:
            raise ValueError("Layer absorption requires a single particle.")
        flux = [0.0]
        for layer, radius in enumerate(self.radii[0]):
            index = self.indices[0][layer]
            radial = np.asarray(_radial(self.k * radius * index, self.order, layer > 0))[self.degrees]
            wave = self.tables[0][layer, self.degrees].reshape(-1, 2, 2) * self.exciting[0, :, :, None]
            value = (wave * radial[:, None, ::2]).sum(axis=-1)
            slope = (wave * radial[:, None, 1::2]).sum(axis=-1)
            flow = -1j * slope[:, 0] * value[:, 0].conj() + 1j * value[:, 1] * slope[:, 1].conj()
            flux.append(radius**2 * self.admittance / 2 * (index.conjugate() * flow.sum()).real)
        return -np.diff(flux) * ureg.W

    def get_farfields(self, *, distance, sampling=None, phi=None, theta=None):
        """Project outgoing waves onto elevation and azimuth at distance in meters."""
        radius = distance.m_as("m")
        if not np.isscalar(radius) or not np.isfinite(radius) or radius <= 0:
            raise ValueError("A positive finite far-field distance is required.")
        mesh = None
        if sampling is not None:
            mesh = _unit_mesh(sampling)
            phi, theta = mesh.spherical_mesh.phi, mesh.spherical_mesh.theta
        p, t = phi.m_as("rad"), theta.m_as("rad")
        directions = np.stack((np.cos(p) * np.cos(t), np.cos(p) * np.sin(t), np.sin(p)), axis=-1)
        elevation = np.stack((-np.sin(p) * np.cos(t), -np.sin(p) * np.sin(t), np.cos(p)), axis=-1)
        azimuth = np.stack((-np.sin(t), np.cos(t), np.zeros_like(p)), axis=-1)
        field = np.zeros_like(directions, dtype=complex)
        phases = np.exp(-1j * self.k * (directions @ self.centers.T))
        for j, (n, m) in enumerate(self.modes):
            if not self.outgoing[:, j].any():
                continue
            tangent, transverse = _transverse_harmonics(order=n, azimuthal_order=m, directions=directions)
            amplitudes = phases @ self.outgoing[:, j]
            field += (-1j) ** (n + 1) * (amplitudes[..., 0, None] * tangent + amplitudes[..., 1, None] * transverse)
        field *= np.exp(1j * self.k * radius) / (self.k * radius)
        pair = tuple(np.sum(field * basis, axis=-1) * ureg.V / ureg.m for basis in (elevation, azimuth))
        return pair if mesh is None else (*pair, mesh)

    def energy_balance(self):
        """Compare integrated far-field power with extinction minus absorbed power."""
        extent = self.k * np.max(np.linalg.norm(self.centers - self.centers.mean(axis=0), axis=1))
        count = int(np.ceil(self.order + 2 * extent + 6))
        if count > 160:
            return None
        cosine, weight = np.polynomial.legendre.leggauss(count)
        phi, theta = np.meshgrid(np.arcsin(cosine), np.arange(2 * count) * np.pi / count)
        first, second = self.get_farfields(phi=phi * ureg.rad, theta=theta * ureg.rad, distance=1 * ureg.m)
        integral = self.admittance * np.pi / (2 * count) * np.sum((abs(first.magnitude) ** 2 + abs(second.magnitude) ** 2) * weight)
        absorption = self.layer_absorption().m_as("W").sum() if len(self.tables) == 1 else self.measures["Pabs"].magnitude
        extinction = self.measures["Pext"].magnitude
        return float(abs(integral + absorption - extinction) / max(abs(extinction), integral, np.finfo(float).tiny))

    def get_stokes(self, **kwargs):
        """Return peak-normalized intensity and fractional polarization."""
        first, second, *mesh = self.get_farfields(**kwargs)
        a, b = first.magnitude, second.magnitude
        intensity = abs(a) ** 2 + abs(b) ** 2
        cross = 2 * a * b.conj()
        values = [intensity / (intensity.max() or 1)]
        for term in (abs(a) ** 2 - abs(b) ** 2, cross.real, -cross.imag):
            values.append(np.divide(term, intensity, out=np.zeros_like(term), where=intensity > 0))
        return (*[value * ureg.dimensionless for value in values], *mesh)

    def fields(self, *, positions, kind):
        """Evaluate complex Cartesian E and H in each material and in the host."""
        if kind not in ("incident", "total", "scattered"):
            raise ValueError("Expected incident, total or scattered fields.")
        if not isinstance(positions, Quantity):
            raise TypeError("positions must have length units.")
        coordinates = np.asarray(positions.m_as("m"))
        if coordinates.ndim < 1 or coordinates.shape[-1] != 3 or np.iscomplexobj(coordinates) or not np.isfinite(coordinates).all():
            raise ValueError("Expected finite real positions of shape (..., 3).")
        # Bound radial tables and angular temporaries for volume plots.
        batch = max(512, 100000 // self.order)
        if coordinates.size > 3 * batch:
            flat = coordinates.reshape(-1, 3)
            electric, magnetic = np.empty_like(flat, dtype=complex), np.empty_like(flat, dtype=complex)
            for start in range(0, len(flat), batch):
                part = slice(start, start + batch)
                fields = self.fields(positions=flat[part] * ureg.m, kind=kind)
                electric[part] = fields.electric.magnitude
                magnetic[part] = fields.magnetic.magnitude
            return ElectromagneticFields(
                positions,
                electric.reshape(coordinates.shape) * ureg.V / ureg.m,
                magnetic.reshape(coordinates.shape) * ureg.A / ureg.m,
                kind,
                fields.boundaries,
            )
        incident = self.spectrum.incident_fields(positions=positions, medium_index=self.host)
        flat = coordinates.reshape(-1, 3)
        electric = incident.electric.m_as("V/m").reshape(-1, 3).copy()
        magnetic = incident.magnetic.m_as("A/m").reshape(-1, 3).copy()
        boundaries = tuple((center, r) for center, radii in zip(self.centers, self.radii) for r in radii)
        if kind == "incident":
            return ElectromagneticFields(positions, incident.electric, incident.magnetic, kind, boundaries)
        radii = np.linalg.norm(flat[:, None, :] - self.centers, axis=-1)
        outside = np.all(radii > np.array([r[-1] for r in self.radii]), axis=1)
        if kind == "scattered" and not outside.all():
            raise ValueError("Scattered fields require samples outside all particles.")
        if kind == "scattered":
            electric.fill(0)
            magnetic.fill(0)
        else:
            electric[~outside] = 0
            magnetic[~outside] = 0
        for i, center in enumerate(self.centers):
            for layer, index in enumerate([*self.indices[i], 1.0]):
                external = layer == len(self.radii[i])
                mask = outside if external else np.searchsorted(self.radii[i], radii[:, i]) == layer
                if not mask.any():
                    continue
                distance = radii[mask, i]
                directions = (flat[mask] - center) / np.where(distance == 0, 1, distance)[:, None]
                directions[distance == 0] = [0, 0, 1]
                arguments = self.k * index * distance
                unique, inverse = np.unique(arguments, return_inverse=True)
                radial = np.array([_radial(z, self.order, layer > 0) for z in unique])[inverse]
                e = np.zeros_like(directions, dtype=complex)
                h = np.zeros_like(e)
                for j, (n, m) in enumerate(self.modes):
                    wave = self.tables[i][layer, n].reshape(2, 2) * self.exciting[i, j, :, None]
                    if external:
                        wave[:, 0] = 0
                    if not wave.any():
                        continue
                    tangent, transverse, scalar = _transverse_harmonics(order=n, azimuthal_order=m, directions=directions, scalar=True)
                    value = radial[:, n, ::2] @ wave.T
                    slope = radial[:, n, 1::2] @ wave.T
                    ratio = np.divide(value, arguments[:, None], out=np.zeros_like(value), where=arguments[:, None] != 0)
                    if n == 1:
                        ratio[distance == 0] = wave[:, 0] / 3
                    normal = np.sqrt(n * (n + 1)) * scalar[:, None] * directions
                    e += value[:, 1, None] * transverse - 1j * (slope[:, 0, None] * tangent + ratio[:, 0, None] * normal)
                    h += value[:, 0, None] * transverse + 1j * (slope[:, 1, None] * tangent + ratio[:, 1, None] * normal)
                electric[mask] += e
                magnetic[mask] += h * index * self.admittance
        return ElectromagneticFields(
            positions,
            electric.reshape(coordinates.shape) * ureg.V / ureg.m,
            magnetic.reshape(coordinates.shape) * ureg.A / ureg.m,
            kind,
            boundaries,
        )

    def get_spf(self, *, sampling, distance):
        """Return the squared electric field on a full angular mesh."""
        first, second, mesh = self.get_farfields(sampling=sampling, distance=distance)
        return abs(first) ** 2 + abs(second) ** 2, mesh

    def plot_system(self, *, show=True):
        """Plot concentric interfaces in a meridional section in nm."""
        figure = go.Figure()
        angle = np.linspace(0, 2 * np.pi, 201)
        for center, radii in zip(self.centers, self.radii):
            for i, radius in enumerate(radii):
                figure.add_scatter(
                    x=(center[0] + radius * np.cos(angle)) * 1e9,
                    y=(center[2] + radius * np.sin(angle)) * 1e9,
                    mode="lines",
                    name=f"Layer {i + 1}",
                )
        figure.update_layout(template="plotly_white", xaxis_title="x (nm)", yaxis_title="z (nm)", yaxis_scaleanchor="x")
        if show:
            figure.show()
        return figure
