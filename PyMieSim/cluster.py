"""Geometry and visualization of non-overlapping spherical particle clusters."""

import numpy as np
import plotly.graph_objects as go
from PyMieSim.single.scatterer import Sphere


class SphereCluster:
    """Geometry of non-overlapping spheres, with a Plotly visualization.

    Parameters
    ----------
    particles : sequence of Sphere
        Spheres with Cartesian ``position`` and diameter in length units.
        Touching is permitted; overlapping interiors are rejected.

    Notes
    -----
    Use as a ``Simulation`` scatterer to solve the coupled spherical waves.
    Check convergence carefully for near-contact particles.
    """

    def __init__(self, *, particles):
        self.particles = tuple(particles)
        if not self.particles or any(not isinstance(particle, Sphere) for particle in self.particles):
            raise ValueError("particles must be a nonempty sequence of Sphere objects.")
        positions = np.array([particle.position.m_as("meter") for particle in self.particles])
        radii = np.array([particle.diameter.m_as("meter") / 2 for particle in self.particles])
        if not np.all(np.isfinite(positions)) or not np.all(np.isfinite(radii)) or np.any(radii <= 0):
            raise ValueError("Particle positions and positive diameters must be finite.")
        for first in range(len(self.particles)):
            for second in range(first + 1, len(self.particles)):
                distance = np.linalg.norm(positions[first] - positions[second])
                if distance < radii[first] + radii[second]:
                    raise ValueError(f"Spheres {first} and {second} overlap.")

    def plot(self, *, show: bool = True) -> go.Figure:
        """Plot the particle geometry in nanometres using Plotly.

        Parameters
        ----------
        show : bool
            Display the interactive figure when true.

        Returns
        -------
        plotly.graph_objects.Figure
            A 3D geometry plot; it does not represent a calculated field.
        """
        phi, theta = np.meshgrid(np.linspace(0, 2 * np.pi, 61), np.linspace(0, np.pi, 31))
        figure = go.Figure()
        for index, particle in enumerate(self.particles):
            center = np.asarray(particle.position.m_as("nanometer"))
            radius = particle.diameter.m_as("nanometer") / 2
            x = center[0] + radius * np.sin(theta) * np.cos(phi)
            y = center[1] + radius * np.sin(theta) * np.sin(phi)
            z = center[2] + radius * np.cos(theta)
            color = "#168aab" if index % 2 == 0 else "#5c68b3"
            figure.add_surface(x=x, y=y, z=z, surfacecolor=np.zeros_like(x), colorscale=[[0, color], [1, color]],
                               showscale=False, name=f"Sphere {index + 1}", hovertemplate=f"Sphere {index + 1}<br>x=%{{x:.1f}} nm<br>y=%{{y:.1f}} nm<br>z=%{{z:.1f}} nm<extra></extra>",
                               lighting=dict(ambient=0.55, diffuse=0.8, specular=0.35, roughness=0.55), showlegend=True)
        figure.update_layout(title="Sphere cluster geometry", scene=dict(xaxis_title="x (nm)", yaxis_title="y (nm)", zaxis_title="z (nm)", aspectmode="data", camera=dict(eye=dict(x=2.0, y=2.0, z=1.5))),
                             template="plotly_white", margin=dict(l=0, r=0, b=0, t=55))
        if show:
            figure.show()
        return figure
