"""Complex electromagnetic field samples and interactive visualization."""

from dataclasses import dataclass
import numpy as np
import plotly.graph_objects as go
from pint import Quantity
from PyMieSim.units import ureg


@dataclass(frozen=True)
class ElectromagneticFields:
    """Cartesian peak phasors with time dependence ``exp(-i omega t)``.

    Parameters
    ----------
    positions : Quantity
        Positions, shape ``(..., 3)`` and length units.
    electric : Quantity
        Complex electric field in V/m, shape ``(..., 3)``.
    magnetic : Quantity
        Complex magnetic field strength in A/m, shape ``(..., 3)``.
    kind : str
        ``total``, ``incident``, or ``scattered``.
    boundaries : tuple
        Internal visualization metadata: pairs of center and radius in meters.
    """
    positions: Quantity
    electric: Quantity
    magnetic: Quantity
    kind: str
    boundaries: tuple = ()

    def plot(self, *, field: str = "electric", component: str = "magnitude", part: str = "magnitude", vectors: bool = False, phase: float = 0.0, quantity: str | None = None, reference: Quantity | None = None, color_range: tuple[float,float] | None = None, show: bool = True) -> go.Figure:
        """Plot field samples on a rectangular Cartesian plane.

        Parameters
        ----------
        field : str
            ``electric`` or ``magnetic``.
        component : str
            ``magnitude``, ``x``, ``y``, or ``z``. Magnitude is the norm of
            the complex vector, rather than a time-averaged intensity.
        part : str
            ``magnitude``, ``real``, ``imaginary``, or ``phase``. Phase is
            in radians and applies to an individual component.
        quantity : str, optional
            Select phase, real, imaginary, magnitude or intensity enhancement.
            Components such as Ex and Hy select both field and direction.
        reference : Quantity, optional
            Positive reference field amplitude for squared enhancement.
        color_range : tuple of float, optional
            Common lower and upper display limits in the plotted units.
        vectors : bool
            Overlay the instantaneous field projected onto the plotted plane.
        phase : float
            Time phase in radians for the vector overlay, using exp(-i phase).
        show : bool
            Display the figure when true.

        Returns
        -------
        plotly.graph_objects.Figure
            Interactive heatmap with particle interfaces overlaid.
        """
        if component in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"):
            field = "electric" if component[0] == "E" else "magnetic"
            component = component[1].lower()
        enhancement = quantity == "enhancement"
        if quantity is not None and not enhancement:
            part = quantity
        if enhancement and (part != "magnitude" or reference is None):
            raise ValueError("Enhancement requires a reference amplitude and magnitude.")
        if field not in {"electric", "magnetic"} or component not in {"magnitude", "x", "y", "z"} or part not in {"magnitude", "real", "imaginary", "phase"}:
            raise ValueError("Invalid field, component, or part.")
        if component == "magnitude" and part != "magnitude":
            raise ValueError("Select x, y, or z to plot a real part, imaginary part, or phase.")
        coordinates = np.asarray(self.positions.m_as("nanometer"))
        if coordinates.ndim != 3 or min(coordinates.shape[:2]) < 2:
            raise ValueError("Plotting requires a rectangular two-dimensional Cartesian grid.")
        varying = [i for i in range(3) if np.ptp(coordinates[..., i]) > 1e-10]
        if len(varying) != 2:
            raise ValueError("The grid must lie in an axis-aligned Cartesian plane.")
        column = next((i for i in varying if np.ptp(coordinates[0, :, i]) > 1e-10 and np.ptp(coordinates[:, 0, i]) < 1e-10), None)
        row = next((i for i in varying if np.ptp(coordinates[:, 0, i]) > 1e-10 and np.ptp(coordinates[0, :, i]) < 1e-10), None)
        if (
            column is None
            or row is None
            or not np.allclose(coordinates[..., column], coordinates[0, :, column][None, :], atol=1e-10)
            or not np.allclose(coordinates[..., row], coordinates[:, 0, row][:, None], atol=1e-10)
        ):
            raise ValueError("The plane must be a rectangular Cartesian grid.")
        quantity = self.electric if field == "electric" else self.magnetic
        units = "V/m" if field == "electric" else "A/m"
        values = quantity.m_as("volt/meter" if field == "electric" else "ampere/meter")
        if component == "magnitude":
            values = np.linalg.norm(values, axis=-1)
        else:
            values = values[..., "xyz".index(component)]
            values = {"magnitude": np.abs, "real": np.real, "imaginary": np.imag, "phase": np.angle}[part](values)
        label = "phase (rad)" if part == "phase" else f"{part} ({units})"
        if enhancement:
            amplitude = reference.m_as(units)
            if not np.isscalar(amplitude) or np.iscomplexobj(amplitude) or not np.isfinite(amplitude) or amplitude <= 0:
                raise ValueError("A finite positive reference amplitude is required.")
            values = (values / amplitude) ** 2
            label = "Squared field enhancement"
        fig = go.Figure(
            go.Heatmap(
                x=coordinates[0, :, column], y=coordinates[:, 0, row], z=values, colorscale="Twilight" if part == "phase" else "Viridis", colorbar={"title": label}
            )
        )
        if color_range is not None:
            low, high = color_range
            if not np.isfinite([low, high]).all() or low >= high:
                raise ValueError("Choose finite increasing color limits.")
            fig.update_traces(zmin=low, zmax=high)
        if vectors:
            if not np.isfinite(phase):
                raise ValueError("phase must be finite.")
            phasor = np.asarray(quantity.m_as("volt/meter" if field == "electric" else "ampere/meter"))
            projected = np.real(phasor[..., [column, row]] * np.exp(-1j * phase))
            peak = np.max(np.linalg.norm(projected, axis=-1))
            if peak > 0:
                stride = max(1, int(np.ceil(max(coordinates.shape[:2]) / 12)))
                x_step = np.min(np.abs(np.diff(coordinates[0, :, column])))
                y_step = np.min(np.abs(np.diff(coordinates[:, 0, row])))
                scale = 0.8 * stride * min(x_step, y_step) / peak
                for row_index in range(0, coordinates.shape[0], stride):
                    for column_index in range(0, coordinates.shape[1], stride):
                        dx, dy = projected[row_index, column_index] * scale
                        if dx != 0 or dy != 0:
                            x = coordinates[row_index, column_index, column]
                            y = coordinates[row_index, column_index, row]
                            fig.add_annotation(
                                x=x + dx / 2,
                                y=y + dy / 2,
                                ax=x - dx / 2,
                                ay=y - dy / 2,
                                xref="x",
                                yref="y",
                                axref="x",
                                ayref="y",
                                showarrow=True,
                                arrowhead=2,
                                arrowsize=0.8,
                                arrowwidth=1,
                                arrowcolor="white",
                                opacity=0.85,
                            )
        fixed = next(i for i in range(3) if i not in varying)
        for center, radius in self.boundaries:
            center = np.asarray(center) * 1e9
            radius *= 1e9
            distance = coordinates[0, 0, fixed] - center[fixed]
            if abs(distance) < radius:
                extent = np.sqrt(radius**2 - distance**2)
                fig.add_shape(
                    type="circle",
                    x0=center[column] - extent,
                    x1=center[column] + extent,
                    y0=center[row] - extent,
                    y1=center[row] + extent,
                    line={"color": "white", "width": 1.5},
                )
        fig.update_layout(
            title=f"{self.kind.capitalize()} {field} field", xaxis_title=f"{'xyz'[column]} (nm)", yaxis_title=f"{'xyz'[row]} (nm)", template="plotly_white"
        )
        fig.update_yaxes(scaleanchor="x", scaleratio=1)
        if show:
            fig.show()
        return fig

    def plot_streamlines(self, *, density=1.0, show=True):
        """Overlay projected time-averaged Poynting streamlines on a uniform plane."""
        figure = self.plot(show=False)
        grid = self.positions.m_as("nm")
        x, y = np.asarray(figure.data[0].x), np.asarray(figure.data[0].y)
        if any(len(axis) < 3 or not np.allclose(np.diff(axis), axis[1] - axis[0]) or axis[1] <= axis[0] for axis in (x, y)):
            raise ValueError("Streamlines require increasing, uniformly spaced axes.")
        column = np.argmax(abs(grid[0, 1] - grid[0, 0]))
        row = np.argmax(abs(grid[1, 0] - grid[0, 0]))
        flow = np.cross(self.electric.m_as("V/m"), self.magnetic.m_as("A/m").conj()).real / 2
        if not np.any(flow[..., [column, row]]):
            raise ValueError("No in-plane energy flow.")
        from plotly.figure_factory import create_streamline

        lines = create_streamline(x, y, flow[..., column], flow[..., row], density=density, line_color="white")
        figure.add_traces(lines.data)
        if show:
            figure.show()
        return figure

    def plot_isosurface(self, *, level: float, show=True):
        """Draw the electric magnitude at a specified level in V/m on a 3D grid."""
        grid = self.positions.m_as("nm")
        values = np.linalg.norm(self.electric.m_as("V/m"), axis=-1)
        if grid.ndim != 4 or min(grid.shape[:3]) < 2 or not values.min() < level < values.max():
            raise ValueError("Choose a 3D grid and an interior isosurface level in V/m.")
        figure = go.Figure(
            go.Isosurface(
                x=grid[..., 0].ravel(),
                y=grid[..., 1].ravel(),
                z=grid[..., 2].ravel(),
                value=values.ravel(),
                isomin=level,
                isomax=level,
                surface_count=1,
                caps=dict(x_show=False, y_show=False, z_show=False),
                showscale=False,
            )
        )
        figure.update_layout(template="plotly_white", scene=dict(aspectmode="data", xaxis_title="x (nm)", yaxis_title="y (nm)", zaxis_title="z (nm)"))
        if show:
            figure.show()
        return figure

    def animate(self, *, component="Ex", frames=32, show=True):
        """Animate a real Cartesian component over one optical period on a plane."""
        if not isinstance(frames, int) or frames < 3 or component not in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"):
            raise ValueError("Select a Cartesian component and at least three frames.")
        field = self.electric.m_as("V/m") if component[0] == "E" else self.magnetic.m_as("A/m")
        values = field[..., "xyz".index(component[1])]
        peak = float(np.max(abs(values))) or 1.0
        figure = self.plot(component=component, quantity="real", color_range=(-peak, peak), show=False)
        figure.update_traces(colorscale="RdBu")
        figure.frames = [
            go.Frame(data=[go.Heatmap(z=(values * np.exp(-1j * phase)).real)], traces=[0]) for phase in np.linspace(0, 2 * np.pi, frames, endpoint=False)
        ]
        figure.update_layout(
            updatemenus=[
                dict(
                    type="buttons",
                    buttons=[
                        dict(label="Play", method="animate", args=[None, dict(frame=dict(duration=60, redraw=True), transition=dict(duration=0))]),
                        dict(label="Pause", method="animate", args=[[None], dict(mode="immediate")]),
                    ],
                )
            ]
        )
        if show:
            figure.show()
        return figure


@dataclass(frozen=True)
class FieldConvergence:
    """Successive quadrature changes for focused electromagnetic fields.

    Parameters
    ----------
    resolutions : tuple of tuple of int
        Angular sample counts used for each field evaluation.
    fields : tuple of ElectromagneticFields
        Fields in the same order as the resolutions.
    electric_relative_change, magnetic_relative_change : numpy.ndarray
        L2 norms of successive complex-field differences divided by the norm
        of the finer result. If both fields are zero the relative change is
        zero; if only the finer field is zero it is infinite.

    Notes
    -----
    Small changes are a diagnostic, not an absolute error bound. Check enough
    resolutions and physically representative positions, especially near
    resonances or for highly displaced particles.
    """

    resolutions: tuple
    fields: tuple
    electric_relative_change: np.ndarray
    magnetic_relative_change: np.ndarray
