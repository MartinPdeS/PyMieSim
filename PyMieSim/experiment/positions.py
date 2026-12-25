"""Ordered paths of spherical particle centers for focused-beam experiments."""

from operator import index
import numpy as np
from pint import Quantity
from PyMieSim.units import ureg


def _lengths(value):
    """Read finite real lengths in meters before constructing a scan."""
    if not isinstance(value, Quantity):
        raise TypeError("Position coordinates require length units.")
    values = np.asarray(value.m_as("meter"))
    if values.dtype.kind not in "iuf" or not np.isfinite(values).all():
        raise ValueError("Position coordinates must be finite real lengths.")
    return values


def _position_rows(position):
    """Return one row per point, including for a single xyz triplet."""
    if isinstance(position, PositionSet):
        return position.coordinates
    rows = np.atleast_2d(_lengths(position))
    if rows.ndim != 2 or rows.shape[1] != 3 or not len(rows):
        raise ValueError("position must have shape (3,) or (N, 3) with N >= 1.")
    return ureg.Quantity(rows.copy(), "meter")


def _position_axis(points):
    """Label axial scans by their varying coordinate and other paths by row."""
    rows = points.magnitude
    varying = np.flatnonzero(np.any(rows != rows[0], axis=0))
    if varying.size == 1:
        component = varying[0]
        return {f"scatterer:{'xyz'[component]}": points[:, component]}
    return {"scatterer:position": np.arange(len(rows))}


class PositionSet:
    """An ordered sequence of particle centers relative to the Gaussian waist.

    Parameters
    ----------
    coordinates : pint.Quantity
        Cartesian lengths with shape (N, 3), or one point of shape (3,).
    """

    def __init__(self, *, coordinates: Quantity):
        self._coordinates = _position_rows(coordinates)

    @property
    def coordinates(self) -> Quantity:
        """Cartesian coordinates as an (N, 3) length quantity in visit order."""
        return self._coordinates.copy()

    @classmethod
    def line(cls, *, start: Quantity, stop: Quantity, samples: int):
        """Sample a straight segment including both endpoints.

        Parameters
        ----------
        start, stop : pint.Quantity
            Cartesian length vectors of shape (3,).
        samples : int
            Number of equally spaced points, at least two.

        Returns
        -------
        PositionSet
            Points ordered from start to stop.
        """
        start_m, stop_m = _lengths(start), _lengths(stop)
        if start_m.shape != (3,) or stop_m.shape != (3,) or index(samples) < 2:
            raise ValueError("line requires two xyz endpoints and at least two samples.")
        return cls(coordinates=np.linspace(start_m, stop_m, samples) * ureg.meter)

    @classmethod
    def circle(cls, *, radius: Quantity, samples: int, plane: str = "xy", center: Quantity | None = None):
        """Sample one revolution without repeating the initial point.

        Parameters
        ----------
        radius : pint.Quantity
            Positive scalar length.
        samples : int
            Number of equally spaced angles, at least three.
        plane : {"xy", "xz", "yz"}
            The angle increases from the first named axis toward the second.
        center : pint.Quantity, optional
            Cartesian center of the circle. Defaults to the beam waist.

        Returns
        -------
        PositionSet
            Points in increasing angular order.
        """
        radius_m = _lengths(radius)
        center_m = np.zeros(3) if center is None else _lengths(center)
        if radius_m.shape != () or radius_m <= 0 or center_m.shape != (3,):
            raise ValueError("circle requires a positive scalar radius and an xyz center.")
        if plane not in ("xy", "xz", "yz") or index(samples) < 3:
            raise ValueError("circle requires plane xy, xz, or yz and at least three samples.")
        angle = np.linspace(0, 2 * np.pi, samples, endpoint=False)
        points = np.broadcast_to(center_m, (samples, 3)).astype(float, copy=True)
        points[:, "xyz".index(plane[0])] += radius_m * np.cos(angle)
        points[:, "xyz".index(plane[1])] += radius_m * np.sin(angle)
        return cls(coordinates=points * ureg.meter)
