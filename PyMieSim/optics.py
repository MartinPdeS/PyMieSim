"""Ideal, spatially uniform polarization optics in the photodiode collection basis."""

from dataclasses import dataclass
from typing import ClassVar
import numpy as np
from pint import Quantity
from PyMieSim.units import ureg, validate_quantity


@dataclass(frozen=True, kw_only=True, eq=False)
class _Element:
    """An oriented element with a fixed complex transmission on its second axis."""

    angle: Quantity
    name: str | None = None
    _prefix: ClassVar[str]
    _transmission: ClassVar[complex]


class LinearPolarizer(_Element):
    """Transmit the field along the selected axis.

    Parameters
    ----------
    angle : pint.Quantity
        Transmission axis from detector vertical toward horizontal. Scalar
        angle or one-dimensional angle array for a detector set.
    name : str, optional
        Unique axis label. Defaults to linear_polarizer_0, then _1, etc.
    """

    _prefix = "linear_polarizer"
    _transmission = 0j


class QuarterWavePlate(_Element):
    """Delay the slow axis by a quarter wave (Jones factor +i).

    Parameters
    ----------
    angle : pint.Quantity
        Fast axis from detector vertical toward horizontal. Scalar
        angle or one-dimensional angle array for a detector set.
    name : str, optional
        Unique axis label. Defaults to quarter_wave_plate_0, then _1, etc.
    """

    _prefix = "quarter_wave_plate"
    _transmission = 1j


class HalfWavePlate(_Element):
    """Delay the slow axis by half a wave (Jones factor -1).

    Parameters
    ----------
    angle : pint.Quantity
        Fast axis from detector vertical toward horizontal. Scalar
        angle or one-dimensional angle array for a detector set.
    name : str, optional
        Unique axis label. Defaults to half_wave_plate_0, then _1, etc.
    """

    _prefix = "half_wave_plate"
    _transmission = -1 + 0j


def _resolve_path(*, optics, target_size=None):
    """Return detector-local names, radians and orthogonal Jones factors.

    Parameters
    ----------
    optics : list or tuple
        Elements in propagation order.
    target_size : int, optional
        Broadcast scalar angles to this many paired rows. Omit for Cartesian axes.

    Returns
    -------
    list of tuple
        One name, angle vector and complex transmission per element.
    """
    if not isinstance(optics, (list, tuple)):
        raise TypeError("optics must be a list or tuple in propagation order")
    counts: dict[str, int] = {}
    names = set()
    path = []
    for element in optics:
        if not isinstance(element, (LinearPolarizer, QuarterWavePlate, HalfWavePlate)):
            raise TypeError("Expected a LinearPolarizer, QuarterWavePlate or HalfWavePlate")
        prefix = element._prefix
        index = counts.get(prefix, 0)
        counts[prefix] = index + 1
        name = element.name if element.name is not None else f"{prefix}_{index}"
        if not isinstance(name, str) or not name.strip() or ":" in name:
            raise ValueError("Optical element names must be nonempty strings without ':'")
        if name in names:
            raise ValueError(f"Duplicate optical element name {name!r}")
        names.add(name)
        validate_quantity(element.angle, unit="radian", registry=ureg, name=f"{name}.angle")
        angles = np.atleast_1d(element.angle.to("radian").magnitude)
        if angles.ndim != 1 or not angles.size or angles.dtype.kind not in "iuf":
            raise ValueError(f"{name}.angle requires a finite real scalar or nonempty 1D array")
        if target_size is not None:
            if angles.size not in (1, target_size) or target_size < 1:
                raise ValueError(f"{name}.angle must contain one or {target_size} angles")
            angles = np.broadcast_to(angles, (target_size,))
        path.append((name, angles.tolist(), element._transmission))
    return path
