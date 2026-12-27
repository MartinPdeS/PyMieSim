"""Cross-check the large-sphere discrepancy by direct spherical Bessel evaluation."""

import numpy as np
from scipy.special import spherical_jn, spherical_yn


def efficiencies(*, x, index, orders, padding=None):
    """Return dimensionless Qsca and Qback for a nonmagnetic sphere in air.

    Parameters
    ----------
    x : float
        Size parameter. Use only for the moderate to large test cases here.
    index : complex
        Relative particle index with positive imaginary part for absorption.
    orders : int
        Last multipole included, starting at order one.

    padding : int, optional
        Use a downward logarithmic derivative recurrence with this many
        extra entries instead of direct internal Bessel derivatives.

    Returns
    -------
    tuple of float
        Scattering and backscattering efficiencies.
    """
    degree = np.arange(1, orders + 1)
    internal = index * x
    psi = x * spherical_jn(degree, x)
    derivative = spherical_jn(degree, x) + x * spherical_jn(degree, x, derivative=True)
    xi = psi + 1j * x * spherical_yn(degree, x)
    outgoing = derivative + 1j * (spherical_yn(degree, x) + x * spherical_yn(degree, x, derivative=True))
    inside = internal * spherical_jn(degree, internal)
    slope = spherical_jn(degree, internal) + internal * spherical_jn(degree, internal, derivative=True)
    if padding is not None:
        depth = max(orders, int(abs(internal))) + padding
        logarithmic = np.zeros(depth, dtype=complex)
        for order in range(depth - 1, 1, -1):
            ratio = order / internal
            logarithmic[order - 1] = ratio - 1 / (logarithmic[order] + ratio)
        inside = 1.0
        slope = logarithmic[degree]
    electric = (index * inside * derivative - psi * slope) / (index * inside * outgoing - xi * slope)
    magnetic = (inside * derivative - index * psi * slope) / (inside * outgoing - index * xi * slope)
    weight = 2 * degree + 1
    scattering = 2 * np.sum(weight * (abs(electric) ** 2 + abs(magnetic) ** 2)) / x**2
    back = abs(np.sum(weight * (-1.0) ** degree * (electric - magnetic))) ** 2 / x**2
    return float(scattering), float(back)


if __name__ == "__main__":
    for size in (100, 500, 1000):
        for loss in (0.0, 0.01):
            for extra in (40, 60, 80):
                print(size, loss, size + extra, efficiencies(x=size, index=1.5 + loss * 1j, orders=size + extra))

    for padding in (16, 32, 64):
        print(padding, efficiencies(x=500, index=1.5, orders=549, padding=padding))
