"""Public-API simulation setups shared by the Gaussian validation gallery and tests."""

import numpy as np
from PyMieSim import Gaussian, Simulation, Sphere, ureg


def lock_laven_intensities(*, angles_deg, in_plane):
    """Compute VV and VH squared amplitudes at signed angles around the yz plane.

    Parameters
    ----------
    angles_deg : array_like
        Scattering angles in degrees from +z toward +y.
    in_plane : bool
        Use the Fig. 2 in-plane displacement or the Fig. 4 transverse displacement.

    Returns
    -------
    vv, vh : numpy.ndarray
        Dimensionless squared co- and cross-polarized scattering amplitudes.
    """
    angles = np.asarray(angles_deg)
    # The paper locates the beam relative to the sphere. PyMieSim locates the sphere relative to the waist.
    source = Gaussian(
        wavelength=514.5 * ureg.nanometer, waist=20 * ureg.micrometer,
        optical_power=1 * ureg.milliwatt, polarization=0 * ureg.degree,
    )
    sphere = Sphere(diameter=86.6 * ureg.micrometer, material=1.33, medium=1.0,
                    position=([0, 40, 0] if in_plane else [40, 0, 0]) * ureg.micrometer)
    distance = 1 * ureg.meter
    elevation, azimuth = Simulation(source=source, scatterer=sphere).farfields(
        phi=np.where(angles <= 180, 90 - angles, angles - 270) * ureg.degree,
        theta=np.where(angles <= 180, 90, -90) * ureg.degree, distance=distance,
    ).electric
    # In the yz plane the azimuthal analyzer is parallel to x (up to sign).
    scale = 2 * np.pi * distance / (source.wavelength * source.amplitude)
    return abs((azimuth * scale).to("").magnitude)**2, abs((elevation * scale).to("").magnitude)**2


def probe_field_linecut(*, offsets_nm, waist_nm):
    """Estimate squared focal field components with a Rayleigh probe observed along +y.

    Parameters
    ----------
    offsets_nm : array_like
        Sphere x coordinates in the focal plane, in nanometers.
    waist_nm : float
        Gaussian waist parameter in nanometers.

    Returns
    -------
    numpy.ndarray
        Rows are x and z squared fields; columns follow the supplied offsets.
        Both rows are normalized to the on-axis squared x field.
    """
    source = Gaussian(
        wavelength=633 * ureg.nanometer, waist=waist_nm * ureg.nanometer,
        optical_power=1 * ureg.milliwatt, polarization=0 * ureg.degree,
    )
    offsets, indices = np.unique(np.r_[0., offsets_nm], return_inverse=True)
    intensities = []
    for offset in offsets:
        sphere = Sphere(
            diameter=2 * ureg.nanometer, material=1.5, medium=1.0,
            position=[offset, 0, 0] * ureg.nanometer,
        )
        elevation, azimuth = Simulation(source=source, scatterer=sphere).farfields(
            phi=[0] * ureg.degree, theta=[90] * ureg.degree, distance=1 * ureg.meter,
        ).electric
        intensities.append([abs(azimuth.m_as("V/m")[0])**2, abs(elevation.m_as("V/m")[0])**2])
    intensities = np.asarray(intensities)
    return intensities[indices[1:]].T / intensities[indices[0], 0]
