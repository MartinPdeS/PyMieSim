#!/usr/bin/env python
# -*- coding: utf-8 -*-

import numpy
from plotly.subplots import make_subplots
from plotly.graph_objects import Figure
from ._plotting import finish_figure
from typing import Optional, Sequence, Tuple
from PyMieSim.units import ureg


class S1S2:
    r"""
    Compute the S1 and S2 scattering amplitude functions for a spherical scatterer.

    The S1 and S2 parameters represent the scattering amplitudes for
    perpendicular and parallel polarizations of light, respectively.

    The formulas for \( S_1 \) and \( S_2 \) are:

    .. math::
        S_1 = \sum\limits_{n=1}^{n_{\text{max}}} \frac{2n+1}{n(n+1)} \left( a_n \pi_n + b_n \tau_n \right) \\
        S_2 = \sum\limits_{n=1}^{n_{\text{max}}} \frac{2n+1}{n(n+1)} \left( a_n \tau_n + b_n \pi_n \right)

    where:

    - :math:`a_n` and :math:`b_n`: Mie coefficients, which depend on the size, shape, and refractive index of the scatterer.
    - :math:`\pi_n` and :math:`\tau_n`: angular functions related to the
      incident and scattered fields.
    - :math:`n_{\text{max}}`: Maximum number of terms in the series, determined by the size parameter of the scatterer.

    These scattering amplitude functions are essential for calculating properties such as scattering phase functions, efficiencies, and angular distribution of scattered light.

    Parameters
    ----------
    setup : object
        Single-scatterer setup exposing ``get_s1s2``.
    sampling : int, optional
        Number of angular samples between :math:`-\pi` and :math:`\pi`.

    Attributes
    ----------
    phi : pint.Quantity
        Sampled angular coordinates in radians.
    S1, S2 : numpy.ndarray or pint.Quantity
        Complex scattering amplitudes for the two polarization components.

    Notes
    -----
    - The S1 and S2 parameters are central to Mie scattering theory and are used to derive many important scattering properties, such as intensity distributions and polarization effects.
    - The `sampling` parameter controls how finely the angular distribution is resolved. A higher value of `sampling` provides more detailed scattering information, which can be critical for accurately modeling the far-field pattern.

    Examples
    --------

    >>> s1s2 = simulation.s1s2(sampling=500)
    >>> print(s1s2.S1, s1s2.S2)

    """

    def __init__(self, setup, sampling: int = 200, *, angles=None):
        """
        Initialize the S1/S2 far-field representation.

        Parameters
        ----------
        setup
            Scattering setup used to compute the amplitude functions.
        sampling
            Number of angular samples spanning :math:`[-\\pi, \\pi]`.
        """
        self.setup = setup
        self.sampling = sampling
        if angles is None:
            self.phi = numpy.linspace(-numpy.pi, numpy.pi, self.sampling) * ureg.radian
        else:
            if not hasattr(angles, "to"):
                raise TypeError("angles must have angular units.")
            values = numpy.atleast_1d(angles.to(ureg.radian).magnitude)
            if values.ndim != 1 or values.size == 0:
                raise ValueError("angles must be a nonempty scalar or one-dimensional quantity.")
            self.phi = values * ureg.radian
            self.sampling = len(values)

        self.S1, self.S2 = self.setup.get_s1s2(
            angles=self.phi
        )

    @property
    def amplitudes(self):
        """Complex ``(S1, S2)`` amplitude functions in the native convention."""
        return self.S1, self.S2

    def plot(
        self,
        figure_size: Tuple[float, float] = (12, 5),
        titles: Sequence[str] = ("S₁ parameter", "S₂ parameter"),
        tight_layout: bool = True,
        save_as: Optional[str] = None,
        show: bool = True,
        ylim: Optional[Tuple[float, float]] = None,
        style=None,
    ) -> Figure:
        """
        Plot the S1 and S2 scattering amplitudes on polar subplots.

        Parameters
        ----------
        figure_size
            Width and height in hundreds of pixels.
        titles
            Two subplot titles applied to the S1 and S2 panels.
        tight_layout
            If True, reduce outer margins.
        save_as
            HTML path or static image path (requires Kaleido for images).
        show
            If True, display the figure with ``figure.show()``.
        ylim
            Optional radial limits applied to both polar subplots.
        style
            Plotly template applied while creating the figure. If omitted, the
            active Plotly template is used.

        Returns
        -------
        Figure
            Figure containing the two polar amplitude plots.
        """
        if len(titles) != 2:
            raise ValueError("titles must contain exactly two entries for the S1 and S2 subplots")

        figure = make_subplots(rows=1, cols=2, specs=[[{"type": "polar"}] * 2], subplot_titles=titles)
        for column, amplitude in enumerate((self.S1, self.S2), 1):
            figure.add_scatterpolar(
                theta=self.phi.m_as("degree"),
                r=numpy.abs(getattr(amplitude, "magnitude", amplitude)),
                mode="lines",
                fill="toself",
                row=1,
                col=column,
            )
        figure.update_polars(radialaxis=dict(range=ylim, showticklabels=False))
        figure.update_layout(width=100 * figure_size[0], height=100 * figure_size[1], showlegend=False)
        return finish_figure(figure=figure, show=show, save_as=save_as, style=style, tight_layout=tight_layout)
