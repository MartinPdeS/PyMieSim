Theory
======

Lorenz-Mie Theory (LMT)
-----------------------

.. note::

  **Lorenz-Mie Theory** (LMT) provides the exact solution for the scattering of a plane wave by a spherical or cylindrical scatterer. The solution is expressed as an infinite summation, which is truncated in practical applications. PyMieSim solves these equations to retrieve several key scattering properties, such as scattering efficiencies and far-field intensities.

.. toctree::
   :maxdepth: 1

   scattering-efficiency

From theory to constructor arguments
------------------------------------

For a homogeneous sphere in a real-index surrounding medium, use:

.. list-table:: Symbols and public API
   :header-rows: 1
   :widths: 22 38 40

   * - Symbol
     - Meaning
     - API argument or output
   * - :math:`\lambda_0`
     - Vacuum wavelength, with length units
     - ``wavelength`` on the incident source
   * - :math:`d=2r`
     - Sphere diameter, with length units
     - ``Sphere(diameter=...)``
   * - :math:`n_p`
     - Particle refractive index, possibly complex
     - ``Sphere(material=...)``; a number or material model
   * - :math:`n_m`
     - Surrounding medium refractive index
     - ``Sphere(medium=...)``
   * - :math:`M=n_p/n_m`
     - Relative index used by the Mie coefficients
     - Computed from ``material`` and ``medium``; supply absolute indices
   * - :math:`x=\pi d n_m/\lambda_0`
     - Size parameter, dimensionless
     - ``simulation.run(Measure.SIZE_PARAMETER)``
   * - :math:`A=\pi d^2/4`
     - Projected sphere area
     - ``simulation.run(Measure.CROSS_SECTION)``

The wavelength in the coefficient equations below is the **medium wavelength**
:math:`\lambda=\lambda_0/n_m`. Pass the vacuum wavelength to the API; do not
rescale it yourself. Material models are also evaluated at the vacuum wavelength.
For core-shell particles, distinguish core diameter from shell thickness using
the :doc:`constructor reference <code/single>`.

Angles and coordinates
----------------------

.. figure:: _static/scattering_coordinates.svg
   :alt: Incident light along positive z and a scattered ray at angle alpha in the x-z plane.
   :width: 760

   Scattering angle :math:`\alpha` is measured from the incident direction.
   Zero is forward scattering and :math:`\pi` is backward scattering.

``Simulation.s1s2(angles=...)`` accepts unit-bearing scattering angles
:math:`\alpha`, for example ``[0, 90, 180] * ureg.degree``. Polarization angle
sets the incident transverse polarization; it is a separate constructor input.

Angular field APIs use ``phi`` and ``theta`` rather than the one-dimensional
scattering angle. In the native ``Spherical`` coordinate conversion,
:math:`\theta` is azimuth in the x-y plane and :math:`\phi` is elevation:

.. math::

   x_c=r\cos\phi\cos\theta,\qquad
   y_c=r\cos\phi\sin\theta,\qquad z_c=r\sin\phi.

The returned components use unit vectors pointing toward increasing elevation
and increasing azimuth, respectively:

.. math::

   \hat e_\phi=(-\sin\phi\cos\theta,-\sin\phi\sin\theta,\cos\phi),
   \qquad \hat e_\theta=(-\sin\theta,\cos\theta,0).

These are the negatives of the conventional polar-angle unit vector and the
oppositely directed azimuth vector sometimes used in scattering-plane formulas.
Thus the polar angle from positive z is :math:`\alpha=\pi/2-\phi`.
For a sphere, :math:`S_2` multiplies the incident polarization parallel to
the scattering plane (the elevation field), and :math:`S_1` multiplies the
perpendicular polarization (the azimuth field). The outgoing radial factor
is :math:`e^{ik_m r}/(ik_m r)`, where :math:`k_m=2\pi n_m/\lambda_0` and the
time dependence is :math:`e^{-i\omega t}`.
Use the returned mesh for structured field arrays: plotting helpers and
structured meshes can use their own angular layout. Do not substitute a
``s1s2`` scattering-angle vector directly for a field mesh coordinate.
Detector ``phi_offset`` and ``gamma_offset`` orient the acceptance cone;
use ``simulation.plot_system()`` to inspect its orientation.

Normalization and physical meaning
----------------------------------

For spheres, efficiencies satisfy :math:`C_i=Q_i A`; ``Qsca`` and ``Qext`` are
not fractions of incident source power and can exceed one. Cross sections
carry area units. Infinite-cylinder cross sections use the backend's cylinder
normalization; do not apply the sphere projected-area formula to them.
``coupling`` is detector-collected power in watts for the configured source.
The detector converts peak electric-field amplitudes to cycle-averaged
irradiance using :math:`n_m \epsilon_0 c |E|^2 / 2` in a lossless medium.

A plot of field magnitude, squared field magnitude, or a normalized angular
pattern has different units and normalization. In particular, the SPF surface
representation is not automatically a probability density whose solid-angle
integral equals one. The :ref:`phase-function example
<sphx_glr_gallery_interpretation_phase_function_size_regimes.py>` explicitly
normalizes its unpolarized angular intensity by its solid-angle integral,
so its curves have units of inverse steradians. Consult :doc:`measures` for
integrated observables and the relevant API docstring for field units.

.. _gaussian-glmt:

Generalized Lorenz–Mie theory for a Gaussian beam
-------------------------------------------------

Generalized Lorenz–Mie theory (GLMT) expands the incident field in vector
spherical waves about the particle center. The expansion specifies how
strongly the beam drives each electric or magnetic multipole. For a
homogeneous sphere or concentric core-shell particle, the response is diagonal
in this basis. The ordinary Mie coefficients :math:`a_n` and :math:`b_n` still govern the particle response
at each order :math:`n`. See `the vector spherical wave expansion by Moreira et al. <https://arxiv.org/abs/1003.2392>`__.

In PyMieSim, :class:`~PyMieSim.single.source.Gaussian` models an unclipped
beam propagating along :math:`+z` in a lossless host. The sphere center
defaults to the beam waist. Use ``waist`` for the Gaussian envelope radius :math:`w_0`
(the paraxial :math:`1/e` field radius) and ``optical_power`` for the total
forward power :math:`P`. At tight focus the vector intensity profile can
depart from a Gaussian. :class:`~PyMieSim.single.source.GaussianPlaneWave`
uses a Gaussian peak irradiance to set the amplitude of a single incident
plane wave.

Incident angular spectrum
~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`\beta` be the angle between a constituent plane wave and
:math:`+z`. Its transverse wavenumber is :math:`k_\perp=k_m\sin\beta`,
where :math:`k_m=2\pi n_m/\lambda_0`. The Gaussian spectrum per unit
transverse-wavevector area is proportional to
:math:`\exp[-(w_0 k_\perp)^2/4]`. In the propagating forward hemisphere,
:math:`d^2k_\perp=k_m^2\cos\beta\,d\Omega`. With
:math:`\mu=\cos\beta`, the dimensionless spectral shape per unit solid
angle is therefore

.. math::

   A(\mu)=\mu\exp\!\left[-\frac{(k_m w_0)^2}{4}(1-\mu^2)\right],
   \qquad 0\leq\mu\leq1.

The input Jones vector is normalized to unit norm and rotated along each
direction's meridian to keep its electric field transverse to its wavevector.
The plane waves add coherently, with a common phase at the origin.

Beam-shape coefficients and power
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With the sphere at the waist, rotational symmetry of the spectrum and the transported transverse
polarization leave only azimuthal orders :math:`m=\pm1`. Averaging over the
incident azimuth gives the same real weight for both Mie channels at each
order. In the angular-function convention
:math:`\pi_n(\mu)=P_n'(\mu)` and
:math:`\tau_n(\mu)=\mu P_n'(\mu)-(1-\mu^2)P_n''(\mu)`, with
:math:`P_n` the Legendre polynomial, the projection factor and beam weight are

.. math::

   d^n_{1,1}(\beta) &= \frac{\pi_n(\mu)+\tau_n(\mu)}{n(n+1)}, \\
   g_n &= \frac{k_m w_0}{2}
          \frac{\displaystyle\int_0^1 A(\mu)d^n_{1,1}(\arccos\mu)\,d\mu}
               {\displaystyle\left[\int_0^1 A(\mu)^2\,d\mu\right]^{1/2}}.

The denominator follows from Parseval's identity for axial power. For a
unit Jones vector and electric field written as a solid-angle integral
with scalar spectrum :math:`C A(\mu)`, the integrated axial Poynting flux is

.. math::

   P=\left(\frac{2\pi}{k_m}\right)^2\frac{n_m\epsilon_0 c}{2}
     C^2\,2\pi\int_0^1 A(\mu)^2\,d\mu.

Writing the scattered fields relative to the paraxial reference field
:math:`E_{\mathrm{ref}}=\sqrt{4P/(\pi w_0^2 n_m\epsilon_0 c)}` gives the
prefactor :math:`k_m w_0/2` in :math:`g_n`. The source's public
``amplitude`` reports this reference with :math:`n_m=1`. At tight focus,
the actual on-axis field follows from the full angular spectrum.

Far fields and detector power
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a homogeneous sphere or a core-shell particle centered at the waist, the
Gaussian calculation replaces :math:`a_n,b_n` by :math:`g_n a_n,g_n b_n`.
The core-shell coefficients describe the concentric particle under plane-wave
illumination; the beam weights depend on the source and host, not the particle
layers. The core diameter and the radial shell thickness define an outer diameter
of ``core_diameter + 2 * shell_thickness``. Evaluate the angular functions at
:math:`\cos\alpha`, where :math:`\alpha` is the observation angle from
:math:`+z`. Apply the Jones projections and the common radial factor
:math:`E_{\mathrm{ref}}e^{ik_m r}/(ik_m r)` to obtain the complex transverse
fields in volts per meter. Detectors use these fields for coupling in watts.
The implementation evaluates the beam projection by Gauss–Legendre
quadrature and reuses the weights for the same source and host up to the
cached multipole order.

For a fixed multipole order, :math:`g_n\to1` as :math:`k_m w_0\to\infty`.
At equal reference field this gives the plane-wave angular pattern. At
fixed optical power the reference field also falls as :math:`1/w_0`.

For a sphere or core-shell particle at ``position``, a three-component length quantity
:math:`\mathbf r_0=(x,y,z)`, the solver coherently integrates the sphere's
rotated plane-wave responses over the incident angular spectrum. For an
incident direction :math:`\hat{\mathbf k}` and an observation direction
:math:`\hat{\mathbf s}`, each contribution acquires the phase

.. math::

   \exp\!\left[i k_m(\hat{\mathbf k}-\hat{\mathbf s})\cdot\mathbf r_0\right].

The incident part evaluates the beam at the displaced sphere, and the outgoing
part refers the scattered field to the fixed waist-centered observation frame.
The outgoing phase affects coherent mode overlaps. The radial distance is
measured from the waist and must be in the far field of the displaced sphere.
Displaced calculations perform quadrature for each observation direction and
cost more than centered calculations, especially for dense angular grids.
``Simulation.plot_system()`` is schematic and depicts the particle centered in
the beam even when the configured position is displaced.

Use ``Simulation.farfields()``, ``Simulation.spf()``, or a detector with
``simulation.run(Measure.COUPLING)`` for far-field observables, or
``Simulation.fields()`` for complex near fields. Both homogeneous spheres and
core-shell particles support displacement through ``Simulation`` and position
sweeps through ``PositionSet``. The plane-wave ``s1s2()`` interface and
plane-wave efficiencies are not defined for focused Gaussian illumination. See the :ref:`core-shell side-detector example
<sphx_glr_gallery_single_focused_gaussian_coreshell.py>`, the :ref:`homogeneous sphere side-detector example
<sphx_glr_gallery_single_focused_gaussian_coupling.py>`, the
:ref:`core-shell displacement scan
<sphx_glr_gallery_experiment_coreshell_focused_gaussian_displacement.py>`, and the
:ref:`normalized phase-function comparison
<sphx_glr_gallery_interpretation_focused_gaussian_phase_function.py>`.

The :ref:`displaced Gaussian scattering example
<sphx_glr_gallery_validation_glmt_displaced_gaussian_benchmarks.py>`
compares off-axis co- and cross-polarized scattering with Lock & Laven's
numerical GLMT curves. The :ref:`Gaussian focal-field example
<sphx_glr_gallery_validation_glmt_gaussian_focal_field.py>`
compares the incident field with Eismann & Banzer's experimental reconstruction.
It uses the transverse component to calibrate the waist, then predicts the
longitudinal component.

Key Relations Governing PyMieSim
--------------------------------

The following are some of the core relations used in PyMieSim to compute the scattered fields and related parameters.

.. math::
   S_1 &= \sum\limits_{n=1}^{n_{\text{max}}} \frac{2n+1}{n(n+1)} \left( a_n \pi_n + b_n \tau_n \right) \\[1.1em]
   S_2 &= \sum\limits_{n=1}^{n_{\text{max}}} \frac{2n+1}{n(n+1)} \left( a_n \tau_n + b_n \pi_n \right) \\[1.1em]
   \text{Fields} &= E_{\theta}(\phi, \theta) \hat{\theta} + E_{\phi}(\phi, \theta) \hat{\phi} \\[1.1em]
   \text{SPF} &= |E_{\parallel}(\phi, \theta)|^2 + |E_{\perp}(\phi, \theta)|^2

.. _mueller_scattering:

Stokes vectors and Mueller matrices
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A Stokes vector describes one beam. A Mueller matrix transforms incident
Stokes vectors into scattered ones. For ``Sphere``, ``CoreShell`` and
``ThreeLayerSphere``, use ``simulation.mueller_matrix()`` with a
``PlaneWave`` or the plane-wave approximation ``GaussianPlaneWave``.
The result excludes detector optics. Focused Gaussian beams and infinite
cylinders require different response models.

Use the local scattering plane for both vectors, with the parallel component
first. For incident laboratory fields :math:`(E_x,E_y)` at observation
azimuth :math:`\beta`, PyMieSim uses
:math:`E_\parallel=E_x\cos\beta+E_y\sin\beta` and
:math:`E_\perp=E_x\sin\beta-E_y\cos\beta`. The outgoing pair is
:math:`(E_\phi,E_\theta)`. For either pair the convention is

.. math::

   I &= |E_\parallel|^2 + |E_\perp|^2 \\
   Q &= |E_\parallel|^2 - |E_\perp|^2 \\
   U &= 2 \operatorname{Re}(E_\parallel E_\perp^*) \\
   V &= -2 \operatorname{Im}(E_\parallel E_\perp^*).

The existing ``stokes()`` display values scale intensity to its sampled
peak and divide Q, U and V by local intensity. Supply unnormalized components
with a common scale to ``response.apply(stokes=...)``. For example,
``[1, 0, 0, 0]`` represents unpolarized unit intensity. Rotate laboratory
Stokes vectors to the local basis before applying the response.

The scattering angle runs from forward (0°) to backward (180°). For the
dimensionless Mie response, with :math:`Z=S_2 S_1^*`,

.. math::

   M = \begin{pmatrix}
       A & B & 0 & 0 \\
       B & A & 0 & 0 \\
       0 & 0 & \operatorname{Re} Z & \operatorname{Im} Z \\
       0 & 0 & -\operatorname{Im} Z & \operatorname{Re} Z
   \end{pmatrix},\qquad
   A=\tfrac12(|S_2|^2+|S_1|^2),\quad B=\tfrac12(|S_2|^2-|S_1|^2).

Only M11, M12, M33 and M34 are stored. Accessing ``response.matrix``
expands them into a real array with units. The last three axes are angle,
output Stokes component and input Stokes component. Cartesian experiments
prepend the varying source and scatterer axes. Detector axes are omitted.

Choose a normalization using :math:`k_m=2\pi n_m/\lambda_0`.

* ``"mie"`` returns :math:`M`. For an incident irradiance Stokes vector,
  divide the transformed vector by :math:`(k_m r)^2` for far-field irradiance
  at distance :math:`r`.
* ``"differential_cross_section"`` returns :math:`M/k_m^2` in m²/sr.
  Integrating its first element over solid angle gives the scattering cross section.
* ``"phase_function"`` returns :math:`M/(k_m^2 C_{sca})` in inverse steradians.
  Its first element integrates to one over the full sphere.
* ``"relative"`` returns :math:`M/M_{11}` and discards absolute intensity.
  For unpolarized input the resulting M12 is signed Q/I.

Division by zero in either normalized response gives NaN. See the
:ref:`three-layer example <sphx_glr_gallery_single_mueller_matrix.py>` and
:ref:`coating sweep <sphx_glr_gallery_experiment_coreshell_mueller_coating.py>`.

Scattering Properties
---------------------

Several important properties of the scatterer can be computed using PyMieSim. These include:

- Scattering efficiency
- Extinction efficiency
- Absorption efficiency
- Back-scattering efficiency
- Forward scattering efficiency
- Backscattering-to-scattering efficiency ratio
- Radiation pressure efficiency
- Anisotropy factor :math:`g`

These properties are computed as follows:

.. math::
   &Q_{\text{sca}} = \frac{2}{x^2} \sum_{n=1}^{n_{\text{max}}} (2n+1)(|a_n|^2 + |b_n|^2) \\[1.1em]
   &Q_{\text{ext}} = \frac{2}{x^2} \sum_{n=1}^{n_{\text{max}}} (2n+1) \operatorname{Re}(a_n + b_n) \\[1.1em]
   &Q_{\text{abs}} = Q_{\text{ext}} - Q_{\text{sca}} \\[1.1em]
   &Q_{\text{back}} = \frac{1}{x^2} \left| \sum_{n=1}^{n_{\text{max}}} (2n+1)(-1)^n (a_n - b_n) \right|^2 \\[1.1em]
   &Q_{\text{forward}} = \frac{1}{x^2} \left| \sum_{n=1}^{n_{\text{max}}} (2n+1)(a_n + b_n) \right|^2 \\[1.1em]
   &Q_{\text{ratio}} = \frac{Q_{\text{back}}}{Q_{\text{sca}}} \\[1.1em]
   &Q_{\text{pr}} = Q_{\text{ext}} - g \cdot Q_{\text{sca}} \\[1.1em]
   &g = \frac{4}{Q_{\text{sca}} x^2} \left[ \sum_{n=1}^{n_{\text{max}}-1} \frac{n(n+2)}{n+1} \operatorname{Re}(a_n a_{n+1}^* + b_n b_{n+1}^*) + \sum_{n=1}^{n_{\text{max}}} \frac{2n+1}{n(n+1)} \operatorname{Re}(a_n b_n^*) \right]

For a sphere, :math:`g` is the signed average of :math:`\cos\alpha`
weighted by scattered intensity, with :math:`\alpha` measured from the
forward direction. It is negative for backward-biased scattering.

The cross-sectional areas can be computed as:

.. math::
   A_s &= \pi r^2 \\[1.1em]
   \sigma_i &= Q_i A_s

Where:
- :math:`r` is the sphere radius and :math:`A_s` its projected area.
- :math:`\sigma_{\text{sca}}`, :math:`\sigma_{\text{ext}}`, and :math:`\sigma_{\text{abs}}` are the scattering, extinction, and absorption cross-sections, respectively.

An and Bn Coefficients
----------------------

The Lorenz-Mie theory also defines the coefficients :math:`a_n` and :math:`b_n`, which characterize the scattered fields. These coefficients vary depending on the scatterer's geometry.

Sphere
~~~~~~

For a spherical scatterer, the :math:`a_n` and :math:`b_n` coefficients are given by:

.. math::
   a_n &= \frac{\mu_{\text{sp}} \Psi_n(x) \Psi_n'(Mx) - \mu M \Psi_n'(x) \Psi_n(Mx)}{\mu_{\text{sp}} \xi_n(x) \Psi_n'(Mx) - \mu M \xi_n'(x) \Psi_n(Mx)} \\[1.1em]
   b_n &= \frac{\mu M \Psi_n(x) \Psi_n'(Mx) - \mu_{\text{sp}} \Psi_n'(x) \Psi_n(Mx)}{\mu M \xi_n(x) \Psi_n'(Mx) - \mu_{\text{sp}} \xi_n'(x) \Psi_n(Mx)}

With:

- :math:`\psi_n` and :math:`\xi_n` being spherical Bessel and Hankel functions.
- :math:`M = \frac{k_{\text{sp}}}{k}` is the relative complex refractive index.
- :math:`x = \frac{\pi d}{\lambda}` is the size parameter.
- :math:`\lambda` is the wavelength in the surrounding medium.

**Note**: PyMieSim assumes :math:`\mu_{\text{sp}} = \mu` for now, but this may change in future updates.

Cylinder
~~~~~~~~

For a normally illuminated infinite cylinder of diameter :math:`d`, let
:math:`x=\pi d n_m/\lambda_0` and :math:`m=n_p/n_m`, where :math:`n_m`
is the host refractive index, :math:`n_p` is the cylinder refractive index,
and :math:`\lambda_0` is the vacuum wavelength supplied to the source.
The exterior and interior radial arguments at the boundary are :math:`x`
and :math:`mx`, respectively. The coefficients for electric fields
perpendicular and parallel to the cylinder axis are

.. math::
   a_n &= \frac{m J_n(mx) J_n'(x) - J_n'(mx) J_n(x)}{m J_n(mx) H_n'(x) - J_n'(mx) H_n(x)} \\[1.1em]
   b_n &= \frac{J_n(mx) J_n'(x) - m J_n'(mx) J_n(x)}{J_n(mx) H_n'(x) - m J_n'(mx) H_n(x)}

Here :math:`J_n` and :math:`H_n` are the cylindrical Bessel and first-kind
Hankel functions, respectively, and primes denote argument derivatives.

Core/Shell Sphere
~~~~~~~~~~~~~~~~~

For core/shell spheres, the coefficients :math:`a_n` and :math:`b_n` are given by more complex expressions:

.. math::
   a_n = \frac{\psi_n [\psi_n'(m_2 y) - A_n \chi_n'(m_2 y)] - m_2 \psi_n'(y) [\psi_n(m_2 y) - A_n \chi_n(m_2 y)]}{\xi_n(y) [\psi_n'(m_2 y) - A_n \chi_n'(m_2 y)] - m_2 \xi_n'(y) [\psi_n(m_2 y) - A_n \chi_n(m_2 y)]}

With:
- :math:`x = \frac{2\pi R_{\text{core}}}{\lambda}` and :math:`y = \frac{2\pi R_{\text{shell}}}{\lambda}`
- :math:`m_1 = \frac{n_{\text{core}}}{n_{\text{medium}}}` and :math:`m_2 = \frac{n_{\text{shell}}}{n_{\text{medium}}}`

At the center of a sphere or a core-shell sphere, the total electric field
is :math:`d_1(E_{0x}, E_{0y}, 0)`, where :math:`d_1` is the internal electric
dipole coefficient for the region containing the center. For a core-shell
sphere, this coefficient includes the effect of the shell.

Three-layer sphere
~~~~~~~~~~~~~~~~~~

Use ``ThreeLayerSphere`` for a concentric, nonmagnetic core and two shells.
For core diameter :math:`d` and radial thicknesses :math:`t_1,t_2`, the
interfaces are at :math:`r_1=d/2`, :math:`r_2=r_1+t_1`, and
:math:`r_3=r_2+t_2`. Supply a positive diameter, nonnegative thicknesses,
absolute material indices and a transparent host. A zero thickness removes
the corresponding shell. An outer shell with the same index as the host
preserves the scattering cross section, but the efficiency still uses the
full projected area :math:`\pi r_3^2`.

For each electric and magnetic multipole the solver starts with a regular
core field. At each interface it matches tangential electric and magnetic
fields in a basis of regular and outgoing Riccati–Bessel functions
:math:`\psi_n(z),\xi_n(z)`, with :math:`z=2\pi n_j r/\lambda_0`.
It computes the regular logarithmic derivative by downward recurrence and
the outgoing derivative by upward recurrence. For a radial expansion
:math:`A\psi_n+B\xi_n`, propagating :math:`B\xi_n^2/i` by ratios across
each shell avoids evaluating the irregular function at the origin.
Normalizing by the external regular amplitude gives the scattering
coefficients. The internal fields are reconstructed on demand.

For three-layer particles, use ``PlaneWave`` or the plane-wave approximation
``GaussianPlaneWave``. Focused ``Gaussian`` illumination also supports
core-shell particles and homogeneous spheres. For large optical thicknesses,
check convergence by increasing ``max_order``. Internal
coefficients can exceed floating-point range even for finite exterior fields.

* :ref:`sphx_glr_gallery_single_three_layer_nearfield.py`
* :ref:`sphx_glr_gallery_experiment_coreshell_three_layer_spectrum.py`

Generalized Lorenz-Mie Theory (GLMT)
------------------------------------

.. note::
  **Coming soon** — Future updates will cover the extension of LMT to more complex scatterers using GLMT.

Coupling Mechanisms
-------------------

There are two main coupling mechanisms for light collection: **coherent coupling** and **non-coherent coupling**.

**Coherent coupling** involves interference and usually results in less light being collected but offers additional information about the sample. **Non-coherent coupling** collects light without interference and is used by instruments like photodiodes.

The mathematical definitions are:

.. math::
   C_{\text{coh}} &= \left| \iint_{\Omega} \Phi_{\text{det}} \cdot \Psi_{\text{scat}}^* \, d\Omega \right|^2 \\[1.1em]
   C_{\text{non-coh}} &= \iint_{\Omega} \left| \Phi_{\text{det}} \right|^2 \cdot \left| \Psi_{\text{scat}} \right|^2 \, d\Omega

**Centered Coupling** assumes the scatterer is perfectly aligned with the detector. For non-centered scenarios, the footprint of the scatterer is defined by:

.. math::
   \eta_{l,m}(\delta_x, \delta_y) = \left| \mathcal{F}^{-1} \{ \Phi_{\text{det}} \cdot \Psi_{\text{scat}} \} \right|^2

The mean coupling can be calculated as:

.. math::
   \widetilde{\eta}_{l,m} = \langle \eta_{l,m} (\delta_x, \delta_y) \rangle

Multipole decomposition
-----------------------

For plane-wave illumination of homogeneous, core-shell and three-layer
spheres, ``Simulation.multipoles()`` exposes the complex electric ``a_n`` and
magnetic ``b_n`` coefficients and their per-order contributions to scattering,
extinction and absorption efficiencies. Efficiencies are normalized by the
projected area of the outer sphere; multiplying by
``modes.geometric_cross_section`` gives cross sections. Absorption contributions
are the difference between extinction and scattering for each mode.

.. code-block:: python

   import numpy as np
   from PyMieSim import PlaneWave, Simulation, Sphere, ureg

   source = PlaneWave(wavelength=600 * ureg.nm, polarization=0 * ureg.degree,
                      amplitude=1 * ureg.volt / ureg.meter)
   sphere = Sphere(diameter=400 * ureg.nm, material=1.6 + 0.04j, medium=1.33)
   modes = Simulation(source=source, scatterer=sphere).multipoles()

   print(modes.orders, modes.electric, modes.magnetic)
   print(modes.electric_scattering + modes.magnetic_scattering)
   print(np.angle(modes.electric))
   print(modes.electric_scattering * modes.geometric_cross_section)

   angles = np.linspace(0, 180, 181) * ureg.degree
   s1_orders, s2_orders = modes.angular_amplitudes(angles=angles)
   intensity_s1 = np.abs(s1_orders.sum(axis=0))**2

Angles are measured from the incident propagation direction. ``s1_orders`` and
``s2_orders`` have shape ``(multipole_order, angle)`` and are dimensionless.
Always sum their complex amplitudes before taking an absolute square: angular
intensities include interference between orders. The additive efficiency
formula does not apply to focused Gaussian beams. Repeat the simulation at
different wavelengths or sizes to follow the coefficients and resonances.

Coherent incident fields
------------------------

``PlaneWaveSuperposition`` describes coherent monochromatic plane waves in a
uniform nonmagnetic, lossless host. Each direction is a Cartesian unit vector,
and each complex electric-field vector is transverse to its direction. Its
amplitude is a peak electric field in V/m at the origin. Fields follow the
:math:`e^{-i\omega t}` convention with spatial phase :math:`e^{+i\mathbf{k}\cdot\mathbf{r}}`.
The returned magnetic field is H in A/m, with host impedance
:math:`Z_0/n`. Relative phases are retained and no power normalization is
applied to user-supplied waves.

.. code-block:: python

   import numpy as np
   from PyMieSim import PlaneWaveSuperposition, ureg

   standing_wave = PlaneWaveSuperposition(
       wavelength=600 * ureg.nm,
       directions=[[0, 0, 1], [0, 0, -1]],
       electric_fields=np.array([[1, 0, 0], [1, 0, 0]]) * ureg.volt / ureg.meter,
   )
   fields = standing_wave.incident_fields(positions=[[0, 0, 0], [0, 0, 150]] * ureg.nm)
   print(fields.electric, fields.magnetic)

``PlaneWaveSuperposition.from_gaussian(source=beam)`` discretizes the existing
focused Gaussian's forward propagating angular spectrum. Set the same host
index for construction and evaluation, and increase ``polar_samples`` and
``azimuth_samples`` to check convergence at the coordinates of interest.
See :ref:`sphx_glr_gallery_single_focused_incident_fields.py`.

The direct ``incident_fields`` method excludes the particle. To include a
homogeneous or core-shell sphere, pass the superposition or regular
``BeamShapeCoefficients`` to ``Simulation`` and evaluate ``fields``. See :doc:`workflows/spherical_waves`
for power normalization, quadrature and field plots.

Coupled spherical waves
------------------------

For non-overlapping homogeneous spheres with regular incident coefficients
:math:`g_i`, the exciting coefficients :math:`u_i` satisfy

.. math::

   u_i = g_i + \sum_{j\ne i} U_{ij} T_j u_j.

Here :math:`T_j` is diagonal with entries :math:`-a_n,-b_n` in the
regular-wave convention of :class:`PyMieSim.BeamShapeCoefficients`.
The C++ implementation evaluates outgoing-to-regular translations using
spherical Hankel functions, spherical harmonics and Wigner 3j symbols.
It solves the dense complex system by partial pivoting. All retained orders
interact. Far-field amplitudes include the phase from each particle center
before summation. The exterior field uses the source origin as phase reference.

For a lossless nonmagnetic host, write :math:`v_i=T_i u_i` and
:math:`A=1/(2Zk^2)`, where :math:`Z` is the host impedance.
With peak phasors in V/m the extinguished power is
:math:`-A\operatorname{Re}\sum_i g_i^\dagger v_i` and the absorbed power is
:math:`-A\operatorname{Re}\sum_i(u_i+v_i)^\dagger v_i`.
Cluster scattering is their difference. Integrating the coherent far-field
intensity provides a separate check on the translation and power conventions.

For concentric layers the solver matches tangential E and H in each parity
at every boundary. The core is regular at the origin. The exterior regular
wave has unit amplitude before illumination weighting. Layer absorption is the
difference between inward and outward boundary fluxes, ordered core first.
