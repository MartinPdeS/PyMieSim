"""
Electric field inside a three-layer sphere
==========================================

Illuminate a high-index core with two dielectric coatings at 600 nm in a
medium of refractive index 1.33. The radial boundaries are 100, 125 and
170 nm from the center. Use the total field to see the interior solution.
The incident plane wave travels along z and its electric field points along x.
"""

from PyMieSim import Measure, PlaneWave, PolarizationState, Simulation, ThreeLayerSphere, ureg

source = PlaneWave(
    wavelength=600 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1 * ureg.volt / ureg.meter,
)
particle = ThreeLayerSphere(
    core_diameter=200 * ureg.nanometer,
    inner_shell_thickness=25 * ureg.nanometer,
    outer_shell_thickness=45 * ureg.nanometer,
    core_material=2.4,
    inner_shell_material=1.45,
    outer_shell_material=2.05,
    medium=1.33,
)
simulation = Simulation(source=source, scatterer=particle)
print(particle.total_diameter.to("nanometer"))
print(simulation.run(Measure.CSCA).to("micrometer**2").quantity)

# %%
# Plot the magnitude in the x-z plane. The incident amplitude is 1 V/m,
# so the numerical values in V/m also give the field enhancement factor.

figure = simulation.nearfields().plot(
    "|E|:abs",
    type="total",
    plane_normal=(0, 1, 0),
    sampling=181,
    figure_size=(7, 6),
    u_range=(-300 * ureg.nm, 300 * ureg.nm),
    v_range=(-300 * ureg.nm, 300 * ureg.nm),
    colormap="inferno",
    show=False,
)
figure.update_xaxes(title="x (nm)")
figure.update_yaxes(title="−z (nm)")
figure.update_layout(title="Total electric field at 600 nm")
figure.update_traces(colorbar_title="|E| (V/m)", selector=dict(type="heatmap"))
figure.show()
