import numpy as np
from plotly.subplots import make_subplots
from PyMieSim import Photodiode, PlaneWave, Simulation, Sphere, ureg

source = PlaneWave(wavelength=750 * ureg.nanometer, polarization=30 * ureg.degree, amplitude=1e5 * ureg.volt / ureg.meter)
NA_values = np.linspace(0.01, 1.3, 25)

# Two cases
cases = [
    ("matched  ns=1.33  nd=1.33", 1.33, 1.33),
    ("mismatch ns=1.60  nd=1.33  (TIR limited)", 1.60, 1.33),
]

results = {}

for label, ns, nd in cases:
    scatterer = Sphere(diameter=5 * ureg.nanometer, material=1.8, medium=ns)
    couplings = []
    for aperture in NA_values:
        detector = Photodiode(
            numerical_aperture=aperture, gamma_offset=0 * ureg.degree,
            phi_offset=0 * ureg.degree, sampling=5000, medium=nd,
        )
        simulation = Simulation(source=source, scatterer=scatterer, detector=detector)
        couplings.append(simulation.run("coupling").quantity.m_as("watt"))

    results[label] = np.array(couplings)

# Normalized curves (shape comparison)
label_matched = cases[0][0]
label_mismatch = cases[1][0]

c_matched = results[label_matched]
c_mismatch = results[label_mismatch]

c_matched_norm = c_matched / c_matched.max()
c_mismatch_norm = c_mismatch / c_mismatch.max()

ratio = c_mismatch / c_matched

# Plot
figure = make_subplots(rows=2, cols=1, shared_xaxes=True)
for label, values in [("Matched", c_matched_norm), ("Index mismatch", c_mismatch_norm)]:
    figure.add_scatter(x=NA_values, y=values, mode="lines+markers", name=label, row=1, col=1)
figure.add_scatter(x=NA_values, y=ratio, mode="lines+markers", name="Ratio", row=2, col=1)
figure.update_yaxes(title_text="Normalized coupling", row=1, col=1)
figure.update_yaxes(title_text="Mismatch / matched", row=2, col=1)
figure.update_xaxes(title_text="Photodiode NA", row=2, col=1)
figure.update_layout(template="plotly_white", height=650)
figure.show()

print("Matched coupling (W):", c_matched.tolist())
print("Mismatch coupling (W):", c_mismatch.tolist())
print("Ratio:", ratio.tolist())
