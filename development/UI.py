"""Explore scattering efficiency interactively in Streamlit."""

import streamlit as st
import numpy as np
from PyMieSim import Experiment, PlaneWaveSet, SphereSet, ureg

st.title("Sphere scattering efficiency")
st.sidebar.header("Plot settings")
num_points = st.sidebar.slider("Number of points", min_value=10, max_value=1000, value=100)
x_label = st.sidebar.text_input("X-axis label", "Wavelength (nm)")
y_label = st.sidebar.text_input("Y-axis label", "Scattering efficiency")
plot_color = st.sidebar.color_picker("Plot color", "#1f77b4")
plot_title = st.sidebar.text_input("Plot title", "Sphere scattering")
diameter = st.sidebar.number_input("Sphere diameter (nm)", min_value=1, value=500)

wavelengths = np.linspace(1000, 3000, num_points)
source = PlaneWaveSet(
    wavelength=wavelengths * ureg.nanometer, polarization=0 * ureg.degree,
    amplitude=1 * ureg.volt / ureg.meter,
)
scatterer = SphereSet(diameter=diameter * ureg.nanometer, material=1.5, medium=1.0)
result = Experiment(scatterer_set=scatterer, source_set=source).run("Qsca")
figure = result.plot(x="source:wavelength", show=False)
figure.update_traces(x=wavelengths, line_color=plot_color)
figure.update_layout(title=plot_title, xaxis_title=x_label, yaxis_title=y_label)
st.plotly_chart(figure)
