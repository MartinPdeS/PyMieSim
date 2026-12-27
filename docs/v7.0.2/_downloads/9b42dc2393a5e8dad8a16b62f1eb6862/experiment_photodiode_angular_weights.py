"""
Experiment Photodiode Angular Weights
=====================================

This example demonstrates how to model a large lens with ``NA=1.2`` oriented
at ``phi=45 degree`` and split by a mirror plane. Only one side of the lens is
kept by building explicit ``angular_weights`` arrays for a sequential
``PhotodiodeSet`` experiment.

At the moment, experiment-side angular weights are supported only through
``PhotodiodeSet.build_sequential(...)``.
"""

import numpy as np
from plotly.subplots import make_subplots
from PyMieSim import (
    Measure,
    Experiment,
    PlaneWave,
    PlaneWaveSet,
    Photodiode as SinglePhotodiode,
    PhotodiodeSet,
    PolarizationSet,
    PolarizationState,
    Sphere as SingleSphere,
    SphereSet,
    ureg,
)



sampling = 1400
detector_numerical_aperture = 1.2
detector_phi_offset = 45 * ureg.degree
detector_gamma_offset = 0 * ureg.degree
detector_medium = 1.5


def normalize(vector: np.ndarray) -> np.ndarray:
    return vector / np.linalg.norm(vector)

# Build one reference single detector so the mesh ordering can be used to create
# explicit experiment-side angular weight vectors.
single_source = PlaneWave(
    wavelength=1000 * ureg.nanometer,
    polarization=PolarizationState(angle=0 * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)

single_scatterer = SingleSphere(
    diameter=1000 * ureg.nanometer,
    material=1.5 + 0.5j,
    medium=1.0,
)

reference_detector = SinglePhotodiode(
    numerical_aperture=detector_numerical_aperture,
    phi_offset=detector_phi_offset,
    gamma_offset=detector_gamma_offset,
    sampling=sampling,
    medium=detector_medium,
)

single_scatterer.init(single_source)
reference_detector.initialize_mesh(single_scatterer)

x_coordinates = np.asarray(reference_detector.mesh.cartesian.x.magnitude)
y_coordinates = np.asarray(reference_detector.mesh.cartesian.y.magnitude)
z_coordinates = np.asarray(reference_detector.mesh.cartesian.z.magnitude)
mesh_coordinates = np.column_stack([x_coordinates, y_coordinates, z_coordinates])

# Build a detector-local basis. The mirror plane contains the collection axis
# and the local horizontal direction, so the sign of the local vertical
# projection selects which side of the split lens is kept.
collection_axis = normalize(mesh_coordinates.mean(axis=0))

reference_up = np.array([0.0, 0.0, 1.0])
if np.abs(np.dot(collection_axis, reference_up)) > 0.95:
    reference_up = np.array([0.0, 1.0, 0.0])

local_horizontal = normalize(np.cross(reference_up, collection_axis))
local_vertical = normalize(np.cross(collection_axis, local_horizontal))
local_vertical_coordinates = mesh_coordinates @ local_vertical

full_weights = np.ones(sampling, dtype=np.complex128)
mirror_kept_side = np.zeros(sampling, dtype=np.complex128)
mirror_kept_side[local_vertical_coordinates >= 0.0] = 1.0
blocked_weights = np.zeros(sampling, dtype=np.complex128)

source_set = PlaneWaveSet.build_sequential(
    target_size=3,
    wavelength=[1000, 1000, 1000] * ureg.nanometer,
    polarization=PolarizationSet(angles=[0, 0, 0] * ureg.degree),
    amplitude=1e5 * ureg.volt / ureg.meter,
)

scatterer_set = SphereSet.build_sequential(
    target_size=3,
    diameter=[1000, 1000, 1000] * ureg.nanometer,
    material=[1.5 + 0.5j, 1.5 + 0.5j, 1.5 + 0.5j],
    medium=[1.0, 1.0, 1.0],
)

detector_set = PhotodiodeSet.build_sequential(
    target_size=3,
    numerical_aperture=[detector_numerical_aperture] * 3,
    phi_offset=[45, 45, 45] * ureg.degree,
    gamma_offset=[0, 0, 0] * ureg.degree,
    sampling=[sampling, sampling, sampling],
    polarization_filter=[0, 0, 0] * ureg.degree,
    medium=[detector_medium, detector_medium, detector_medium],
    angular_weights=[
        full_weights,
        mirror_kept_side,
        blocked_weights,
    ],
)

experiment = Experiment(
    scatterer_set=scatterer_set,
    source_set=source_set,
    detector_set=detector_set,
)

coupling = experiment.get_sequential(Measure.COUPLING)

# %%
figure = make_subplots(
    rows=1, cols=3, specs=[[{"type": "scene"}, {"type": "scene"}, {"type": "xy"}]],
    subplot_titles=("Full detector", "Masked detector", "Coupled power"),
)
active = np.abs(mirror_kept_side) > 0
for column, mask, color, label in [
    (1, slice(None), "#4c72b0", "Full"),
    (2, active, "#4c72b0", "Active"),
    (2, ~active, "#d9d9d9", "Blocked"),
]:
    figure.add_scatter3d(
        x=x_coordinates[mask], y=y_coordinates[mask], z=z_coordinates[mask],
        mode="markers", marker=dict(color=color, size=2), name=label, row=1, col=column,
    )
figure.update_scenes(
    xaxis_range=[-1, 1], yaxis_range=[-1, 1], zaxis_range=[-1, 1], aspectmode="cube",
    camera=dict(projection_type="orthographic", eye=dict(x=1.3, y=1, z=0.67)),
)
power = coupling * 1e6
figure.add_bar(x=["Full", "Kept side", "Blocked"], y=power, marker_color=["#4c72b0", "#dd8452", "#9a9a9a"], name="Power (µW)", row=1, col=3)
figure.update_yaxes(title_text="Coupling (µW)", row=1, col=3)
figure.update_layout(template="plotly_white", showlegend=False, height=420)
figure.show()
