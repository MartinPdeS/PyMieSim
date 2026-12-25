"""Independent-scattering reductions of spherical-particle populations."""

from typing import TYPE_CHECKING
import numpy as np
from ..distributions import ParticleSizeDistribution
from ..population import JointParticleDistribution
from pint import Quantity
from pint.errors import DimensionalityError
from ..labeled_array import LabeledArray
from ..measures import MeasureLike, validate_measures
from .scatterer_set import CoreShellSet, SphereSet, ThreeLayerSphereSet

if TYPE_CHECKING:
    from .setup import Experiment


INDEPENDENT_SCATTERING_ASSUMPTIONS = (
    "Non-interacting particles under the same prescribed illumination.",
    "No interparticle electromagnetic coupling or multiple scattering.",
    "No positional correlations or interference between different particles.",
    "Cross sections and coupled powers are averages per particle, not totals for a sample.",
)
CROSS_SECTIONS = ("Csca", "Cext", "Cabs", "Cback", "Cforward", "Cpr")
EFFICIENCIES = {"Q" + name[1:]: name for name in CROSS_SECTIONS}
SUPPORTED_MEASURES = (*CROSS_SECTIONS, *EFFICIENCIES, "g", "coupling")


def average_size_distribution(
    experiment: "Experiment",
    distribution: ParticleSizeDistribution | JointParticleDistribution,
    measures: tuple[MeasureLike, ...],
    drop_unique_level: bool,
    *,
    efficiency_weighting: str = "area",
    g_weighting: str = "scattering",
) -> LabeledArray:
    """Reduce a spherical population using explicit number fractions."""
    if not isinstance(distribution, (ParticleSizeDistribution, JointParticleDistribution)):
        raise TypeError("distribution must be a ParticleSizeDistribution or JointParticleDistribution")
    if not isinstance(experiment.scatterer_set, (SphereSet, CoreShellSet, ThreeLayerSphereSet)):
        raise TypeError("Size-distribution averaging currently requires a SphereSet of homogeneous spheres or a coated-sphere set")
    components = (experiment.source_set, experiment.scatterer_set, experiment.detector_set)
    if any(component is not None and component.is_sequential for component in components):
        raise ValueError("Size-distribution averaging requires a Cartesian parameter grid, not sequential sets")
    if efficiency_weighting not in ("area", "number"):
        raise ValueError("efficiency_weighting must be 'area' or 'number'")
    if g_weighting not in ("scattering", "number", "detector"):
        raise ValueError("g_weighting must be 'scattering', 'number', or 'detector'")
    available = tuple(name for name in SUPPORTED_MEASURES if name in experiment.available_measures)
    names = validate_measures(measures, available, experiment=True)
    if "g" in names and g_weighting == "detector" and experiment.detector_set is None:
        raise ValueError("detector weighting requires a detector set")
    diameter_dimension = "scatterer:diameter" if isinstance(experiment.scatterer_set, SphereSet) else "scatterer:core_diameter"
    mapping = experiment.scatterer_set.get_mapping()
    diameters = distribution.diameters.to("meter").magnitude
    configured = mapping[diameter_dimension].to("meter").magnitude
    if np.shape(configured) != diameters.shape or not np.allclose(configured, diameters, rtol=1e-12, atol=0):
        raise ValueError(f"{diameter_dimension} nodes must match distribution.diameters in the same order")

    if isinstance(distribution, JointParticleDistribution):
        properties = distribution.properties
        dimensions = (diameter_dimension, *(f"scatterer:{name}" for name in properties))
        weights = distribution.number_fractions
        for name, axis in properties.items():
            dimension = f"scatterer:{name}"
            if dimension not in mapping or dimension == "scatterer:medium":
                raise ValueError(f"{name!r} is not a particle property axis in this experiment")
            configured_axis = mapping[dimension]
            if isinstance(configured_axis, Quantity):
                if not isinstance(axis, Quantity):
                    raise ValueError(f"property {name!r} requires units compatible with the experiment")
                try:
                    axis = axis.to(configured_axis.units).magnitude
                except DimensionalityError as error:
                    raise ValueError(f"property {name!r} has incompatible units") from error
                configured_axis = configured_axis.magnitude
            elif isinstance(axis, Quantity):
                raise ValueError(f"property {name!r} must match the dimensionless experiment axis")
            expected = np.asarray(configured_axis)
            actual = np.asarray(axis)
            if expected.shape != actual.shape:
                raise ValueError(f"property {name!r} must match experiment axis values and order")
            if name.endswith("material") and any(hasattr(value, "get_refractive_index") for value in actual):
                configured_materials = getattr(experiment.scatterer_set, name)
                matches = all(
                    value is configured_materials[index] if hasattr(value, "get_refractive_index")
                    else value == expected[index]
                    for index, value in enumerate(actual)
                )
            elif np.issubdtype(expected.dtype, np.number) and np.issubdtype(actual.dtype, np.number):
                matches = np.allclose(expected, actual, rtol=1e-12, atol=0)
            else:
                matches = np.array_equal(expected, actual)
            if not matches:
                raise ValueError(f"property {name!r} must match experiment axis values and order")
        size_distribution = distribution.size_distribution
    else:
        dimensions = (diameter_dimension,)
        weights = distribution.number_fractions
        size_distribution = distribution

    required = []
    candidates: tuple[str, ...]
    for name in names:
        if name in EFFICIENCIES and efficiency_weighting == "area":
            candidates = (EFFICIENCIES[name],)
        elif name == "g" and g_weighting != "number":
            candidates = ("g", "Csca" if g_weighting == "scattering" else "coupling")
        else:
            candidates = (name,)
        for candidate in candidates:
            if candidate not in required:
                required.append(candidate)
    evaluated = experiment._build_labeled_array(required, drop_unique_level=False)
    template = evaluated if len(required) == 1 else evaluated.isel({"measure": 0})
    all_values = evaluated.as_numpy()
    values_by_name = {name: all_values if len(required) == 1 else all_values[index] for index, name in enumerate(required)}
    reduction_axes = tuple(template.dims.index(name) for name in dimensions)
    outputs = []
    weighting = {}
    for name in names:
        if name in EFFICIENCIES and efficiency_weighting == "area":
            outer_diameter = np.asarray(0.0)
            for coordinate in (diameter_dimension, "scatterer:shell_thickness", "scatterer:inner_shell_thickness", "scatterer:outer_shell_thickness"):
                if coordinate in template.dims:
                    axis_shape = [1] * len(template.dims)
                    axis_shape[template.dims.index(coordinate)] = len(template.coords[coordinate])
                    factor = 1 if coordinate == diameter_dimension else 2
                    outer_diameter = outer_diameter + factor * np.asarray(mapping[coordinate].to("meter").magnitude).reshape(axis_shape)
            area = np.broadcast_to(np.pi / 4 * outer_diameter ** 2, template.as_numpy().shape)
            mean_area = np.tensordot(area, weights, axes=(reduction_axes, tuple(range(weights.ndim))))
            mean_cross_section = np.tensordot(values_by_name[EFFICIENCIES[name]], weights, axes=(reduction_axes, tuple(range(weights.ndim))))
            outputs.append(mean_cross_section / mean_area)
            weighting[name] = "mean_cross_section / mean_projected_area"
        elif name == "g" and g_weighting != "number":
            weight_measure = "Csca" if g_weighting == "scattering" else "coupling"
            physical_weight = values_by_name[weight_measure]
            if np.any(~np.isfinite(physical_weight)) or np.any(physical_weight < 0):
                raise ValueError(f"Ensemble g requires finite nonnegative {weight_measure} weights")
            denominator = np.tensordot(physical_weight, weights, axes=(reduction_axes, tuple(range(weights.ndim))))
            if np.any(~np.isfinite(denominator)) or np.any(denominator <= 0):
                raise ValueError(f"Ensemble g is undefined where the mean {weight_measure} is zero or nonpositive")
            numerator = np.tensordot(values_by_name["g"] * physical_weight, weights, axes=(reduction_axes, tuple(range(weights.ndim))))
            outputs.append(numerator / denominator)
            weighting[name] = "scattering_cross_section" if g_weighting == "scattering" else "detected_power"
        else:
            outputs.append(np.tensordot(values_by_name[name], weights, axes=(reduction_axes, tuple(range(weights.ndim)))))
            weighting[name] = "number"

    dims = [dim for dim in template.dims if dim not in dimensions]
    coords = {dim: template.coords[dim] for dim in dims}
    values = outputs[0] if len(outputs) == 1 else np.stack(outputs)
    if len(outputs) > 1:
        dims.insert(0, "measure")
        coords["measure"] = np.asarray(names, dtype=object)
    if drop_unique_level:
        for axis in reversed(range(len(dims))):
            if dims[axis] != "measure" and len(coords[dims[axis]]) == 1:
                values = np.take(values, 0, axis=axis)
                coords.pop(dims.pop(axis))
    attrs = {
        "units": {name: experiment._determine_unit(name) for name in names},
        "coordinate_units": {dim: unit for dim, unit in template.attrs["coordinate_units"].items() if dim in dims},
        "measures": tuple(names), "approximation": "independent_scattering",
        "assumptions": INDEPENDENT_SCATTERING_ASSUMPTIONS, "weighting": weighting,
        "size_distribution": {"diameters_m": diameters.tolist(), "number_fractions": size_distribution.number_fractions.tolist()},
        "joint_distribution": {"dimensions": dimensions, "number_fractions": weights.tolist()},
    }
    return LabeledArray(values, dims, coords, attrs, names[0] if len(names) == 1 else None)
