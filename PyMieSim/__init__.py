try:
    from ._version import version as __version__

except ImportError:
    __version__ = "0.0.0"

from ._native import check_native_extensions

check_native_extensions()

import PyMieSim.units as _
import PyMieSim.material as _
import PyMieSim.polarization as _

from .single.api import Simulation
from .single.multipoles import Multipoles
from .optics import LinearPolarizer, HalfWavePlate, QuarterWavePlate
from .single.representations import MuellerMatrix
from .measures import (
    Cabs, Cback, Cext, Cforward, Cpr, Cratio, Csca,
    Measure, MeasureLike, MeasureName, Qabs, Qback, Qext, Qforward, Qpr, Qratio, Qsca,
    coupling, cross_section, g, g_with_farfields, size_parameter,
)
from .distributions import ParticleSizeDistribution
from .population import JointParticleDistribution
from .inverse import FitParameter, MeasuredData, ParameterFitResult, fit_parameters
from .inverse import FitResult, Observation, Parameter
from .results import SimulationResult, SimulationResults
from .coordinates import Cartesian, Spherical, VectorField
from .experiment.detector_set import CoherentModeSet, PhotodiodeSet
from .experiment.material_set import MaterialSet, MediumSet
from .experiment.polarization_set import PolarizationSet
from .experiment.scatterer_set import CoreShellSet, InfiniteCylinderSet, SphereSet, ThreeLayerSphereSet
from .experiment.positions import PositionSet
from .experiment.source_set import GaussianPlaneWaveSet, GaussianSet, PlaneWaveSet
from .experiment.setup import Experiment
from .experiment.convergence import PopulationConvergence, population_convergence
from .material import (
    ConstantMaterial,
    ConstantMedium,
    SellmeierMaterial,
    SellmeierMedium,
    TabulatedMaterial,
    TabulatedMedium,
)
from .materials import from_pyoptik
from .mesh import FibonacciMesh, FullMesh
from .labeled_array import LabeledArray
from .polarization import LeftCircular, PolarizationState, RightCircular
from .single.detector import CoherentMode, IntegratingSphere, Photodiode
from .single.scatterer import CoreShell, InfiniteCylinder, Sphere, ThreeLayerSphere
from .single.source import FocusedGaussian, Gaussian, GaussianPlaneWave, PlaneWave
from .units import ureg

__all__ = [
    "JointParticleDistribution",
    "PopulationConvergence",
    "population_convergence",
    "LinearPolarizer", "HalfWavePlate", "QuarterWavePlate",
    "from_pyoptik",
    "ParticleSizeDistribution",
    "ParameterFitResult",
    "MeasuredData",
    "FitParameter",
    "FitResult",
    "Observation",
    "Parameter",
    "fit_parameters",
    "Cartesian",
    "CoherentMode",
    "ConstantMaterial",
    "ConstantMedium",
    "Cabs",
    "Cback",
    "Cext",
    "Cforward",
    "Cpr",
    "Cratio",
    "Csca",
    "CoreShell",
    "CoreShellSet",
    "ThreeLayerSphere",
    "ThreeLayerSphereSet",
    "CoherentModeSet",
    "Experiment",
    "FibonacciMesh",
    "FullMesh",
    "Gaussian",
    "GaussianPlaneWave",
    "FocusedGaussian",
    "InfiniteCylinder",
    "IntegratingSphere",
    "LeftCircular",
    "LabeledArray",
    "MaterialSet",
    "Multipoles",
    "Measure",
    "MeasureLike",
    "MeasureName",
    "MediumSet",
    "Photodiode",
    "PhotodiodeSet",
    "PlaneWave",
    "PolarizationState",
    "PolarizationSet",
    "Qabs",
    "Qback",
    "Qext",
    "Qforward",
    "Qpr",
    "Qratio",
    "Qsca",
    "RightCircular",
    "SellmeierMaterial",
    "SellmeierMedium",
    "Simulation",
    "MuellerMatrix",
    "Sphere",
    "SphereSet",
    "SimulationResult",
    "SimulationResults",
    "Spherical",
    "TabulatedMaterial",
    "TabulatedMedium",
    "VectorField",
    "coupling",
    "cross_section",
    "g",
    "g_with_farfields",
    "size_parameter",
    "GaussianPlaneWaveSet",
    "GaussianSet",
    "PositionSet",
    "InfiniteCylinderSet",
    "PlaneWaveSet",
    "__version__",
    "ureg",
]
