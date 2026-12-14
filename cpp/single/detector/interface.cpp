#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <pybind11/complex.h>
#include <pybind11/stl.h>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <pint/pint.h>

#include <utils/casting.h>
#include <utils/numpy_interface.h>

#include <single/detector/coherent_mode.h>
#include <single/detector/integrating_sphere.h>
#include <single/detector/photodiode.h>
#include <single/scatterer/utils.h>

namespace py = pybind11;

PYBIND11_MODULE(detector, module) {
    // Register ModeField before exposing BaseDetector::mode_field.  Without
    // loading its pybind11 module first, accessing that property fails when
    // pybind11 tries to convert the C++ value to Python.
    py::module_::import("PyMieSim.single.mode_field");

    py::object ureg = get_shared_ureg();

    auto format_base_detector_repr = [](const std::string &name, const BaseDetector &self) {
        std::ostringstream stream;
        stream << "<" << name << " sampling=" << self.sampling << ", numerical_aperture=" << self.numerical_aperture << ", phi_offset=" << self.phi_offset << " rad"
               << ", gamma_offset=" << self.gamma_offset << " rad"
               << ">";
        return stream.str();
    };

    py::class_<BaseDetector, std::shared_ptr<BaseDetector>>(module, "BaseDetector")
        .def_readwrite(
            "medium",
            &BaseDetector::medium,
            R"pbdoc(
                Medium in which the detector is immersed.

                The medium determines the refractive index surrounding the
                detector and is used when computing angular collection and
                interface transmission effects.
            )pbdoc"
        )
        .def_property_readonly(
            "numerical_aperture",
            [](BaseDetector &self) { return py::float_(self.numerical_aperture); },
            R"pbdoc(
                Numerical aperture of the detector.

                Controls the angular extent of the collected scattered field.
            )pbdoc"
        )
        .def_readonly(
            "mesh",
            &BaseDetector::fibonacci_mesh,
            R"pbdoc(
                Fibonacci angular mesh used by the detector.

                The mesh defines the angular directions on which detector fields
                and coupling integrals are sampled.
            )pbdoc"
        )
        .def_property_readonly(
            "max_angle",
            [ureg](BaseDetector &self) { return py::float_(self.max_angle) * ureg.attr("radian"); },
            R"pbdoc(
                Maximum detector collection angle.

                Returns
                -------
                pint.Quantity
                    Maximum collection angle in radians.
            )pbdoc"
        )
        .def_property_readonly(
            "min_angle",
            [ureg](BaseDetector &self) { return py::float_(self.min_angle) * ureg.attr("radian"); },
            R"pbdoc(
                Minimum detector collection angle.

                Returns
                -------
                pint.Quantity
                    Minimum collection angle in radians.
            )pbdoc"
        )
        .def(
            "initialize_mesh",
            &BaseDetector::initialize_mesh,
            py::arg("scatterer"),
            R"pbdoc(
                Initialize the detector mesh for a scatterer.

                Parameters
                ----------
                scatterer : BaseScatterer
                    Scatterer used to configure detector dependent angular
                    quantities.
            )pbdoc"
        )
        .def_property(
            "scalar_field",
            [](BaseDetector &self) { return vector_as_numpy_view(self, self.scalar_field); },
            [](BaseDetector &self, py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> array) { vector_assign_from_numpy(self.scalar_field, array); },
            R"pbdoc(
                Complex detector scalar field samples.

                The getter returns a zero copy NumPy view tied to the detector
                lifetime. The setter accepts any one dimensional array castable to
                ``numpy.complex128``.

                Returns
                -------
                numpy.ndarray
                    Complex array with shape ``(sampling,)``.
            )pbdoc"
        )
        .def_property(
            "angular_weights",
            [](BaseDetector &self) { return vector_as_numpy_view(self, self.angular_weights); },
            [](BaseDetector &self, py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> array) {
                std::vector<complex128> weights;
                vector_assign_from_numpy(weights, array);

                try {
                    self.set_angular_weights(weights);
                } catch (const std::invalid_argument &error) {
                    throw py::value_error(error.what());
                }
            },
            R"pbdoc(
                Persistent multiplicative weights on the detector angular mesh.

                These weights are defined on the detector Fibonacci mesh ordering.
                They are multiplied into the intrinsic detector scalar response
                every time the mesh is reinitialized, so they persist across
                repeated coupling evaluations.

                The setter requires a one dimensional complex array with shape
                ``(sampling,)``. Setting elements to zero masks those angular
                sampling points out of the detector response.

                Returns
                -------
                numpy.ndarray
                    Complex array with shape ``(sampling,)``.
            )pbdoc"
        )
        .def(
            "get_structured_scalarfield",
            [](BaseDetector &self, const size_t sampling) {
                std::vector<complex128> vector = self.get_structured_scalarfield(sampling);
                return vector_to_numpy_copy(vector, {sampling, sampling});
            },
            py::arg("sampling"),
            R"pbdoc(
                Compute a structured representation of the scalar field.

                Parameters
                ----------
                sampling : int
                    Number of samples per structured angular dimension.

                Returns
                -------
                numpy.ndarray
                    Complex scalar field array with shape ``(sampling, sampling)``.
            )pbdoc"
        )
        .def(
            "get_poynting_field",
            [ureg](BaseDetector &self, std::shared_ptr<BaseScatterer> scatterer, const py::object &distance, std::shared_ptr<BaseSource> source) {
                const double distance_value = validated_quantity(distance, "meter", "distance", true).attr("to")("meter").attr("magnitude").cast<double>();

                self.prepare_mesh(scatterer, source->wavelength);
                std::vector<double> vector = self.get_poynting_field(scatterer, source, distance_value);

                py::array_t<double> array = vector_to_numpy_copy(vector, {vector.size()});

                return (array * ureg.attr("watt/meter**2")).attr("to_compact")();
            },
            py::arg("scatterer"),
            py::arg("distance") = 1.0,
            py::arg("source"),
            R"pbdoc(
                Compute the sampled Poynting field magnitude.

                Parameters
                ----------
                scatterer : BaseScatterer
                    Scatterer that produces the scattered field.
                distance : pint.Quantity
                    Observation distance from the scatterer.
                source : BaseSource
                    Incident source illuminating the scatterer.

                Returns
                -------
                pint.Quantity
                    Poynting field magnitude sampled on the detector mesh, with
                    units of watts per square meter.
            )pbdoc"
        )
        .def(
            "get_energy_flow",
            [ureg](BaseDetector &self, std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
                self.prepare_mesh(scatterer, source->wavelength);
                const double energy_flow = self.get_energy_flow(scatterer, source);
                return (py::float_(energy_flow) * ureg.attr("watt")).attr("to_compact")();
            },
            py::arg("scatterer"),
            py::arg("source"),
            R"pbdoc(
                Compute the total radiated energy flow sampled by the detector.

                Parameters
                ----------
                scatterer : BaseScatterer
                    Scatterer that produces the scattered field.
                source : BaseSource
                    Incident source illuminating the scatterer.

                Returns
                -------
                pint.Quantity
                    Total energy flow in watts.
            )pbdoc"
        )
        .def_readonly(
            "sampling",
            &BaseDetector::sampling,
            R"pbdoc(
                Number of angular samples used by the detector mesh.
            )pbdoc"
        )
        .def_property_readonly(
            "phi_offset",
            [ureg](BaseDetector &self) { return py::float_(self.phi_offset) * ureg.attr("radian"); },
            R"pbdoc(
                Azimuthal orientation offset of the detector.

                Returns
                -------
                pint.Quantity
                    Azimuthal offset in radians.
            )pbdoc"
        )
        .def_property_readonly(
            "gamma_offset",
            [ureg](BaseDetector &self) { return py::float_(self.gamma_offset) * ureg.attr("radian"); },
            R"pbdoc(
                Polar orientation offset of the detector.

                Returns
                -------
                pint.Quantity
                    Polar offset in radians.
            )pbdoc"
        )
        .def_property_readonly(
            "polarization_filter",
            [](BaseDetector &self) { return py::cast(self.polarization_filter); },
            R"pbdoc(
                Polarization filter applied before coupling evaluation.
            )pbdoc"
        )
        .def_readonly(
            "mode_field",
            &BaseDetector::mode_field,
            R"pbdoc(
                Mode field associated with coherent detector calculations.
            )pbdoc"
        )
        .def_readonly(
            "mode_id",
            &BaseDetector::mode_id,
            R"pbdoc(
                Identifier of the detector mode family and order.
            )pbdoc"
        )
        .def(
            "get_coupling",
            [ureg](BaseDetector &self, std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
                const double coupling = self.get_coupling(scatterer, source);
                return (py::float_(coupling) * ureg.attr("watt")).attr("to_compact")();
            },
            py::arg("scatterer"),
            py::arg("source"),
            R"pbdoc(
                Compute optical power coupled into the detector.

                Parameters
                ----------
                scatterer : BaseScatterer
                    Scatterer producing the scattered field.
                source : BaseSource
                    Incident source illuminating the scatterer.

                Returns
                -------
                pint.Quantity
                    Coupled optical power in watts.
            )pbdoc"
        )
        .def(
            "__repr__",
            [format_base_detector_repr](const BaseDetector &self) { return format_base_detector_repr("BaseDetector", self); },
            R"pbdoc(
                Return a concise representation of the detector state.
            )pbdoc"
        );

    py::class_<Photodiode, BaseDetector, std::shared_ptr<Photodiode>>(
        module,
        "Photodiode",
        R"pbdoc(
            Photodiode detector for Lorenz Mie scattering simulations.

            A photodiode integrates the scattered power over an angular
            collection aperture defined by its numerical aperture, orientation,
            optional obscuration cache, and polarization filter.
        )pbdoc"
    )
        .def(
            py::init([ureg](const py::object &numerical_aperture, const py::object &phi_offset, const py::object &gamma_offset, const py::object &medium, const py::object &polarization_filter, const py::object &cache_numerical_aperture, const std::size_t sampling, const py::object &optics) {
                const double numerical_aperture_value = validated_no_unit(numerical_aperture, "numerical_aperture", true).cast<double>();

                std::shared_ptr<BaseMedium> parsed_medium;

                if (medium.is(py::none()))
                    parsed_medium = std::make_shared<ConstantMedium>(1.0);
                else
                    parsed_medium = parse_medium_object(medium, ureg);

                auto detector = std::make_shared<Photodiode>(
                    sampling,
                    numerical_aperture_value,
                    validated_no_unit(cache_numerical_aperture, "cache_numerical_aperture", true).cast<double>(),
                    validated_quantity(phi_offset, "radian", "phi_offset", true).attr("to")("radian").attr("magnitude").cast<double>(),
                    validated_quantity(gamma_offset, "radian", "gamma_offset", true).attr("to")("radian").attr("magnitude").cast<double>(),
                    polarization_filter.is_none() ? PolarizationState() : Casting::Polarization::cast_py_to_polarization_state(polarization_filter),
                    std::move(parsed_medium)
                );

                if (!optics.is_none()) {
                    auto path = py::module_::import("PyMieSim.optics").attr("_resolve_path")(py::arg("optics") = optics, py::arg("target_size") = 1).cast<OpticalPath>();

                    if (!path.empty()) {
                        if (!detector->polarization_filter.is_empty)
                            throw py::value_error("Cannot combine optics and polarization_filter.");

                        detector->optics = compose_optics(path, 0, false);
                    }
                }

                return detector;
            }),
            py::arg("numerical_aperture"),
            py::arg("phi_offset"),
            py::arg("gamma_offset"),
            py::arg("medium") = py::none(),
            py::arg("polarization_filter") = PolarizationState(),
            py::arg("cache_numerical_aperture") = py::float_(0.0),
            py::arg("sampling") = 200,
            py::arg("optics") = py::none(),
            R"pbdoc(
                Construct a photodiode detector.

                Parameters
                ----------
                numerical_aperture : float
                    Numerical aperture defining the detector collection angle.
                phi_offset : pint.Quantity
                    Azimuthal orientation offset.
                gamma_offset : pint.Quantity
                    Polar orientation offset.
                medium : BaseMedium or float, optional
                    Surrounding medium. If ``None``, a constant refractive index
                    of 1.0 is used.
                optics : sequence, optional
                    Uniform polarizers and wave plates in propagation order with scalar angles. Mutually exclusive with polarization_filter.
                polarization_filter : PolarizationState, optional
                    Polarization filter applied before detection.
                cache_numerical_aperture : float, optional
                    Numerical aperture of the central obscuration cache.
                sampling : int, optional
                    Number of angular samples on the detector mesh.
            )pbdoc"
        )
        .def(
            "print_properties",
            &Photodiode::print_properties,
            py::arg("precision") = 4,
            R"pbdoc(
                Print photodiode properties.

                Parameters
                ----------
                precision : int, optional
                    Number of decimal places used for floating point values.
            )pbdoc"
        )
        .def(
            "__repr__",
            [](const Photodiode &self) {
                std::ostringstream stream;
                stream << "<Photodiode"
                       << " sampling=" << self.sampling << ", numerical_aperture=" << self.numerical_aperture << ", cache_numerical_aperture=" << self.cache_numerical_aperture << ", phi_offset=" << self.phi_offset << " rad"
                       << ", gamma_offset=" << self.gamma_offset << " rad"
                       << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the photodiode parameters.
            )pbdoc"
        );

    py::class_<CoherentMode, BaseDetector, std::shared_ptr<CoherentMode>>(
        module,
        "CoherentMode",
        R"pbdoc(
            Coherent mode detector for Lorenz Mie scattering simulations.

            A coherent mode detector projects the scattered field onto a specified
            collecting mode and can account for orientation, rotation, numerical
            aperture, obscuration cache, and polarization filtering.
        )pbdoc"
    )
        .def(
            py::init([ureg](
                         const std::string &mode_number,
                         const py::object &numerical_aperture,
                         const py::object &phi_offset,
                         const py::object &gamma_offset,
                         const py::object &rotation,
                         const py::object &medium,
                         const py::object &cache_numerical_aperture,
                         const py::object &polarization_filter,
                         const py::object &mean_coupling,
                         const std::size_t &sampling
                     ) {
                const double numerical_aperture_value = validated_no_unit(numerical_aperture, "numerical_aperture", true).cast<double>();

                std::shared_ptr<BaseMedium> parsed_medium;

                if (medium.is(py::none()))
                    parsed_medium = std::make_shared<ConstantMedium>(1.0);
                else
                    parsed_medium = parse_medium_object(medium, ureg);

                if (numerical_aperture_value < 0.0)
                    throw std::runtime_error("Numerical aperture must be non negative.");

                if (numerical_aperture_value > 0.342)
                    std::printf("Warning: numerical aperture exceeds 0.342 for coherent detectors, which may violate the paraxial approximation.\n");

                return std::make_shared<CoherentMode>(
                    mode_number,
                    sampling,
                    numerical_aperture_value,
                    validated_no_unit(cache_numerical_aperture, "cache_numerical_aperture", true).cast<double>(),
                    validated_quantity(phi_offset, "radian", "phi_offset", true).attr("to")("radian").attr("magnitude").cast<double>(),
                    validated_quantity(gamma_offset, "radian", "gamma_offset", true).attr("to")("radian").attr("magnitude").cast<double>(),
                    Casting::Polarization::cast_py_to_polarization_state(polarization_filter),
                    validated_quantity(rotation, "radian", "rotation", true).attr("to")("radian").attr("magnitude").cast<double>(),
                    mean_coupling.cast<bool>(),
                    std::move(parsed_medium)
                );
            }),
            py::arg("mode_number"),
            py::arg("numerical_aperture"),
            py::arg("phi_offset"),
            py::arg("gamma_offset"),
            py::arg("rotation"),
            py::arg("medium") = py::none(),
            py::arg("cache_numerical_aperture") = py::float_(0.0),
            py::arg("polarization_filter") = PolarizationState(),
            py::arg("mean_coupling") = false,
            py::arg("sampling") = 200,
            R"pbdoc(
                Construct a coherent mode detector.

                Parameters
                ----------
                mode_number : str
                    Mode identifier, for example ``"LP01"`` or ``"HG12"``.
                numerical_aperture : float
                    Numerical aperture defining the angular collection region.
                phi_offset : pint.Quantity
                    Azimuthal orientation offset.
                gamma_offset : pint.Quantity
                    Polar orientation offset.
                rotation : pint.Quantity
                    Rotation of the detector mode field.
                medium : BaseMedium or float, optional
                    Surrounding medium. If ``None``, a constant refractive index
                    of 1.0 is used.
                cache_numerical_aperture : float, optional
                    Numerical aperture of the central obscuration cache.
                polarization_filter : PolarizationState, optional
                    Polarization filter applied before coherent projection.
                mean_coupling : bool, optional
                    If ``True``, use mean coupling behavior where supported by
                    the detector implementation.
                sampling : int, optional
                    Number of angular samples on the detector mesh.
            )pbdoc"
        )
        .def_property_readonly(
            "rotation",
            [ureg](CoherentMode &self) { return py::float_(self.rotation) * ureg.attr("radian"); },
            R"pbdoc(
                Rotation angle of the coherent mode field.

                Returns
                -------
                pint.Quantity
                    Rotation angle in radians.
            )pbdoc"
        )
        .def(
            "print_properties",
            &CoherentMode::print_properties,
            py::arg("precision") = 4,
            R"pbdoc(
                Print coherent mode detector properties.

                Parameters
                ----------
                precision : int, optional
                    Number of decimal places used for floating point values.
            )pbdoc"
        )
        .def(
            "__repr__",
            [](const CoherentMode &self) {
                std::ostringstream stream;
                stream << "<CoherentMode"
                       << " mode_number=" << self.mode_number << ", sampling=" << self.sampling << ", numerical_aperture=" << self.numerical_aperture << ", rotation=" << self.rotation << " rad"
                       << ", mean_coupling=" << (self.mean_coupling ? "True" : "False") << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the coherent detector parameters.
            )pbdoc"
        );

    py::class_<IntegratingSphere, BaseDetector, std::shared_ptr<IntegratingSphere>>(
        module,
        "IntegratingSphere",
        R"pbdoc(
            Integrating sphere detector for Lorenz Mie scattering simulations.

            The integrating sphere represents full angular collection over the
            detector mesh, optionally with polarization filtering.
        )pbdoc"
    )
        .def(
            py::init([](const py::object &polarization_filter, const std::size_t &sampling) { return std::make_shared<IntegratingSphere>(sampling, Casting::Polarization::cast_py_to_polarization_state(polarization_filter)); }),
            py::arg("polarization_filter") = PolarizationState(),
            py::arg("sampling") = 400,
            R"pbdoc(
                Construct an integrating sphere detector.

                Parameters
                ----------
                polarization_filter : PolarizationState, optional
                    Polarization filter applied before detection.
                sampling : int, optional
                    Number of angular samples on the detector mesh.
            )pbdoc"
        )
        .def(
            "print_properties",
            &IntegratingSphere::print_properties,
            py::arg("precision") = 4,
            R"pbdoc(
                Print integrating sphere detector properties.

                Parameters
                ----------
                precision : int, optional
                    Number of decimal places used for floating point values.
            )pbdoc"
        )
        .def(
            "__repr__",
            [](const IntegratingSphere &self) {
                std::ostringstream stream;
                stream << "<IntegratingSphere sampling=" << self.sampling << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the integrating sphere parameters.
            )pbdoc"
        );
}
