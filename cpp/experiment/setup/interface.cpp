#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <unordered_map>

#include "./setup.h"
#include <utils/defines.h>
#include <utils/numpy_interface.h>

namespace py = pybind11;

namespace {

std::string format_shape(const std::vector<size_t> &shape) {
    std::ostringstream stream;
    stream << "(";
    for (size_t index = 0; index < shape.size(); ++index) {
        if (index != 0)
            stream << ", ";
        stream << shape[index];
    }
    if (shape.size() == 1)
        stream << ",";
    stream << ")";
    return stream.str();
}

std::string repr_or_none(const py::object &object) {
    return object.is_none() ? "None" : py::repr(object).cast<std::string>();
}

using GetterMap = std::unordered_map<std::string, Setup::Getter>;

template <Setup::Getter getter> void bind_getter(py::class_<Setup> &setup, GetterMap &getters, const std::string &name) {
    getters.emplace(name, getter);
    setup.def(("get_" + name).c_str(), [](Setup &self) {
        auto [output, shape] = self.get_data<getter>();
        return vector_to_numpy_copy(output, shape);
    });
    setup.def(("get_" + name + "_sequential").c_str(), [](Setup &self) {
        auto output = self.get_data_sequential<getter>();
        return vector_to_numpy_copy(output, {output.size()});
    });
}

} // namespace

PYBIND11_MODULE(_setup, module) {
    module.doc() = "Interface for conducting Lorenz-Mie Theory (LMT) experiments within the PyMieSim package.";

    py::class_<Setup> setup(module, "Setup");
    setup
        .def(
            py::init<std::shared_ptr<ScattererSet>, std::shared_ptr<BaseSourceSet>, std::shared_ptr<BaseDetectorSet>, bool>(),
            py::arg("scatterer_set"),
            py::arg("source_set"),
            py::arg("detector_set") = nullptr,
            py::arg("debug_mode") = false,
            R"pbdoc(
                Setup class for conducting Lorenz-Mie Theory (LMT) simulations.

                This class manages the interaction between scatterers, sources, and detectors,
                providing methods to compute scattering properties, coupling coefficients,
                and far-field patterns.

                Parameters
                ----------
                debug_mode : bool, optional
                    If set to True, enables debug printing for tracing computations. Default is True.
            )pbdoc"
        )
        .def(
            "_get_mueller",
            [](Setup &self, const std::vector<double> &angles, const std::string &normalization) {
                auto [output, shape] = self.get_mueller(angles, normalization);
                return vector_to_numpy_copy(output, shape);
            },
            py::arg("angles"),
            py::arg("normalization")
        )
        .def("_prepare_sweep", &Setup::prepare_sweep, py::arg("sequential"))
        .def_readwrite("scatterer_set", &Setup::scatterer_set)
        .def_readwrite("source_set", &Setup::source_set)
        .def_readwrite("detector_set", &Setup::detector_set)
        .def_readonly("debug_mode", &Setup::debug_mode)
        .def_readonly("array_shape", &Setup::array_shape)
        .def_readonly("total_iterations", &Setup::total_iterations)
        .def(
            "__repr__",
            [](const Setup &self) {
                std::ostringstream stream;
                stream << "<Setup"
                       << " scatterer_set=" << repr_or_none(py::cast(self.scatterer_set)) << ", source_set=" << repr_or_none(py::cast(self.source_set)) << ", detector_set=" << repr_or_none(py::cast(self.detector_set)) << ", array_shape=" << format_shape(self.array_shape)
                       << ", total_iterations=" << self.total_iterations << ", debug_mode=" << (self.debug_mode ? "True" : "False") << ">";
                return stream.str();
            }
        )
        .def(
            "get_coupling_sequential",
            [](Setup &self) {
                std::vector<double> coupling_array = self.get_coupling_sequential();
                return vector_to_numpy_copy(coupling_array, {coupling_array.size()});
            },
            R"pbdoc(
                Retrieves the coupling power for a combination of scatterers, sources, and detectors in a sequential manner.
                Returns
                -------
                numpy.ndarray
                    A numpy array containing the coupling coefficients.
            )pbdoc"
        )
        .def(
            "get_coupling",
            [](Setup &self) {
                auto [coupling_array, coupling_shape] = self.get_coupling();
                return vector_to_numpy_copy(coupling_array, coupling_shape);
            },
            R"pbdoc(
                Retrieves the coupling power for a combination of scatterers, sources, and detectors.
            )pbdoc"
        )
        .def(
            "_get_farfields",
            [](Setup &self, const FibonacciMesh &mesh, const double distance) {
                auto [farfield_array, farfield_shape] = self.get_farfields(mesh, distance);
                return vector_to_numpy_copy(farfield_array, farfield_shape);
            },
            pybind11::arg("mesh"),
            pybind11::arg("distance") = 1.0,
            R"pbdoc(
                Retrieves the far-field patterns for a combination of scatterers and sources on a Fibonacci mesh.

                Parameters
                ----------
                mesh : FibonacciMesh
                    The Fibonacci mesh for far-field sampling.
                distance : float, optional
                    The distance at which to compute the far-fields. Default is 1.0.

                Returns
                -------
                numpy.ndarray
                    A numpy array containing the far-field patterns.
            )pbdoc"
        );

    GetterMap getters{{"coupling", nullptr}};
    bind_getter<&BaseScatterer::get_a1>(setup, getters, "a1");
    bind_getter<&BaseScatterer::get_a2>(setup, getters, "a2");
    bind_getter<&BaseScatterer::get_a3>(setup, getters, "a3");
    bind_getter<&BaseScatterer::get_b1>(setup, getters, "b1");
    bind_getter<&BaseScatterer::get_b2>(setup, getters, "b2");
    bind_getter<&BaseScatterer::get_b3>(setup, getters, "b3");
    bind_getter<&BaseScatterer::get_a11>(setup, getters, "a11");
    bind_getter<&BaseScatterer::get_a12>(setup, getters, "a12");
    bind_getter<&BaseScatterer::get_a13>(setup, getters, "a13");
    bind_getter<&BaseScatterer::get_b11>(setup, getters, "b11");
    bind_getter<&BaseScatterer::get_b12>(setup, getters, "b12");
    bind_getter<&BaseScatterer::get_b13>(setup, getters, "b13");
    bind_getter<&BaseScatterer::get_a21>(setup, getters, "a21");
    bind_getter<&BaseScatterer::get_a22>(setup, getters, "a22");
    bind_getter<&BaseScatterer::get_a23>(setup, getters, "a23");
    bind_getter<&BaseScatterer::get_b21>(setup, getters, "b21");
    bind_getter<&BaseScatterer::get_b22>(setup, getters, "b22");
    bind_getter<&BaseScatterer::get_b23>(setup, getters, "b23");
    bind_getter<&BaseScatterer::get_Qsca>(setup, getters, "Qsca");
    bind_getter<&BaseScatterer::get_Qext>(setup, getters, "Qext");
    bind_getter<&BaseScatterer::get_Qabs>(setup, getters, "Qabs");
    bind_getter<&BaseScatterer::get_Qpr>(setup, getters, "Qpr");
    bind_getter<&BaseScatterer::get_Qforward>(setup, getters, "Qforward");
    bind_getter<&BaseScatterer::get_Qback>(setup, getters, "Qback");
    bind_getter<&BaseScatterer::get_Qratio>(setup, getters, "Qratio");
    bind_getter<&BaseScatterer::get_Csca>(setup, getters, "Csca");
    bind_getter<&BaseScatterer::get_Cext>(setup, getters, "Cext");
    bind_getter<&BaseScatterer::get_Cabs>(setup, getters, "Cabs");
    bind_getter<&BaseScatterer::get_Cpr>(setup, getters, "Cpr");
    bind_getter<&BaseScatterer::get_Cforward>(setup, getters, "Cforward");
    bind_getter<&BaseScatterer::get_Cback>(setup, getters, "Cback");
    bind_getter<&BaseScatterer::get_Cratio>(setup, getters, "Cratio");
    bind_getter<&BaseScatterer::get_g>(setup, getters, "g");

    setup.def("_get_measures_chunk", [getters](Setup &self, const std::vector<std::string> &names, size_t begin, size_t end) {
        std::vector<Setup::Getter> requested;
        requested.reserve(names.size());

        for (const auto &name : names) {
            const auto entry = getters.find(name);

            if (entry == getters.end())
                throw std::invalid_argument("Unknown measure: " + name);

            requested.push_back(entry->second);
        }

        auto [output, shape] = self.get_measures_chunk(requested, begin, end);
        return vector_to_numpy_copy(output, shape);
    });
    setup.def("_get_measures", [getters](Setup &self, const std::vector<std::string> &names) {
        std::vector<Setup::Getter> requested;
        requested.reserve(names.size());

        for (const auto &name : names) {
            const auto entry = getters.find(name);

            if (entry == getters.end())
                throw std::invalid_argument("Unknown measure: " + name);

            requested.push_back(entry->second);
        }

        auto [output, shape] = self.get_measures(requested);
        return vector_to_numpy_copy(output, shape);
    });
}
