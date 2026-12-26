#include "interface.h"
#include "cluster/waves.h"
#include <pint/pint.h>
#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

PYBIND11_MODULE(scatterer, module) {
    module.doc() = R"pbdoc(
        Lorenz-Mie Theory (LMT) C++ binding module for PyMieSim Python package.

        This module provides C++ bindings for the PyMieSim Python package, which implements the Lorenz-Mie Theory (LMT) for light scattering by spherical particles and other scatterers.
    )pbdoc";

    register_base_scatterer(module);

    register_sphere(module);

    register_coreshell(module);

    register_cylinder(module);
    module.def("_radial", &cluster::radial);
    module.def("_layers", &cluster::layers, pybind11::call_guard<pybind11::gil_scoped_release>());
    module.def(
        "_excite",
        [](const std::vector<cluster::Point> &centers, const cluster::Vector &incident, const cluster::Vector &response, int order) {
            auto result = cluster::excite(centers, incident, response, order);
            return std::make_pair(std::move(result.values), result.relative_residual);
        },
        pybind11::call_guard<pybind11::gil_scoped_release>()
    );
}
