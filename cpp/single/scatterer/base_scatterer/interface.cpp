#include "../interface.h"
#include "../cylinder/cylinder.h"
#include "./base_scatterer.h"
#include <pint/pint.h>
#include <pybind11/pybind11.h>
#include <sstream>
#include <utils/numpy_interface.h>

namespace py = pybind11;

void register_base_scatterer(py::module_ &module) {

    py::object ureg = get_shared_ureg();

    py::class_<BaseScatterer, std::shared_ptr<BaseScatterer>>(module, "BaseScatterer")
        .def_readonly("max_order", &BaseScatterer::max_order, "Current multipole truncation order, or zero before automatic initialization.")
        .def(
            "init",
            &BaseScatterer::init,
            py::arg("source"),
            py::arg("max_order") = 0,
            R"pbdoc(
                Initializes the scatterer by computing size parameter, cross section, and scattering coefficients.

                Parameters
                ----------
                source : BaseSource
                    The source of the electromagnetic field, used to determine incident field properties for scatterer initialization.
                max_order : int, optional
                    The maximum order of the coefficients to compute (default is 0, which means it will be computed based on the size parameter).
            )pbdoc"
        )
        .def(
            "compute_cn_dn",
            &BaseScatterer::compute_cn_dn,
            py::arg("max_order") = 0,
            R"pbdoc(
                Computes the coefficients cn and dn for the scatterer.

                Parameters
                ----------
                max_order : int, optional
                    The maximum order of the coefficients to compute (default is 0, which means it will be computed based on the size parameter).
            )pbdoc"
        )
        .def(
            "compute_an_bn",
            &BaseScatterer::compute_an_bn,
            py::arg("max_order") = 0,
            R"pbdoc(
                Computes the coefficients an and bn for the scatterer.
                Parameters
                ----------
                max_order : int, optional
                    The maximum order of the coefficients to compute (default is 0, which means it will be computed based on the size parameter).
            )pbdoc"
        )
        .def(
            "get_coefficient",
            &BaseScatterer::get_coefficient,
            py::arg("type"),
            py::arg("order"),
            R"pbdoc(
                Returns a specific scattering coefficient for a given type and order.

                Parameters
                ----------
                type : str
                    The type of coefficient ('an', 'bn', 'cn', 'dn').
                order : int
                    The order of the scattering coefficient.

                Returns
                -------
                float
                    The value of the specified scattering coefficient.
            )pbdoc"
        )
        .def(
            "__repr__",
            [](const BaseScatterer &self) {
                std::ostringstream stream;
                stream << "<BaseScatterer"
                       << " max_order=" << self.max_order << ", size_parameter=" << self.size_parameter << ", cross_section=" << self.cross_section << (dynamic_cast<const InfiniteCylinder *>(&self) ? " m" : " m^2") << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the initialized scatterer state.
            )pbdoc"
        );
}
