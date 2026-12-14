#include "../interface.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <pint/pint.h>

#include <utils/numpy_interface.h>

#include <single/scatterer/utils.h>

#include "./cylinder.h"

namespace py = pybind11;

void register_cylinder(py::module_ &module) {
    py::object ureg = get_shared_ureg();

    py::class_<InfiniteCylinder, BaseScatterer, std::shared_ptr<InfiniteCylinder>>(
        module,
        "InfiniteCylinder",
        R"pbdoc(
            Infinite cylindrical scatterer for Lorenz Mie simulations.

            The cylinder is defined by its diameter, material, surrounding
            medium, and optional maximum expansion order. It exposes the
            cylindrical scattering coefficients and basic geometric properties
            used by the PyMieSim scattering engine.
        )pbdoc"
    )
        .def(
            py::init([ureg](const py::object &diameter, const py::object &material, const py::object &medium, const std::size_t max_order) {
                const double diameter_meter = validated_quantity(diameter, "meter", "diameter", true).attr("to")("meter").attr("magnitude").cast<double>();

                const std::shared_ptr<BaseMaterial> parsed_material = parse_material_object(material, ureg);

                const std::shared_ptr<BaseMedium> parsed_medium = parse_medium_object(medium, ureg);

                return std::make_shared<InfiniteCylinder>(diameter_meter, std::move(parsed_material), std::move(parsed_medium), max_order);
            }),
            py::arg("diameter"),
            py::arg("material"),
            py::arg("medium"),
            py::arg("max_order") = 0,
            R"pbdoc(
                Construct an infinite cylindrical scatterer.

                Parameters
                ----------
                diameter : pint.Quantity
                    Cylinder diameter. The value is converted internally to
                    meters.
                material : BaseMaterial or complex
                    Cylinder material model, or a constant complex refractive
                    index.
                medium : BaseMedium or float
                    Surrounding medium model, or a constant real refractive
                    index.
                max_order : int, optional
                    Maximum expansion order used in the cylindrical Mie
                    calculation. If zero, the implementation chooses an
                    appropriate truncation order.

                Notes
                -----
                The cylinder is infinite in the scattering model. The plotting
                helper draws a finite cylinder only as a normalized visual
                representation.
            )pbdoc"
        )
        .def(
            "__repr__",
            [](const InfiniteCylinder &self) {
                std::ostringstream stream;
                stream << "<InfiniteCylinder"
                       << " diameter=" << self.diameter << " m"
                       << ", max_order=" << self.max_order << ", material=" << py::repr(py::cast(self.material)).cast<std::string>() << ", medium=" << py::repr(py::cast(self.medium)).cast<std::string>() << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the infinite-cylinder parameters.
            )pbdoc"
        )
        .def_readonly_static(
            "property_names",
            &InfiniteCylinder::property_names,
            R"pbdoc(
                Names of the physical properties exposed by the cylinder.
            )pbdoc"
        )
        .def_property_readonly(
            "diameter",
            [ureg](const InfiniteCylinder &self) { return (py::float_(self.diameter) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Cylinder diameter.

                Returns
                -------
                pint.Quantity
                    Diameter expressed as a compact length unit.
            )pbdoc"
        )
        .def(
            "print_properties",
            [](const InfiniteCylinder &self, int precision) { py::print(self.properties_table(precision), py::arg("end") = ""); },
            py::arg("precision") = 4,
            R"pbdoc(
                Print the cylinder properties to standard output.

                Parameters
                ----------
                precision : int, optional
                    Decimal places used in scientific notation (default: 4).
            )pbdoc"
        )
        .def_readonly(
            "material",
            &InfiniteCylinder::material,
            R"pbdoc(
                Material model of the cylinder.
            )pbdoc"
        )
        .def_readonly(
            "medium",
            &InfiniteCylinder::medium,
            R"pbdoc(
                Medium surrounding the cylinder.
            )pbdoc"
        )
        .def_property_readonly(
            "radius",
            [ureg](const InfiniteCylinder &self) { return (py::float_(self.diameter / 2.0) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Cylinder radius.

                Returns
                -------
                pint.Quantity
                    Radius expressed as a compact length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "a1n",
            [](InfiniteCylinder &self) { return vector_as_numpy_view(self, self.a1n); },
            R"pbdoc(
                Cylindrical scattering coefficients \(a_{1n}\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the \(a_{1n}\)
                    coefficients.
            )pbdoc"
        )
        .def_property_readonly(
            "b1n",
            [](InfiniteCylinder &self) { return vector_as_numpy_view(self, self.b1n); },
            R"pbdoc(
                Cylindrical scattering coefficients \(b_{1n}\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the \(b_{1n}\)
                    coefficients.
            )pbdoc"
        )
        .def_property_readonly(
            "a2n",
            [](InfiniteCylinder &self) { return vector_as_numpy_view(self, self.a2n); },
            R"pbdoc(
                Cylindrical scattering coefficients \(a_{2n}\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the \(a_{2n}\)
                    coefficients.
            )pbdoc"
        )
        .def_property_readonly(
            "b2n",
            [](InfiniteCylinder &self) { return vector_as_numpy_view(self, self.b2n); },
            R"pbdoc(
                Cylindrical scattering coefficients \(b_{2n}\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the \(b_{2n}\)
                    coefficients.
            )pbdoc"
        );
}