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
#include <pybind11/stl.h>

#include <pint/pint.h>

#include <utils/numpy_interface.h>

#include <single/scatterer/utils.h>

#include "./sphere.h"

namespace py = pybind11;

void register_sphere(py::module_ &module) {
    py::object ureg = get_shared_ureg();

    py::class_<Sphere, BaseScatterer, std::shared_ptr<Sphere>>(
        module,
        "Sphere",
        R"pbdoc(
            Spherical scatterer for Lorenz Mie simulations.

            The sphere is defined by its diameter, material, surrounding medium,
            and optional maximum multipole order. It exposes the Mie scattering
            coefficients and basic geometric properties used by the PyMieSim
            scattering engine.
        )pbdoc"
    )
        .def(
            py::init([ureg](const py::object &diameter, const py::object &material, const py::object &medium, const std::size_t max_order, const py::object &position) {
                const double diameter_meter = validated_quantity(diameter, "meter", "diameter", true).attr("to")("meter").attr("magnitude").cast<double>();

                const std::shared_ptr<BaseMaterial> parsed_material = parse_material_object(material, ureg);

                const std::shared_ptr<BaseMedium> parsed_medium = parse_medium_object(medium, ureg);

                auto sphere = std::make_shared<Sphere>(diameter_meter, std::move(parsed_material), std::move(parsed_medium), max_order);

                if (!position.is_none()) {
                    auto coordinates = py::array::ensure(validated_quantity(position, "meter", "position").attr("to")("meter").attr("magnitude"));

                    if (!coordinates || coordinates.ndim() != 1 || coordinates.shape(0) != 3 || coordinates.dtype().kind() == 'c')
                        throw py::value_error("position must be a real length vector of shape (3,).");

                    sphere->position = coordinates.cast<std::array<double, 3>>();

                    for (double coordinate : sphere->position)
                        if (!std::isfinite(coordinate))
                            throw py::value_error("position coordinates must be finite.");
                }

                return sphere;
            }),
            py::arg("diameter"),
            py::arg("material"),
            py::arg("medium"),
            py::arg("max_order") = 0,
            py::kw_only(),
            py::arg("position") = py::none(),
            R"pbdoc(
                Construct a spherical scatterer.

                Parameters
                ----------
                diameter : pint.Quantity
                    Sphere diameter. The value is converted internally to meters.
                material : BaseMaterial or complex
                    Sphere material model, or a constant complex refractive index.
                medium : BaseMedium or float
                    Surrounding medium model, or a constant real refractive index.
                max_order : int, optional
                    Maximum multipole order used in the Mie expansion. If zero,
                    the implementation chooses an appropriate truncation order.

                position : pint.Quantity, optional
                    Sphere center [x, y, z] relative to the Gaussian waist. Defaults to the origin.

                Notes
                -----
                The material and medium may be dispersive objects or constant
                refractive indices, depending on the Python object passed to the
                constructor.
            )pbdoc"
        )
        .def_property_readonly("position", [ureg](const Sphere &sphere) { return ureg.attr("Quantity")(py::cast(sphere.position), "meter"); })
        .def(
            "__repr__",
            [](const Sphere &self) {
                std::ostringstream stream;
                stream << "<Sphere"
                       << " diameter=" << self.diameter << " m"
                       << ", max_order=" << self.max_order << ", material=" << py::repr(py::cast(self.material)).cast<std::string>() << ", medium=" << py::repr(py::cast(self.medium)).cast<std::string>() << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the sphere parameters.
            )pbdoc"
        )
        .def_readonly_static(
            "property_names",
            &Sphere::property_names,
            R"pbdoc(
                Names of the physical properties exposed by the sphere.
            )pbdoc"
        )
        .def(
            "print_properties",
            [](const Sphere &self, int precision) { py::print(self.properties_table(precision), py::arg("end") = ""); },
            py::arg("precision") = 4,
            R"pbdoc(
                Print the sphere properties to standard output.

                Parameters
                ----------
                precision : int, optional
                    Decimal places used in scientific notation (default: 4).
            )pbdoc"
        )
        .def_property_readonly(
            "diameter",
            [ureg](const Sphere &self) { return (py::float_(self.diameter) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Sphere diameter.

                Returns
                -------
                pint.Quantity
                    Diameter expressed as a compact length unit.
            )pbdoc"
        )
        .def_readonly(
            "material",
            &Sphere::material,
            R"pbdoc(
                Material model of the sphere.
            )pbdoc"
        )
        .def_readonly(
            "medium",
            &Sphere::medium,
            R"pbdoc(
                Medium surrounding the sphere.
            )pbdoc"
        )
        .def_property_readonly(
            "radius",
            [ureg](const Sphere &self) { return (py::float_(self.diameter / 2.0) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Sphere radius.

                Returns
                -------
                pint.Quantity
                    Radius expressed as a compact length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "volume",
            [ureg](const Sphere &self) {
                const double radius = self.diameter / 2.0;
                const double volume = (4.0 / 3.0) * Constants::PI * std::pow(radius, 3);

                return (py::float_(volume) * ureg.attr("meter**3")).attr("to_compact")();
            },
            R"pbdoc(
                Sphere volume.

                Returns
                -------
                pint.Quantity
                    Volume expressed as a compact cubic length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "an",
            [](Sphere &self) { return vector_as_numpy_view(self, self.an); },
            R"pbdoc(
                Electric type external Mie coefficients \(a_n\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the external scattering
                    coefficients \(a_n\).
            )pbdoc"
        )
        .def_property_readonly(
            "bn",
            [](Sphere &self) { return vector_as_numpy_view(self, self.bn); },
            R"pbdoc(
                Magnetic type external Mie coefficients \(b_n\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the external scattering
                    coefficients \(b_n\).
            )pbdoc"
        )
        .def_property_readonly(
            "cn",
            [](Sphere &self) { return vector_as_numpy_view(self, self.cn); },
            R"pbdoc(
                Electric type internal Mie coefficients \(c_n\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the internal coefficients
                    \(c_n\).
            )pbdoc"
        )
        .def_property_readonly(
            "dn",
            [](Sphere &self) { return vector_as_numpy_view(self, self.dn); },
            R"pbdoc(
                Magnetic type internal Mie coefficients \(d_n\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the internal coefficients
                    \(d_n\).
            )pbdoc"
        );
}