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

#include "../three_layer_sphere/three_layer_sphere.h"
#include "./coreshell.h"

namespace py = pybind11;

void register_coreshell(py::module_ &module) {
    py::object ureg = get_shared_ureg();

    py::class_<CoreShell, BaseScatterer, std::shared_ptr<CoreShell>>(
        module,
        "CoreShell",
        R"pbdoc(
            Core shell spherical scatterer for Lorenz Mie simulations.

            The particle is defined by a spherical core, a concentric shell,
            their respective optical materials, and the surrounding medium. It
            exposes the Mie coefficients and geometric properties required by the
            PyMieSim scattering engine.
        )pbdoc"
    )
        .def(
            py::init([ureg](const py::object &core_diameter, const py::object &shell_thickness, const py::object &core_material, const py::object &shell_material, const py::object &medium, const int max_order, const py::object &position) {
                const double core_diameter_meter = validated_quantity(core_diameter, "meter", "core_diameter", true).attr("to")("meter").attr("magnitude").cast<double>();

                const double shell_thickness_meter = validated_quantity(shell_thickness, "meter", "shell_thickness", true).attr("to")("meter").attr("magnitude").cast<double>();

                const std::shared_ptr<BaseMaterial> parsed_core_material = parse_material_object(core_material, ureg);

                const std::shared_ptr<BaseMaterial> parsed_shell_material = parse_material_object(shell_material, ureg);

                const std::shared_ptr<BaseMedium> parsed_medium = parse_medium_object(medium, ureg);

                auto particle = std::make_shared<CoreShell>(core_diameter_meter, shell_thickness_meter, std::move(parsed_core_material), std::move(parsed_shell_material), std::move(parsed_medium), max_order);
                particle->position = parse_scatterer_position(position);
                return particle;
            }),
            py::arg("core_diameter"),
            py::arg("shell_thickness"),
            py::arg("core_material"),
            py::arg("shell_material"),
            py::arg("medium"),
            py::arg("max_order") = 0,
            py::kw_only(),
            py::arg("position") = py::none(),
            R"pbdoc(
                Construct a core shell spherical scatterer.

                Parameters
                ----------
                core_diameter : pint.Quantity
                    Diameter of the spherical core. The value is converted
                    internally to meters.
                shell_thickness : pint.Quantity
                    Thickness of the shell surrounding the core. The value is
                    converted internally to meters.
                core_material : BaseMaterial or complex
                    Core material model, or a constant complex refractive index.
                shell_material : BaseMaterial or complex
                    Shell material model, or a constant complex refractive index.
                medium : BaseMedium or float
                    Surrounding medium model, or a constant real refractive index.
                max_order : int, optional
                    Maximum multipole order used in the Mie expansion. If zero,
                    the implementation chooses an appropriate truncation order.
                position : pint.Quantity, optional
                    Core-shell center [x, y, z] relative to the Gaussian waist.
                    Defaults to the origin. A nonzero position requires Gaussian.

                Notes
                -----
                The external particle radius is
                ``core_diameter / 2 + shell_thickness``. The plotting helper uses
                normalized display radii and does not draw the particle at its
                physical nanometer scale.
            )pbdoc"
        )
        .def_property_readonly("position", [ureg](const CoreShell &particle) { return ureg.attr("Quantity")(py::cast(particle.position), "meter"); })
        .def(
            "__repr__",
            [](const CoreShell &self) {
                std::ostringstream stream;
                stream << "<CoreShell"
                       << " core_diameter=" << self.core_diameter << " m"
                       << ", shell_thickness=" << self.shell_thickness << " m"
                       << ", max_order=" << self.max_order << ", core_material=" << py::repr(py::cast(self.core_material)).cast<std::string>() << ", shell_material=" << py::repr(py::cast(self.shell_material)).cast<std::string>() << ", medium=" << py::repr(py::cast(self.medium)).cast<std::string>()
                       << ">";
                return stream.str();
            },
            R"pbdoc(
                Return a concise representation of the core-shell parameters.
            )pbdoc"
        )
        .def(
            "print_properties",
            [](const CoreShell &self, int precision) { py::print(self.properties_table(precision), py::arg("end") = ""); },
            py::arg("precision") = 4,
            R"pbdoc(
                Print the core shell scatterer properties to standard output.

                Parameters
                ----------
                precision : int, optional
                    Decimal places used in scientific notation (default: 4).
            )pbdoc"
        )
        .def_property_readonly(
            "core_diameter",
            [ureg](const CoreShell &self) { return (py::float_(self.core_diameter) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Diameter of the core.

                Returns
                -------
                pint.Quantity
                    Core diameter expressed as a compact length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "shell_thickness",
            [ureg](const CoreShell &self) { return (py::float_(self.shell_thickness) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Thickness of the shell.

                Returns
                -------
                pint.Quantity
                    Shell thickness expressed as a compact length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "total_diameter",
            [ureg](const CoreShell &self) { return (py::float_(self.total_diameter) * ureg.attr("meter")).attr("to_compact")(); },
            R"pbdoc(
                Outer diameter of the complete core-shell particle.
            )pbdoc"
        )
        .def_readonly(
            "core_material",
            &CoreShell::core_material,
            R"pbdoc(
                Material model of the core.
            )pbdoc"
        )
        .def_readonly(
            "shell_material",
            &CoreShell::shell_material,
            R"pbdoc(
                Material model of the shell.
            )pbdoc"
        )
        .def_readonly("medium", &CoreShell::medium, "Shared surrounding medium.")
        .def_readonly_static(
            "property_names",
            &CoreShell::property_names,
            R"pbdoc(
                Names of the physical properties exposed by the core shell scatterer.
            )pbdoc"
        )
        .def_property_readonly(
            "radius",
            [ureg](const CoreShell &self) {
                const double radius = self.core_diameter / 2.0 + self.shell_thickness;

                return (py::float_(radius) * ureg.attr("meter")).attr("to_compact")();
            },
            R"pbdoc(
                Outer radius of the core shell particle.

                Returns
                -------
                pint.Quantity
                    Outer radius expressed as a compact length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "volume",
            [ureg](const CoreShell &self) {
                const double core_radius = self.core_diameter / 2.0;
                const double shell_outer_radius = core_radius + self.shell_thickness;

                const double volume = (4.0 / 3.0) * Constants::PI * (shell_outer_radius * shell_outer_radius * shell_outer_radius - core_radius * core_radius * core_radius);

                return (py::float_(volume) * ureg.attr("meter**3")).attr("to_compact")();
            },
            R"pbdoc(
                Shell volume excluding the core volume.

                Returns
                -------
                pint.Quantity
                    Shell volume expressed as a compact cubic length unit.
            )pbdoc"
        )
        .def_property_readonly(
            "an",
            [](CoreShell &self) { return vector_as_numpy_view(self, self.an); },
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
            [](CoreShell &self) { return vector_as_numpy_view(self, self.bn); },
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
            [](CoreShell &self) { return vector_as_numpy_view(self, self.cn); },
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
            [](CoreShell &self) { return vector_as_numpy_view(self, self.dn); },
            R"pbdoc(
                Magnetic type internal Mie coefficients \(d_n\).

                Returns
                -------
                numpy.ndarray
                    Zero copy complex array containing the internal coefficients
                    \(d_n\).
            )pbdoc"
        );

    auto meter = ureg.attr("meter");
    py::class_<ThreeLayerSphere, BaseScatterer, std::shared_ptr<ThreeLayerSphere>>(module, "ThreeLayerSphere", R"doc(
        Concentric, nonmagnetic core and two shells under plane-wave illumination.

        Parameters
        ----------
        core_diameter : Quantity
            Positive core diameter.
        inner_shell_thickness, outer_shell_thickness : Quantity
            Nonnegative radial lengths. Zero removes the corresponding shell.
        core_material, inner_shell_material, outer_shell_material : complex or BaseMaterial
            Absolute refractive indices or wavelength-dependent materials from inside out.
        medium : float or BaseMedium
            Transparent host medium.
        max_order : int, optional
            Multipole truncation order. Zero selects the order automatically.
    )doc")
        .def(
            py::init([ureg](py::object diameter, py::object inner, py::object outer, py::object core_material, py::object inner_material, py::object outer_material, py::object medium, size_t order) {
                auto length = [](const py::object &value, const char *name) { return validated_quantity(value, "meter", name, true).attr("m_as")("meter").cast<double>(); };
                ThreeLayerSphere::Materials layers{parse_material_object(core_material, ureg), parse_material_object(inner_material, ureg), parse_material_object(outer_material, ureg)};
                return std::make_shared<ThreeLayerSphere>(length(diameter, "core_diameter"), length(inner, "inner_shell_thickness"), length(outer, "outer_shell_thickness"), std::move(layers), parse_medium_object(medium, ureg), order);
            }),
            py::arg("core_diameter"),
            py::arg("inner_shell_thickness"),
            py::arg("outer_shell_thickness"),
            py::arg("core_material"),
            py::arg("inner_shell_material"),
            py::arg("outer_shell_material"),
            py::arg("medium"),
            py::arg("max_order") = 0
        )
        .def_readonly_static("property_names", &ThreeLayerSphere::property_names)
        .def_property_readonly("core_diameter", [meter](const ThreeLayerSphere &s) { return py::float_(2 * s.radii[0]) * meter; })
        .def_property_readonly("inner_shell_thickness", [meter](const ThreeLayerSphere &s) { return py::float_(s.radii[1] - s.radii[0]) * meter; })
        .def_property_readonly("outer_shell_thickness", [meter](const ThreeLayerSphere &s) { return py::float_(s.radii[2] - s.radii[1]) * meter; })
        .def_property_readonly("total_diameter", [meter](const ThreeLayerSphere &s) { return py::float_(2 * s.radii[2]) * meter; })
        .def_property_readonly("radius", [meter](const ThreeLayerSphere &s) { return py::float_(s.radii[2]) * meter; })
        .def_property_readonly("core_material", [](const ThreeLayerSphere &s) { return s.materials[0]; })
        .def_property_readonly("inner_shell_material", [](const ThreeLayerSphere &s) { return s.materials[1]; })
        .def_property_readonly("outer_shell_material", [](const ThreeLayerSphere &s) { return s.materials[2]; })
        .def_property_readonly("medium", [](const ThreeLayerSphere &s) { return s.medium; })
        .def_property_readonly("an", [](const ThreeLayerSphere &s) { return vector_to_numpy_copy(s.an); })
        .def_property_readonly("bn", [](const ThreeLayerSphere &s) { return vector_to_numpy_copy(s.bn); })
        .def_property_readonly(
            "cn",
            [](ThreeLayerSphere &s) {
                s.compute_cn_dn();
                return vector_to_numpy_copy(s.cn);
            }
        )
        .def_property_readonly(
            "dn",
            [](ThreeLayerSphere &s) {
                s.compute_cn_dn();
                return vector_to_numpy_copy(s.dn);
            }
        )
        .def(
            "print_properties",
            [](const ThreeLayerSphere &s, int precision) { py::print(s.properties_table(precision)); },
            py::arg("precision") = 4
        )
        .def("__repr__", [](const ThreeLayerSphere &s) { return s.properties_table(5); });
}
