#include "labeled_array.h"

#include <pybind11/stl.h>

#include <algorithm>
#include <stdexcept>

PYBIND11_MODULE(labeled_array, module) {
    module.doc() = "Small native labeled-array container for experiment results.";
    py::class_<LabeledArray>(module, "LabeledArray")
        .def(py::init<py::object, std::vector<std::string>, py::dict, py::dict, py::object>(), py::arg("values"), py::arg("dims"), py::arg("coords") = py::dict(), py::arg("attrs") = py::dict(), py::arg("name") = py::none())
        .def_property_readonly("values", &LabeledArray::to_numpy)
        .def_property_readonly("dims", &LabeledArray::dims)
        .def_readonly("coords", &LabeledArray::coords_)
        .def_readonly("attrs", &LabeledArray::attrs_)
        .def_property_readonly("diagnostics", [](const LabeledArray &self) { return self.attrs_.attr("get")("diagnostics"); })
        .def_readonly("name", &LabeledArray::name_)
        .def_property_readonly("shape", &LabeledArray::shape)
        .def_property_readonly("ndim", [](const LabeledArray &self) { return self.values_.ndim(); })
        .def(
            "__array__",
            [](const LabeledArray &self, py::object dtype, py::object copy) { return py::module_::import("numpy").attr("asarray")(self.as_numpy(), py::arg("dtype") = dtype, py::arg("copy") = copy); },
            py::arg("dtype") = py::none(),
            py::arg("copy") = py::none(),
            "Return numeric values without coordinates, dimension labels or units. Storage may be shared unless copy=True."
        )
        .def("to_numpy", &LabeledArray::to_numpy)
        .def("as_numpy", &LabeledArray::as_numpy)
        .def_property_readonly("magnitude", &LabeledArray::as_numpy)
        .def_property_readonly("quantity", &LabeledArray::quantity)
        .def_property_readonly(
            "units",
            [](const LabeledArray &self) -> py::object {
                const py::object value = self.quantity();
                return value.attr("units");
            }
        )
        .def("to", &LabeledArray::to, py::arg("unit"))
        .def("as_dataframe", &LabeledArray::as_dataframe)
        .def("isel", &LabeledArray::isel, py::arg("indexers"))
        .def(
            "__getitem__",
            [](const LabeledArray &self, const std::string &measure) {
                if (!self.attrs_.contains("measures"))
                    throw py::key_error(measure);

                const auto measures = self.attrs_["measures"].cast<py::sequence>();
                py::ssize_t index = -1;
                for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(measures.size()); ++i)
                    if (py::str(measures[i]).cast<std::string>() == measure) {
                        index = i;
                        break;
                    }
                if (index < 0)
                    throw py::key_error(measure);

                LabeledArray result = self;
                if (std::find(self.dims_.begin(), self.dims_.end(), "measure") != self.dims_.end()) {
                    const py::object coordinates = self.coords_["measure"].attr("tolist")();
                    if (!coordinates.equal(py::list(measures)))
                        throw std::invalid_argument("measure coordinates must match measure metadata.");
                    py::dict selection;
                    selection["measure"] = index;
                    result = self.isel(selection);
                }
                result.name_ = py::str(measure);
                result.attrs_ = result.attrs_.attr("copy")();
                result.attrs_["measures"] = py::make_tuple(measure);
                if (result.attrs_.contains("units")) {
                    const py::dict units = result.attrs_["units"].cast<py::dict>();
                    py::dict selected_units;
                    if (units.contains(py::str(measure)))
                        selected_units[py::str(measure)] = units[py::str(measure)];
                    result.attrs_["units"] = selected_units;
                }
                return result;
            },
            py::arg("measure")
        )
        .def(
            "mean",
            [](const LabeledArray &self, py::object dim, py::object x) {
                if (!dim.is_none() && !x.is_none())
                    throw std::invalid_argument("provide either dim= or x=, not both");
                return self.mean(x.is_none() ? dim : x);
            },
            py::arg("dim") = py::none(),
            py::arg("x") = py::none()
        )
        .def("plot", &LabeledArray::plot, py::arg("x") = py::none(), py::arg("y") = py::none(), py::arg("ax") = py::none(), py::arg("cmap") = py::str("viridis"), py::arg("std") = py::none(), py::arg("alpha") = 0.4, py::arg("legend") = true, py::arg("show") = true)
        .def("__repr__", &LabeledArray::repr);
}
