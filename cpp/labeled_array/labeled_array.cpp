#include "labeled_array.h"
#include <pybind11/stl.h>

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>

LabeledArray::LabeledArray(py::object values, std::vector<std::string> dims, py::dict coords, py::dict attrs, py::object name) : values_(py::array::ensure(values)), dims_(std::move(dims)), coords_(std::move(coords)), attrs_(std::move(attrs)), name_(std::move(name)) {
    if (!values_)
        throw std::invalid_argument("values must be convertible to a NumPy array");
    if (static_cast<std::size_t>(values_.ndim()) != dims_.size())
        throw std::invalid_argument("the number of dimension names must match values.ndim");

    for (std::size_t axis = 0; axis < dims_.size(); ++axis) {
        if (dims_[axis].empty())
            throw std::invalid_argument("dimension names cannot be empty");
        if (std::find(dims_.begin(), dims_.begin() + static_cast<long>(axis), dims_[axis]) != dims_.begin() + static_cast<long>(axis))
            throw std::invalid_argument("dimension names must be unique");

        py::str dimension(dims_[axis]);
        if (!coords_.contains(dimension)) {
            py::module_ numpy = py::module_::import("numpy");
            coords_[dimension] = numpy.attr("arange")(values_.shape(axis));
        }

        py::array coordinate = py::array::ensure(coords_[dimension]);
        if (!coordinate || coordinate.ndim() != 1 || coordinate.shape(0) != values_.shape(axis))
            throw std::invalid_argument("each coordinate must be one-dimensional and match its axis length");
        coords_[dimension] = coordinate;
    }

    for (std::pair<py::handle, py::handle> item : coords_) {
        std::string dimension = py::cast<std::string>(item.first);
        if (std::find(dims_.begin(), dims_.end(), dimension) == dims_.end())
            throw std::invalid_argument("coordinates may only be provided for named dimensions");
    }
}

py::array LabeledArray::to_numpy() const {
    return values_;
}

py::array LabeledArray::as_numpy() const {
    return values_;
}

py::object LabeledArray::quantity() const {
    if (!attrs_.contains("measures") || !attrs_.contains("units"))
        throw std::invalid_argument("Quantity conversion requires measure and unit metadata.");
    const auto measures = attrs_["measures"].cast<py::sequence>();
    if (measures.size() != 1)
        throw std::invalid_argument("Select one measure before accessing its quantity.");
    const auto units = attrs_["units"].cast<py::dict>();
    return py::module_::import("PyMieSim.units").attr("ureg").attr("Quantity")(as_numpy(), units[measures[0]]);
}

LabeledArray LabeledArray::to(py::object unit) const {
    const py::object converted = quantity().attr("to")(unit);
    py::dict attributes = attrs_.attr("copy")();
    const auto measures = attributes["measures"].cast<py::sequence>();
    py::dict units;
    units[measures[0]] = converted.attr("units");
    attributes["units"] = units;
    return LabeledArray(converted.attr("magnitude"), dims_, coords_, attributes, name_);
}

py::object LabeledArray::as_dataframe() const {
    py::module_ numpy = py::module_::import("numpy");
    py::object dataframe_type = py::module_::import("pandas").attr("DataFrame");
    py::dict columns;

    auto add_coordinate_column = [this, &numpy, &columns](std::size_t coordinate_axis, const std::string &dimension, py::array source_values) {
        py::array coordinate = coords_[py::str(dimension)];
        py::tuple coordinate_shape(source_values.ndim());
        for (py::ssize_t i = 0; i < source_values.ndim(); ++i)
            coordinate_shape[i] = py::int_(i == static_cast<py::ssize_t>(coordinate_axis) ? source_values.shape(i) : 1);
        py::tuple value_shape(source_values.ndim());
        for (py::ssize_t i = 0; i < source_values.ndim(); ++i)
            value_shape[i] = py::int_(source_values.shape(i));
        py::object reshaped = coordinate.attr("reshape")(coordinate_shape);
        py::object broadcasted = numpy.attr("broadcast_to")(reshaped, value_shape);
        columns[py::str(dimension)] = broadcasted.attr("reshape")(-1);
    };

    bool has_measure_axis = !dims_.empty() && dims_[0] == "measure";
    if (has_measure_axis) {
        py::array first_measure = py::array::ensure(numpy.attr("take")(values_, 0, py::arg("axis") = 0));
        for (std::size_t axis = 1; axis < dims_.size(); ++axis)
            add_coordinate_column(axis - 1, dims_[axis], first_measure);
        py::array measure_names = coords_[py::str("measure")];
        for (py::ssize_t index = 0; index < measure_names.shape(0); ++index) {
            py::object measure = measure_names.attr("__getitem__")(index);
            py::object measure_values = numpy.attr("take")(values_, index, py::arg("axis") = 0);
            columns[measure] = measure_values.attr("reshape")(-1);
        }
    } else {
        for (std::size_t axis = 0; axis < dims_.size(); ++axis)
            add_coordinate_column(axis, dims_[axis], values_);
        std::string value_name = name_.is_none() ? "value" : py::cast<std::string>(name_);
        columns[py::str(value_name)] = values_.attr("reshape")(-1);
    }

    if (attrs_.contains("paired_coordinates") && std::find(dims_.begin(), dims_.end(), "sample") != dims_.end()) {
        py::dict paired = attrs_["paired_coordinates"].cast<py::dict>();
        for (auto item : paired) {
            py::object coordinate = py::reinterpret_borrow<py::object>(item.second);
            if (py::hasattr(coordinate, "magnitude"))
                coordinate = coordinate.attr("magnitude");
            py::array values = py::array::ensure(coordinate);
            if (!values)
                throw std::invalid_argument("Paired coordinates must be array-like.");
            if (values.ndim() == 1) {
                columns[item.first] = values;
            } else if (values.ndim() == 2 && values.shape(1) == 3 && py::str(item.first).cast<std::string>() == "scatterer:position") {
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const std::string name = std::string("scatterer:") + "xyz"[axis];
                    columns[py::str(name)] = values.attr("__getitem__")(py::make_tuple(py::slice(py::none(), py::none(), py::none()), py::int_(axis)));
                }
            } else {
                throw std::invalid_argument("Paired coordinates must be one-dimensional or Cartesian positions.");
            }
        }
    }

    py::object dataframe = dataframe_type(columns);
    py::dict dataframe_attrs = dataframe.attr("attrs").cast<py::dict>();
    for (std::pair<py::handle, py::handle> item : attrs_)
        dataframe_attrs[item.first] = item.second;
    if (attrs_.contains(py::str("coordinate_units"))) {
        py::dict units;
        if (attrs_.contains(py::str("units")))
            units = attrs_.attr("__getitem__")(py::str("units")).cast<py::dict>();
        py::dict coordinate_units = attrs_[py::str("coordinate_units")].cast<py::dict>();
        for (std::pair<py::handle, py::handle> item : coordinate_units)
            units[item.first] = item.second;
        dataframe_attrs[py::str("units")] = units;
    }
    return dataframe;
}

LabeledArray LabeledArray::isel(py::dict indexers) const {
    py::module_ numpy = py::module_::import("numpy");
    py::object selected_values = values_;
    std::vector<std::string> new_dims;
    py::dict new_coords;
    py::dict selected_attrs = attrs_.attr("copy")();
    py::object selected_name = name_;
    py::ssize_t current_axis = 0;

    for (std::size_t axis = 0; axis < dims_.size(); ++axis) {
        py::str dimension(dims_[axis]);
        bool provided = indexers.contains(dimension);
        if (!provided) {
            new_dims.push_back(dims_[axis]);
            new_coords[dimension] = coords_[dimension];
            ++current_axis;
            continue;
        }
        py::object selector = indexers[dimension];

        if (dims_[axis] == "sample" && selected_attrs.contains("paired_coordinates")) {
            py::dict coordinates = selected_attrs["paired_coordinates"].cast<py::dict>();
            py::dict selected;
            for (auto item : coordinates)
                selected[item.first] = py::reinterpret_borrow<py::object>(item.second).attr("__getitem__")(selector);
            selected_attrs["paired_coordinates"] = selected;
        }

        if (selected_attrs.contains("position_dimension") && dimension.equal(selected_attrs["position_dimension"])) {
            auto positions = selected_attrs["positions"].attr("__getitem__")(selector);
            selected_attrs["positions"] = positions.attr("reshape")(-1, 3);

            if (py::isinstance<py::int_>(selector))
                selected_attrs.attr("pop")("position_dimension");
        }

        py::object selected_coordinate;
        if (py::isinstance<py::int_>(selector)) {
            py::ssize_t index = selector.cast<py::ssize_t>();
            selected_values = numpy.attr("take")(selected_values, index, py::arg("axis") = current_axis);
            selected_coordinate = numpy.attr("take")(coords_[dimension], index);
            if (dims_[axis] == "measure") {
                selected_name = py::str(selected_coordinate);
                selected_attrs["measures"] = py::make_tuple(selected_name);
                for (const char *key : {"units", "weighting"}) {
                    if (selected_attrs.contains(key)) {
                        py::dict source = selected_attrs[key].cast<py::dict>();
                        py::dict chosen;
                        if (source.contains(selected_name))
                            chosen[selected_name] = source[selected_name];
                        selected_attrs[key] = chosen;
                    }
                }
            }
            continue;
        }
        if (!py::isinstance<py::slice>(selector))
            throw std::invalid_argument("isel currently accepts only integer and slice indexers");

        py::tuple selectors(selected_values.attr("ndim").cast<std::size_t>());
        for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(selectors.size()); ++i)
            selectors[i] = py::slice(py::none(), py::none(), py::none());
        selectors[current_axis] = selector;
        selected_values = selected_values.attr("__getitem__")(selectors);
        selected_coordinate = coords_[dimension].attr("__getitem__")(selector);
        if (dims_[axis] == "measure") {
            const py::list selected_measures = selected_coordinate.attr("tolist")();
            selected_attrs["measures"] = py::tuple(selected_measures);
            for (const char *key : {"units", "weighting"}) {
                if (selected_attrs.contains(key)) {
                    const py::dict source = selected_attrs[key].cast<py::dict>();
                    py::dict chosen;
                    for (const auto measure : selected_measures)
                        if (source.contains(measure))
                            chosen[measure] = source[measure];
                    selected_attrs[key] = chosen;
                }
            }
        }
        new_dims.push_back(dims_[axis]);
        new_coords[dimension] = selected_coordinate;
        ++current_axis;
    }

    return LabeledArray(selected_values, new_dims, new_coords, selected_attrs, selected_name);
}

py::object LabeledArray::mean(py::object dimension) const {
    py::module_ numpy = py::module_::import("numpy");
    if (dimension.is_none()) {
        if (std::find(dims_.begin(), dims_.end(), "measure") != dims_.end())
            throw std::invalid_argument("Select a measure before reducing; different measures may have different units.");
        return numpy.attr("mean")(values_);
    }

    std::string dim = py::cast<std::string>(dimension);
    if (dim == "measure")
        throw std::invalid_argument("Select a measure before reducing; different measures may have different units.");
    std::vector<std::string>::const_iterator iterator = std::find(dims_.begin(), dims_.end(), dim);
    if (iterator == dims_.end())
        throw std::invalid_argument("unknown dimension: " + dim);
    std::size_t axis = static_cast<std::size_t>(std::distance(dims_.begin(), iterator));
    py::object reduced = numpy.attr("mean")(values_, py::arg("axis") = axis);
    std::vector<std::string> new_dims;
    py::dict new_coords;
    for (std::size_t i = 0; i < dims_.size(); ++i) {
        if (i != axis) {
            new_dims.push_back(dims_[i]);
            new_coords[py::str(dims_[i])] = coords_[py::str(dims_[i])];
        }
    }
    return py::cast(LabeledArray(reduced, new_dims, new_coords, attrs_, name_));
}

py::object LabeledArray::plot(py::object x, py::object y, py::object ax, py::object cmap, py::object std_dimension, double alpha, bool show_legend, bool show) const {
    return py::module_::import("PyMieSim.result_plot")
        .attr("plot_result")(py::arg("result") = py::cast(this, py::return_value_policy::reference), py::arg("x") = x, py::arg("y") = y, py::arg("ax") = ax, py::arg("cmap") = cmap, py::arg("std") = std_dimension, py::arg("alpha") = alpha, py::arg("legend") = show_legend, py::arg("show") = show);
}

py::tuple LabeledArray::dims() const {
    py::tuple result(dims_.size());
    for (std::size_t i = 0; i < dims_.size(); ++i)
        result[i] = py::str(dims_[i]);
    return result;
}

py::tuple LabeledArray::shape() const {
    py::tuple result(values_.ndim());
    for (py::ssize_t i = 0; i < values_.ndim(); ++i)
        result[i] = py::int_(values_.shape(i));
    return result;
}

std::string LabeledArray::repr() const {
    std::ostringstream stream;
    if (!name_.is_none() && attrs_.contains("measures") && attrs_.contains("units")) {
        const auto measures = attrs_["measures"].cast<py::sequence>();
        const auto units = attrs_["units"].cast<py::dict>();
        if (measures.size() == 1 && units.contains(measures[0]) && values_.ndim() == 0) {
            const py::object formatted = py::module_::import("builtins").attr("format")(quantity(), ".5g~P");
            stream << py::str(name_).cast<std::string>() << " = " << py::str(formatted).cast<std::string>();
            return stream.str();
        }
    }
    stream << "LabeledArray(";
    if (!name_.is_none())
        stream << "name=" << py::repr(name_).cast<std::string>() << ", ";
    stream << "shape=" << py::str(shape()).cast<std::string>() << ", dims=" << py::str(dims()).cast<std::string>() << ")";
    return stream.str();
}
