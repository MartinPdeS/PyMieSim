#include "distributions.h"
#include <pint/pint.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace py = pybind11;

std::pair<std::vector<double>, std::vector<double>> hermite(size_t order) {
    if (order == 0)
        throw std::invalid_argument("quadrature order must be positive");
    // Golub-Welsch: the Hermite Jacobi matrix has zero diagonal and
    // off-diagonal entries sqrt(k/2). Its eigenvalues are the nodes.
    std::vector<double> diagonal(order, 0.0), off_diagonal(order, 0.0);
    std::vector<double> first_row(order, 0.0);
    first_row.front() = 1.0;

    for (size_t k = 1; k < order; ++k)
        off_diagonal[k - 1] = std::sqrt(0.5 * k);

    // Implicit shifted QL, accumulating only the first eigenvector row.
    // Its squared entries give the quadrature weights up to sqrt(pi).
    const double epsilon = std::numeric_limits<double>::epsilon();

    for (size_t left = 0; left < order; ++left) {
        for (size_t iteration = 0;; ++iteration) {
            size_t right = left;

            while (right + 1 < order && std::abs(off_diagonal[right]) > epsilon * (std::abs(diagonal[right]) + std::abs(diagonal[right + 1])))
                ++right;

            if (right == left)
                break;

            if (iteration == 64)
                throw std::runtime_error("Gauss-Hermite eigensolver failed to converge");

            double shift = (diagonal[left + 1] - diagonal[left]) / (2 * off_diagonal[left]);
            shift = diagonal[right] - diagonal[left] + off_diagonal[left] / (shift + std::copysign(std::hypot(shift, 1.0), shift));
            double sine = 1.0, cosine = 1.0, correction = 0.0;

            for (size_t upper = right; upper > left; --upper) {
                const size_t lower = upper - 1;
                const double rotated = sine * off_diagonal[lower];
                const double projected = cosine * off_diagonal[lower];
                const double radius = std::hypot(shift, rotated);
                off_diagonal[upper] = radius;
                sine = radius == 0.0 ? 0.0 : rotated / radius;
                cosine = radius == 0.0 ? 1.0 : shift / radius;
                const double pivot = diagonal[upper] - correction;
                const double delta = (diagonal[lower] - pivot) * sine + 2 * cosine * projected;
                correction = sine * delta;
                diagonal[upper] = pivot + correction;
                shift = cosine * delta - projected;
                const double component = first_row[upper];
                first_row[upper] = sine * first_row[lower] + cosine * component;
                first_row[lower] = cosine * first_row[lower] - sine * component;
            }

            diagonal[left] -= correction;
            off_diagonal[left] = shift;
            off_diagonal[right] = 0.0;
        }
    }

    std::vector<size_t> indices(order);
    std::iota(indices.begin(), indices.end(), size_t{0});
    std::sort(indices.begin(), indices.end(), [&](size_t a, size_t b) { return diagonal[a] < diagonal[b]; });
    const double mass = std::sqrt(std::acos(-1.0));
    std::vector<double> nodes(order), weights(order);

    for (size_t k = 0; k < order; ++k) {
        const size_t index = indices[k];
        nodes[k] = diagonal[index];
        weights[k] = mass * first_row[index] * first_row[index];
    }

    if (order % 2 == 1)
        nodes[order / 2] = 0.0;

    return {std::move(nodes), std::move(weights)};
}

void require_positive_finite(double value, const char *name) {
    if (!std::isfinite(value) || value <= 0.0)
        throw py::value_error(std::string(name) + " must be a finite positive scalar");
}

size_t parse_sampling(py::object value) {
    if (py::isinstance<py::bool_>(value) || !py::isinstance<py::int_>(value))
        throw py::value_error("sampling must be a positive integer");
    const long long sampling = value.cast<long long>();
    if (sampling < 1)
        throw py::value_error("sampling must be a positive integer");
    return static_cast<size_t>(sampling);
}

std::vector<double> normalized_weights(py::object values, size_t expected) {
    py::module_ numpy = py::module_::import("numpy");
    if (numpy.attr("iscomplexobj")(values).cast<bool>())
        throw py::value_error("number_weights must be real");
    std::vector<double> weights = array_like_1d_to_double_vector(std::move(values));
    if (weights.size() != expected || weights.empty())
        throw py::value_error("number_weights must be a nonempty one-dimensional array matching the number of sizes or components");
    double maximum = 0.0;
    for (double weight : weights) {
        if (!std::isfinite(weight) || weight < 0.0)
            throw py::value_error("number_weights must be finite and nonnegative, with at least one positive weight");
        maximum = std::max(maximum, weight);
    }
    if (maximum == 0.0)
        throw py::value_error("number_weights must be finite and nonnegative, with at least one positive weight");
    double total = 0.0;
    for (double &weight : weights) {
        weight /= maximum;
        total += weight;
    }
    for (double &weight : weights)
        weight /= total;
    return weights;
}

ParticleSizeDistribution::ParticleSizeDistribution(py::object diameters, py::object number_weights) {
    if (!py::hasattr(diameters, "to"))
        throw py::type_error("diameters must carry length units");
    py::module_ numpy = py::module_::import("numpy");
    if (numpy.attr("iscomplexobj")(diameters.attr("magnitude")).cast<bool>())
        throw py::value_error("diameters must be real");
    diameters_ = quantity_1d_to_meters_vector(std::move(diameters));
    if (diameters_.empty())
        throw py::value_error("diameters must be a nonempty one-dimensional array");
    for (double diameter : diameters_)
        require_positive_finite(diameter, "diameters");
    weights_ = normalized_weights(std::move(number_weights), diameters_.size());
}

ParticleSizeDistribution::ParticleSizeDistribution(std::vector<double> diameters, std::vector<double> weights, bool normalize) : diameters_(std::move(diameters)), weights_(std::move(weights)) {
    for (double diameter : diameters_)
        require_positive_finite(diameter, "diameters");
    if (normalize) {
        py::gil_scoped_acquire gil;
        weights_ = normalized_weights(py::cast(weights_), diameters_.size());
    }
}

py::object ParticleSizeDistribution::diameters() const {
    return py::cast(diameters_) * get_shared_ureg().attr("meter");
}

py::array_t<double> ParticleSizeDistribution::number_fractions() const {
    py::array_t<double> result(weights_.size());
    std::copy(weights_.begin(), weights_.end(), result.mutable_data());
    return result;
}

ParticleSizeDistribution ParticleSizeDistribution::monodisperse(py::object diameter) {
    double value = quantity_scalar_to_meters(std::move(diameter));
    require_positive_finite(value, "diameter");
    return ParticleSizeDistribution({value}, {1.0}, false);
}

ParticleSizeDistribution ParticleSizeDistribution::uniform(py::object minimum, py::object maximum, size_t sampling) {
    auto [lower, upper] = bounds(std::move(minimum), std::move(maximum));
    auto [nodes, weights] = legendre_unit(sampling);
    for (double &node : nodes)
        node = lower + (upper - lower) * node;
    return ParticleSizeDistribution(std::move(nodes), std::move(weights), true);
}

ParticleSizeDistribution ParticleSizeDistribution::lognormal(py::object median, double geometric_std, size_t sampling) {
    validate_sampling(sampling);
    py::module_ numpy = py::module_::import("numpy");
    if (!py::hasattr(median, "to") || numpy.attr("asarray")(median.attr("magnitude")).attr("ndim").cast<int>() != 0)
        throw py::value_error("median_diameter must be a finite positive scalar");
    double value = quantity_scalar_to_meters(std::move(median));
    require_positive_finite(value, "median_diameter");
    if (!std::isfinite(geometric_std) || geometric_std < 1.0)
        throw py::value_error("geometric_std must be finite and at least one");
    if (geometric_std == 1.0)
        return ParticleSizeDistribution({value}, {1.0}, false);
    auto [nodes, weights] = hermite(sampling);
    const double factor = std::sqrt(2.0) * std::log(geometric_std);
    for (double &node : nodes)
        node = value * std::exp(factor * node);
    return ParticleSizeDistribution(std::move(nodes), std::move(weights), true);
}

ParticleSizeDistribution ParticleSizeDistribution::truncated_normal(py::object mean, py::object standard_deviation, py::object minimum, py::object maximum, size_t sampling) {
    double location = quantity_scalar_to_meters(std::move(mean));
    double width = quantity_scalar_to_meters(std::move(standard_deviation));
    require_positive_finite(location, "mean_diameter");
    require_positive_finite(width, "standard_deviation");
    auto [lower, upper] = bounds(std::move(minimum), std::move(maximum));
    auto [nodes, weights] = legendre_unit(sampling);
    double maximum_log_density = -INFINITY;
    for (double &node : nodes) {
        node = lower + (upper - lower) * node;
        maximum_log_density = std::max(maximum_log_density, -0.5 * std::pow((node - location) / width, 2));
    }
    for (size_t i = 0; i < weights.size(); ++i)
        weights[i] *= std::exp(-0.5 * std::pow((nodes[i] - location) / width, 2) - maximum_log_density);
    return ParticleSizeDistribution(std::move(nodes), std::move(weights), true);
}

ParticleSizeDistribution ParticleSizeDistribution::triangular(py::object minimum, py::object mode, py::object maximum, size_t sampling) {
    auto [lower, upper] = bounds(std::move(minimum), std::move(maximum));
    double peak = quantity_scalar_to_meters(std::move(mode));
    require_positive_finite(peak, "mode_diameter");
    if (peak < lower || peak > upper)
        throw py::value_error("mode_diameter must lie between the minimum and maximum diameters");
    auto [unit_nodes, unit_weights] = legendre_unit(sampling);
    std::vector<double> nodes, weights;
    double left_fraction = (peak - lower) / (upper - lower);
    if (peak > lower)
        for (size_t i = 0; i < unit_nodes.size(); ++i) {
            nodes.push_back(lower + (peak - lower) * unit_nodes[i]);
            weights.push_back(2 * unit_weights[i] * unit_nodes[i] * left_fraction);
        }
    if (peak < upper)
        for (size_t i = 0; i < unit_nodes.size(); ++i) {
            nodes.push_back(peak + (upper - peak) * unit_nodes[i]);
            weights.push_back(2 * unit_weights[i] * (1 - unit_nodes[i]) * (1 - left_fraction));
        }
    return ParticleSizeDistribution(std::move(nodes), std::move(weights), true);
}

ParticleSizeDistribution ParticleSizeDistribution::mixture(py::iterable distributions, py::object number_weights) {
    std::vector<ParticleSizeDistribution> components;
    for (py::handle item : distributions) {
        if (!py::isinstance<ParticleSizeDistribution>(item))
            throw py::value_error("distributions must be a nonempty sequence of ParticleSizeDistribution objects");
        components.push_back(item.cast<ParticleSizeDistribution>());
    }
    if (components.empty())
        throw py::value_error("distributions must be a nonempty sequence of ParticleSizeDistribution objects");
    std::vector<double> component_weights = normalized_weights(std::move(number_weights), components.size());
    std::vector<double> nodes, weights;
    for (size_t i = 0; i < components.size(); ++i)
        for (size_t j = 0; j < components[i].diameters_.size(); ++j) {
            nodes.push_back(components[i].diameters_[j]);
            weights.push_back(component_weights[i] * components[i].weights_[j]);
        }
    return ParticleSizeDistribution(std::move(nodes), std::move(weights), true);
}

std::string ParticleSizeDistribution::repr() const {
    return "ParticleSizeDistribution(samples=" + std::to_string(diameters_.size()) + ", weighting='number')";
}

void ParticleSizeDistribution::validate_sampling(size_t sampling) {
    if (sampling == 0)
        throw py::value_error("sampling must be a positive integer");
}

std::pair<double, double> ParticleSizeDistribution::bounds(py::object minimum, py::object maximum) {
    double lower = quantity_scalar_to_meters(std::move(minimum));
    double upper = quantity_scalar_to_meters(std::move(maximum));
    require_positive_finite(lower, "minimum_diameter");
    require_positive_finite(upper, "maximum_diameter");
    if (lower >= upper)
        throw py::value_error("minimum_diameter must be smaller than maximum_diameter");
    return {lower, upper};
}

std::pair<std::vector<double>, std::vector<double>> ParticleSizeDistribution::legendre_unit(size_t sampling) {
    validate_sampling(sampling);
    auto [nodes, weights] = legendre(sampling);
    for (double &node : nodes)
        node = (node + 1) / 2;
    for (double &weight : weights)
        weight /= 2;
    return {nodes, weights};
}
