#include "three_layer_sphere.h"
#include <algorithm>
#include <iomanip>
#include <sstream>

namespace {
using C = complex128;
constexpr C imaginary{0., 1.};

// Riccati functions psi = z j_n and xi = z h_n^(1). Store logarithmic
// derivatives and ratios to avoid evaluating a divergent Neumann function
// in a small core. Each table is consumed in increasing multipole order.
struct Boundary {
    C argument;
    std::vector<C> regular_derivative;
    C outgoing_derivative = imaginary;
    C inverse_xi;

    Boundary(C z, size_t order, bool need_inverse) : argument(z), inverse_xi(need_inverse ? imaginary * std::exp(-imaginary * z) : C{}) {
        const double magnitude = std::abs(z);

        if (!(magnitude > 0 && magnitude <= 1e6))
            throw std::invalid_argument("Layer size parameter must be finite and in (0, 1e6].");

        const size_t depth = std::max(order, static_cast<size_t>(magnitude + 6 * std::cbrt(magnitude))) + 32;
        regular_derivative.resize(depth + 1);

        for (size_t n = depth; n > 1; --n) {
            const C ratio = static_cast<double>(n) / z;
            regular_derivative[n - 1] = ratio - 1. / (regular_derivative[n] + ratio);
        }
    }

    C advance(size_t n) {
        const C ratio = static_cast<double>(n) / argument;
        const C step = ratio - outgoing_derivative;
        outgoing_derivative = 1. / step - ratio;
        inverse_xi /= step;
        return step;
    }
};

struct Wave {
    C regular = 1.;
    C scaled_outgoing = 0.;
};

// Represent A psi + B xi by (A, B xi^2/i). The Wronskian gives
// psi xi/i = 1/(xi'/xi - psi'/psi). The common xi_next/xi_previous
// multiplier cancels from the exterior ratio and is restored for near fields.
Wave match(Wave wave, const Boundary &inside, const Boundary &outside, C index_ratio, size_t n, bool electric) {
    if (index_ratio == 1.)
        return wave;

    const C h = inside.outgoing_derivative;
    const C product = 1. / (h - inside.regular_derivative[n]);
    C value = wave.regular * product + wave.scaled_outgoing;
    C derivative = h * value - wave.regular;

    if (electric)
        derivative *= index_ratio;
    else
        value *= index_ratio;

    const C next_h = outside.outgoing_derivative;
    const C regular = next_h * value - derivative;
    return {regular, value - regular / (next_h - outside.regular_derivative[n])};
}

struct Interface {
    size_t layer;
    C ratio;
    Boundary inside, outside;
    C propagation;
};
} // namespace

ThreeLayerSphere::ThreeLayerSphere(double diameter, double inner, double outer, Materials layers, std::shared_ptr<BaseMedium> host, size_t order)
    : CoatedSphere(order, std::move(host)), radii{diameter / 2, diameter / 2 + inner, diameter / 2 + inner + outer}, materials(std::move(layers)), requested_order(order) {
    if (!(diameter > 0 && inner >= 0 && outer >= 0 && std::isfinite(radii.back())))
        throw std::invalid_argument("core_diameter must be positive and shell thicknesses must be finite and nonnegative.");

    size_parameter = size_parameter_squared = 0;
    compute_cross_section();
}

void ThreeLayerSphere::compute_cross_section() {
    cross_section = Constants::PI * radii.back() * radii.back();
}

void ThreeLayerSphere::compute_size_parameter(const std::shared_ptr<BaseSource> &source) {
    size_parameter = source->wavenumber_vacuum * medium->get_refractive_index() * radii.back();

    if (!(size_parameter > 0 && size_parameter <= 1e6))
        throw std::invalid_argument("Exterior size parameter must be in (0, 1e6].");

    size_parameter_squared = size_parameter * size_parameter;
}

void ThreeLayerSphere::init(const std::shared_ptr<BaseSource> &source, size_t order) {
    medium->initialize(source->wavelength);
    compute_size_parameter(source);

    for (size_t layer = 0; layer < radii.size(); ++layer) {
        if (layer && radii[layer] == radii[layer - 1])
            continue;

        materials[layer]->initialize(source->wavelength);
        indices_at_wavelength[layer] = materials[layer]->get_refractive_index();
    }

    const size_t selected = order ? order : requested_order;
    compute_an_bn(selected ? selected : get_wiscombe_criterion(size_parameter));
}

void ThreeLayerSphere::compute_an_bn(size_t order) {
    solve(order ? order : max_order, false);
}

void ThreeLayerSphere::compute_cn_dn(size_t order) {
    if (cn.empty() || (order && order != max_order))
        solve(order ? order : max_order, true);
}

void ThreeLayerSphere::solve(size_t order, bool internal) {
    if (!order || !size_parameter)
        throw std::logic_error("Initialize ThreeLayerSphere with a source before computing coefficients.");

    if (order > 1100000)
        throw std::invalid_argument("Requested multipole order is too large.");

    std::vector<Interface> boundaries;
    const double host = medium->get_refractive_index();
    const double vacuum_k = size_parameter / (host * radii.back());

    for (size_t layer = 0; layer < radii.size();) {
        size_t next = layer + 1;

        while (next < radii.size() && radii[next] == radii[layer])
            ++next;

        const C index = indices_at_wavelength[layer];
        const C next_index = next < radii.size() ? indices_at_wavelength[next] : C(host);
        const double radius = vacuum_k * radii[layer];
        const double thickness = layer ? radii[layer] - radii[layer - 1] : 0.;
        boundaries.push_back({layer, next_index / index, Boundary(index * radius, order, internal), Boundary(next_index * radius, order, internal || next == radii.size()), std::exp(imaginary * index * vacuum_k * thickness)});
        layer = next;
    }

    std::vector<C> electric_external(order), magnetic_external(order);
    std::vector<C> electric_core, magnetic_core;
    std::array<Expansion, 2> electric_shells, magnetic_shells;

    if (internal) {
        electric_core.resize(order);
        magnetic_core.resize(order);

        for (auto *family : {&electric_shells, &magnetic_shells}) {
            for (auto &shell : *family) {
                shell.regular.resize(order);
                shell.outgoing.resize(order);
            }
        }
    }

    for (size_t n = 1; n <= order; ++n) {
        C previous_step = 1.;

        for (auto &boundary : boundaries) {
            const C step = boundary.inside.advance(n);

            if (boundary.layer)
                boundary.propagation *= step / previous_step;

            previous_step = boundary.outside.advance(n);
        }

        auto propagate = [&](bool is_electric, auto &core, auto &shells) {
            Wave wave;
            C scale = 1.;

            for (const auto &boundary : boundaries) {
                const auto layer = boundary.layer;

                if (layer) {
                    wave.scaled_outgoing *= boundary.propagation * boundary.propagation;

                    if (internal) {
                        auto &shell = shells[layer - 1];
                        const C inverse = boundary.inside.inverse_xi;
                        shell.regular[n - 1] = scale * wave.regular;
                        shell.outgoing[n - 1] = scale * wave.scaled_outgoing * imaginary * inverse * inverse;
                    }
                }

                wave = match(wave, boundary.inside, boundary.outside, boundary.ratio, n, is_electric);

                if (internal)
                    scale *= boundary.inside.inverse_xi / boundary.outside.inverse_xi;
            }

            if (internal) {
                const C normalization = 1. / (scale * wave.regular);

                if (!std::isfinite(std::abs(normalization)))
                    throw std::runtime_error("Internal multipole normalization is outside floating-point range.");

                core[n - 1] = normalization;

                for (auto &shell : shells) {
                    shell.regular[n - 1] *= normalization;
                    shell.outgoing[n - 1] *= normalization;

                    if (!std::isfinite(std::abs(shell.regular[n - 1])) || !std::isfinite(std::abs(shell.outgoing[n - 1])))
                        throw std::runtime_error("Internal shell coefficients are outside floating-point range.");
                }
            }

            const C inverse = boundaries.back().outside.inverse_xi;
            const C coefficient = -imaginary * inverse * inverse * wave.scaled_outgoing / wave.regular;

            if (!std::isfinite(std::abs(coefficient)))
                throw std::runtime_error("Nonfinite three-layer Mie coefficient at order " + std::to_string(n));

            return coefficient;
        };
        electric_external[n - 1] = propagate(true, electric_core, electric_shells);
        magnetic_external[n - 1] = propagate(false, magnetic_core, magnetic_shells);
    }

    max_order = order;
    an.swap(electric_external);
    bn.swap(magnetic_external);
    cn.swap(magnetic_core);
    dn.swap(electric_core);
    electric.swap(electric_shells);
    magnetic.swap(magnetic_shells);
}

std::array<ShellExpansion, 2> ThreeLayerSphere::shells() const {
    auto shell = [&](size_t i) { return ShellExpansion{radii[i + 1], indices_at_wavelength[i + 1], magnetic[i].regular, magnetic[i].outgoing, electric[i].regular, electric[i].outgoing, true}; };
    return {shell(0), shell(1)};
}

std::vector<C> ThreeLayerSphere::get_total_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    compute_cn_dn();
    return evaluate_field(x, y, z, field_type, source, false, radii[0], indices_at_wavelength[0], shells());
}

std::vector<C> ThreeLayerSphere::get_scattered_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    return evaluate_field(x, y, z, field_type, source, true, radii[0], indices_at_wavelength[0], shells());
}

std::string ThreeLayerSphere::properties_table(int precision) const {
    std::ostringstream stream;
    stream << std::setprecision(precision) << "ThreeLayerSphere radii (m) " << radii[0] << ", " << radii[1] << ", " << radii[2] << "\n";

    if (!an.empty())
        stream << "Qsca " << get_Qsca() << "  Qext " << get_Qext() << "  Qabs " << get_Qabs() << "\n";

    return stream.str();
}
