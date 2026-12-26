#include "./coreshell.h"
#include <algorithm>
#include <array>
#include <functional>
#include <tuple>

// ---------------------- Methods ---------------------------------------

void CoreShell::init(const std::shared_ptr<BaseSource> &source, const size_t _max_order) {
    if (is_displaced() && !dynamic_cast<const Gaussian *>(source.get()))
        throw std::invalid_argument("Nonzero CoreShell.position requires Gaussian illumination.");

    this->core_material->initialize(source->wavelength);
    this->shell_material->initialize(source->wavelength);
    this->medium->initialize(source->wavelength);

    this->total_diameter = this->core_diameter + 2.0 * this->shell_thickness;

    this->compute_cross_section();
    this->compute_size_parameter(source);

    this->max_order = (_max_order == 0) ? this->get_wiscombe_criterion(this->size_parameter) : _max_order;

    this->cn.clear();
    this->dn.clear();
    this->compute_an_bn(this->max_order);
}

void CoreShell::compute_size_parameter(const std::shared_ptr<BaseSource> &source) {
    const double medium_refractive_index = this->medium->get_refractive_index();

    this->x_shell = source->wavenumber_vacuum * this->total_diameter / 2.0 * medium_refractive_index;
    this->x_core = source->wavenumber_vacuum * this->core_diameter / 2.0 * medium_refractive_index;

    this->size_parameter = this->x_shell;
    this->size_parameter_squared = std::pow(this->size_parameter, 2);
}

void CoreShell::compute_cross_section() {
    this->cross_section = Constants::PI * std::pow(this->total_diameter / 2.0, 2);
}

void CoreShell::apply_medium() {
    throw std::runtime_error(
        "CoreShell::apply_medium should not be used. "
        "Relative refractive indices are computed locally in compute_an_bn."
    );
}

void CoreShell::compute_an_bn(const size_t max_order) {
    this->an.resize(max_order);
    this->bn.resize(max_order);

    const complex128 core_refractive_index = this->core_material->get_refractive_index();
    const complex128 shell_refractive_index = this->shell_material->get_refractive_index();
    const double medium_refractive_index = this->medium->get_refractive_index();

    const complex128 core_relative_refractive_index = core_refractive_index / medium_refractive_index;
    const complex128 shell_relative_refractive_index = shell_refractive_index / medium_refractive_index;
    const complex128 shell_to_core_relative_index = shell_relative_refractive_index / core_relative_refractive_index;

    const complex128 u = core_relative_refractive_index * this->x_core;
    const complex128 v = shell_relative_refractive_index * this->x_core;
    const complex128 w = shell_relative_refractive_index * this->x_shell;

    const complex128 sqrt_half_pi_v = std::sqrt(0.5 * Constants::PI * v);
    const complex128 sqrt_half_pi_w = std::sqrt(0.5 * Constants::PI * w);
    const complex128 sqrt_half_pi_x_shell = std::sqrt(0.5 * Constants::PI * this->x_shell);

    const size_t max_argument_index = static_cast<size_t>(std::max(std::abs(core_relative_refractive_index * this->x_shell), std::abs(shell_relative_refractive_index * this->x_shell)));

    const size_t number_of_downward_terms = std::max(max_order, max_argument_index) + 16;

    std::vector<complex128> pv(max_order + 1);
    std::vector<complex128> pw(max_order + 1);
    std::vector<complex128> py(max_order + 1);

    std::vector<complex128> chv(max_order + 1);
    std::vector<complex128> chw(max_order + 1);
    std::vector<complex128> chy(max_order + 1);

    std::vector<complex128> gsy(max_order + 1);
    std::vector<complex128> gs1y(max_order + 1);

    std::vector<complex128> p1y(max_order + 2);
    std::vector<complex128> ch1y(max_order + 2);

    p1y[0] = std::sin(this->x_shell);
    ch1y[0] = std::cos(this->x_shell);

    for (size_t order = 0; order < max_order + 1; ++order) {
        const double nu = static_cast<double>(order) + 1.5;

        pw[order] = sqrt_half_pi_w * Cylindrical_::Jn(nu, w);
        pv[order] = sqrt_half_pi_v * Cylindrical_::Jn(nu, v);
        py[order] = sqrt_half_pi_x_shell * Cylindrical_::Jn(nu, this->x_shell);

        chv[order] = -sqrt_half_pi_v * Cylindrical_::Yn(nu, v);
        chw[order] = -sqrt_half_pi_w * Cylindrical_::Yn(nu, w);
        chy[order] = -sqrt_half_pi_x_shell * Cylindrical_::Yn(nu, this->x_shell);

        p1y[order + 1] = py[order];
        ch1y[order + 1] = chy[order];

        gsy[order] = py[order] - complex128(0.0, 1.0) * chy[order];
        gs1y[order] = p1y[order] - complex128(0.0, 1.0) * ch1y[order];
    }

    std::vector<complex128> Du(number_of_downward_terms, 0.0);
    std::vector<complex128> Dv(number_of_downward_terms, 0.0);
    std::vector<complex128> Dw(number_of_downward_terms, 0.0);

    for (int index = static_cast<int>(number_of_downward_terms) - 1; index > 1; --index) {
        Du[index - 1] = static_cast<double>(index) / u - 1.0 / (Du[index] + static_cast<double>(index) / u);
        Dv[index - 1] = static_cast<double>(index) / v - 1.0 / (Dv[index] + static_cast<double>(index) / v);
        Dw[index - 1] = static_cast<double>(index) / w - 1.0 / (Dw[index] + static_cast<double>(index) / w);
    }

    Du.erase(Du.begin());
    Dv.erase(Dv.begin());
    Dw.erase(Dw.begin());

    std::vector<complex128> uu(max_order);
    std::vector<complex128> vv(max_order);
    std::vector<complex128> fv(max_order);
    std::vector<complex128> dns(max_order);
    std::vector<complex128> gns(max_order);
    std::vector<complex128> a1(max_order);
    std::vector<complex128> b1(max_order);

    for (size_t order = 0; order < max_order; ++order) {
        const double idx = static_cast<double>(order + 1);

        uu[order] = shell_to_core_relative_index * Du[order] - Dv[order];
        vv[order] = Du[order] / shell_to_core_relative_index - Dv[order];
        fv[order] = pv[order] / chv[order];

        dns[order] = ((uu[order] * fv[order] / pw[order]) / (uu[order] * (pw[order] - chw[order] * fv[order]) + pw[order] / pv[order] / chv[order])) + Dw[order];

        gns[order] = ((vv[order] * fv[order] / pw[order]) / (vv[order] * (pw[order] - chw[order] * fv[order]) + pw[order] / pv[order] / chv[order])) + Dw[order];

        a1[order] = dns[order] / shell_relative_refractive_index + idx / this->x_shell;
        b1[order] = shell_relative_refractive_index * gns[order] + idx / this->x_shell;

        this->an[order] = (py[order] * a1[order] - p1y[order]) / (gsy[order] * a1[order] - gs1y[order]);
        this->bn[order] = (py[order] * b1[order] - p1y[order]) / (gsy[order] * b1[order] - gs1y[order]);
    }
}

double CoatedSphere::get_Qsca() const {
    double value = 0.0;

    for (size_t it = 0; it < this->max_order; ++it) {
        const double n = static_cast<double>(it) + 1.0;
        value += (2.0 * n + 1.0) * (std::pow(std::abs(this->an[it]), 2) + std::pow(std::abs(this->bn[it]), 2));
    }

    return value * 2.0 / this->size_parameter_squared;
}

double CoatedSphere::get_Qext() const {
    double value = 0.0;

    for (size_t it = 0; it < this->max_order; ++it) {
        const double n = static_cast<double>(it) + 1.0;
        value += (2.0 * n + 1.0) * std::real(this->an[it] + this->bn[it]);
    }

    return value * 2.0 / this->size_parameter_squared;
}

double CoatedSphere::get_Qback() const {
    complex128 value = 0.0;

    for (size_t it = 0; it < this->max_order; ++it) {
        const double n = static_cast<double>(it) + 1.0;
        value += (2.0 * n + 1.0) * std::pow(-1.0, n) * (this->an[it] - this->bn[it]);
    }

    value = std::pow(std::abs(value), 2.0) / this->size_parameter_squared;
    return std::abs(value);
}

double CoatedSphere::get_Qforward() const {
    complex128 value = 0.0;

    for (size_t it = 0; it < this->max_order; ++it) {
        const double n = static_cast<double>(it) + 1.0;
        value += (2.0 * n + 1.0) * (this->an[it] + this->bn[it]);
    }

    value = std::pow(std::abs(value), 2.0) / this->size_parameter_squared;
    return std::abs(value);
}

double CoatedSphere::get_g() const {
    return this->get_spherical_asymmetry_factor();
}

std::pair<std::vector<complex128>, std::vector<complex128>> CoatedSphere::compute_s1s2(const std::vector<double> &phi) const {
    return compute_illuminated_s1s2(phi, nullptr);
}

std::pair<std::vector<complex128>, std::vector<complex128>> CoatedSphere::compute_illuminated_s1s2(const std::vector<double> &phi, const BaseSource *illumination) const {
    std::vector<complex128> S1;
    std::vector<complex128> S2;

    S1.reserve(phi.size());
    S2.reserve(phi.size());

    std::vector<double> mu;
    mu.reserve(phi.size());

    std::vector<double> prefactor = this->get_prefactor();

    if (const Gaussian *beam = dynamic_cast<const Gaussian *>(illumination)) {
        if (!dynamic_cast<const CoreShell *>(this))
            throw std::invalid_argument("Gaussian requires a homogeneous Sphere or a CoreShell.");

        const std::vector<double> coefficients = beam->beam_shape_coefficients(medium->get_refractive_index(), max_order);

        for (size_t order = 0; order < max_order; ++order)
            prefactor[order] *= coefficients[order];
    }

    for (const double angle : phi)
        mu.push_back(std::cos(angle - Constants::PI / 2.0));

    for (size_t index = 0; index < phi.size(); ++index) {
        auto [pin, taun] = this->get_pi_tau(mu[index], this->max_order);

        complex128 S1_temp = 0.0;
        complex128 S2_temp = 0.0;

        for (size_t order = 0; order < this->max_order; ++order) {
            S1_temp += prefactor[order] * (this->an[order] * pin[order] + this->bn[order] * taun[order]);
            S2_temp += prefactor[order] * (this->an[order] * taun[order] + this->bn[order] * pin[order]);
        }

        S1.push_back(S1_temp);
        S2.push_back(S2_temp);
    }

    return std::make_pair(std::move(S1), std::move(S2));
}

namespace {
using C = complex128;

struct RadialFunctions {
    C z;
    C y;
    C derivative;
};

RadialFunctions radial_functions(const size_t n, const C &kr) {
    const C j = Spherical_::jn(static_cast<double>(n), kr);
    const C y = Spherical_::yn(static_cast<double>(n), kr);
    const C jm1 = Spherical_::jn(static_cast<double>(n - 1), kr);
    return {j, y, (kr * jm1 - static_cast<double>(n) * j) / kr};
}

RadialFunctions outgoing_functions(const size_t n, const C &kr) {
    const C h = Spherical_::H1n(static_cast<double>(n), kr);
    const C hm1 = Spherical_::H1n(static_cast<double>(n - 1), kr);
    return {h, C{0.0, 0.0}, (kr * hm1 - static_cast<double>(n) * h) / kr};
}

std::array<C, 2> solve_two_by_two(const C &a, const C &b, const C &c, const C &d, const C &rhs_a, const C &rhs_b) {
    const C determinant = a * d - b * c;
    return {(rhs_a * d - b * rhs_b) / determinant, (a * rhs_b - rhs_a * c) / determinant};
}
} // namespace

void CoreShell::compute_cn_dn(const size_t requested_order) {
    const size_t order_count = requested_order == 0 ? this->max_order : requested_order;
    this->cn.resize(order_count);
    this->dn.resize(order_count);
    this->shell_m_regular.resize(order_count);
    this->shell_m_irregular.resize(order_count);
    this->shell_n_regular.resize(order_count);
    this->shell_n_irregular.resize(order_count);

    const C medium_index = this->medium->get_refractive_index();
    const C core_index = this->core_material->get_refractive_index() / medium_index;
    const C shell_index = this->shell_material->get_refractive_index() / medium_index;
    const C core_radius_argument = core_index * this->x_core;
    const C shell_inner_argument = shell_index * this->x_core;
    const C shell_outer_argument = shell_index * this->x_shell;
    const C outer_argument = C{this->x_shell, 0.0};

    // Solve the two interface conditions independently for the TE (M) and
    // TM (N) multipoles.  This is a little more verbose than the closed
    // Aden–Kerker expressions, but is much easier to audit and handles the
    // three radial regions explicitly.
    for (size_t index = 0; index < order_count; ++index) {
        const size_t n = index + 1;
        const RadialFunctions shell_j = radial_functions(n, shell_outer_argument);
        const RadialFunctions shell_i = radial_functions(n, shell_inner_argument);
        const RadialFunctions outer_j = radial_functions(n, outer_argument);
        const RadialFunctions outer_h = outgoing_functions(n, outer_argument);

        const C outer_m = outer_j.z - this->bn[index] * outer_h.z;
        const C outer_m_h = outer_j.derivative - this->bn[index] * outer_h.derivative;
        const std::array<C, 2> shell_m = solve_two_by_two(
            shell_j.z, Spherical_::yn(static_cast<double>(n), shell_outer_argument), shell_index * shell_j.derivative,
            shell_index * (shell_outer_argument * Spherical_::yn(static_cast<double>(n - 1), shell_outer_argument) - static_cast<double>(n) * Spherical_::yn(static_cast<double>(n), shell_outer_argument)) / shell_outer_argument, outer_m, outer_m_h
        );

        const C outer_n = outer_j.derivative - this->an[index] * outer_h.derivative;
        const C outer_n_h = outer_j.z - this->an[index] * outer_h.z;
        const std::array<C, 2> shell_n = solve_two_by_two(
            shell_j.derivative, (shell_outer_argument * Spherical_::yn(static_cast<double>(n - 1), shell_outer_argument) - static_cast<double>(n) * Spherical_::yn(static_cast<double>(n), shell_outer_argument)) / shell_outer_argument, shell_index * shell_j.z,
            shell_index * Spherical_::yn(static_cast<double>(n), shell_outer_argument), outer_n, outer_n_h
        );

        this->shell_m_regular[index] = shell_m[0];
        this->shell_m_irregular[index] = shell_m[1];
        this->shell_n_regular[index] = shell_n[0];
        this->shell_n_irregular[index] = shell_n[1];

        const C core_m_boundary = shell_m[0] * shell_i.z + shell_m[1] * Spherical_::yn(static_cast<double>(n), shell_inner_argument);
        const C core_n_boundary = shell_n[0] * shell_i.derivative + shell_n[1] * (shell_inner_argument * Spherical_::yn(static_cast<double>(n - 1), shell_inner_argument) - static_cast<double>(n) * Spherical_::yn(static_cast<double>(n), shell_inner_argument)) / shell_inner_argument;

        this->cn[index] = core_m_boundary / Spherical_::jn(static_cast<double>(n), core_radius_argument);
        this->dn[index] = core_n_boundary / ((core_radius_argument * Spherical_::jn(static_cast<double>(n - 1), core_radius_argument) - static_cast<double>(n) * Spherical_::jn(static_cast<double>(n), core_radius_argument)) / core_radius_argument);
    }
}

std::vector<complex128> CoatedSphere::
    evaluate_field(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source, bool scattered_only, double core_radius, complex128 core_index, std::span<const ShellExpansion> shells) const {
    const bool vector_field = field_type == "__electric_vector" || field_type == "__magnetic_vector";
    const bool magnetic = field_type == "Hx" || field_type == "Hy" || field_type == "Hz" || field_type == "|H|" || field_type == "__magnetic_vector";
    if (!magnetic && !vector_field && field_type != "Ex" && field_type != "Ey" && field_type != "Ez" && field_type != "|E|")
        throw std::invalid_argument("Invalid field_type. Must be one of: Ex, Ey, Ez, |E|, Hx, Hy, Hz, |H|");
    if (x.size() != y.size() || x.size() != z.size())
        throw std::invalid_argument("x, y, z vectors must have the same length");

    const C i_unit{0.0, 1.0};
    const double medium_index = this->medium->get_refractive_index();
    const double amplitude = source->amplitude_in_medium(medium_index);
    const C incident_x = source->polarization.jones_vector[0] * amplitude;
    const C incident_y = source->polarization.jones_vector[1] * amplitude;
    const double k_medium = source->wavenumber_vacuum * medium_index;
    const double outer_radius = shells.back().radius;
    std::vector<C> values(vector_field ? x.size() * 3 : x.size(), C{0.0, 0.0});

    auto clamp = [](double value) { return std::max(-1.0, std::min(1.0, value)); };
    auto radial = [](size_t n, const C &argument, int kind) {
        if (kind == 2)
            return outgoing_functions(n, argument);
        RadialFunctions result = radial_functions(n, argument);
        if (kind == 1) {
            result.z = result.y;
            result.derivative = (argument * Spherical_::yn(static_cast<double>(n - 1), argument) - static_cast<double>(n) * result.z) / argument;
        }
        return result;
    };

    for (size_t point = 0; point < x.size(); ++point) {
        const double radius = std::sqrt(x[point] * x[point] + y[point] * y[point] + z[point] * z[point]);
        if (scattered_only && radius < outer_radius)
            continue;

        const bool in_core = radius < core_radius;
        const auto shell = std::find_if(shells.begin(), shells.end(), [radius](const auto &layer) { return radius < layer.radius; });
        const C index_at_point = in_core ? core_index : (shell != shells.end() ? shell->index : medium_index);
        const C impedance_factor = magnetic ? index_at_point / (Constants::MU0 * Constants::LIGHT_SPEED) : C{1.0, 0.0};
        const C e0x = (magnetic ? -incident_y : incident_x) * impedance_factor;
        const C e0y = (magnetic ? incident_x : incident_y) * impedance_factor;
        const C argument = source->wavenumber_vacuum * index_at_point * radius;

        if (in_core && std::abs(argument) < 1e-15) {
            // The electric dipole coefficient in the core determines the regular field at the origin.
            const C center_coefficient = magnetic ? this->cn.front() : this->dn.front();
            const C center_x = center_coefficient * e0x;
            const C center_y = center_coefficient * e0y;
            if (vector_field) {
                values[3 * point] = center_x;
                values[3 * point + 1] = center_y;
                values[3 * point + 2] = 0;
            } else if (field_type == "Ex" || field_type == "Hx")
                values[point] = center_x;
            else if (field_type == "Ey" || field_type == "Hy")
                values[point] = center_y;
            else if (field_type == "|E|" || field_type == "|H|")
                values[point] = std::hypot(std::abs(center_x), std::abs(center_y));
            continue;
        }

        const double theta = std::acos(clamp(z[point] / radius));
        const double phi = std::atan2(y[point], x[point]);
        const double st = std::sin(theta), ct = std::cos(theta);
        const double sp = std::sin(phi), cp = std::cos(phi);
        auto [pi, tau] = this->get_pi_tau(std::cos(theta), this->max_order);

        C erx{}, etx{}, epx{}, ery{}, ety{}, epy{};
        for (size_t index = 0; index < this->max_order; ++index) {
            const size_t n = index + 1;
            const double nd = static_cast<double>(n);
            const C en = C{std::cos(Constants::PI * n / 2.0), std::sin(Constants::PI * n / 2.0)} * (2.0 * nd + 1.0) / (nd * (nd + 1.0));
            const C nn1 = nd * (nd + 1.0);
            const C p1 = pi[index] * st;
            C mx, nx, my, ny, md, ndv;
            if (scattered_only) {
                const RadialFunctions f = radial(n, C{k_medium * radius, 0.0}, 2);
                mx = -this->bn[index] * f.z;
                nx = -this->an[index] * f.z;
                md = -this->bn[index] * f.derivative;
                ndv = -this->an[index] * f.derivative;
                my = mx;
                ny = nx;
            } else if (in_core) {
                const RadialFunctions f = radial(n, argument, 0);
                mx = this->cn[index] * f.z;
                nx = this->dn[index] * f.z;
                md = this->cn[index] * f.derivative;
                ndv = this->dn[index] * f.derivative;
                my = mx;
                ny = nx;
            } else if (shell != shells.end()) {
                const RadialFunctions f = radial(n, argument, 0);
                const RadialFunctions fy = radial(n, argument, shell->outgoing ? 2 : 1);
                mx = shell->m_regular[index] * f.z + shell->m_second[index] * fy.z;
                nx = shell->n_regular[index] * f.z + shell->n_second[index] * fy.z;
                md = shell->m_regular[index] * f.derivative + shell->m_second[index] * fy.derivative;
                ndv = shell->n_regular[index] * f.derivative + shell->n_second[index] * fy.derivative;
                my = mx;
                ny = nx;
            } else {
                const RadialFunctions fj = radial(n, C{k_medium * radius, 0.0}, 0);
                const RadialFunctions fh = radial(n, C{k_medium * radius, 0.0}, 2);
                mx = fj.z - this->bn[index] * fh.z;
                nx = fj.z - this->an[index] * fh.z;
                md = fj.derivative - this->bn[index] * fh.derivative;
                ndv = fj.derivative - this->an[index] * fh.derivative;
                my = mx;
                ny = nx;
            }
            // Curl swaps the M and N families; rotate the incident polarization
            // and scale by the local wave admittance to obtain H from E.
            if (magnetic) {
                std::swap(mx, nx);
                std::swap(my, ny);
                std::swap(md, ndv);
            }
            const C mor_t = cp * pi[index] * mx, mor_p = -sp * tau[index] * mx;
            const C mer_t = sp * pi[index] * my, mer_p = cp * tau[index] * my;
            const C ner_r = cp * nn1 * p1 * (nx / argument);
            const C ner_t = cp * tau[index] * ndv, ner_p = -sp * pi[index] * ndv;
            const C nor_r = sp * nn1 * p1 * (ny / argument);
            const C nor_t = sp * tau[index] * ndv, nor_p = cp * pi[index] * ndv;
            erx += en * (-i_unit * ner_r);
            etx += en * (mor_t - i_unit * ner_t);
            epx += en * (mor_p - i_unit * ner_p);
            ery += en * (-i_unit * nor_r);
            ety += en * (mer_t - i_unit * nor_t);
            epy += en * (mer_p - i_unit * nor_p);
        }
        C er = e0x * erx + e0y * ery, et = e0x * etx + e0y * ety, ep = e0x * epx + e0y * epy;
        const C ex = er * st * cp + et * ct * cp - ep * sp;
        const C ey = er * st * sp + et * ct * sp + ep * cp;
        const C ez = er * ct - et * st;
        if (vector_field) {
            values[3 * point] = ex;
            values[3 * point + 1] = ey;
            values[3 * point + 2] = ez;
        } else if (field_type == "Ex" || field_type == "Hx")
            values[point] = ex;
        else if (field_type == "Ey" || field_type == "Hy")
            values[point] = ey;
        else if (field_type == "Ez" || field_type == "Hz")
            values[point] = ez;
        else
            values[point] = std::sqrt(std::norm(ex) + std::norm(ey) + std::norm(ez));
    }
    return values;
}

std::vector<complex128> CoreShell::get_total_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    if (this->cn.size() != this->max_order || this->dn.size() != this->max_order)
        this->compute_cn_dn(this->max_order);
    const ShellExpansion shell{total_diameter / 2, shell_material->get_refractive_index(), shell_m_regular, shell_m_irregular, shell_n_regular, shell_n_irregular, false};
    return evaluate_field(x, y, z, field_type, source, false, core_diameter / 2, core_material->get_refractive_index(), {&shell, 1});
}

std::vector<complex128> CoreShell::get_scattered_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    if (this->an.size() != this->max_order || this->bn.size() != this->max_order)
        this->compute_an_bn(this->max_order);
    const ShellExpansion shell{total_diameter / 2, shell_material->get_refractive_index(), shell_m_regular, shell_m_irregular, shell_n_regular, shell_n_irregular, false};
    return evaluate_field(x, y, z, field_type, source, true, core_diameter / 2, core_material->get_refractive_index(), {&shell, 1});
}

std::string CoreShell::properties_table(int precision) const {
    std::string output;

    // Table header
    append_property_format(output, "\n");
    append_property_format(output, "+-------------------+------------------------------+-----------+\n");
    append_property_format(output, "| name              | value                        | unit      |\n");
    append_property_format(output, "+-------------------+------------------------------+-----------+\n");

    // Geometry and indices (these are CoreShell members)
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "core_diameter", precision, this->core_diameter, "m");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "shell_thickness", precision, this->shell_thickness, "m");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "total_diameter", precision, this->total_diameter, "m");

    append_property_format(output, "| %-17s | %14.*e + %14.*ei | %-9s |\n", "core_n", precision, std::real(this->core_material->get_refractive_index()), precision, std::imag(this->core_material->get_refractive_index()), "RIU");

    append_property_format(output, "| %-17s | %14.*e + %14.*ei | %-9s |\n", "shell_n", precision, std::real(this->shell_material->get_refractive_index()), precision, std::imag(this->shell_material->get_refractive_index()), "RIU");

    double radius = 0.5 * this->total_diameter;
    double volume = (4.0 / 3.0) * Constants::PI * std::pow(radius, 3);

    // BaseScatterer computed properties (assumed to exist as members)
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "size_parameter", precision, this->size_parameter, "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "radius", precision, radius, "m");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "volume", precision, volume, "m^3");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "cross_section", precision, this->cross_section, "m^2");

    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "g", precision, this->get_g(), "1");

    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qsca", precision, this->get_Qsca(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qext", precision, this->get_Qext(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qabs", precision, this->get_Qabs(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qback", precision, this->get_Qback(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qratio", precision, this->get_Qratio(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Qpr", precision, this->get_Qpr(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Csca", precision, this->get_Csca(), "m^2");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Cext", precision, this->get_Cext(), "m^2");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Cabs", precision, this->get_Cabs(), "m^2");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Cback", precision, this->get_Cback(), "m^2");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Cratio", precision, this->get_Cratio(), "1");
    append_property_format(output, "| %-17s | %14.*e                   | %-9s |\n", "Cpr", precision, this->get_Cpr(), "m^2");

    append_property_format(output, "+-------------------+------------------------------+-----------+\n");
    append_property_format(output, "\n");

    return output;
}
